import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.spatial.distance import pdist
from scipy.stats import f_oneway

from secondary_motility import (
    bootstrap_rescue,
    euclidean_permutation_tests,
    pairwise_multivariate_comparisons,
    pc_score_comparisons,
)

COMPARISONS = [("CK423", "RK218"), ("CK423", "RK219")]


def test_pc_scores_have_one_four_test_holm_family_and_signed_effect_sizes():
    pc1 = np.r_[np.arange(10, 15), np.arange(5), np.arange(20, 25)]
    scores = pd.DataFrame({
        "genotype": np.repeat(["CK423", "RK218", "RK219"], 5),
        "PC1": pc1, "PC2": -pc1,
    })
    result = pc_score_comparisons(scores, COMPARISONS)
    assert result["component"].tolist() == ["PC1", "PC1", "PC2", "PC2"]
    assert result["n_group1_eligible_worms"].tolist() == [5] * 4
    assert result["n_group2_eligible_worms"].tolist() == [5] * 4
    assert result["group1_median"].tolist() == [12, 12, -12, -12]
    assert result["group2_iqr"].tolist() == [2] * 4
    assert result["u_statistic"].tolist() == [25, 0, 0, 25]
    assert result["rank_biserial_correlation"].tolist() == [1, -1, -1, 1]
    np.testing.assert_allclose(result["p_value_unadjusted"], 2 / 252)
    np.testing.assert_allclose(result["p_value_adjusted"], 8 / 252)
    assert result["significance_stars"].tolist() == ["*"] * 4


def test_permutation_statistics_match_distance_formulas_and_seeded_reference():
    a = np.array([[0, 0], [1, 1], [0, 2]])
    b = np.array([[3, 2], [5, 4], [6, 3], [5, 6]])
    pool = np.vstack([a, b])

    def distance_statistics(group_a, group_b):
        total = pdist(np.vstack([group_a, group_b]), "sqeuclidean").sum() / len(pool)
        within = sum(pdist(group, "sqeuclidean").sum() / len(group) for group in (group_a, group_b))
        pseudo_f = (total - within) / (within / (len(pool) - 2))
        distances = [np.linalg.norm(group - group.mean(axis=0), axis=1) for group in (group_a, group_b)]
        return pseudo_f, (total - within) / total, f_oneway(*distances).statistic

    expected = distance_statistics(a, b)
    rng = np.random.default_rng(201)
    reference_f = []
    for _ in range(99):
        order = rng.permutation(len(pool))
        reference_f.append(np.asarray(distance_statistics(pool[order[:len(a)]], pool[order[len(a):]]))[[0, 2]])
    reference_f = np.asarray(reference_f)
    thresholds = np.asarray(expected)[[0, 2]]
    p = (1 + ((reference_f > thresholds) | np.isclose(reference_f, thresholds)).sum(axis=0)) / 100

    result = euclidean_permutation_tests(a, b, permutations=99, seed=201)
    assert result == euclidean_permutation_tests(a, b, permutations=99, seed=201)
    assert [result[k] for k in ("permanova_pseudo_f", "permanova_r_squared", "permdisp_f")] == pytest.approx(expected)
    assert [result["permanova_p_value_unadjusted"], result["permdisp_p_value_unadjusted"]] == pytest.approx(p)


def test_pairwise_multivariate_tests_flag_dispersion_and_adjust_separate_families():
    radii = np.arange(1., 7.)
    wide_group = np.column_stack((np.r_[-radii, radii], np.zeros(12)))
    groups = {"CK423": np.zeros((12, 2)), "RK218": wide_group, "RK219": wide_group + [20, 0]}
    result = pairwise_multivariate_comparisons(groups, COMPARISONS, permutations=499, seed=99)
    assert result["random_seed"].tolist() == [99, 100]
    assert result["permanova_r_squared"].iloc[0] == pytest.approx(0)
    assert result["permanova_p_value_unadjusted"].iloc[0] == 1
    assert result["potential_dispersion_limitation"].tolist() == [True, True]
    for name in ("permanova", "permdisp"):
        first, second = sorted(result[f"{name}_p_value_unadjusted"])
        adjusted = sorted(result[f"{name}_p_value_adjusted"])
        assert adjusted == pytest.approx([min(1, 2 * first), min(1, max(2 * first, second))])


def test_rescue_geometry_is_unbounded_and_bootstrap_resamples_both_references():
    groups = {
        "N2": np.array([[4, -2], [4, 2]]),
        "CK423": np.array([[0, -1], [0, 1]]),
        "RK218": np.array([[6, 1], [6, 1]]),
        "RK219": np.array([[-1, -2], [-1, -2]]),
    }
    rescue = bootstrap_rescue(groups, "CK423", "N2", iterations=600, seed=57).set_index("genotype")
    pd.testing.assert_frame_equal(
        rescue, bootstrap_rescue(groups, "CK423", "N2", iterations=600, seed=57).set_index("genotype")
    )
    assert rescue["percent_rescue"].tolist() == [100, 0, 150, -25]
    assert rescue["perpendicular_distance"].tolist() == [0, 0, 1, 2]
    for label, anchor in (("N2", 100), ("CK423", 0)):
        assert rescue.loc[label, ["percent_rescue_ci_low", "percent_rescue_ci_high"]].tolist() == [anchor, anchor]
        assert rescue.loc[label, ["perpendicular_distance_ci_low", "perpendicular_distance_ci_high"]].tolist() == [0, 0]
    assert rescue.loc["RK218", "percent_rescue_ci_low"] < 150
    assert rescue.loc["RK218", "perpendicular_distance_ci_high"] > 1

    # Independent direct re-projection of the seeded draws, including both uncertain references.
    rngs = [np.random.default_rng(child) for child in np.random.SeedSequence(57).spawn(len(groups))]
    draws = [matrix[rng.integers(len(matrix), size=(600, len(matrix)))].mean(axis=1)
             for matrix, rng in zip(groups.values(), rngs, strict=True)]
    projection = []
    distance = []
    for n2, ck423, rk218 in zip(*draws[:3], strict=True):
        direction = n2 - ck423
        unit = direction / np.linalg.norm(direction)
        projected_length = np.dot(rk218 - ck423, unit)
        projection.append(100 * projected_length / np.linalg.norm(direction))
        distance.append(np.linalg.norm(rk218 - ck423 - projected_length * unit))
    np.testing.assert_allclose(
        rescue.loc["RK218", ["percent_rescue_ci_low", "percent_rescue_ci_high"]].to_numpy(),
        np.quantile(projection, [0.025, 0.975]),
    )
    np.testing.assert_allclose(
        rescue.loc["RK218", ["perpendicular_distance_ci_low", "perpendicular_distance_ci_high"]].to_numpy(),
        np.quantile(distance, [0.025, 0.975]),
    )


def test_missing_phenotype_and_coincident_rescue_references_fail_clearly():
    complete = np.array([[0, 0], [1, 0]])
    with pytest.raises(ValueError, match="finite complete-case"):
        euclidean_permutation_tests(complete, np.full((2, 2), np.nan), permutations=9, seed=2)
    with pytest.raises(ValueError, match="centroids coincide"):
        bootstrap_rescue({"a": complete, "b": complete}, "a", "b", iterations=20, seed=2)


def test_saved_notebook_wires_secondary_analyses_to_existing_pca_and_separate_outputs():
    notebook_path = Path(__file__).parents[1] / "02_Analysis_and_Plotting.ipynb"
    cells = json.loads(notebook_path.read_bytes())["cells"]
    primary = next(i for i, cell in enumerate(cells) if "n_planned=14" in "".join(cell["source"]))
    secondary = next(i for i, cell in enumerate(cells) if "from secondary_motility import" in "".join(cell["source"]))
    source = "".join(cells[secondary]["source"])
    assert secondary > primary
    assert cells[secondary - 1]["cell_type"] == "markdown"
    assert "primary_z.loc[secondary_group_labels.eq(genotype)]" in source
    assert "pc_score_comparisons(multivariate_motility_pca_scores, PLANNED_WORM_LEVEL_COMPARISONS)" in source
    assert "permutations=9_999" in source
    assert "iterations=10_000" in source
    assert "STATISTICS_DIR / 'pc_score_comparisons.csv'" in source
    assert "STATISTICS_DIR / 'permanova_permdisp_results.csv'" in source
    assert "STATISTICS_DIR / 'multivariate_phenotypic_rescue.csv'" in source
