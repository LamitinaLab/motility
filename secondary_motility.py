"""Secondary worm-level analyses of the existing complete-case PCA cohort."""

from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from motility_pipeline import holm_adjust_pvalues, rank_biserial_from_u


def pc_score_comparisons(
    scores: pd.DataFrame, comparisons: Sequence[tuple[str, str]]
) -> pd.DataFrame:
    """Test PC1 and PC2, with a single Holm family across both components."""
    genotypes = scores["genotype"].astype(str)
    rows = []
    for component in ("PC1", "PC2"):
        for group1, group2 in comparisons:
            a = scores.loc[genotypes.eq(group1), component].astype(float)
            b = scores.loc[genotypes.eq(group2), component].astype(float)
            a, b = a[np.isfinite(a)], b[np.isfinite(b)]
            if a.empty or b.empty:
                raise ValueError(f"No eligible {component} scores for {group1} versus {group2}.")
            u, p = mannwhitneyu(a, b, alternative="two-sided")
            rows.append({
                "component": component, "group1": group1, "group2": group2,
                "n_group1_eligible_worms": len(a), "n_group2_eligible_worms": len(b),
                "group1_median": a.median(), "group1_iqr": a.quantile(0.75) - a.quantile(0.25),
                "group2_median": b.median(), "group2_iqr": b.quantile(0.75) - b.quantile(0.25),
                "u_statistic": u, "rank_biserial_correlation": rank_biserial_from_u(u, len(a), len(b)),
                "p_value_unadjusted": p,
            })
    results = pd.DataFrame(rows)
    results["p_value_adjusted"] = holm_adjust_pvalues(results["p_value_unadjusted"])
    results["significance_stars"] = pd.cut(
        results["p_value_adjusted"], [-np.inf, 0.0001, 0.001, 0.01, 0.05, np.inf],
        labels=["****", "***", "**", "*", "ns"], right=False,
    ).astype(str)
    return results


def _group_matrix(values: np.ndarray, *, min_worms: int = 1) -> np.ndarray:
    matrix = np.asarray(values, dtype=float)
    if matrix.ndim != 2 or matrix.shape[0] < min_worms or matrix.shape[1] == 0:
        raise ValueError(f"Each genotype must have at least {min_worms} worm(s) and one phenotype.")
    if not np.isfinite(matrix).all():
        raise ValueError("Multivariate analyses require finite complete-case phenotype values.")
    return matrix


def _f_ratio(between: float, within: float, residual_df: int) -> float:
    if within == 0:
        return np.inf if between > 0 else 0.0
    return between / (within / residual_df)


def _pair_statistics(a: np.ndarray, b: np.ndarray) -> tuple[float, float, float, float, float]:
    """Euclidean PERMANOVA and centroid-based PERMDISP for one allocation."""
    n_a, n_b = len(a), len(b)
    size_factor = n_a * n_b / (n_a + n_b)
    residual_df = n_a + n_b - 2
    centroid_a, centroid_b = a.mean(axis=0), b.mean(axis=0)
    squared_a = np.square(a - centroid_a).sum(axis=1)
    squared_b = np.square(b - centroid_b).sum(axis=1)

    # For Euclidean distances, the distance-based sums of squares equal these
    # sums of squared deviations in the original standardized feature space.
    between = size_factor * np.square(centroid_a - centroid_b).sum()
    within = squared_a.sum() + squared_b.sum()
    pseudo_f = _f_ratio(between, within, residual_df)
    r_squared = between / (between + within) if between + within > 0 else 0.0

    distance_a, distance_b = np.sqrt(squared_a), np.sqrt(squared_b)
    mean_a, mean_b = distance_a.mean(), distance_b.mean()
    dispersion_between = size_factor * (mean_a - mean_b) ** 2
    dispersion_within = np.square(distance_a - mean_a).sum() + np.square(distance_b - mean_b).sum()
    dispersion_f = _f_ratio(dispersion_between, dispersion_within, residual_df)
    return pseudo_f, r_squared, dispersion_f, mean_a, mean_b


def euclidean_permutation_tests(
    group1: np.ndarray, group2: np.ndarray, *, permutations: int, seed: int
) -> dict[str, float]:
    """Run both pairwise tests on fixed-size label permutations with plus-one p-values."""
    a, b = _group_matrix(group1, min_worms=2), _group_matrix(group2, min_worms=2)
    if a.shape[1] != b.shape[1] or permutations < 1:
        raise ValueError("Use the same phenotype columns for both groups and at least one permutation.")
    samples = np.vstack([a, b])
    observed = _pair_statistics(a, b)
    permuted_f = np.empty((permutations, 2))
    rng = np.random.default_rng(seed)
    for i in range(permutations):
        shuffled = samples[rng.permutation(len(samples))]
        permuted_f[i] = np.asarray(_pair_statistics(shuffled[:len(a)], shuffled[len(a):]))[[0, 2]]

    observed_f = np.asarray(observed)[[0, 2]]
    # Count ties despite harmless roundoff from a different summation order.
    extreme = (permuted_f >= observed_f) | np.isclose(permuted_f, observed_f, rtol=1e-12, atol=1e-14)
    p_permanova, p_permdisp = (1 + extreme.sum(axis=0)) / (1 + permutations)
    return {
        "permanova_pseudo_f": observed[0], "permanova_r_squared": observed[1],
        "permanova_p_value_unadjusted": p_permanova,
        "permdisp_f": observed[2], "permdisp_p_value_unadjusted": p_permdisp,
        "group1_mean_distance_to_centroid": observed[3], "group2_mean_distance_to_centroid": observed[4],
    }


def pairwise_multivariate_comparisons(
    groups: Mapping[str, np.ndarray], comparisons: Sequence[tuple[str, str]], *, permutations: int, seed: int
) -> pd.DataFrame:
    """Report separate Holm families for pairwise PERMANOVA and PERMDISP."""
    rows = []
    for offset, (group1, group2) in enumerate(comparisons):
        a, b = groups[group1], groups[group2]
        pair_seed = seed + offset
        rows.append({
            "group1": group1, "group2": group2,
            "n_group1_eligible_worms": len(a), "n_group2_eligible_worms": len(b),
            **euclidean_permutation_tests(a, b, permutations=permutations, seed=pair_seed),
            "permutations": permutations, "random_seed": pair_seed,
        })
    results = pd.DataFrame(rows)
    for test in ("permanova", "permdisp"):
        results[f"{test}_p_value_adjusted"] = holm_adjust_pvalues(results[f"{test}_p_value_unadjusted"])
    results["potential_dispersion_limitation"] = results["permdisp_p_value_unadjusted"].lt(0.05)
    return results


def _rescue_coordinates(centroids: np.ndarray, origin_index: int, target_index: int):
    displacements = centroids - centroids[:, [origin_index]]
    axes = displacements[:, target_index]
    squared_lengths = np.square(axes).sum(axis=1)
    if (squared_lengths <= np.finfo(float).eps ** 2).any():
        raise ValueError("A rescue axis is undefined because the reference centroids coincide.")
    projected = (displacements * axes[:, None]).sum(axis=2) / squared_lengths[:, None]
    off_axis = np.linalg.norm(displacements - projected[..., None] * axes[:, None], axis=2)
    return 100 * projected, off_axis


def bootstrap_rescue(
    groups: Mapping[str, np.ndarray], origin: str, target: str, *, iterations: int, seed: int
) -> pd.DataFrame:
    """Project each genotype centroid and bootstrap both rescue coordinates by worm."""
    if iterations < 1:
        raise ValueError("At least one bootstrap iteration is required.")
    labels = list(groups)
    matrices = [_group_matrix(groups[label]) for label in labels]
    reference_indices = (labels.index(origin), labels.index(target))

    observed_centroids = np.stack([matrix.mean(axis=0) for matrix in matrices])[None, ...]
    percent, distance = _rescue_coordinates(observed_centroids, *reference_indices)
    generators = [np.random.default_rng(child) for child in np.random.SeedSequence(seed).spawn(len(labels))]
    boot_percent = np.empty((iterations, len(labels)))
    boot_distance = np.empty_like(boot_percent)
    for start in range(0, iterations, 256):
        stop = min(start + 256, iterations)
        batch_centroids = []
        for matrix, rng in zip(matrices, generators, strict=True):
            indices = rng.integers(len(matrix), size=(stop - start, len(matrix)))
            batch_centroids.append(matrix[indices].mean(axis=1))
        boot_percent[start:stop], boot_distance[start:stop] = _rescue_coordinates(
            np.stack(batch_centroids, axis=1), *reference_indices
        )

    percent_low, percent_high = np.quantile(boot_percent, [0.025, 0.975], axis=0)
    distance_low, distance_high = np.quantile(boot_distance, [0.025, 0.975], axis=0)
    return pd.DataFrame({
        "genotype": labels, "n_complete_case_worms": [len(matrix) for matrix in matrices],
        "percent_rescue": percent[0],
        "percent_rescue_ci_low": percent_low, "percent_rescue_ci_high": percent_high,
        "perpendicular_distance": distance[0],
        "perpendicular_distance_ci_low": distance_low, "perpendicular_distance_ci_high": distance_high,
        "bootstrap_iterations": iterations, "bootstrap_seed": seed,
    })
