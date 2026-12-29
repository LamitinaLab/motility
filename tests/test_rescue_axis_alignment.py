import numpy as np
import pandas as pd
import pytest

from rescue_axis_alignment import extend_rescue_with_pc1
from secondary_motility import bootstrap_rescue


def _example():
    groups = {
        "N2": np.array([[4., 1.], [4., -1.], [5., 0.]]),
        "CK423": np.array([[0., 0.], [0., 1.], [1., -1.]]),
        "RK218": np.array([[2., 2.], [3., 1.], [2., 0.]]),
        "RK219": np.array([[1., -2.], [2., -1.], [1., -1.]]),
    }
    rescue = bootstrap_rescue(groups, "CK423", "N2", iterations=200, seed=11)
    return groups, rescue


def test_alignment_contributions_sum_and_sign_invariance():
    groups, rescue = _example()
    basis = np.eye(2)
    result, summary = extend_rescue_with_pc1(
        rescue, groups, basis, "CK423", "N2", iterations=500, seed=17
    )
    flipped, flipped_summary = extend_rescue_with_pc1(
        rescue, groups, np.diag([-1., 1.]), "CK423", "N2", iterations=500, seed=17
    )
    assert summary["component_percentages"].sum() == pytest.approx(100)
    assert summary["absolute_cosine"] == pytest.approx(flipped_summary["absolute_cosine"])
    assert summary["angle_degrees"] == pytest.approx(flipped_summary["angle_degrees"])
    assert summary["pc1_pc2_percentage"] == pytest.approx(100)
    for column in ("pc1_percent_rescue", "pc1_percent_rescue_ci_low", "pc1_percent_rescue_ci_high"):
        np.testing.assert_allclose(result[column], flipped[column])
    pd.testing.assert_frame_equal(result[rescue.columns], rescue)
    repeated, _ = extend_rescue_with_pc1(
        rescue, groups, basis, "CK423", "N2", iterations=500, seed=17
    )
    pd.testing.assert_frame_equal(result, repeated)


def test_near_zero_reference_pc1_denominator_is_explicitly_undefined():
    groups = {
        "CK423": np.array([[0., 0.], [0., 0.]]),
        "N2": np.array([[0., 2.], [0., 2.]]),
        "RK218": np.array([[1., 1.], [1., 1.]]),
    }
    rescue = bootstrap_rescue(groups, "CK423", "N2", iterations=20, seed=1)
    result, summary = extend_rescue_with_pc1(
        rescue, groups, np.eye(2), "CK423", "N2", iterations=100, seed=2
    )
    assert summary["status"] == "undefined_or_unstable_reference_denominator"
    assert summary["invalid_bootstrap_draws"] == 100
    assert result["pc1_percent_rescue"].isna().all()
    assert result["pc1_percent_rescue_ci_low"].isna().all()


def test_instability_in_one_bootstrap_draw_reports_undefined_ci():
    groups = {
        "CK423": np.array([[0., 0.], [0., 0.]]),
        "N2": np.array([[0., 2.], [2., 2.]]),
        "RK218": np.array([[1., 1.], [1., 1.]]),
    }
    rescue = bootstrap_rescue(groups, "CK423", "N2", iterations=30, seed=1)
    result, summary = extend_rescue_with_pc1(
        rescue, groups, np.eye(2), "CK423", "N2", iterations=100, seed=2
    )
    assert summary["invalid_bootstrap_draws"] > 0
    assert np.isfinite(result["pc1_percent_rescue"]).all()
    assert result["pc1_percent_rescue_ci_low"].isna().all()


def test_seven_component_axis_fractions_sum_to_one_hundred_percent():
    groups = {
        "CK423": np.zeros((3, 7)),
        "N2": np.tile([4., 2., 1., 0., 0., 0., 0.], (3, 1)),
        "RK218": np.tile([2., 1., 0., 0., 0., 0., 0.], (3, 1)),
    }
    rescue = bootstrap_rescue(groups, "CK423", "N2", iterations=20, seed=3)
    result, summary = extend_rescue_with_pc1(
        rescue, groups, np.eye(7), "CK423", "N2", iterations=100, seed=4
    )
    fractions = result.loc[0, [f"rescue_axis_squared_fraction_PC{i}" for i in range(1, 8)]]
    assert fractions.sum() == pytest.approx(1.0, abs=1e-12)
    assert summary["component_percentages"].sum() == pytest.approx(100.0, abs=1e-10)
    assert summary["pc1_pc2_percentage"] == pytest.approx(100 * 20 / 21)
