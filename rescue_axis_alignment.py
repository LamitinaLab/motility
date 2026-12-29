"""Alignment of the seven-phenotype rescue vector with the fixed PCA basis."""

from collections.abc import Mapping

import numpy as np
import pandas as pd


def extend_rescue_with_pc1(
    rescue: pd.DataFrame,
    groups: Mapping[str, np.ndarray],
    components: np.ndarray,
    origin: str,
    target: str,
    *,
    iterations: int,
    seed: int,
    denominator_relative_tolerance: float = 1e-8,
) -> tuple[pd.DataFrame, dict]:
    """Append fixed-basis PC1 rescue and axis geometry without changing existing columns.

    A bootstrap CI is undefined if even one reference draw has a near-zero PC1
    denominator. The invalid count and stability status are reported explicitly.
    """
    if iterations < 1:
        raise ValueError("At least one bootstrap iteration is required.")
    labels = list(groups)
    if set(rescue["genotype"]) != set(labels) or len(rescue) != len(labels):
        raise ValueError("Rescue rows must match genotype groups exactly.")
    matrices = [np.asarray(groups[label], dtype=float) for label in labels]
    widths = {matrix.shape[1] for matrix in matrices if matrix.ndim == 2}
    if len(widths) != 1 or any(len(matrix) == 0 or not np.isfinite(matrix).all() for matrix in matrices):
        raise ValueError("Groups require nonempty finite complete-case matrices of equal width.")
    width = widths.pop()
    basis = np.asarray(components, dtype=float)
    if basis.shape != (width, width) or not np.isfinite(basis).all():
        raise ValueError("The fixed PCA basis must be a finite square component matrix.")
    if not np.allclose(basis @ basis.T, np.eye(width), atol=1e-10):
        raise ValueError("The PCA components must form an orthonormal basis.")
    if origin not in groups or target not in groups or origin == target:
        raise ValueError("The reference genotypes must be distinct and present.")

    centroids = np.stack([matrix.mean(axis=0) for matrix in matrices])
    axis = centroids[labels.index(target)] - centroids[labels.index(origin)]
    axis_length = float(np.linalg.norm(axis))
    if axis_length <= np.finfo(float).eps:
        raise ValueError("The seven-dimensional reference rescue axis is undefined.")
    basis_projection = basis @ axis
    contributions = np.square(basis_projection) / axis_length**2
    cosine = float(abs(basis_projection[0]) / axis_length)
    angle = float(np.degrees(np.arccos(np.clip(cosine, 0, 1))))
    threshold = max(float(np.finfo(float).eps), denominator_relative_tolerance * axis_length)
    denominator = float(basis_projection[0])

    # Use numeric group means directly; no PCA model or standardized input is refitted.
    pc1_means = centroids @ basis[0]
    observed = np.full(len(labels), np.nan)
    if abs(denominator) > threshold:
        observed = 100 * (pc1_means - pc1_means[labels.index(origin)]) / denominator
        observed[labels.index(origin)] = 0.0
        observed[labels.index(target)] = 100.0

    rngs = [np.random.default_rng(child) for child in np.random.SeedSequence(seed).spawn(len(labels))]
    draws = np.empty((iterations, len(labels)))
    for start in range(0, iterations, 256):
        stop = min(start + 256, iterations)
        for index, (matrix, rng) in enumerate(zip(matrices, rngs, strict=True)):
            sampled = rng.integers(len(matrix), size=(stop - start, len(matrix)))
            draws[start:stop, index] = (matrix[sampled].mean(axis=1) @ basis[0])
    boot_denominator = draws[:, labels.index(target)] - draws[:, labels.index(origin)]
    invalid = ~np.isfinite(boot_denominator) | (np.abs(boot_denominator) <= threshold)
    intervals = np.full((2, len(labels)), np.nan)
    if np.isfinite(observed).all() and not invalid.any():
        ratios = 100 * (draws - draws[:, [labels.index(origin)]]) / boot_denominator[:, None]
        intervals = np.quantile(ratios, [0.025, 0.975], axis=0)
        intervals[:, labels.index(origin)] = 0.0
        intervals[:, labels.index(target)] = 100.0

    augmented = rescue.copy()
    row_index = {label: index for index, label in enumerate(labels)}
    ordered = np.array([row_index[label] for label in augmented["genotype"]])
    augmented["pc1_percent_rescue"] = observed[ordered]
    augmented["pc1_percent_rescue_ci_low"] = intervals[0, ordered]
    augmented["pc1_percent_rescue_ci_high"] = intervals[1, ordered]
    augmented["pc1_minus_seven_dimensional_rescue_percentage_points"] = (
        augmented["pc1_percent_rescue"] - augmented["percent_rescue"]
    )
    augmented["pc1_bootstrap_invalid_denominator_draws"] = int(invalid.sum())
    augmented["pc1_bootstrap_iterations"] = iterations
    augmented["pc1_bootstrap_seed"] = seed
    augmented["pc1_reference_denominator"] = denominator
    augmented["pc1_denominator_instability_threshold"] = threshold
    augmented["pc1_rescue_status"] = (
        "stable" if np.isfinite(observed).all() and not invalid.any()
        else "undefined_or_unstable_reference_denominator"
    )
    augmented["pc1_rescue_axis_absolute_cosine"] = cosine
    augmented["pc1_rescue_axis_angle_degrees"] = angle
    for i, fraction in enumerate(contributions, 1):
        augmented[f"rescue_axis_squared_fraction_PC{i}"] = fraction
    augmented["rescue_axis_squared_fraction_PC1_PC2"] = float(contributions[:2].sum())

    summary = {
        "absolute_cosine": cosine,
        "angle_degrees": angle,
        "component_percentages": 100 * contributions,
        "pc1_pc2_percentage": 100 * float(contributions[:2].sum()),
        "pc1_denominator": denominator,
        "instability_threshold": threshold,
        "invalid_bootstrap_draws": int(invalid.sum()),
        "status": augmented["pc1_rescue_status"].iloc[0],
    }
    return augmented, summary
