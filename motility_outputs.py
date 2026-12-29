"""Canonical production output locations and isolated notebook run paths."""

import os
from pathlib import Path

FIGURES_PDF_NAME = "Motility_Analysis_Figures.pdf"
METHODOLOGY_NAME = "Analysis_Methodology.md"
RESULTS_SUBDIR_ENV = "MOTILITY_ANALYSIS_RESULTS_SUBDIR"


def analysis_output_root(project):
    """Use the production root, or a named run within the project validation root."""
    project = Path(project).resolve()
    run = os.getenv(RESULTS_SUBDIR_ENV)
    if not run:
        return project / "results"
    if run in {".", ".."} or run.rstrip(" .") != run or any(c in run for c in "/\\:"):
        raise ValueError(f"{RESULTS_SUBDIR_ENV} must be a single folder name.")
    validation = project / "validation"
    destination = validation / run
    if validation.resolve() != validation or destination.resolve() != destination:
        raise ValueError("The validation output directory must be inside the project validation root.")
    return destination


PRODUCTION_CSV_FILES = {
    "data": (
        "center_point_conditional_wave_duty_diagnostic.csv",
        "center_point_wave_amplitude_and_duty_diagnostic.csv",
        "center_point_wave_segment_diagnostic.csv",
        "center_point_wave_track_diagnostic.csv",
        "conditional_vs_total_wave_duty_comparison.csv",
        "multivariate_motility_pca_explained_variance.csv",
        "multivariate_motility_pca_genotype_centroids.csv",
        "multivariate_motility_pca_input.csv",
        "multivariate_motility_pca_loadings.csv",
        "multivariate_motility_pca_scores.csv",
        "seven_primary_motility_phenotypes_master.csv",
        "translation_body_thrashing_phenotype.csv",
    ),
    "qc": (
        "center_point_conditional_wave_duty_group_summary.csv",
        "center_point_wave_amplitude_and_duty_group_summary.csv",
        "center_point_wave_group_summary.csv",
        "multivariate_motility_pca_influence_audit.csv",
        "multivariate_motility_pca_missingness_audit.csv",
        "multivariate_motility_pca_no_body_rate_loadings.csv",
        "multivariate_motility_pca_no_body_rate_scores.csv",
        "multivariate_motility_pca_no_body_rate_variance.csv",
        "multivariate_motility_pca_no_speed_loadings.csv",
        "multivariate_motility_pca_no_speed_scores.csv",
        "multivariate_motility_pca_no_speed_variance.csv",
        "multivariate_motility_pca_pearson_correlations.csv",
        "multivariate_motility_pca_redundancy_centroid_comparison.csv",
        "multivariate_motility_pca_redundancy_nearest_centroids.csv",
        "multivariate_motility_pca_redundancy_variance_comparison.csv",
        "multivariate_motility_pca_spearman_correlations.csv",
        "multivariate_motility_pca_variable_summary.csv",
        "multivariate_motility_pca_video_summary.csv",
        "multivariate_motility_pca_wave_speed_sensitivity_loadings.csv",
        "multivariate_motility_pca_wave_speed_sensitivity_scores.csv",
        "multivariate_motility_pca_wave_speed_sensitivity_variance.csv",
        "primary_pca_eligibility_broad_metric_summary.csv",
        "primary_pca_eligibility_by_genotype.csv",
        "primary_pca_eligibility_by_video.csv",
        "primary_pca_eligibility_reason_summary.csv",
        "primary_pca_eligibility_within_genotype.csv",
        "qc_fit_dataset_overview.csv",
        "qc_fit_group_summary.csv",
        "qc_fit_track_metrics.csv",
        "qc_fit_video_summary.csv",
        "seven_primary_phenotype_correlation_comparison.csv",
        "seven_primary_phenotype_multicollinearity.csv",
        "seven_primary_phenotype_pairwise_correlations.csv",
        "seven_primary_phenotype_redundancy_summary.csv",
        "seven_primary_phenotype_within_genotype_correlations.csv",
    ),
    "statistics": (
        "body_angular_rate_group_summary.csv",
        "multivariate_phenotypic_rescue.csv",
        "pc_score_comparisons.csv",
        "permanova_permdisp_results.csv",
        "seven_primary_worm_level_mann_whitney_holm_statistics.csv",
        "speed_group_summary.csv",
        "speed_pairwise_tests.csv",
        "speed_within_auxin_pairwise_tests.csv",
        "thrashing_group_summary.csv",
        "thrashing_pairwise_tests.csv",
    ),
}

PRODUCTION_RELATIVE_FILES = frozenset({
    FIGURES_PDF_NAME,
    METHODOLOGY_NAME,
    *(f"{folder}/{name}" for folder, names in PRODUCTION_CSV_FILES.items() for name in names),
})
