"""Collect notebook figures and publish one complete vector report."""

import os
from pathlib import Path
from tempfile import NamedTemporaryFile

from matplotlib import font_manager, rcParams
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import QuadMesh


def configure_report_fonts():
    """Use Arial when installed and the bundled DejaVu Sans otherwise."""
    available = {font.name for font in font_manager.fontManager.ttflist}
    family = "Arial" if "Arial" in available else "DejaVu Sans"
    rcParams.update({
        "font.family": [family, "DejaVu Sans"],
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "pdf.use14corefonts": False,
    })
    return family


class FigureReport:
    """Render registered figures in report order after the analysis has succeeded."""

    def __init__(self, pages):
        self.pages = dict(pages)
        self._figures = {}

    def add(self, key, figure):
        if key not in self.pages:
            raise ValueError(f"Unknown report page: {key}")
        self._figures[key] = figure

    def write(self, destination):
        absent = self.pages.keys() - self._figures.keys()
        if absent:
            raise ValueError(f"Missing report figures: {', '.join(sorted(absent))}")
        destination = Path(destination)
        # Stage on the same filesystem so the previous report survives a failed render.
        with NamedTemporaryFile(dir=destination.parent, prefix=f".{destination.stem}-",
                                suffix=".tmp", delete=False) as staged:
            temporary = Path(staged.name)
        try:
            with PdfPages(temporary, metadata={"Title": "Motility Analysis Figures"}) as pdf:
                for key in self.pages:
                    figure = self._figures[key]
                    # Matplotlib rasterizes continuous colorbars by default.
                    # Keep heatmaps and their scales editable in the report.
                    for mesh in figure.findobj(match=QuadMesh):
                        mesh.set_rasterized(False)
                    pdf.savefig(figure, bbox_inches="tight")
                if pdf.get_pagecount() != len(self.pages):
                    raise RuntimeError("The PDF did not render every registered figure.")
            os.replace(temporary, destination)
        finally:
            temporary.unlink(missing_ok=True)
        return len(self.pages)


REPORT_PAGES = (
    ('seven_motility_phenotypes_and_pca_summary', 'Seven primary motility phenotypes and PCA summary'),
    ('pc_score_comparisons', 'PC1 and PC2 statistical comparisons'),
    ('multivariate_phenotypic_rescue', 'Multivariate phenotypic rescue'),
    ('pca_phenotype_loadings', 'PCA phenotype loadings'),
    ('mean_speed_comparison_raw_and_normalized', 'Absolute and N2-normalized swimming speed'),
    ('body_angular_rate_comparison', 'Median and P90 body angular rate'),
    ('center_point_wave_group_summary', 'Center-Point frequency, phase-linearity, wavelength and wave speed'),
    ('center_point_wave_angular_amplitude_by_genotype', 'Coherent wave angular amplitude'),
    ('center_point_conditional_wave_duty_by_genotype', 'Conditional coherent-wave duty'),
    ('thrashing_frequency_comparison', 'Canonical thrashing frequency and valid-estimate coverage'),
    ('track_trajectories_by_genotype', 'Genotype-specific normalized trajectories'),
    ('translation_body_thrashing_phenotype', 'Translation, body movement and canonical thrashing estimability'),
    ('qc_fit_metrics', 'Worm-level Fit quality dashboard'),
    ('qc_fit_video_metrics', 'Video-level Fit quality and outlier burden'),
    ('center_point_coherent_wave_time_fraction_by_genotype', 'Coherent-wave duty over all analyzable time'),
    ('center_point_wave_amplitude_duty_relationships', 'Wave amplitude and duty relationships'),
    ('conditional_vs_total_wave_duty', 'Conditional versus observed-time coherent-wave duty'),
    ('seven_primary_phenotype_correlation_heatmaps', 'Seven-phenotype correlations'),
    ('seven_primary_phenotype_redundancy_summary', 'Seven-phenotype redundancy diagnostics'),
    ('primary_pca_eligibility_audit', 'Primary PCA eligibility audit'),
    ('multivariate_motility_pca_explained_variance', 'PCA explained variance'),
    ('multivariate_motility_pca_genotype_summary', 'PCA genotype centroids and spread'),
    ('multivariate_motility_pca_scores_3d', 'Three-dimensional PCA scores'),
    ('multivariate_motility_pca_by_video', 'PCA video-cluster QC'),
    ('multivariate_motility_pca_wave_speed_sensitivity', 'PCA wave representation sensitivity'),
    ('multivariate_motility_pca_redundancy_sensitivity', 'PCA sensitivity to speed and body-rate redundancy'),
)
