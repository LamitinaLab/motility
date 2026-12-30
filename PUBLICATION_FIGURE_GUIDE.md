# Publication Figure Guide

The optional final cell of Notebook 02 builds publication composites from the
analysis already completed in that kernel. It does not run tests, multiplicity
corrections, PCA fitting, scaling, rescue calculations, or bootstraps.

## Modes and a minimal configuration

The saved cell defaults to disabled. A normal Run All therefore retains exactly
the canonical 59-file results inventory.

~~~python
PUBLICATION_FIGURE = {
    "mode": "preview",  # disabled | preview | publication
    "panels": [{"type": "primary", "metric": "mean_speed"}],
}
~~~

Disabled performs no rendering, source access, directory creation or export.
Preview displays a figure and returns its provenance in memory, without files.
Publication displays and writes an atomic bundle under project-root
publication_figures/. Change only the dictionary in the final notebook cell.
The module supplies defaults for omitted settings and rejects unknown keys.

Standalone Python usage after constructing an AnalysisContext:

~~~python
from motility_publication_figures import generate_publication_figure
result = generate_publication_figure(config, context, display=False)
figure, axes = result["figure"], result["axes"]
~~~

## Panel registry and options

Every panel has type, optional id, row, col, rowspan, colspan, title, and optional
style, axes, annotations and genotypes dictionaries. Rows and columns start at
zero. IDs default to A, B, C... in list order; implicit placement is row-major.
Duplicate IDs, overlapping grid regions and out-of-range spans fail.

| Type | Options and analyzed sources |
|---|---|
| primary | metric: one identifier below. Worm-level master and original 14-test statistics family. |
| trajectories | Normalized X/Y tracks. selection controls all, explicit or representative worms. Use genotypes.select for genotype-specific axes. Equal aspect; no geometry or speed is recalculated. |
| pca_scores | components defaults to ["PC1","PC2"]; any distinct two of PC1-PC3. centroids=True, ellipses=True. label_offsets maps genotype IDs to point offsets. Reuses saved scores, centroids, variance and coefficients. Ellipses describe one-SD spread, not a CI. |
| pca_loadings | components defaults to PC1-PC7; colorbar=True. Signed saved eigenvector coefficients. |
| pc_distribution | component="PC1" or "PC2". Original complete-case scores and original four-test Holm family. |
| multivariate_rescue | Saved seven-dimensional percent_rescue and 95% bootstrap interval. |
| perpendicular_distance | Saved unsigned off-axis distance and interval in standardized units. |
| pc1_rescue | Saved PC1-specific rescue and interval. Unstable/undefined denominator status fails clearly. |
| rescue_axis_contributions | Saved squared-axis fractions across all seven PCs, PC1 absolute cosine/angle and PC1+PC2 fraction. |

No new statistical tests are added to PCA, trajectory, loading or rescue panels.

## Primary phenotype identifiers

| Identifier | Display label |
|---|---|
| mean_speed | Mean swimming speed (micrometres/s) |
| median_body_angular_rate_deg_s | Median body angular rate (deg/s) |
| duration_weighted_center_wave_frequency_hz | Body-wave frequency (Hz) |
| duration_weighted_center_wavelength_body_lengths | Body wavelength (body lengths) |
| duration_weighted_center_phase_linearity_r2 | Wave phase-linearity (R squared) |
| duration_weighted_center_wave_angular_amplitude_deg | Coherent-wave angular amplitude (deg) |
| fraction_qualifying_time_coherent_wave | Conditional coherent-wave duty |

Matplotlib uses mathtext for micrometres and R squared. Eligibility stays metric
specific. Missing measurements remain unavailable; true zero duty remains zero.
The manifest records eligible plotted worm IDs and excluded missing measurements.

## Dimensions, positioning and spans

layout.preset is single_column (3.5-inch width), double_column (7-inch width,
default), or presentation (10.5-inch width). Automatic height is 2.5 inches per
row. layout.size_inches overrides both dimensions.

~~~python
config = {
    "mode": "preview",
    "layout": {
        "size_inches": (7, 6.5), "nrows": 3, "ncols": 2,
        "height_ratios": (1, 1, 1), "width_ratios": (1, 1),
        "margins": {"left": .12, "right": .95, "bottom": .12, "top": .95},
        "wspace": .55, "hspace": .65,
    },
    "panels": [
        {"type": "pca_scores", "row": 0, "col": 0, "colspan": 2},
        {"type": "pc_distribution", "component": "PC1", "row": 1, "col": 0},
        {"type": "pc1_rescue", "row": 1, "col": 1, "rowspan": 2},
        {"type": "rescue_axis_contributions", "row": 2, "col": 0},
    ],
}
~~~

Margins are normalized figure coordinates. Grid spacing uses Matplotlib GridSpec
fractions. Export uses the configured physical bounds, not an automatic tight
crop. Give loading labels and rescue n labels sufficient margin.

## Genotype identity, order and labels

Defaults use the exact notebook genotype order and RGB colors. They are never
assigned by display position. Settings may be global or panel-specific:

~~~python
"genotypes": {
    "select": ["N2", "CK423", "RK218"],
    "order": ["N2", "RK218", "CK423"],
    "labels": {"CK423": "CK423 mutant"},
    "colors": {"CK423": "#ae9d31"},
}
~~~

Overrides change presentation only and are recorded in provenance. Global
order controls the shared legend. Conflicting labels/colors for the same
genotype across panels are rejected when a shared legend is enabled.

A displayed subset does not refit or change the analysis cohort. Because it may
remove a planned comparison from view, set
annotations.allow_omitted_comparisons=True explicitly. Both displayed and omitted
comparison records and their original adjusted p-values remain in provenance.
Population tables in the export retain the original complete analysis cohorts.

## Distribution styles

The default is ["box", "observations"], following production's boxes and jittered
worms. Available layers are box, violin, observations, mean_sem and median_iqr.
Any sensible combination can be set globally or on a panel:

~~~python
"style": {"distribution": ["violin", "observations", "median_iqr"]}
~~~

Mean and SEM use only the already eligible plotted observations. They are
descriptive display summaries and never replace saved tests. Violin densities
are confined to the observed range (cut=0); constant or singleton samples fail
clearly because density is undefined. SEM requires at least two observations.

Fill and observation opacities are independent: style.box_alpha controls box
faces, style.violin.alpha controls violin fills, style.observation_alpha controls
individual worms in distribution panels, and style.pca_observation_alpha controls
PCA worm points. Initial defaults are 0.35, 0.35, 0.75 and 0.45 respectively.
All four can be overridden globally or in a panel's style dictionary. They do
not affect median/IQR marks, centroid coordinates, eligibility or statistics.

Other style options:

~~~python
"style": {
    "font_family": "Arial", "font_fallback": "DejaVu Sans",
    "facecolor": "white",
    "font_sizes": {
        "axis": 8, "tick": 7, "legend": 7,
        "annotation": 7, "letter": 12, "title": 8,
    },
    "line_widths": {"spine": .8, "tick": .75, "bracket": .8, "interval": 1.5},
    "marker_size": 8,
    "box_alpha": .35,
    "observation_alpha": .75,
    "pca_observation_alpha": .45,
    "jitter": {"seed": 76741, "width": .18},
    "violin": {"width": .65, "alpha": .35, "linewidth": .7, "cut": 0},
}
~~~

Marker sizes are scatter areas in points squared. Jitter is deterministic from
seed, panel identity and genotype after sorting worm IDs; panel rearrangement
and source-row order do not change jitter.

## Statistics, n labels, letters and legends

~~~python
"annotations": {
    "statistics": "existing",  # existing | none
    "show_ns": True, "sample_sizes": True,
    "panel_letters": True, "letter_offset_points": (-24, 5),
    "allow_omitted_comparisons": False,
},
"legend": {"shared": True, "location": "lower center", "ncol": 5},
~~~

Primary panels reuse their existing 14-test Holm family. PC distributions reuse
the four-test PC1/PC2 family. Missing or duplicated comparison rows, mismatched
genotype/worm IDs, counts, medians, IQRs, p/star labels, and changed source
fingerprints fail clearly. context_from_notebook also compares live table
identities and values to saved analyzed CSVs.

With shared=False no figure-wide legend is added; genotype axes and labels still
identify the plotted groups. Rescue point/interval panels carry no significance
brackets. Interval caps are drawn independently of point estimates, preserving
percentile intervals that need not contain the observed estimate.

Rescue-axis reference coordinates are fixed by definition. Directional rescue
panels draw the origin at 0% and target at 100% as open squares labeled (ref.);
they do not display a bootstrap effect interval for either reference. Off-axis
panels similarly identify their reference distances as fixed at zero. Suppressor
estimates and saved intervals are unchanged and remain unbounded. Automatic
horizontal margins include the full interval extent, including intervals below
0% or above 100%. Counts and saved reference intervals remain in provenance.

PCA centroid labels use configurable panel.label_offsets in typographic points,
for example {"N2": (4, 18), "RK201": (-8, -22)}. Deterministic display-space
collision avoidance separates label text while preserving the original centroid
coordinates and connector anchors.

## Axes

~~~python
"axes": {
    "xlabel": "", "ylabel": "Swimming speed",
    "ylim": (0, 800), "yinterval": 200,
    "xlim": None, "xticks": None, "yticks": None,
    "xinterval": None, "allow_clipping": False,
    "genotype_tick_rotation": 0,
    "spines": {"left": True, "bottom": True, "right": False, "top": False},
}
~~~

Ordinary Cartesian plots show left and bottom spines by default. Override
individual axes.spines entries globally or per panel to reveal or hide borders.
Heatmap panels retain their matrix borders and colorbar outlines independently
of these Cartesian defaults.

Genotype tick labels default to horizontal. axes.genotype_tick_rotation sets
distribution-panel genotype label rotation in degrees globally or per panel.

Explicit ticks and an interval on the same axis conflict. Limits that hide data
or intervals fail unless allow_clipping=True is explicitly selected; this
override is recorded. Statistical headroom and n labels are reserved separately.
Inspect compact layouts to confirm labels, brackets and letters fit.

## Representative trajectories

All trajectories are drawn by default. For deterministic representatives:

~~~python
{"type": "trajectories",
 "genotypes": {"select": ["CK423"]},
 "selection": {"mode": "representative", "metric": "mean_speed", "count": 1}}
~~~

Selection ranks available worms by distance from the genotype median of the
specified existing primary phenotype, with track_id as the tie-breaker. No
coverage score or new phenotype is invented. The manifest records selected and
candidate IDs, metric and median. Nonselected IDs are explicit.

For nominated worms:

~~~python
"selection": {"mode": "explicit", "track_ids": {"CK423": ["CK423_0001_1"]}}
~~~

Every requested ID must exist and match its genotype. Trajectories use saved
coordinates, sorted by frame and time; duplicate frames or unavailable
coordinates fail instead of silently dropping rows.

## Initial six-panel example

The saved notebook cell configures a 7 x 6.5-inch, three-row/two-column composite:
A speed, B body angular rate, C wave frequency, D wavelength, E PC1/PC2 scores,
F seven-dimensional directional rescue with 95% bootstrap intervals. This example
uses violin fills, individual observations and median/IQR summaries, horizontal
genotype tick labels, and no shared legend. Its margins and spacing are set for
the compact layout. The alternative validation example is 10.5 x 8 inches.
Other distribution layers and shared legends remain available.

For an alternative compact rescue comparison:

~~~python
config = {
    "mode": "preview",
    "figure_name": "rescue_comparison",
    "layout": {"preset": "double_column", "ncols": 2},
    "panels": [
        {"type": "multivariate_rescue"},
        {"type": "pc1_rescue"},
        {"type": "perpendicular_distance"},
        {"type": "rescue_axis_contributions"},
    ],
}
~~~

The span example above and the minimal example are independent working
configurations; adapt labels and margins to the intended publication size.

## Export, source data and reproduction

Publication bundles use this ignored layout:

    publication_figures/<dataset-id>/<figure-name>/<unique-export-id>/
        figure.pdf
        figure.svg
        figure.png
        configuration.json
        provenance.json
        source_data/*.csv

Dataset identity combines existing recording dates and a recording-key
fingerprint. Each export gets a unique ID and never overwrites an earlier
bundle. export.root defaults to publication_figures; isolated development
exports may use a path under validation/. Other roots, traversal, symlinks and
junctions are rejected.

Only panel dependencies are included: no raw videos, frame geometry, unrelated
QC tables or permutation results. Complete worm cohorts, master eligibility and
original comparison families are retained where needed to validate numerical
consistency. This intentionally includes the seven-metric master and 14 primary
comparison rows for a primary-panel bundle, even if only one phenotype is shown.

The manifest records configuration, dataset recording identities, Git commit
and dirty state, source paths/hashes, numerical frame fingerprints, module hash,
package versions, actual font, selected/omitted observations and comparisons,
representative IDs, source-data hashes and generated-file hashes. A hidden
.partial staging directory becomes visible only after all files and provenance
are complete. An export failure leaves a hidden staging directory marked
EXPORT_FAILED.txt, not a successful bundle.

~~~python
from motility_publication_figures import render_from_bundle
result = render_from_bundle("/path/to/export-id", mode="preview")
~~~

Replay verifies file hashes, loads exported analyzed tables and uses the same
validators and renderers. It needs no original active dataset. To export a new
bundle, use mode="publication" and an allowed output_root. Preview works after
copying a bundle elsewhere. Cross-version Matplotlib/font rendering may differ;
the exact environment and generator hash are recorded. Bundle hashes detect
accidental changes; they are not a digital signature.

## CorelDRAW

PDF is fully vector with embedded TrueType subsets. SVG retains text elements
(svg.fonttype="none") and vector geometry; matching fonts must be installed in
CorelDRAW. PNG is 600 dpi at the configured physical dimensions. Import PDF as
editable text where supported and verify mathtext and transparency in the
installed CorelDRAW version. Automatic validation checks PDF image objects,
embedded fonts, SVG text and PNG pixel dimensions; manual CorelDRAW import is
still required.

## Scientific limits

Worms remain independent replicates under the existing analysis. Publication
presentation does not address recording/video clustering or generalization from
one experiment. PCA spread ellipses are descriptive. Rescue percentages are
unbounded and should be interpreted alongside off-axis differences.
