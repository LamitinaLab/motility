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

Margins are normalized figure coordinates and minimum plotting-grid insets.
Compact spacing fits actual decoration clearances; configured spacing honors
GridSpec fractions as minimum gaps. Spanning decorations use local cell insets. Export retains the exact
configured physical dimensions, without an automatic tight crop.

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
The default shared alignment pass reserves space for labels, brackets, letters
and fixed-reference notes. Panel letters use common figure-space grid-cell
anchors; individual panels never nudge their letters around local labels.
Resolved geometry and text-clearance measurements are recorded in provenance.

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

## Compact multipanel composition and structural alignment

The default layout keeps panel-letter rows/columns and equivalent plotting-cell
boundaries exactly aligned. Axis-title positions are flexible by default, so a
long categorical tick label in an untitled panel does not move another panel's
title away from its own axis. Typography and scientific data remain unchanged.

~~~python
"layout": {
    "alignment": {
        "enabled": True,
        "y_title_alignment": "local",       # local | compatible | strict
        "title_compatibility_points": 8,
        "spacing": "compact",               # compact | configured
        "column_gap_points": None,           # optional minimum physical gap
        "row_gap_points": None,
        "row_clearance_points": 8,           # extra clearance between row decorations
        "horizontal_margins": {
            "grid": {"left": None, "right": None},
            "spanning": {"left": None, "right": None},
        },
        "padding_points": 4,
        "tick_padding_points": 3.5,
        "tick_length_points": 3.5,
        "label_padding_points": 5,
        "wrap_labels": True,                 # categorical ticks and legend
        "wrap_axis_titles": False,
    },
},
"axes": {"ylabel_padding_points": None, "xlabel_padding_points": None},
~~~

The three y-title policies are:

| Policy | Behavior |
|---|---|
| local (default) | Each title sits at its own configured padding from its own tick labels. |
| compatible | Title-bearing panels with matching cell extents and nearby natural title positions align together. |
| strict | All title-bearing panels within each equivalent column class share one title coordinate. |

Untitled panels do not participate in any title alignment target. Spanning panels
form separate classes and cannot impose their full label width on unrelated
non-spanning titles. Compatible groups have a maximum natural-position spread of
`title_compatibility_points`; this is a physical-space criterion, independent of
strain names, phenotype names or particular example figures.

Global `label_padding_points` supplies the default title-to-tick gap. A panel can
set `axes.ylabel_padding_points`, for example 7, for a local override; null uses
the global value. Local mode produces that actual edge-to-edge y-title gap.
Compatible/strict modes may add space to achieve their requested alignment.
X-axis titles retain shared row anchors among titled panels with matching cell
extents; untitled panels do not displace their captions. The analogous
`axes.xlabel_padding_points` sets their minimum local padding.

Automatic axis-title wrapping is disabled. Existing explicit newlines, including
fixed-reference explanations, remain intact. Set `wrap_axis_titles=True` to enable
wrapping, independently of categorical-tick/legend wrapping. Mathematical tokens
stay atomic. Full metadata fields, analytical strain IDs and source values are
preserved; displayed wrapping never merges or renames analytical groups.

### Compact gaps, margins and spans

Compact spacing measures opposing decorations only where their horizontal or
vertical projected extents overlap. It does not sum unrelated bounding-box
extrema into large empty gutters. Configured figure margins remain minimum grid
insets. `column_gap_points` and `row_gap_points` provide optional point-valued
minimum gaps in compact mode; actual gaps expand when necessary for clearance.
`row_clearance_points=8` adds eight points to the existing decoration-to-decoration
clearance between rows. This includes panel letters, ticks and axis titles. Set it
to zero to recover the previous row-clearance policy, or choose another finite,
nonnegative point value. It is independent of the plot-edge `row_gap_points` floor.

`spacing="configured"` additionally honors existing `layout.wspace` and
`layout.hspace` as minimum GridSpec-style fractions of average plot size. The
requested values remain in configuration/provenance in both modes. Use configured
spacing for deliberate extra whitespace, or explicit point gaps for direct
physical control in compact mode. Figure dimensions and font sizes are retained;
fonts are never silently reduced. When necessary, an unwrapped title can slide
along its axis to remain within the figure, without changing its perpendicular
title-to-tick padding. Shared column/row letter adjustments resolve actual
collisions while preserving exact letter alignment.

Horizontal alignment groups follow occupied rows. Bands containing one-column
panels share the regular `grid` group, with common plotting boundaries, equivalent
panel widths and letter columns across those rows. An isolated band of spanning
panels has independent horizontal margins and column gaps. Row spans connect every
row they occupy; panels sharing occupied rows keep compatible horizontal
partitioning. Group membership uses cell geometry, never panel IDs or plot types.

`horizontal_margins.grid` and `horizontal_margins.spanning` independently override
the left/right minimum figure fractions for these groups. Null inherits
`layout.margins`. Existing explicitly configured wide margins are honored until
overridden; the engine does not guess whether a margin was intended for labels.
For a figure whose legacy margin was sized for a heatmap, the regular grid can use
the standard margins while retaining the heatmap's configured margins:

~~~yaml
layout:
  margins: {left: 0.24, right: 0.93, bottom: 0.10, top: 0.96}
  alignment:
    horizontal_margins:
      grid: {left: 0.12, right: 0.98}
      spanning: {left: null, right: null}
    row_clearance_points: 8
~~~

A span's data rectangle can additionally inset inside its own structural cell to
accommodate labels and colorbars. These measured requirements and span letter
adjustments cannot enlarge unrelated grid margins. Within a mixed occupied band,
partial spans retain their neighboring cell partition and reserve local label
insets. Row spans, column spans and combinations remain supported.

Panel letters are figure text anchored to structural cells. Column x coordinates
remain exact within each horizontal group and equivalent column extent; row y
coordinates remain shared. Spanning headers have separate column adjustments, so
their labels cannot move regular headers. A common row-header adjustment resolves
collisions within that row; interrow clearance handles adjacent-row ticks and
titles. Individual letters never move independently of their alignment class.
Figure-wide `annotations.letter_offset_points` remains configurable. Conflicting
per-panel offsets within a shared row/column fail clearly. Setting
`layout.alignment.enabled=False` opts out of shared alignment.

Colorbars occupy their span's reserved space. Equal-unit trajectory views extend
limits to fit their rectangle without changing observations. Incompatible fixed
trajectory limits fail clearly. Tick lengths and padding are explicit point
values, independent of inherited styles. Major tick locations freeze after
fitting, preserving geometry across export DPI changes.

The engine uses explicit
[figure-coordinate axis title positioning](https://matplotlib.org/stable/api/_as_gen/matplotlib.axis.Axis.set_label_coords.html);
[automatic Matplotlib label alignment](https://matplotlib.org/stable/api/_as_gen/matplotlib.figure.Figure.align_labels.html)
alone does not provide the local/compatible policies, structural letters and
span-local decoration space together.

### Measurement, validation and replay

The renderer checks structural text, titles, ticks, letters, statistical
annotations, notes and legends for clipping and overlap. Out-of-view locator ticks
are excluded. Unfittable layouts fail clearly rather than exporting broken text.

`layout_geometry` records separate structural grid-cell and actual plot bounds,
figure-space letter/title anchors, displayed labels and title-alignment groups.
`composition_metrics` records each actual title-to-tick gap, total plotting-area
utilization, row-weighted horizontal plot utilization, unused horizontal space
in points, and mean plot width. Each panel records its horizontal alignment group.
`composition_metrics.alignment_groups` reports the occupied rows/panels, horizontal
utilization, unused horizontal points, title gaps and structural alignment errors
for each group. Group plotting-area utilization divides plot area by the full
figure width times occupied structural row heights, excluding interrow gutters;
`plotting_area_fraction_of_figure` separately gives its share of total figure area.
The existing overall metrics retain their definitions. These distinguish compact
text positioning from structural alignment. Local mode does not require identical
y-title coordinates; compatible and strict modes align within the relevant group.

Existing scientific/source/statistical provenance remains intact. Layout policy,
padding and both generator/layout-engine hashes accompany exports. Bundle replay
uses the same saved configuration and analyzed source data. No scientific analysis,
PCA fit, rescue calculation, bootstrap or statistical test is performed.

### Layout defaults and YAML configuration

The preceding alignment example lists every alignment default. Values with a
`_points` suffix use typographic points; optional gaps default to null (no extra
minimum), and horizontal margin overrides default to null (inherit the figure
margins). `padding_points=4` sets the decoration clearance and outer safety inset;
`tick_padding_points=3.5` sets the tick-to-label distance and
`tick_length_points=3.5` sets major tick length (minor ticks use 60%).
`label_padding_points=5` sets the default title-to-tick-label gap.
All point values must be finite and nonnegative. Margin overrides must be finite
figure fractions from 0 to 1 and leave positive width after inheritance.

| Layout setting | Default | Meaning / supported values |
|---|---|---|
| preset | double_column | single_column (3.5 inches), double_column (7), presentation (10.5) |
| size_inches | null | Explicit [width, height]; otherwise preset width and 2.5 inches per resolved row |
| nrows | null | Inferred from occupied panel rows |
| ncols | 2 | One panel uses its occupied width unless explicitly configured |
| height_ratios, width_ratios | null | Equal row/column sizes; optional positive relative sizes |
| margins | {left: 0.12, right: 0.98, bottom: 0.13, top: 0.95} | Minimum figure-fraction grid insets |
| wspace, hspace | 0.55, 0.65 | GridSpec fractions used as minimum gaps in configured spacing |
| axes.ylabel_padding_points, axes.xlabel_padding_points | null | Global or per-panel title padding; null inherits label_padding_points |

This YAML lists the complete alignment configuration with its defaults. Merge it
into a figure configuration containing `mode` and `panels`. YAML null corresponds
to Python None, and YAML booleans correspond to Python True/False.

~~~yaml
layout:
  alignment:
    enabled: true
    y_title_alignment: local       # local | compatible | strict
    title_compatibility_points: 8
    spacing: compact               # compact | configured
    column_gap_points: null
    row_gap_points: null
    row_clearance_points: 8
    horizontal_margins:
      grid: {left: null, right: null}
      spanning: {left: null, right: null}
    padding_points: 4
    tick_padding_points: 3.5
    tick_length_points: 3.5
    label_padding_points: 5
    wrap_labels: true
    wrap_axis_titles: false
axes:
  ylabel_padding_points: null
  xlabel_padding_points: null
~~~
