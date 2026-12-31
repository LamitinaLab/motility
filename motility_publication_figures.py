"""Configurable, presentation-only publication figures from analyzed motility tables.

No fitting, hypothesis testing, multiplicity adjustment or bootstrap is performed.
Imports of scientific/plotting libraries occur only for enabled modes.
"""
from copy import deepcopy
from dataclasses import dataclass, field
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import uuid

METRICS = {
    "mean_speed": r"Mean swimming speed ($\mu$m/s)",
    "median_body_angular_rate_deg_s": "Median body angular rate (deg/s)",
    "duration_weighted_center_wave_frequency_hz": "Body-wave frequency (Hz)",
    "duration_weighted_center_wavelength_body_lengths": "Body wavelength (body lengths)",
    "duration_weighted_center_phase_linearity_r2": r"Wave phase-linearity ($R^2$)",
    "duration_weighted_center_wave_angular_amplitude_deg": "Coherent-wave angular amplitude (deg)",
    "fraction_qualifying_time_coherent_wave": "Conditional coherent-wave duty",
}
PRESETS = {"single_column": 3.5, "double_column": 7., "presentation": 10.5}
DEFAULTS = {
    "mode": "disabled", "dataset": {"id": "auto"}, "figure_name": "motility_summary",
    "layout": {"preset": "double_column", "size_inches": None, "nrows": None, "ncols": 2,
               "height_ratios": None, "width_ratios": None,
               "margins": {"left": .12, "right": .98, "bottom": .13, "top": .95},
               "wspace": .55, "hspace": .65,
               "alignment": {"enabled": True, "padding_points": 4, "tick_padding_points": 3.5, "tick_length_points": 3.5,
                             "label_padding_points": 5, "wrap_labels": True, "wrap_axis_titles": False,
                             "y_title_alignment": "local", "title_compatibility_points": 8,
                             "spacing": "compact", "column_gap_points": None, "row_gap_points": None, "row_clearance_points": 8,
                             "horizontal_margins": {"grid": {"left": None, "right": None},
                                                    "spanning": {"left": None, "right": None}}}},
    "style": {"font_family": "Arial", "font_fallback": "DejaVu Sans", "facecolor": "white",
              "font_sizes": {"axis": 8, "tick": 7, "legend": 7, "annotation": 7, "letter": 12, "title": 8},
              "line_widths": {"spine": .8, "tick": .75, "bracket": .8, "interval": 1.5},
              "marker_size": 8, "box_alpha": .35, "observation_alpha": .75, "pca_observation_alpha": .45, "distribution": ["box", "observations"],
              "violin": {"width": .65, "alpha": .35, "linewidth": .7, "cut": 0},
              "jitter": {"seed": 76741, "width": .18}},
    "genotypes": {"select": None, "order": None, "labels": {}, "colors": {}},
    "annotations": {"statistics": "existing", "show_ns": True, "sample_sizes": True,
                    "panel_letters": True, "letter_offset_points": (-24, 5),
                    "allow_omitted_comparisons": False},
    "legend": {"shared": True, "location": "lower center", "ncol": 5},
    "axes": {"xlabel": None, "ylabel": None, "xlim": None, "ylim": None,
             "xticks": None, "yticks": None, "xinterval": None, "yinterval": None,
             "allow_clipping": False,
             "spines": {"left": True, "bottom": True, "right": False, "top": False},
             "genotype_tick_rotation": 0, "ylabel_padding_points": None, "xlabel_padding_points": None},
    "panels": [],
    "export": {"root": "publication_figures", "formats": ["pdf", "svg", "png"],
               "png_dpi": 600, "overwrite": False},
}
# Registry values are data dependencies; rendering dispatch uses the same names.
PANEL_REGISTRY = {
    "primary": ("master", "primary_statistics"),
    "trajectories": ("tracks", "master"),
    "pca_scores": ("master", "scores", "centroids", "variance", "loadings"),
    "pca_loadings": ("loadings",),
    "pc_distribution": ("master", "scores", "loadings", "pc_statistics"),
    "multivariate_rescue": ("master", "scores", "loadings", "rescue"),
    "perpendicular_distance": ("master", "scores", "loadings", "rescue"),
    "pc1_rescue": ("master", "scores", "loadings", "rescue"),
    "rescue_axis_contributions": ("rescue",),
}
SOURCE_NAMES = {
    "master": ("seven_primary_motility_phenotypes_master", "data/seven_primary_motility_phenotypes_master.csv"),
    "tracks": ("df_tracks", None),
    "scores": ("multivariate_motility_pca_scores", "data/multivariate_motility_pca_scores.csv"),
    "centroids": ("multivariate_motility_pca_genotype_centroids", "data/multivariate_motility_pca_genotype_centroids.csv"),
    "variance": ("multivariate_motility_pca_explained_variance", "data/multivariate_motility_pca_explained_variance.csv"),
    "loadings": ("multivariate_motility_pca_loadings", "data/multivariate_motility_pca_loadings.csv"),
    "primary_statistics": ("primary_worm_level_statistics", "statistics/seven_primary_worm_level_mann_whitney_holm_statistics.csv"),
    "pc_statistics": ("pc_comparison_results", "statistics/pc_score_comparisons.csv"),
    "rescue": ("rescue_results", "statistics/multivariate_phenotypic_rescue.csv"),
}


def _json(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=True, allow_nan=False, default=lambda x: x.item())


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _frame_hash(frame):
    # Consistent across CSV round-trips (float_precision='round_trip').
    return hashlib.sha256(frame.to_csv(index=False, lineterminator="\n").encode()).hexdigest()


def _merge(base, override, *, strict=True):
    result = deepcopy(base)
    for key, value in override.items():
        if strict and key not in base:
            raise ValueError(f"Unknown configuration key: {key}")
        if isinstance(value, dict) and isinstance(result.get(key), dict):
            # Label/color mappings are intentionally open-ended.
            result[key] = _merge(result[key], value, strict=strict and bool(result[key]))
        else:
            result[key] = deepcopy(value)
    return result


@dataclass
class AnalysisContext:
    tables: dict
    genotype_order: list
    genotype_colors: dict
    comparisons: list
    dataset: dict
    project: Path
    origins: dict = field(default_factory=dict)
    git: dict = field(default_factory=dict)
    fingerprints: dict = field(default_factory=dict)
    bundle_origin: str | None = None

    def __post_init__(self):
        self.project = Path(self.project).resolve()
        if not self.fingerprints:
            self.fingerprints = {name: _frame_hash(frame) for name, frame in self.tables.items()}

    def verify(self, names):
        for name in names:
            if name not in self.tables:
                raise ValueError(f"Required analyzed source unavailable: {name}")
            if _frame_hash(self.tables[name]) != self.fingerprints[name]:
                raise ValueError(f"Analyzed source changed after context capture: {name}")


def context_from_notebook(namespace, config=None):
    """Capture only sources requested by config; explicit context feeds all renderers."""
    import pandas as pd
    cfg = resolve_config(config or {"mode": "preview", "panels": [{"type": "primary", "metric": "mean_speed"}]})
    needed = _dependencies(cfg)
    project = Path(namespace["BASE_DIR"]).resolve()
    results = Path(namespace["RESULTS_DIR"])
    tables, origins = {}, {}
    for key in sorted(needed):
        variable, relative = SOURCE_NAMES[key]
        if variable not in namespace:
            raise ValueError(f"Run the analysis first: missing {variable}")
        frame = namespace[variable].copy(deep=True)
        source = project / "Data" / "Processed" / "normalized_tracks.csv" if key == "tracks" else results / relative
        if key == "tracks":
            # Presentation label columns are derived in the notebook; the exact
            # archived numerical input uses the original normalized track schema.
            columns = ["Frame", "Time", "X", "Y", "Speed", "genotype", "auxin_mM", "track_id"]
            frame = frame[columns]
        disk = pd.read_csv(source, dtype={c: "string" for c in ("track_id", "genotype", "date", "video_id")},
                           float_precision="round_trip")
        if list(frame.columns) != list(disk.columns) or len(frame) != len(disk):
            raise ValueError(f"Live/disk source schema or size differs: {source}")
        for column in frame:
            a, b = frame[column], disk[column]
            if pd.api.types.is_numeric_dtype(a) and not pd.api.types.is_bool_dtype(a):
                import numpy as np
                if not np.allclose(a.to_numpy(dtype=float), pd.to_numeric(b).to_numpy(dtype=float),
                                   rtol=1e-12, atol=1e-12, equal_nan=True):
                    raise ValueError(f"Live/disk numerical inconsistency: {key}.{column}")
            else:
                left = a.astype("string").fillna("<NA>").tolist()
                right = b.astype("string").fillna("<NA>").tolist()
                if left != right:
                    raise ValueError(f"Live/disk identity inconsistency: {key}.{column}")
        tables[key] = frame
        origins[key] = {"notebook_variable": variable, "path": str(source), "sha256": _sha(source)}
    audit = namespace["completeness_audit"]
    keys = audit[["date", "genotype", "video_id"]].astype(str).sort_values(["date", "genotype", "video_id"])
    fingerprint = _frame_hash(keys)
    dates = sorted(keys["date"].unique())
    dataset = {"id": "_".join(dates) + "_" + fingerprint[:10], "dates": dates,
               "recording_keys": keys.to_dict("records"), "recording_count": len(keys),
               "recording_fingerprint": fingerprint}
    def git(args):
        return subprocess.check_output(["git", *args], cwd=project, text=True, stderr=subprocess.DEVNULL).strip()
    try:
        revision = {"commit": git(["rev-parse", "HEAD"]), "dirty": bool(git(["status", "--porcelain"]))}
    except (OSError, subprocess.CalledProcessError):
        revision = {"commit": None, "dirty": None}
    return AnalysisContext(tables, list(namespace["current_genotype_order"]),
                           dict(namespace["current_genotype_colors"]),
                           list(namespace["PLANNED_WORM_LEVEL_COMPARISONS"]), dataset, project, origins, revision)


def resolve_config(config):
    cfg = _merge(DEFAULTS, config)
    if cfg["mode"] not in ("disabled", "preview", "publication"):
        raise ValueError("Mode must be disabled, preview or publication.")
    if cfg["mode"] == "disabled":
        return cfg
    if not cfg["panels"]:
        raise ValueError("At least one publication panel is required.")
    # A single panel uses the available width unless an explicit grid reserves cells.
    if len(cfg["panels"]) == 1 and "ncols" not in config.get("layout", {}):
        panel = cfg["panels"][0]
        cfg["layout"]["ncols"] = panel.get("col", 0) + panel.get("colspan", 1)
    positions, ids = set(), set()
    allowed = {"id", "type", "metric", "component", "components", "row", "col", "rowspan", "colspan",
               "style", "axes", "annotations", "genotypes", "title", "centroids", "ellipses",
               "label_offsets", "colorbar", "selection"}
    for i, panel in enumerate(cfg["panels"]):
        if set(panel) - allowed:
            raise ValueError(f"Unknown panel keys: {sorted(set(panel) - allowed)}")
        panel.setdefault("id", chr(65 + i))
        panel.setdefault("row", i // cfg["layout"]["ncols"])
        panel.setdefault("col", i % cfg["layout"]["ncols"])
        panel.setdefault("rowspan", 1); panel.setdefault("colspan", 1)
        if panel["id"] in ids or panel.get("type") not in PANEL_REGISTRY:
            raise ValueError("Duplicate panel id or unknown panel type.")
        ids.add(panel["id"])
        for key in ("row", "col", "rowspan", "colspan"):
            if not isinstance(panel[key], int) or isinstance(panel[key], bool) or panel[key] < (1 if "span" in key else 0):
                raise ValueError(f"Invalid panel grid coordinate: {key}")
        cells = {(r, c) for r in range(panel["row"], panel["row"] + panel["rowspan"])
                 for c in range(panel["col"], panel["col"] + panel["colspan"])}
        if positions & cells:
            raise ValueError("Publication panels overlap in the grid.")
        positions |= cells
        for section in ("style", "axes", "annotations", "genotypes"):
            if section in panel:
                _merge(cfg[section], panel[section])
        panel_style = _merge(cfg["style"], panel.get("style", {}))
        for alpha in (panel_style["box_alpha"], panel_style["violin"]["alpha"],
                      panel_style["observation_alpha"], panel_style["pca_observation_alpha"]):
            if not isinstance(alpha, (int, float)) or not 0 <= alpha <= 1:
                raise ValueError("Fill and observation opacity values must be between zero and one.")
        panel_axes = _merge(cfg["axes"], panel.get("axes", {}))
        import math
        for key in ("ylabel_padding_points", "xlabel_padding_points"):
            value = panel_axes[key]
            if value is not None and (isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0):
                raise ValueError("Local axis-title padding must be finite, nonnegative points or null.")
        if any(not isinstance(value, bool) for value in panel_axes["spines"].values()):
            raise ValueError("Spine visibility values must be booleans.")
        if not isinstance(panel_axes["genotype_tick_rotation"], (int, float)):
            raise ValueError("Genotype tick rotation must be numeric.")
    layout = cfg["layout"]
    alignment = layout["alignment"]
    if any(not isinstance(alignment[k], bool) for k in ("enabled", "wrap_labels", "wrap_axis_titles")):
        raise ValueError("Layout alignment and wrapping must be booleans.")
    import math
    for key in ("padding_points", "tick_padding_points", "tick_length_points", "label_padding_points", "title_compatibility_points", "row_clearance_points"):
        value = alignment[key]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
            raise ValueError("Alignment padding must be finite, nonnegative points.")
    if alignment["y_title_alignment"] not in ("local", "compatible", "strict"):
        raise ValueError("Y-title alignment must be local, compatible or strict.")
    if alignment["spacing"] not in ("compact", "configured"):
        raise ValueError("Alignment spacing must be compact or configured.")
    for key in ("column_gap_points", "row_gap_points"):
        value = alignment[key]
        if value is not None and (isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0):
            raise ValueError("Optional grid gaps must be finite, nonnegative points or null.")
    for group, bounds in alignment['horizontal_margins'].items():
        resolved = {}
        for edge in ('left', 'right'):
            value = bounds[edge]
            if value is not None and (isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or not 0 <= value <= 1):
                raise ValueError('Horizontal margins must be finite figure fractions between zero and one, or null.')
            resolved[edge] = layout['margins'][edge] if value is None else value
        if resolved['left'] >= resolved['right']:
            raise ValueError('Horizontal margins must leave positive plotting width.')
    rows = max(r for r, _ in positions) + 1
    layout["nrows"] = layout["nrows"] or rows
    if rows > layout["nrows"] or max(c for _, c in positions) >= layout["ncols"]:
        raise ValueError("Panel span extends outside the grid.")
    if layout["preset"] not in PRESETS:
        raise ValueError("Unknown figure width preset.")
    layout["size_inches"] = layout["size_inches"] or (PRESETS[layout["preset"]], 2.5 * layout["nrows"])
    if len(layout["size_inches"]) != 2 or min(layout["size_inches"]) <= 0:
        raise ValueError("Figure dimensions must be positive.")
    for key, count in (("height_ratios", layout["nrows"]), ("width_ratios", layout["ncols"])):
        if layout[key] is not None and (len(layout[key]) != count or min(layout[key]) <= 0):
            raise ValueError(f"Invalid {key}.")
    m = layout["margins"]
    if not (0 <= m["left"] < m["right"] <= 1 and 0 <= m["bottom"] < m["top"] <= 1):
        raise ValueError("Invalid figure margins.")
    if min(layout["wspace"], layout["hspace"]) < 0:
        raise ValueError("Grid spacing must be nonnegative.")
    if cfg["export"]["overwrite"] or set(cfg["export"]["formats"]) != {"pdf", "svg", "png"}:
        raise ValueError("Publication bundles require PDF, SVG and PNG with overwrite=False.")
    if cfg["export"]["png_dpi"] != 600:
        raise ValueError("Publication PNG export must use 600 dpi.")
    return cfg


def _dependencies(cfg):
    return {name for p in cfg["panels"] for name in PANEL_REGISTRY[p["type"]]}


def _require(frame, columns, source):
    missing = set(columns) - set(frame)
    if missing:
        raise ValueError(f"{source} missing columns: {sorted(missing)}")


def _unique(frame, column, source):
    _require(frame, [column], source)
    if frame[column].isna().any() or frame[column].duplicated().any():
        raise ValueError(f"{source} has missing or duplicate {column}.")


def _validate_context(context, cfg):
    import numpy as np
    import pandas as pd
    needed = _dependencies(cfg)
    context.verify(needed)
    if len(context.genotype_order) != len(set(context.genotype_order)):
        raise ValueError("Duplicate genotypes in production order.")
    if set(context.genotype_order) != set(context.genotype_colors):
        raise ValueError("Production genotype order and color identities differ.")
    t = context.tables
    for name in needed & {"master", "scores"}:
        _unique(t[name], "track_id", name)
        _require(t[name], ["genotype"], name)
        if not set(t[name]["genotype"].astype(str)) <= set(context.genotype_order):
            raise ValueError(f"Unknown genotype identities in {name}.")
    if "scores" in needed:
        master = t["master"].set_index("track_id")
        scores = t["scores"].set_index("track_id")
        complete = master["primary_pca_complete_case"].astype(str).str.lower().eq("true")
        if set(scores.index) != set(master.index[complete]):
            raise ValueError("PCA worm identities differ from the saved complete-case cohort.")
        if not scores.genotype.astype(str).equals(master.loc[scores.index, "genotype"].astype(str)):
            raise ValueError("PCA worm/genotype identities disagree.")
        zcols = ["z_" + name for name in METRICS]
        _require(scores, [*zcols, *[f"PC{i}" for i in range(1, 8)]], "scores")
        loadings = t["loadings"].set_index("phenotype_variable").loc[list(METRICS)]
        if not np.allclose(scores[zcols].to_numpy(float) @ loadings[[f"PC{i}" for i in range(1, 8)]].to_numpy(float),
                           scores[[f"PC{i}" for i in range(1, 8)]].to_numpy(float), rtol=1e-10, atol=1e-10):
            raise ValueError("Saved scores, standardized observations and PCA coefficients disagree.")
    if "loadings" in needed:
        _unique(t["loadings"], "phenotype_variable", "loadings")
        if set(t["loadings"].phenotype_variable) != set(METRICS):
            raise ValueError("Loading phenotype identities differ from the seven primary metrics.")
    if "centroids" in needed:
        _unique(t["centroids"], "genotype", "centroids")
        for row in t["centroids"].itertuples():
            group = t["scores"].loc[t["scores"].genotype.astype(str).eq(str(row.genotype))]
            if len(group) != row.n_complete_case_worms:
                raise ValueError("Saved centroid sample size disagrees with PCA cohort.")
            for pc in ("PC1", "PC2", "PC3"):
                if not np.isclose(group[pc].mean(), getattr(row, "mean_" + pc), rtol=1e-10, atol=1e-10):
                    raise ValueError("Saved PCA centroid coordinates disagree with scores.")
    if "rescue" in needed:
        _unique(t["rescue"], "genotype", "rescue")
        if "scores" in needed:
            counts = t["scores"].groupby("genotype").size()
            for row in t["rescue"].itertuples():
                if counts.get(row.genotype, -1) != row.n_complete_case_worms:
                    raise ValueError("Rescue cohort counts disagree with PCA scores.")
    # No inferential calculation: verify descriptive consistency of the exact cohorts.
    for name, data_name, key in (("primary_statistics", "master", "phenotype"),
                                 ("pc_statistics", "scores", "component")):
        if name not in needed:
            continue
        stats = t[name]
        _require(stats, [key, "group1", "group2", "p_value_adjusted", "significance_stars",
                         "n_group1_eligible_worms", "n_group2_eligible_worms",
                         "group1_median", "group2_median", "group1_iqr", "group2_iqr"], name)
        if stats.duplicated([key, "group1", "group2"]).any():
            raise ValueError("Duplicate saved statistical comparisons.")
        expected_metrics = list(METRICS) if name == "primary_statistics" else ["PC1", "PC2"]
        expected = {(metric, a, b) for metric in expected_metrics for a, b in context.comparisons}
        found = set(stats[[key, "group1", "group2"]].itertuples(index=False, name=None))
        if found != expected:
            raise ValueError("Saved statistical family is incomplete or inconsistent.")
        for _, row in stats.iterrows():
            p = float(row.p_value_adjusted)
            star = "****" if p < .0001 else "***" if p < .001 else "**" if p < .01 else "*" if p < .05 else "ns"
            if not 0 <= p <= 1 or str(row.significance_stars) != star:
                raise ValueError("Saved adjusted p-value and significance annotation disagree.")
            for index in (1, 2):
                group = row[f"group{index}"]
                values = pd.to_numeric(t[data_name].loc[t[data_name].genotype.astype(str).eq(group), row[key]], errors="raise")
                if np.isinf(values.to_numpy(float)).any():
                    raise ValueError("Infinite analyzed observations are inconsistent with eligibility.")
                values = values.dropna()
                if len(values) != int(row[f"n_group{index}_eligible_worms"]):
                    raise ValueError("Statistical eligible sample sizes disagree.")
                for suffix, actual in (("median", values.median()), ("iqr", values.quantile(.75) - values.quantile(.25))):
                    if not np.isclose(actual, float(row[f"group{index}_{suffix}"]), rtol=1e-10, atol=1e-10):
                        raise ValueError("Statistical observations/metric values disagree with saved summaries.")
    return needed


def _settings(cfg, panel):
    return {name: _merge(cfg[name], panel.get(name, {}))
            for name in ("style", "axes", "annotations", "genotypes")}


def _order(context, settings):
    import matplotlib.colors as mc
    options = settings["genotypes"]
    selected = options["select"] if options["select"] is not None else context.genotype_order
    order = options["order"] if options["order"] is not None else context.genotype_order
    if len(selected) != len(set(selected)) or not set(selected) <= set(context.genotype_order):
        raise ValueError("Unknown or duplicate genotype selection.")
    if len(order) != len(set(order)) or not set(selected) <= set(order) or not set(order) <= set(context.genotype_order):
        raise ValueError("Genotype ordering must include every selected identity.")
    order = [g for g in order if g in selected]
    if not order:
        raise ValueError("At least one genotype is required.")
    if (set(options["labels"]) | set(options["colors"])) - set(context.genotype_order):
        raise ValueError("Label/color overrides contain unknown genotypes.")
    colors = {g: mc.to_rgba(options["colors"].get(g, context.genotype_colors[g])) for g in order}
    labels = {g: options["labels"].get(g, g) for g in order}
    if len(set(labels.values())) != len(labels):
        raise ValueError("Display labels must identify genotypes uniquely.")
    return order, colors, labels


def _record(frame, metric=None):
    import numpy as np
    valid = np.isfinite(frame[metric].to_numpy(float)) if metric else np.ones(len(frame), dtype=bool)
    return {"plotted_worm_ids": frame.loc[valid, "track_id"].astype(str).tolist(),
            "excluded_worm_ids": frame.loc[~valid, "track_id"].astype(str).tolist(),
            "exclusion_reason": "existing metric unavailable" if (~valid).any() else None}


def _distribution(ax, frame, metric, order, colors, style, panel_id):
    import numpy as np
    layers = style["distribution"]
    layers = [layers] if isinstance(layers, str) else layers
    if not layers or len(layers) != len(set(layers)) or set(layers) - {"box", "violin", "observations", "mean_sem", "median_iqr"}:
        raise ValueError("Unknown, repeated or empty distribution layers.")
    for i, genotype in enumerate(order):
        group = frame.loc[frame.genotype.astype(str).eq(genotype)].sort_values("track_id")
        values = group[metric].to_numpy(float)
        if np.isinf(values).any():
            raise ValueError("Infinite observations cannot be silently omitted.")
        values = values[np.isfinite(values)]
        if not len(values):
            raise ValueError(f"No eligible {metric} observations for {genotype}")
        color = colors[genotype]
        if "box" in layers:
            box = ax.boxplot([values], positions=[i], widths=.55, showfliers=False,
                             patch_artist=True, manage_ticks=False,
                             medianprops={"color": ".25"}, boxprops={"linewidth": .8})
            from matplotlib.colors import to_rgba
            box["boxes"][0].set_facecolor(to_rgba(color, alpha=style["box_alpha"]))
        if "violin" in layers:
            if len(values) < 2 or np.ptp(values) == 0:
                raise ValueError(f"Violin density is undefined for {genotype}; choose another style.")
            parts = ax.violinplot([values], positions=[i], widths=style["violin"]["width"],
                                  showmeans=False, showextrema=False, showmedians=False)
            if style["violin"]["cut"] != 0:
                raise ValueError("Violin cut must be zero; density remains within observed values.")
            for body in parts["bodies"]:
                body.set_facecolor(color); body.set_edgecolor(color)
                body.set_alpha(style["violin"]["alpha"]); body.set_linewidth(style["violin"]["linewidth"])
        if "observations" in layers:
            stable_seed = int.from_bytes(hashlib.sha256(
                f"{style['jitter']['seed']}:{panel_id}:{genotype}".encode()).digest()[:8], "little")
            jitter = np.random.default_rng(stable_seed).uniform(-style["jitter"]["width"], style["jitter"]["width"], len(values))
            ax.scatter(i + jitter, values, s=style["marker_size"], color=color,
                       alpha=style["observation_alpha"], linewidths=0, zorder=3)
        if "mean_sem" in layers:
            if len(values) < 2:
                raise ValueError("SEM requires at least two observations.")
            ax.errorbar(i, values.mean(), yerr=values.std(ddof=1) / np.sqrt(len(values)), fmt="o",
                        color="black", markersize=3, capsize=3, zorder=4)
        if "median_iqr" in layers:
            q1, median, q3 = np.quantile(values, [.25, .5, .75])
            ax.vlines(i, q1, q3, color="black", linewidth=2, zorder=4)
            ax.scatter(i, median, s=15, color="black", zorder=5)


def _brackets(ax, rows, order, annotations, record, linewidth):
    records = []
    available = rows[rows.group1.isin(order) & rows.group2.isin(order)]
    omitted = rows.loc[~rows.index.isin(available.index)]
    if len(omitted) and not annotations["allow_omitted_comparisons"]:
        raise ValueError("A displayed genotype subset excludes saved comparisons; explicitly set allow_omitted_comparisons=True.")
    if annotations["statistics"] not in ("existing", "none"):
        raise ValueError("Statistical annotations must use existing or none.")
    for _, row in rows.iterrows():
        item = {"group1": row.group1, "group2": row.group2, "adjusted_p": float(row.p_value_adjusted),
                "significance": row.significance_stars}
        item["displayed"] = bool(row.name in available.index and annotations["statistics"] == "existing"
                                  and (annotations["show_ns"] or row.significance_stars != "ns"))
        item["reason_if_hidden"] = None if item["displayed"] else "explicit display control or genotype subset"
        records.append(item)
    show = [item for item in records if item["displayed"]]
    bottom, top = ax.get_ylim()
    ax.set_ylim(bottom, bottom + (top - bottom) / .69)
    for i, item in enumerate(show):
        height = .72 + .10 * i
        left, right = order.index(item["group1"]), order.index(item["group2"])
        ax.plot([left, left, right, right], [height - .02, height, height, height - .02],
                color="black", linewidth=linewidth, transform=ax.get_xaxis_transform(), clip_on=False)
        ax.text((left + right) / 2, height + .006, item["significance"], ha="center", va="bottom",
                transform=ax.get_xaxis_transform())
    record["statistical_annotations"] = records


def _render_panel(ax, panel, context, cfg):
    import numpy as np
    import pandas as pd
    from matplotlib.patches import Ellipse
    settings = _settings(cfg, panel)
    style, annotations = settings["style"], settings["annotations"]
    order, colors, labels = _order(context, settings)
    kind, tables = panel["type"], context.tables
    record = {"id": panel["id"], "type": kind, "sources": list(PANEL_REGISTRY[kind]),
              "genotype_order": order, "colors": colors, "labels": labels,
              "sample_sizes": {}, "statistical_annotations": []}
    if kind in ("primary", "pc_distribution"):
        metric = panel.get("metric") if kind == "primary" else panel.get("component", "PC1")
        if metric not in (METRICS if kind == "primary" else ("PC1", "PC2")):
            raise ValueError(f"Unsupported metric/component: {metric}")
        frame = tables["master" if kind == "primary" else "scores"]
        frame = frame.loc[frame.genotype.astype(str).isin(order)].copy()
        _require(frame, [metric, "track_id", "genotype"], kind)
        record.update(_record(frame, metric))
        record["metric"] = metric
        _distribution(ax, frame, metric, order, colors, style, panel["id"])
        rotation = settings["axes"]["genotype_tick_rotation"]
        ax.set_xticks(range(len(order)), [labels[g] for g in order], rotation=rotation,
                      ha="center" if rotation == 0 else "right")
        ax.set_xlim(-.6, len(order) - .4)
        ax.set_ylabel(METRICS[metric] if kind == "primary" else f"{metric} score")
        table = tables["primary_statistics" if kind == "primary" else "pc_statistics"]
        key = "phenotype" if kind == "primary" else "component"
        _brackets(ax, table.loc[table[key].eq(metric)], order, annotations, record, style["line_widths"]["bracket"])
        for i, g in enumerate(order):
            n = int(np.isfinite(frame.loc[frame.genotype.astype(str).eq(g), metric]).sum())
            record["sample_sizes"][g] = n
            if annotations["sample_sizes"]:
                ax.text(i, .985, f"n={n}", transform=ax.get_xaxis_transform(), ha="center", va="top")
    elif kind == "trajectories":
        frame = tables["tracks"]
        _require(frame, ["track_id", "genotype", "Frame", "Time", "X", "Y"], "tracks")
        known = tables["master"].set_index("track_id")
        identities = frame[["track_id", "genotype"]].drop_duplicates()
        if identities.track_id.duplicated().any() or not set(identities.track_id) <= set(known.index):
            raise ValueError("Trajectory worm identities do not match analyzed worms.")
        for row in identities.itertuples():
            if str(known.loc[row.track_id, "genotype"]) != str(row.genotype):
                raise ValueError("Trajectory genotype identity mismatch.")
        selection = panel.get("selection", {"mode": "all"})
        if set(selection) - {"mode", "metric", "count", "track_ids"}:
            raise ValueError("Unknown trajectory selection option.")
        mode = selection.get("mode", "all")
        if mode not in ("all", "representative", "explicit"):
            raise ValueError("Unknown trajectory selection mode.")
        record["representatives"] = []
        record["selection"] = selection
        for g in order:
            group = frame.loc[frame.genotype.astype(str).eq(g)]
            candidates = sorted(group.track_id.astype(str).unique())
            selected = candidates
            if mode == "explicit":
                requested = selection.get("track_ids", {}).get(g, [])
                if not requested or len(requested) != len(set(requested)) or not set(requested) <= set(candidates):
                    raise ValueError("Explicit trajectory IDs must be present and unique for each genotype.")
                selected = requested
            elif mode == "representative":
                metric = selection.get("metric", "mean_speed")
                if metric not in METRICS:
                    raise ValueError("Representative selection requires an existing primary metric.")
                values = known.loc[candidates, metric].dropna()
                count = selection.get("count", 1)
                if not isinstance(count, int) or count < 1 or len(values) < count:
                    raise ValueError("Not enough eligible representative trajectories.")
                ranking = pd.DataFrame({"track_id": values.index.astype(str),
                                        "distance_from_median": abs(values - values.median()).to_numpy()})
                selected = ranking.sort_values(["distance_from_median", "track_id"]).head(count).track_id.tolist()
                record["representatives"].append({"genotype": g, "metric": metric, "median": float(values.median()),
                                                   "selected_track_ids": selected, "candidate_track_ids": candidates})
            if not selected:
                raise ValueError(f"No trajectories available for {g}.")
            for track in selected:
                points = group.loc[group.track_id.astype(str).eq(track)].sort_values(["Frame", "Time"])
                if points.Frame.duplicated().any() or not np.isfinite(points[["Time", "X", "Y"]].to_numpy(float)).all():
                    raise ValueError("Trajectory has duplicate frames or unavailable coordinates.")
                ax.plot(points.X, points.Y, color=colors[g], alpha=.55, linewidth=.6)
            record["sample_sizes"][g] = len(selected)
            record.setdefault("plotted_worm_ids", []).extend(selected)
            record.setdefault("excluded_worm_ids", []).extend(sorted(set(candidates) - set(selected)))
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel(r"X position ($\mu$m)"); ax.set_ylabel(r"Y position ($\mu$m)")
    elif kind == "pca_scores":
        components = panel.get("components", ["PC1", "PC2"])
        if len(components) != 2 or len(set(components)) != 2 or any(c not in ("PC1", "PC2", "PC3") for c in components):
            raise ValueError("PCA score plots support two distinct saved PC1-PC3 components.")
        x, y = components
        variance = tables["variance"].set_index("PC").explained_variance_ratio
        centroids = tables["centroids"].set_index("genotype")
        record["components"] = components
        for g in order:
            group = tables["scores"].loc[tables["scores"].genotype.astype(str).eq(g)].sort_values("track_id")
            if group.empty:
                raise ValueError(f"No PCA worms for {g}.")
            ax.scatter(group[x], group[y], s=style["marker_size"], color=colors[g], alpha=style["pca_observation_alpha"], linewidths=0)
            if panel.get("ellipses", True):
                covariance = np.cov(group[[x, y]].to_numpy(float), rowvar=False, ddof=1)
                eigenvalues, eigenvectors = np.linalg.eigh(covariance)
                if len(group) < 3 or eigenvalues.min() <= np.finfo(float).eps:
                    raise ValueError(f"Descriptive covariance ellipse unavailable for {g}; disable ellipses explicitly.")
                indices = np.argsort(eigenvalues)[::-1]
                vec = eigenvectors[:, indices[0]]
                ellipse = Ellipse(group[[x, y]].mean().to_numpy(float), 2*np.sqrt(eigenvalues[indices[0]]),
                                  2*np.sqrt(eigenvalues[indices[1]]),
                                  angle=np.degrees(np.arctan2(vec[1], vec[0])),
                                  facecolor=colors[g], edgecolor=colors[g], alpha=.12, linewidth=.8)
                ax.add_patch(ellipse)
            if panel.get("centroids", True):
                center = centroids.loc[g]
                point = (center["mean_" + x], center["mean_" + y])
                ax.scatter(*point, color=colors[g], s=35, edgecolor="black", linewidth=.8, zorder=5)
                offsets = {"N2": (4, 18), "CK423": (-10, -12), "RK218": (0, -20),
                           "RK219": (8, 12), "RK201": (-8, -22)}
                dx, dy = panel.get("label_offsets", {}).get(g, offsets.get(g, (6, 6)))
                ax.annotate(labels[g], point, xytext=(dx, dy), textcoords="offset points",
                            ha="right" if dx < 0 else "left" if dx > 0 else "center",
                            va="top" if dy < 0 else "bottom",
                            arrowprops={"arrowstyle": "-", "color": colors[g], "lw": .6},
                            bbox={"facecolor": "white", "edgecolor": "none", "alpha": .8, "pad": .1}, zorder=6)
            record["sample_sizes"][g] = len(group)
            record.setdefault("plotted_worm_ids", []).extend(group.track_id.astype(str))
        _separate_centroid_labels(ax)
        ax.set_xlabel(f"{x} ({100*variance.loc[x]:.1f}% variance)")
        ax.set_ylabel(f"{y} ({100*variance.loc[y]:.1f}% variance)")
        record["ellipse_interpretation"] = "descriptive one-SD spread; not confidence intervals"
    elif kind == "pca_loadings":
        components = panel.get("components", [f"PC{i}" for i in range(1, 8)])
        if not components or len(components) != len(set(components)) or any(c not in [f"PC{i}" for i in range(1, 8)] for c in components):
            raise ValueError("Unknown loading components.")
        frame = tables["loadings"].set_index("phenotype_variable").loc[list(METRICS), components]
        values = frame.to_numpy(float)
        if not np.isfinite(values).all():
            raise ValueError("Nonfinite loading coefficients.")
        limit = abs(values).max()
        mesh = ax.pcolormesh(values, cmap="RdBu_r", vmin=-limit, vmax=limit, rasterized=False)
        ax.set_xticks(np.arange(len(components)) + .5, components)
        ax.set_yticks(np.arange(7) + .5, [METRICS[m] for m in METRICS])
        ax.invert_yaxis()
        for i in range(7):
            for j in range(len(components)):
                ax.text(j+.5, i+.5, f"{values[i,j]:+.2f}", ha="center", va="center",
                        color="white" if abs(values[i,j]) > .6*limit else "black")
        if panel.get("colorbar", True):
            ax._publication_colorbar = ax.figure.colorbar(mesh, ax=ax, label="Eigenvector coefficient")
        record["components"] = components
    elif kind in ("multivariate_rescue", "perpendicular_distance", "pc1_rescue"):
        column = {"multivariate_rescue": "percent_rescue", "perpendicular_distance": "perpendicular_distance",
                  "pc1_rescue": "pc1_percent_rescue"}[kind]
        frame = tables["rescue"].set_index("genotype")
        _require(frame, [column, column+"_ci_low", column+"_ci_high", "n_complete_case_worms"], "rescue")
        record["metric"] = column
        references = _rescue_references(context)
        if kind == "perpendicular_distance":
            references = {genotype: 0. for genotype in references}
        record["reference_genotypes"] = references
        record["rescue_display"] = []
        for i, g in enumerate(order):
            if g not in frame.index:
                raise ValueError(f"Missing rescue genotype {g}.")
            row = frame.loc[g]
            if kind == "pc1_rescue" and row.pc1_rescue_status != "stable":
                raise ValueError(f"PC1 rescue undefined or unstable for {g}; inspect saved diagnostics.")
            value, low, high = [float(row[c]) for c in (column, column+"_ci_low", column+"_ci_high")]
            if not np.isfinite([value, low, high]).all() or low > high:
                raise ValueError("Rescue estimate/CI unavailable or inconsistent.")
            if g in references:
                if not np.isclose(value, references[g], atol=1e-10):
                    raise ValueError("Saved reference coordinate disagrees with its fixed rescue anchor.")
                ax.scatter(value, i, facecolors="none", s=25, edgecolors=colors[g],
                           marker="s", linewidth=1.1, zorder=3)
            else:
                ax.hlines(i, low, high, color=colors[g], linewidth=style["line_widths"]["interval"])
                ax.vlines([low, high], i-.08, i+.08, color=colors[g], linewidth=.7)
                ax.scatter(value, i, color=colors[g], s=25, edgecolor=".25", linewidth=.6, zorder=3)
            record["rescue_display"].append({
                "genotype": g, "value": value, "role": "fixed_reference" if g in references else "estimated",
                "interval_displayed": g not in references,
                "saved_ci_low": low, "saved_ci_high": high,
            })
            record["sample_sizes"][g] = int(row.n_complete_case_worms)
        rescue_labels = [
            (f"{labels[g]} (ref.)" if g in references else
             f"{labels[g]} (n={record['sample_sizes'][g]})" if annotations["sample_sizes"] else labels[g])
            for g in order
        ]
        ax.set_yticks(range(len(order)), rescue_labels); ax.invert_yaxis()
        ax.set_xlabel("Off-axis distance (standardized units)" if kind == "perpendicular_distance" else "Phenotypic rescue (%)")
        if kind != "perpendicular_distance":
            for anchor in (0, 100):
                ax.axvline(anchor, color=".6", linestyle="--", linewidth=.6, zorder=0)
            ax.set_xlabel("Phenotypic rescue (%)\nOpen squares: fixed reference genotypes")
        else:
            ax.set_xlabel("Off-axis distance (standardized units)\nOpen squares: reference distances fixed at zero")
        ax.margins(x=.10, y=.12)
    elif kind == "rescue_axis_contributions":
        frame = tables["rescue"]
        columns = [f"rescue_axis_squared_fraction_PC{i}" for i in range(1, 8)]
        fields = [*columns, "pc1_rescue_axis_absolute_cosine", "pc1_rescue_axis_angle_degrees",
                  "rescue_axis_squared_fraction_PC1_PC2"]
        _require(frame, fields, "rescue")
        values = frame[fields].to_numpy(float)
        if not np.isfinite(values).all() or not np.allclose(values, values[[0]], rtol=1e-12, atol=1e-12):
            raise ValueError("Repeated rescue-axis alignment results disagree.")
        fractions = frame.iloc[0][columns].to_numpy(float)
        if (fractions < 0).any() or not np.isclose(fractions.sum(), 1, atol=1e-10):
            raise ValueError("Saved rescue-axis contributions do not sum to one.")
        ax.bar(range(7), 100*fractions, color=".45")
        ax.set_xticks(range(7), [f"PC{i}" for i in range(1, 8)])
        ax.set_ylabel("Squared rescue-axis length (%)")
        row = frame.iloc[0]
        ax.text(.98, .96, f"|cos| = {row.pc1_rescue_axis_absolute_cosine:.3f}\n"
                f"Angle = {row.pc1_rescue_axis_angle_degrees:.2f} deg\n"
                f"PC1+PC2 = {100*row.rescue_axis_squared_fraction_PC1_PC2:.2f}%",
                ha="right", va="top", transform=ax.transAxes)
        record["saved_alignment"] = frame.iloc[0][fields].to_dict()
    ax.set_title(panel.get("title", ""), loc="left", fontsize=style["font_sizes"]["title"])
    for tick in ax.get_xticklabels() + ax.get_yticklabels():
        tick.set_fontsize(style["font_sizes"]["tick"])
    for text in ax.texts:
        text.set_fontsize(style["font_sizes"]["annotation"])
    ax.xaxis.label.set_fontsize(style["font_sizes"]["axis"])
    ax.yaxis.label.set_fontsize(style["font_sizes"]["axis"])
    for name, spine in ax.spines.items():
        spine.set_linewidth(style["line_widths"]["spine"])
        if kind != "pca_loadings":
            spine.set_visible(settings["axes"]["spines"][name])
        else:
            # Matrix boundaries are independent of Cartesian spine defaults.
            spine.set_visible(True)
    record["presentation"] = {
        "box_alpha": style["box_alpha"], "violin_alpha": style["violin"]["alpha"],
        "observation_alpha": style["observation_alpha"],
        "pca_observation_alpha": style["pca_observation_alpha"],
        "spines": {name: spine.get_visible() for name, spine in ax.spines.items()},
        "genotype_tick_rotation": settings["axes"]["genotype_tick_rotation"],
    }
    ax.tick_params(width=style["line_widths"]["tick"])
    from matplotlib import font_manager
    from matplotlib.text import Text
    available = {font.name for font in font_manager.fontManager.ttflist}
    panel_font = style["font_family"] if style["font_family"] in available else style["font_fallback"]
    if panel_font not in available:
        raise ValueError("Panel font and fallback are unavailable.")
    for text in ax.findobj(match=Text):
        text.set_fontfamily(panel_font)
    record["font_used"] = panel_font
    _apply_axes(ax, settings["axes"], record)
    return record



def _rescue_references(context):
    """Read fixed anchors from saved results; never estimate a rescue axis."""
    import numpy as np
    frame = context.tables["rescue"].set_index("genotype")
    origin = context.comparisons[0][0]
    if origin not in frame.index or not np.isclose(frame.loc[origin, "percent_rescue"], 0):
        raise ValueError("The saved rescue-origin identity or anchor is unavailable.")
    target = frame.loc[
        np.isclose(frame["percent_rescue"], 100) &
        np.isclose(frame["percent_rescue_ci_low"], 100) &
        np.isclose(frame["percent_rescue_ci_high"], 100) &
        np.isclose(frame["perpendicular_distance"], 0)
    ]
    if len(target) != 1:
        raise ValueError("A unique fixed target reference cannot be identified in saved rescue results.")
    return {origin: 0., str(target.index[0]): 100.}


def _separate_centroid_labels(ax):
    """Deterministic display-space separation; saved centroid anchors stay fixed."""
    from matplotlib.text import Annotation, Text
    labels = [text for text in ax.texts if isinstance(text, Annotation)]
    for _ in range(12):
        ax.figure.canvas.draw()
        renderer = ax.figure.canvas.get_renderer()
        moved = False
        for i, first in enumerate(labels):
            for second in labels[i+1:]:
                if Text.get_window_extent(first, renderer).expanded(1.08, 1.12).overlaps(
                        Text.get_window_extent(second, renderer).expanded(1.08, 1.12)):
                    x, y = first.get_position(); first.set_position((x, y+3))
                    x, y = second.get_position(); second.set_position((x, y-3))
                    moved = True
        if not moved:
            break


def _apply_axes(ax, options, record):
    from matplotlib.ticker import MultipleLocator
    import numpy as np
    for coordinate in ("x", "y"):
        limits, ticks, interval = (options[coordinate + suffix] for suffix in ("lim", "ticks", "interval"))
        label = options[coordinate + "label"]
        if label is not None:
            getattr(ax, "set_" + coordinate + "label")(label)
        if ticks is not None and interval is not None:
            raise ValueError("Choose explicit ticks or a tick interval, not both.")
        if interval is not None:
            if interval <= 0:
                raise ValueError("Tick interval must be positive.")
            getattr(ax, coordinate + "axis").set_major_locator(MultipleLocator(interval))
        if ticks is not None:
            getattr(ax, "set_" + coordinate + "ticks")(ticks)
        if limits is not None:
            if len(limits) != 2 or not np.isfinite(limits).all() or limits[0] >= limits[1]:
                raise ValueError("Axis limits must be finite and increasing.")
            data = ax.dataLim.intervalx if coordinate == "x" else ax.dataLim.intervaly
            if (data[0] < limits[0] or data[1] > limits[1]) and not options["allow_clipping"]:
                raise ValueError(f"{coordinate} limits would hide plotted data/intervals; set allow_clipping explicitly.")
            getattr(ax, "set_" + coordinate + "lim")(limits)
    record["axis_overrides"] = options


def _safe_output_root(project, configured):
    project = Path(project).resolve()
    path = Path(configured)
    if not path.is_absolute():
        path = project / path
    absolute = Path(os.path.abspath(path))
    allowed = (project / "publication_figures", project / "validation")
    if not any(absolute == root or root in absolute.parents for root in allowed):
        raise ValueError("Publication outputs must be under project publication_figures/ or validation/.")
    current = project
    for part in absolute.relative_to(project).parts:
        current = current / part
        if current.is_symlink() or (current.exists() and getattr(current.stat(follow_symlinks=False), "st_file_attributes", 0) & 0x400):
            raise ValueError("Publication output path contains a link or junction.")
    if absolute.resolve() != absolute:
        raise ValueError("Publication output path is redirected.")
    return absolute


def _safe_name(value):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value) or value.endswith((".", " ")):
        raise ValueError("Dataset/figure names must be safe single directory names.")
    if value.split(".")[0].upper() in {"CON", "PRN", "AUX", "NUL", *[f"COM{i}" for i in range(1,10)], *[f"LPT{i}" for i in range(1,10)]}:
        raise ValueError("Reserved Windows directory name.")
    return value


def _source_subset(name, frame, cfg):
    # The original full Holm family needs all its phenotype columns for
    # descriptive consistency validation during bundle replay.
    return frame.copy()


def _export(fig, cfg, context, manifest, needed):
    from matplotlib.collections import QuadMesh
    root = _safe_output_root(context.project, cfg["export"]["root"])
    dataset_id = cfg["dataset"]["id"]
    if dataset_id == "auto":
        dataset_id = context.dataset["id"]
    parent = root / _safe_name(dataset_id) / _safe_name(cfg["figure_name"])
    _safe_output_root(context.project, parent)
    parent.mkdir(parents=True, exist_ok=True)
    export_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ") + "_" + uuid.uuid4().hex[:8]
    final, staged = parent / export_id, parent / ("." + export_id + ".partial")
    staged.mkdir(exist_ok=False)
    try:
        source_dir = staged / "source_data"
        source_dir.mkdir()
        sources = {}
        for name in sorted(needed):
            frame = _source_subset(name, context.tables[name], cfg)
            path = source_dir / (name + ".csv")
            frame.to_csv(path, index=False, lineterminator="\n")
            sources[name] = {"filename": "source_data/" + path.name, "sha256": _sha(path),
                             "columns": list(frame), "rows": len(frame),
                             "string_columns": [c for c in frame if str(frame[c].dtype) in ("object", "string", "str")]}
        (staged / "configuration.json").write_text(_json(cfg) + "\n", encoding="utf-8")
        for artist in fig.findobj():
            if hasattr(artist, "set_rasterized"):
                artist.set_rasterized(False)
        for mesh in fig.findobj(match=QuadMesh):
            mesh.set_rasterized(False)
        for extension in cfg["export"]["formats"]:
            fig.savefig(staged / ("figure." + extension), dpi=600, bbox_inches=None, facecolor=cfg["style"]["facecolor"])
        manifest["source_data"] = sources
        manifest["generated_files"] = [
            {"filename": path.relative_to(staged).as_posix(), "sha256": _sha(path), "bytes": path.stat().st_size}
            for path in sorted(staged.rglob("*")) if path.is_file()
        ]
        manifest["status"] = "complete"
        (staged / "provenance.json").write_text(_json(manifest) + "\n", encoding="utf-8")
        if final.exists():
            raise ValueError("Refusing to overwrite a publication bundle.")
        staged.rename(final)
    except Exception:
        (staged / "EXPORT_FAILED.txt").write_text("Export did not complete. This hidden staging directory is not a publication bundle.\n", encoding="utf-8")
        raise
    return final


def generate_publication_figure(config, context=None, *, context_factory=None, display=True):
    """Render/display/export; disabled returns before context or plotting access."""
    if config.get("mode", "disabled") == "disabled":
        return None
    cfg = resolve_config(config)
    if context is None:
        if context_factory is None:
            raise ValueError("Enabled publication modes require an analysis context.")
        context = context_factory(cfg)
    needed = _validate_context(context, cfg)
    import numpy as np
    import pandas as pd
    import matplotlib
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.lines import Line2D
    style = cfg["style"]
    fonts = {font.name for font in font_manager.fontManager.ttflist}
    font = style["font_family"] if style["font_family"] in fonts else style["font_fallback"]
    if font not in fonts:
        raise ValueError("Neither requested font nor fallback is available.")
    rc = {"font.family": [font], "font.size": style["font_sizes"]["annotation"],
          "axes.labelsize": style["font_sizes"]["axis"], "axes.titlesize": style["font_sizes"]["title"],
          "xtick.labelsize": style["font_sizes"]["tick"], "ytick.labelsize": style["font_sizes"]["tick"],
          "pdf.fonttype": 42, "pdf.use14corefonts": False, "svg.fonttype": "none",
          "mathtext.fontset": "dejavusans", "figure.facecolor": style["facecolor"],
          "savefig.bbox": None,
          "figure.autolayout": False, "figure.constrained_layout.use": False}
    manifest = {"schema_version": 1, "dataset": context.dataset, "git": context.git,
                "configuration": cfg, "font_requested": style["font_family"], "font_used": font,
                "genotype_order": context.genotype_order, "genotype_colors": context.genotype_colors,
                "planned_comparisons": context.comparisons, "source_origins": {n: context.origins.get(n) for n in needed},
                "source_fingerprints": {n: context.fingerprints[n] for n in needed},
                "generator_sha256": _sha(__file__),
                "reproduced_from_bundle": context.bundle_origin,
                "versions": {"numpy": np.__version__, "pandas": pd.__version__, "matplotlib": matplotlib.__version__},
                "statistical_families": {"primary": "14 prespecified comparisons; original Holm adjustment",
                                         "pc_scores": "4 secondary comparisons; original Holm adjustment"},
                "panels": []}
    figure = None
    with plt.rc_context(rc):
        try:
            layout = cfg["layout"]
            figure = plt.figure(figsize=layout["size_inches"], dpi=100, layout="none")
            grid = figure.add_gridspec(layout["nrows"], layout["ncols"], height_ratios=layout["height_ratios"],
                                       width_ratios=layout["width_ratios"], **layout["margins"],
                                       wspace=layout["wspace"], hspace=layout["hspace"])
            axes, legend_entries = {}, {}
            for panel in cfg["panels"]:
                ax = figure.add_subplot(grid[panel["row"]:panel["row"]+panel["rowspan"],
                                             panel["col"]:panel["col"]+panel["colspan"]])
                axes[panel["id"]] = ax
                record = _render_panel(ax, panel, context, cfg)
                record["grid"] = {k: panel[k] for k in ("row", "col", "rowspan", "colspan")}
                manifest["panels"].append(record)
                for genotype in record["genotype_order"]:
                    identity = (record["labels"][genotype], tuple(record["colors"][genotype]))
                    if cfg["legend"]["shared"] and genotype in legend_entries and legend_entries[genotype] != identity:
                        raise ValueError("A shared legend cannot represent conflicting genotype labels/colors.")
                    legend_entries[genotype] = identity
            if cfg["legend"]["shared"]:
                order = [g for g in (cfg["genotypes"]["order"] or context.genotype_order) if g in legend_entries]
                order += [g for g in context.genotype_order if g in legend_entries and g not in order]
                handles = [Line2D([], [], marker="o", linestyle="", markersize=4,
                                  markerfacecolor=legend_entries[g][1], markeredgecolor="black",
                                  markeredgewidth=.4, label=legend_entries[g][0]) for g in order]
                figure.legend(handles=handles, loc=cfg["legend"]["location"], ncol=cfg["legend"]["ncol"],
                              fontsize=style["font_sizes"]["legend"], frameon=False)
            from motility_publication_layout import align_publication_layout
            import motility_publication_layout as layout_module
            manifest["layout_engine_sha256"] = _sha(layout_module.__file__)
            manifest["layout_geometry"] = align_publication_layout(
                figure, axes, cfg, manifest["panels"], lambda panel: _settings(cfg, panel), _fit_rescue_annotations,
                DEFAULTS["annotations"]["letter_offset_points"],
            )
            figure.canvas.draw()
            context.verify(needed)
            bundle = _export(figure, cfg, context, manifest, needed) if cfg["mode"] == "publication" else None
            figure.canvas.draw()
            if display:
                plt.show()
            return {"figure": figure, "axes": axes, "provenance": manifest, "bundle": bundle}
        except Exception:
            if figure is not None:
                plt.close(figure)
            raise


def render_from_bundle(bundle, *, mode="preview", output_root=None, display=True):
    """Reproduce panels from exported analyzed data without any active dataset."""
    if mode == "disabled":
        return None
    import pandas as pd
    bundle = Path(bundle).resolve()
    manifest = json.loads((bundle / "provenance.json").read_text(encoding="utf-8"))
    if manifest.get("status") != "complete" or manifest.get("schema_version") != 1:
        raise ValueError("Not a complete supported publication bundle.")
    for item in manifest["generated_files"]:
        name = Path(item["filename"])
        if name.is_absolute() or ".." in name.parts:
            raise ValueError("Unsafe bundle path.")
        path = bundle / name
        if path.is_symlink() or path.resolve() != path or _sha(path) != item["sha256"]:
            raise ValueError(f"Bundle file hash/path verification failed: {name}")
    config = json.loads((bundle / "configuration.json").read_text(encoding="utf-8"))
    if config != manifest["configuration"]:
        raise ValueError("Bundle configuration and provenance disagree.")
    config["mode"] = mode
    if output_root is not None:
        config["export"]["root"] = str(output_root)
    tables = {}
    for name, info in manifest["source_data"].items():
        relative = Path(info["filename"])
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError("Unsafe source-data bundle path.")
        source = bundle / relative
        if source.resolve() != source or _sha(source) != info["sha256"]:
            raise ValueError(f"Source data hash/path mismatch: {name}")
        tables[name] = pd.read_csv(source, dtype={c: "string" for c in info["string_columns"]},
                                   float_precision="round_trip")
    project = next((p for p in [bundle, *bundle.parents] if (p/"motility_outputs.py").exists()), bundle.parent)
    context = AnalysisContext(tables, manifest["genotype_order"], manifest["genotype_colors"],
                              [tuple(pair) for pair in manifest["planned_comparisons"]],
                              manifest["dataset"], project, manifest["source_origins"], manifest["git"],
                              bundle_origin=str(bundle))
    result = generate_publication_figure(config, context, display=display)
    if result:
        result["provenance"]["reproduced_from_bundle"] = str(bundle)
    return result


def _fit_rescue_annotations(ax, axes):
    """Reserve display space to the right of CIs without changing saved coordinates."""
    artists = [a for a in ax.texts if a.get_gid() == "directional-rescue-statistic"]
    if not artists:
        return
    for _ in range(5):
        ax.figure.canvas.draw()
        renderer = ax.figure.canvas.get_renderer()
        overflow = max(a.get_window_extent(renderer).x1 for a in artists) - ax.bbox.x1 + 3
        if overflow <= 0:
            return
        if axes["xlim"] is not None:
            if not axes["allow_clipping"]:
                raise ValueError("Explicit x limits would clip rescue statistical annotations.")
            return
        if overflow >= ax.bbox.width * .8:
            raise ValueError("Rescue annotation is too wide for the panel; enlarge the panel or reduce its font size.")
        left, right = ax.get_xlim()
        ax.set_xlim(left, right + (right-left)*overflow/(ax.bbox.width-overflow))
