# Motility Analysis

## Purpose

This project quantifies *C. elegans* swimming and body-wave behavior from WormLab exports. The three-notebook pipeline preserves transparent biological measurements, eligibility states, acquisition-cluster context, and worm-level traceability.

The current dataset represents one experimental run. Worm-level comparisons describe this experiment; independent experimental repeats remain necessary for generalized biological inference.

## Current workflow

1. WormLab CSV exports and YAML metadata are placed under `Data/Raw/`.
2. `01_Data_Wrangling.ipynb` aligns the five WormLab export sources, audits sampling, applies Fit-aware QC, and writes processed tables.
3. `02_Analysis_and_Plotting.ipynb` produces phenotype summaries, Center-Point wave analysis, the 14 primary comparisons, PCA, secondary multivariate statistics, and a consolidated figure PDF.
4. `03_Archiving.ipynb` checks the production output inventory, archives the run, and verifies active and archived files before cleanup authorization.

See [WORKFLOW.md](WORKFLOW.md) for operating instructions, [OUTPUT_GUIDE.md](OUTPUT_GUIDE.md) for file families, and [QUICK_START.md](QUICK_START.md) for the short run sequence.

## Required WormLab exports

Each acquisition requires aligned exports for Position, Fit, Length, Bending Angle - Mid-Point, and Center Points, together with YAML genotype/treatment metadata. Current spatial sampling expects 17 Center Points. Center Points are the geometric source for traveling-wave phenotypes.

## Seven primary phenotypes

| Phenotype | Biological interpretation |
|---|---|
| Mean swimming speed | Translation through space |
| Median body angular rate | Typical posture-change intensity |
| Center-Point wave frequency | Oscillatory timing |
| Center-Point wavelength | Traveling-wave geometry |
| Phase-linearity R² | Organization of spatial phase progression |
| Center-Point wave angular amplitude | Bend magnitude within coherent waves |
| Conditional coherent-wave duty | Persistence of coherent-wave behavior when sufficient continuous data exist |

Movement performance/timing comprises speed, body angular rate, and wave frequency. Wave structure/organization comprises wavelength, phase-linearity R², and amplitude. Conditional duty represents behavioral persistence. These phenotypes are biologically distinct but not statistically independent: speed and body angular rate show the strongest redundancy, wave frequency also contributes to the shared timing axis, and amplitude and conditional duty add especially distinct information.

## Measurement essentials

Mean speed uses Euclidean endpoint displacement across the validated 14-frame lookback divided by actual elapsed WormLab time; it is not accumulated path length.

Body angular rate uses midpoint bending angle, a 2-frame lookback (about 0.14 s at 14 fps), actual timestamps, and wrapping across ±180°. The median describes typical intensity and P90 the upper movement-intensity tail.

Canonical thrashing uses Fit-valid midpoint-angle data in unbridged continuous segments of at least 5 s. An autocorrelation-based repeating rhythm must fall within 0.5–3.0 Hz. It does not use an explicit literal “more than one counted cycle” rule, and isolated or nonperiodic movement receives no frequency estimate.

Center-Point waves use 17 points, 15 interior signed local turning angles computed with `atan2(cross, dot)`, cumulative centerline arc length, normalized body position, and actual WormLab time. No equal-point-spacing or anatomical head/tail assumption is required. Reversing stored point order changes signed phase direction and mirrors the visualization, while preserving frequency, absolute phase slope, wavelength magnitude, wave-speed magnitude, phase-linearity R², and amplitude. Local turning angle is not labeled curvature.

## Experimental design

```text
experimental run
→ genotype / treatment condition
→ video acquisition cluster
→ tracked worm
```

Worms are organism-level observations. Worms within a video share an acquisition cluster; videos are not biological replicates. Current recordings are approximately 60 s at about 14 fps (roughly 840 frames). The recorded duration and wave eligibility limit which worms contribute to complete-case analysis.

## Eligibility

- Broad eligibility: mean speed and median body angular rate.
- Wave-conditional: frequency, wavelength, phase-linearity R², and amplitude.
- Eligibility-aware persistence: conditional coherent-wave duty.

Three states must remain distinct:

1. A valid coherent wave is detected: wave properties are measurable.
2. Enough continuous qualifying data exist but no coherent wave is detected: wave properties are `NaN`; conditional duty may legitimately be 0.
3. Continuous qualifying data are insufficient: wave properties and conditional duty are `NaN`.

Missing does not mean zero.

## PCA

The primary PCA is unsupervised, worm-level, complete-case, and fit to seven standardized variables without genotype. The current validated run includes 223 of 241 worms, mainly limited by coherent-wave eligibility. Consequently, it summarizes the wave-eligible subset rather than all tracked worms without bias.

PCA describes covariance among the seven features. The retained sensitivity analyses compare the genotype geometry after replacing frequency and wavelength with wave speed, or omitting speed or body angular rate.

Secondary analyses test PC1 and PC2 with a separate Holm correction, compare the seven-feature distributions with Euclidean PERMANOVA and centroid-based PERMDISP, and estimate rescue along and perpendicular to the CK423-to-N2 axis with worm-level bootstrapping. The rescue table also quantifies alignment of that seven-dimensional axis with the fixed PCA basis and provides separately seeded PC1-specific rescue intervals.

## Prior planning context

Earlier prospective planning estimated minimum detectable differences in biological units and standardized effect sizes. Intraclass-correlation scenarios of 0, 0.05 and 0.10 represented increasing video-level clustering. The planning compared pooled, WT-like, typical-mutant and high-mutant variability.

That work used 40?50 raw worms per genotype per run as a practical benchmark. The relevant target depends on the endpoint, biological effect size, eligibility, variability, clustering and desired power. Earlier duration sensitivity supported the approximately 60-second recording protocol for this assay. Independent runs provide the basis for generalizing beyond one experiment.

## Outputs

- `Data/Processed/` holds Notebook 01 processed inputs and ingestion audits.
- `results/Motility_Analysis_Figures.pdf` is the editable vector figure report.
- `results/Analysis_Methodology.md` documents the methods, findings, limitations and PDF page order.
- `results/statistics/`, `results/data/` and `results/qc/` hold the numerical outputs.
- `validation/` holds isolated runs, test output and development reviews outside experimental archives.
- `legacy_storage/results_20261228T225500Z/` holds the checksum-verified legacy results relocated under the approved manifest. Earlier development runs are under `validation/legacy_runs/`. `Data/Archive/` historical archives are never migration sources or destinations.

See [OUTPUT_GUIDE.md](OUTPUT_GUIDE.md) for the inventory and [WORKFLOW.md](WORKFLOW.md) for isolation and archive checks.

## Environment

The current development environment is a Conda environment named `wormlab`:

```bash
conda activate wormlab
python -m pip install -r requirements.txt
```

The environment name and interpreter path are local examples, not requirements. The repository may reside on a local, mapped, or network drive.

## Reproducibility caveat

All current variance, eligibility, PCA, and secondary inference derive from one experimental run. Future independent runs may differ, and stronger biological conclusions require independent replication.

See [PUBLICATION_FIGURE_GUIDE.md](PUBLICATION_FIGURE_GUIDE.md) for the optional configuration-driven publication generator, isolated export bundles and reproduction from exported analyzed data. The saved notebook defaults to disabled.
