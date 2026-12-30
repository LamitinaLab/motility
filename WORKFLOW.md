# Motility Analysis Workflow

This is the detailed operating procedure. For a short checklist, use [QUICK_START.md](QUICK_START.md); for output interpretation, use [OUTPUT_GUIDE.md](OUTPUT_GUIDE.md).

## 1. Prepare WormLab exports

Use repository-relative organization such as:

```text
Data/Raw/<date>/<group>/
├── metadata_<group>.yaml   #optional
└── <video_id>/
    ├── ...Position.csv
    ├── ...Fit.csv
    ├── ...Length.csv
    ├── ...Bending Angle - Mid-Point.csv
    └── ...Center Points.csv
```

The repository may live on a mapped or network drive. Required sources are Position, Fit, Length, Bending Angle - Mid-Point, and Center Points. Current sampling expects 17 Center Points. Preserve YAML genotype/treatment metadata and video identifiers.

## 2. Activate the Python environment

```bash
conda activate wormlab
which python
```

The current development interpreter is `/opt/anaconda3/envs/wormlab/bin/python`. Other machines may use different paths or environment names. A cross-platform alternative is to create an environment and install `requirements.txt`.

## 3. Run Notebook 1 — data wrangling

Open `01_Data_Wrangling.ipynb`, save it, and run top-to-bottom after raw-data changes. It ingests and aligns five WormLab source families; audits duplicates, alignment, and sampling density; preserves missing observations; applies Fit-aware interval QC; calculates production speed, body angular rate, and canonical thrashing; and writes `Data/Processed/`.


## 4. Run Notebook 2 — analysis and plotting

`02_Analysis_and_Plotting.ipynb` validates the recording inventory, then analyzes the seven primary phenotypes and the planned 14 Mann?Whitney U comparisons. It also includes canonical thrashing, genotype-specific trajectories, Fit and wave eligibility QC, complete-case PCA and sensitivities, PC score comparisons, permutational multivariate tests, seven-dimensional bootstrap rescue, and fixed-basis PC1 alignment and rescue estimates.

## 5. Review results and QC

Review `results/Motility_Analysis_Figures.pdf` in the documented page order. Check Fit coverage, source alignment, wave-conditional eligibility, canonical thrashing coverage, PCA complete-case retention and video context. Review the numerical output in `statistics/`, `data/` and `qc/` alongside `Analysis_Methodology.md`.

The hierarchy is experimental run ? genotype/treatment ? video acquisition cluster ? worm. Worm-level comparisons and bootstrap intervals describe the current experiment.

## 6. Isolate development runs

Set `MOTILITY_ANALYSIS_RESULTS_SUBDIR` before launching the Notebook 02 kernel. Use one unique folder name. For example, in PowerShell:

```powershell
$env:MOTILITY_ANALYSIS_RESULTS_SUBDIR = 'analysis_review_20261228'
jupyter lab
```

This writes under `validation/analysis_review_20261228/`. Store executed notebooks, figure inspection renders, regression logs, pytest temporary directories and migration reviews under `validation/`. Give each run its own directory. For a production run, launch the kernel with the variable unset.

## 7. Archive

Notebook 03 checks the recording completeness audit and the exact production inventory before it creates an archive. Additional files or directories under `results/` block archiving. Review the reported paths and obtain approval before moving or retiring legacy data. The archive includes the complete production result tree and the notebook source dependencies. Cleanup requires a matching SHA-256 manifest and distinct primary and secondary authorizations. The project-root `validation/` and `legacy_storage/` directories stay outside the active cleanup targets. `Data/Archive/` and its descendants are read-only historical archives. Before any approved legacy-results relocation, verify the 616-file inventory, reject reparse points and destination collisions, record a read-only historical archive inventory, and prepare a path/size/SHA-256 manifest. Recheck file integrity and the archive inventory afterward. The approved 585-file reconciliation is complete, with 460 earlier-run files under `validation/legacy_runs/`, 125 other outputs under `legacy_storage/results_20261228T225500Z/`, and a verified manifest under `validation/production_reconciliation_20261228/`. Historical archives remained unchanged. Only 31 QC CSVs currently remain under `results/`; run Notebook 02 manually in production mode and review its complete canonical output before any real Notebook 03 archive preflight.

## 8. Git workflow

```bash
git status
git add <specific intentional files>
git commit -m "descriptive message"
git push
```

Avoid `git add .` unless every modified and untracked file has been reviewed. Do not force-add raw data or large result trees casually.

## 9. Full-rerun strategy

Notebook 2 is computationally expensive. On the current development machine a full execution takes roughly 15–20 minutes, varying by storage, machine, and environment.

- Use targeted cells during development.
- Use a targeted check for Markdown-only work.
- Before finalizing a scientific or structural change, save, reopen, syntax-check, run top-to-bottom once, and inspect stored errors.

## 10. Interpretation reminders

- Missing wave estimates are not zeros.
- Current p-values describe worms within one run.
- Independent experimental repeats remain necessary.

See [PUBLICATION_FIGURE_GUIDE.md](PUBLICATION_FIGURE_GUIDE.md) for the optional configuration-driven publication generator, isolated export bundles and reproduction from exported analyzed data. The saved notebook defaults to disabled.
