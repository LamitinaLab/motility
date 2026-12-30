# Motility Analysis — Quick Start

## 1. Activate an environment

```bash
conda activate wormlab
which python
```

The development interpreter resembles `/opt/anaconda3/envs/wormlab/bin/python`; another machine may use a different path or environment name. Install dependencies with `python -m pip install -r requirements.txt` if needed.

## 2. Confirm raw WormLab exports

Under `Data/Raw/`, confirm Position, Fit, Length, Bending Angle - Mid-Point, and Center Points, together with YAML genotype/treatment metadata. Current sampling expects 17 Center Points.

## 3. Run Notebook 1

Run `01_Data_Wrangling.ipynb` top-to-bottom after raw-data changes. It aligns sources, preserves missing data, audits sampling, calculates production metrics, and writes `Data/Processed/`.

## 4. Run Notebook 2

Open `02_Analysis_and_Plotting.ipynb`, restart the kernel, and run it from top to bottom. A production run writes the figure PDF, methodology and categorized CSVs under `results/`.

For a development run, set `MOTILITY_ANALYSIS_RESULTS_SUBDIR` to a unique run name before starting the kernel. Outputs go to `validation/<run-name>/`. Center-Point calculations and network I/O are the main runtime costs.

## 5. Review outputs

- Open `results/Motility_Analysis_Figures.pdf` and review the figures in PDF page order.
- Use `results/Analysis_Methodology.md` for the page inventory, methods and interpretive limits.
- Review the CSVs in `results/statistics/`, `results/data/` and `results/qc/`. The rescue CSV includes PC1 alignment, PC1-specific rescue and bootstrap denominator status.

See [OUTPUT_GUIDE.md](OUTPUT_GUIDE.md).

## 6. Run Notebook 3

Run the archive stages of `03_Archiving.ipynb` and review the manifest. The notebook reports unexpected production files and stops before copying. Review and reconcile those files before archiving. The cleanup cells require two separate authorizations.

## 7. Git checkpoint

```bash
git status
git add <specific intentional files>
git commit -m "descriptive message"
git push
```

Do not use `git add .` unless every change has been reviewed.

## 8. Interpretation reminders

- Missing wave estimates are `NaN`, not zero.
- Videos are acquisition clusters, not biological replicates.
- Primary PCA describes the wave-eligible complete-case subset.
- The current dataset is one experimental run.
- Independent experimental repeats remain necessary.

See [PUBLICATION_FIGURE_GUIDE.md](PUBLICATION_FIGURE_GUIDE.md) for the optional configuration-driven publication generator, isolated export bundles and reproduction from exported analyzed data. The saved notebook defaults to disabled.
