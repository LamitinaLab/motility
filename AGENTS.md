# Codex project instructions

## General
- Preserve the metadata-driven analysis pipeline.
- Do not hard-code genotype names when metadata-derived selectors are available.
- Do not change phenotype definitions unless explicitly requested.
- Keep Notebook 01 focused on ingestion/wrangling and Notebook 02 on analysis.
- Do not modify archived notebooks unless explicitly requested.
- Every executable code cell should have a clear Markdown cell immediately preceding it.
- Prefer the smallest safe patch.

## Validation
- Use validation proportional to the change.
- Do not run the entire pipeline for trivial documentation, labeling, or plotting-only edits when narrower validation is sufficient.
- For changes affecting shared functions, phenotype calculations, dependencies, or execution order, perform fresh-kernel validation.
- Preserve existing primary phenotype, PCA, and statistics schemas unless explicitly instructed otherwise.
- Use `MOTILITY_ANALYSIS_RESULTS_SUBDIR` with a unique run name for isolated Notebook 02 runs. Keep executed notebooks, pytest temporary files and logs, figure inspection renders, and development reports under `validation/`.
- Keep experimental archives and active cleanup targets separate from `validation/` and project-root `legacy_storage/`. Treat `Data/Archive/` and every historical archive descendant as strictly read-only. Report unexpected production results before any archive copy or cleanup. Reconcile existing files only with approval and a reviewed path, size and SHA-256 manifest; reject links, junctions, path aliases and destination collisions.

## Task timing
Before beginning substantial work:
1. Inspect enough of the relevant code to estimate the scope.
2. Report an approximate time estimate:
   - Quick: <5 min
   - Moderate: 5–15 min
   - Long: 15–30 min
   - Very long: >30 min
3. When useful, separate:
   - investigation/editing time
   - validation/execution time
4. Identify likely runtime bottlenecks such as:
   - full notebook execution
   - Center-Point recomputation
   - simulations
   - network-drive I/O
5. Proceed automatically after reporting the estimate.
6. Update the estimate if the scope changes materially.