# Analysis workflow

## Authorized analysis environment

The core MIMIC-IV and eICU pipelines, R1 scripts, and eICU E2 scripts require separately authorized data. Configure paths in `public_config.py` or supported environment variables. Do not put patient-level data, credentials, or private results in this repository.

## Statistical analysis order

1. MIMIC-IV pipeline Step 1 → Step 2 → Step 3 → Step 4B. Step 5A is a separate dechallenge branch.
2. Original manuscript code for the original analysis sequence.
3. Phase 1 R1-01 through R1-10.
4. Phase 2 R1-11 through R1-15.
5. Final corrected sensitivity implementations: Phase 3 R1-13 and Phase 4 R1-14.
6. eICU E2: cohort builder → model runner → sensitivity runner.

Review the QA outputs from each analysis before using its result. Reruns may be computationally intensive. Historical scripts are retained for provenance; use the corrected Phase 3/4 versions for the final R1-13/R1-14 specifications.

## Publication figure workflow

The eight final figure files and their aggregate plotting inputs are included under `publication_figures/`. To redraw, set `CEF_R1_FIGURE_DATA` to `publication_figures/data` and set `CEF_R1_FIGURE_OUTPUT` to a separate output directory, then run:

```powershell
powershell -ExecutionPolicy Bypass -File <configured-python-launcher> publication_figures/scripts/render_publication_figures.py
```

For figure data preparation from frozen aggregate outputs held in the authorized environment, set the source environment variables listed in `publication_figures/README.md` and run `prepare_figure_data.py`. The renderer consumes aggregate CSVs only and performs no statistical fitting. Run `publication_figures/scripts/qa_package.py` after rendering to verify output formats and arithmetic crosswalks.

## Tables

The code sources for Tables S1–S7 are listed in `publication_tables/TABLE_SOURCE_MAP.csv`. Their source analysis scripts run in the statistical workflow above. The final R2 workbook is not bundled because one Table S1 cell contains a small count (n=7); a separate table-formatting/assembly script was not present among the source files.
