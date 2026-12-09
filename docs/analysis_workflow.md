# Analysis workflow

## Authorized analysis environment

MIMIC-IV and eICU statistical scripts require separately authorized source data. Configure paths in `public_config.py` or supported environment variables. Do not put patient-level data, credentials, or private results in this repository.

## Statistical analysis order

1. MIMIC-IV pipeline Steps 1-4B; Step 5A is a separate dechallenge branch.
2. Original manuscript analysis sequence.
3. Phase 1 R1-01 through R1-10.
4. Phase 2 R1-11 through R1-15.
5. Final corrected R1-13 and R1-14 implementations in Phase 3 and Phase 4.
6. eICU E2 cohort builder, model runner, and sensitivity runner.

Use the corrected Phase 3/4 versions for final R1-13/R1-14 specifications. Review each analysis QA output before using its result.

## Figures

The original submitted assets are in `publication_figures/figures/`. The figure generation code reads the 17 included aggregate CSVs and writes plots to a separate output directory. Run `python publication_figures/scripts/verify_figures.py --render-dir <output-directory>` to check generated PDF annotations and aggregate input structure. The renderer and input preparation script do not fit statistical models.

## Tables

Sources for Tables S1-S7 are listed in `publication_tables/TABLE_SOURCE_MAP.csv`. The final workbook is not bundled; its analysis sources are listed in the table map.
