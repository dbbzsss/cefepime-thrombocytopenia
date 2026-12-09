# Platelet phenotype definition influences comparative safety estimates for cefepime in hospitalized adults

Reproducible analytic code for comparative platelet safety analyses of cefepime using MIMIC-IV and eICU.

This repository contains the submitted core analysis code, executed R1-01 through R1-15 analyses, the Phase 3 time-order correction for R1-13, the Phase 4 dose-specific correction for R1-14, the eICU E2 analyses, and the final publication figure scripts with disclosure-reviewed aggregate plot inputs.

## Data access and privacy

Analyses use MIMIC-IV v3.1 and the eICU Collaborative Research Database v2.0. Access requires the applicable PhysioNet credentialing, training, data-use agreement, and institutional approvals. Patient-level data, identifiers, credentials, and raw database files are not included. Any patient-level analysis must run only in an authorized local environment. The bundled figure CSVs are group-level plotting summaries; no patient-specific event times or row-level identifiers are present.

## Repository contents

- `original_submission/` and `scripts/original_submission/embedded_scripts/`: submitted core code and its embedded cohort, outcome, figure, and table scripts.
- `scripts/pipeline/`: MIMIC-IV cohort, clinical comparability, overlap PS, primary outcome, and dechallenge builders.
- `scripts/phase1/`, `scripts/phase2/`, `scripts/phase3/`, and `scripts/phase4/`: executed R1-01–R1-15 analyses and the final corrected R1-13/R1-14 implementations.
- `scripts/eicu/`: eICU E2 cohort and evaluation scripts.
- `publication_figures/`: eight final figures in PDF, EPS, 600-dpi TIFF, and PNG, plus rendering code, 15 disclosure-reviewed aggregate plotting inputs, captions, source hashes, mapping, and QA.
- `publication_tables/TABLE_SOURCE_MAP.csv`: mapping from each of Supplementary Tables S1–S7 to its analysis-generation scripts.
- `docs/`: analysis order, data requirements, statistical methods, source mapping, and release QA.

The final R2 Supplementary Tables workbook is not included: its Table S1 contains a small aggregate count (n=7). The table analysis code and source mapping remain in the repository. No independent formatter for the final R2 workbook was present in the source package, so no replacement table-assembly logic was invented.

## Software

The analysis release records Python 3.11.5 and pinned package versions in `requirements.txt` and `PHASE4_VERSION_RECORD.json`. The publication figure QA was run with Python 3.11.5, NumPy 1.26.4, pandas 2.3.3, Matplotlib 3.11.1, and Pillow 9.4.0. Historical version records describe the environments used for prior analyses; they do not guarantee a new end-to-end run in a freshly provisioned environment.

## Analysis order

1. Configure authorized local data and output paths using `public_config.py` or the documented environment variables. Keep new outputs separate from frozen inputs.
2. Build the MIMIC-IV cohort with pipeline Step 1 → Step 2 → Step 3 → Step 4B. Step 5A dechallenge is a separate branch.
3. Run the original manuscript scripts under `scripts/original_submission/embedded_scripts/` for the original estimands and outputs documented in `CODE_TO_PAPER_MAP.csv`.
4. Run Phase 1 R1-01 through R1-10, followed by Phase 2 R1-11 through R1-15, in numeric order.
5. Use `scripts/phase3/R1_13_meds_timevarying_corrected.py` for the final timestamp-restricted R1-13 sensitivity and `scripts/phase4/R1_14_adjusted_dose.py` for the final dose-specific R1-14 analysis. The earlier Phase 2 implementations are retained as historical versions.
6. For eICU E2 raw rebuilding, run the cohort builder, model runner, and sensitivity runner under `scripts/eicu/` in that order.
7. To redraw the eight figures from the bundled summaries, set `CEF_R1_FIGURE_DATA=publication_figures/data` and `CEF_R1_FIGURE_OUTPUT` to a separate writable path, then run `publication_figures/scripts/render_publication_figures.py`. The rendering script does not refit statistical models. The optional `prepare_figure_data.py` reads only frozen aggregate CSV outputs available in the authorized environment.

See `docs/analysis_workflow.md` for execution details and `docs/data_requirements.md` for expected fields. The repository does not claim one-command reproduction from raw databases to every manuscript result; follow script-level QA and provenance requirements.

## Statistical methods and output mapping

The main MIMIC-IV comparison uses propensity-score overlap weighting and competing-risk cumulative incidence. Bootstrap branches, imputation rules, landmark estimands, and exploratory analyses are described in `docs/statistical_methods.md`. Figure-to-source status, including inferred supplementary numbering where applicable, is documented in `publication_figures/FIGURE_MANUSCRIPT_MAPPING.csv`. Supplementary Table S1–S7 analysis sources are listed in `publication_tables/TABLE_SOURCE_MAP.csv`.

## Citation and license

Cite this code release using `CITATION.cff` and the version-specific DOI [10.5281/zenodo.25011646](https://doi.org/10.5281/zenodo.25011646) (reserved for v1.1.0; registration follows publication). Author names and order in the citation file follow the final manuscript; no ORCID has been added without source evidence. The code and documentation are released under the MIT License. This license does not grant access to or redistribution rights for MIMIC-IV or eICU.
