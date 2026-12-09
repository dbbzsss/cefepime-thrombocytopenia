# Public Code Final QA — v1.1.0

## Scope

The release updates manuscript metadata, includes the final figure rendering code and disclosure-reviewed aggregate plotting inputs, and preserves historical analysis scripts. No patient-level analysis was rerun and no statistical model logic was edited. Zenodo has reserved 10.5281/zenodo.25011646 for v1.1.0; the DOI will register when the draft is published.

## Checks

| Check | Status | Evidence |
|---|---|---|
| required_code_and_maps | PASS | all required R1, phase-correction, figure, and table-map files present |
| official_title | PASS | official manuscript title present in README, citation, Zenodo metadata, and core script |
| reserved_version_doi | PASS | v1.1.0 DOI 10.5281/zenodo.25011646 is reserved in Zenodo and recorded in README/CITATION.cff |
| python_syntax | PASS | 57 Python files compiled with compile(); no scripts executed |
| restricted_or_archive_files | PASS | no raw database, patient-level, workbook, or nested archive files |
| csv_identifier_headers | PASS | no patient or encounter identifier columns in release CSV files |
| personal_paths | PASS | no user-specific or absolute source paths found |
| credential_scan | PASS | no credential-like literals found |
| figure_exports | PASS | 32 output files across expected vector and raster formats |
| figure_source_manifest | PASS | all listed frozen figure assets match byte sizes and SHA-256 |
| analysis_logic_preservation | PASS | 52 prior analysis scripts preserved byte-for-byte; core bundle AST unchanged after title/header docstring; 3 final figure scripts included |
| supplementary_table_mapping | PASS | S1-S7 each mapped to source analysis scripts; patient-count workbook omitted after n=7 disclosure check |

## Limits

Python syntax compilation does not establish end-to-end statistical reproducibility. Figure assets were taken from the final frozen figure package and were not regenerated in this release-validation step. The final R2 supplementary workbook is excluded because the disclosure scan found an aggregate cell count of 7; analysis scripts and S1-S7 source mapping remain included.
