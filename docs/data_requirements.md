# Data requirements and access

## Restricted sources

- MIMIC-IV v3.1 and eICU-CRD v2.0 are restricted clinical databases. Obtain access and satisfy training, data-use, and institutional requirements through PhysioNet before using them.
- No raw database, patient-level Parquet/CSV, identifier, or derived patient record is included in this repository.
- Do not commit database extracts, patient-level analytic files, credentials, tokens, local `.env` files, or institution-specific access material.

## Environment variables

The code uses configurable roots rather than personal absolute paths. Depending on the selected workflow, configure `MIMIC_ANALYSIS_ROOT`, `MIMICIV_ROOT`, `EICU_ANALYSIS_ROOT`, `EICU_RAW_ROOT`, `R1_OUTPUT_ROOT`, and optionally `MANUSCRIPT_ASSETS_ROOT`. The Phase 4 R1-14 script uses `MIMIC_HEMATOLOGY_ROOT` and `SCIENTIFIC_REPORTS_R1_OUTPUT_DIR` for its frozen cohort inputs and independent outputs. Exact requirements are script-specific.

## Expected input families

- MIMIC source tables used by cohort derivation: hospital and ICU admissions, patients, medication administration/order, diagnosis, laboratory, microbiology, transfers/services, and ICU input/procedure data.
- Frozen MIMIC derivatives: Step1 new-user/administration records, Step2 clinical comparison records, Step3 PS/overlap records, Step4B primary outcome records, and Step5A dechallenge records.
- eICU source and frozen derivatives: E2 analytic cohort and longitudinal platelet measurements with observation times/values.

The scripts contain the authoritative field names and filters. The lists above identify input families, not a guarantee that every source table is needed for every script. Keep all patient-level inputs in an authorized local environment and use a separate output location.
