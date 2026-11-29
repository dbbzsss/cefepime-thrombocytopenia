# Platelet phenotype definition influences comparative safety estimates for cefepime in hospitalized adults

Reproducible analytic code for comparative platelet safety analyses of cefepime using MIMIC-IV and eICU databases.

This repository contains the original submitted analysis code and the executed revision analyses associated with the manuscript **“Platelet phenotype definition influences comparative safety estimates for cefepime in hospitalized adults.”** The code covers MIMIC-IV v3.1 and the eICU Collaborative Research Database v2.0.

## Data access and privacy

MIMIC-IV and eICU data are not included. Access requires the applicable PhysioNet credentialing, training, data-use agreement, and institutional approvals. The repository contains no patient-level records, identifiers, database credentials, or analysis-result datasets. Derived analytic inputs must remain in an authorized environment and cannot be redistributed with this code.

## What this code does

The repository includes the submitted core analytic script and its figure/table scripts, the executed R1-01 through R1-15 supplementary analyses, the time-order-corrected Phase 3 R1-13 code, the final Phase 4 R1-14 dose-specific PS correction, MIMIC-IV cohort/outcome builders, and eICU E2 cohort and evaluation scripts. Historical code is retained where needed to document the analysis sequence; the corrected Phase 3 and Phase 4 scripts are identified as the current versions for those analyses.

This repository is **not represented as a one-command reproduction from raw databases to every manuscript result**. The analyses require separately authorized raw data or frozen derived inputs, run in the documented order, with analysis-specific outputs and QA reviewed at each step. The syntax checks reported for this release do not establish a fresh end-to-end statistical reproduction.

## Software and dependencies

The final Phase 4 environment record identifies Python 3.11.5. Dependency pins are listed in [`requirements.txt`](requirements.txt); the recorded runtime package versions are summarized in [`PHASE4_VERSION_RECORD.json`](PHASE4_VERSION_RECORD.json). Version records reflect the execution environments recorded for the analyses and are not a guarantee that every script has been rerun in a newly provisioned environment.

## Analysis order

1. Prepare the authorized MIMIC-IV/eICU environment and set the required paths as environment variables; never edit the scripts to embed local absolute paths.
2. For the MIMIC-IV pipeline, build the four-drug new-user cohort, clinical comparability data, propensity-score overlap data, and primary outcome data with `scripts/pipeline/step1_build_four_drug_cohort.py` through `step4b_build_primary_outcomes.py`. Dechallenge generation in `step5a_build_dechallenge.py` is a separate branch.
3. Run the original manuscript scripts under `scripts/original_submission/embedded_scripts/` for the figures and tables identified in the mapping file.
4. Run Phase 1 R1-01 through R1-10 in numeric order, then Phase 2 R1-11 through R1-15 in numeric order.
5. For the final time-order-clean R1-13 sensitivity, use `scripts/phase3/R1_13_meds_timevarying_corrected.py`; the Phase 2 R1-13 script is historical. For final dose-specific R1-14 results, use `scripts/phase4/R1_14_adjusted_dose.py`; the Phase 2 R1-14 script is historical.
6. For eICU E2, run the cohort builder, model runner, then sensitivity runner under `scripts/eicu/`.

See [`docs/analysis_workflow.md`](docs/analysis_workflow.md) for execution notes and [`docs/data_requirements.md`](docs/data_requirements.md) for input families and expected fields. Outputs must be written to a separate authorized output directory; do not overwrite frozen inputs or historical results.

## Methods and manuscript mapping

The primary MIMIC-IV comparison uses propensity-score overlap weighting and competing-risk cumulative incidence. Bootstrap branches and sensitivity estimands are described in [`docs/statistical_methods.md`](docs/statistical_methods.md). Original figure/table script mappings and the R1 aggregate-analysis relationships are documented in [`docs/manuscript_output_mapping.md`](docs/manuscript_output_mapping.md) and `CODE_TO_PAPER_MAP.csv`.

## How to cite

Author order and affiliations in [`CITATION.cff`](CITATION.cff) were transcribed from the final submission manuscript. The corresponding-author email is included there as listed in that manuscript. No ORCID or DOI has been added because none was verified for this code release. A version-specific software DOI can only be added after a real Zenodo record is created.

## License

This code is released under the [MIT License](LICENSE). Copyright holders: Haiyan Liu, Xiangdong Shen, and Qin Lu. The license applies to the code and documentation in this repository; it does not grant access to or redistribution rights for MIMIC-IV or eICU data.
