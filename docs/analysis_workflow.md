# Analysis workflow

## Scope

The repository preserves the submitted code and the scripts used for the MIMIC-IV and eICU analyses, with revision analyses grouped by phase. It is a collection of ordered scripts and supporting modules; it is not a turnkey raw-database-to-manuscript pipeline.

## Recommended sequence

1. Configure authorized MIMIC-IV v3.1 and eICU v2.0 access and separate input/output roots. No patient-level data are supplied.
2. If rebuilding MIMIC derived inputs, follow `scripts/pipeline/step1_build_four_drug_cohort.py`, `step2_build_clinical_comparability.py`, `step3_build_overlap_ps.py`, and `step4b_build_primary_outcomes.py`. `step5a_build_dechallenge.py` is a separate branch.
3. Reproduce manuscript figures/tables only after checking the exact inputs expected by each `scripts/original_submission/embedded_scripts/09*` script.
4. Run Phase 1 R1-01 through R1-10 in numeric order; inspect each analysis-specific QA before continuing.
5. Run Phase 2 R1-11 through R1-15 in numeric order. For the final R1-13 model use the corrected Phase 3 script; for the final R1-14 dose model use the corrected Phase 4 script. The earlier Phase 2 scripts are retained as historical provenance.
6. For an eICU raw rebuild, run the E2 cohort builder, model runner, and sensitivity runner in that order. R1-09 is an archived estimate recheck, not the raw cohort builder.

## Execution notes

Run scripts with the locally authorized Python environment. Preserve the script tree so sibling support modules remain resolvable. Set the repository root on `PYTHONPATH` when needed by `public_config.py`; set data and output locations using the environment variables documented in `public_config.py` and each script. Use a new output directory for each run. Review QA and compare the exact input manifest before interpreting output.

Syntax compilation confirms parseability only; it does not prove that each workflow can be executed end-to-end with newly provisioned data.
