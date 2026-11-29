from pathlib import Path
import os
PACKAGE_ROOT=Path(__file__).resolve().parent
MIMIC_ANALYSIS_ROOT=Path(os.environ.get("MIMIC_ANALYSIS_ROOT","./data/mimic_derived"))
MIMICIV_ROOT=Path(os.environ.get("MIMICIV_ROOT","./data/mimic-iv"))
EICU_ANALYSIS_ROOT=Path(os.environ.get("EICU_ANALYSIS_ROOT","./data/eicu_derived"))
EICU_E2_ROOT=EICU_ANALYSIS_ROOT/"EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2"
EICU_RAW_ROOT=Path(os.environ.get("EICU_RAW_ROOT","./data/eicu-2.0"))
R1_OUTPUT_ROOT=Path(os.environ.get("R1_OUTPUT_ROOT","./output/r1"))
PHASE1_OUTPUT=R1_OUTPUT_ROOT/"phase1"
PHASE2_OUTPUT=R1_OUTPUT_ROOT/"phase2"
PHASE3_OUTPUT=R1_OUTPUT_ROOT/"phase3"
MIMIC_PROJECT_ROOT=Path(os.environ.get("MIMIC_PROJECT_ROOT","./work/mimic"))
MANUSCRIPT_ASSETS_ROOT=Path(os.environ.get("MANUSCRIPT_ASSETS_ROOT","./data/manuscript_assets"))
SPREADSHEET_SKILL_PATH=Path(os.environ.get("SPREADSHEET_SKILL_PATH","./SPREADSHEET_SKILL.md"))
SUBMISSION_CODE=PACKAGE_ROOT/"original_submission"/"Supplementary_Core_Analytic_Code.py"
SUBMISSION_ZIP=PACKAGE_ROOT/"original_submission_code_reference.zip"
