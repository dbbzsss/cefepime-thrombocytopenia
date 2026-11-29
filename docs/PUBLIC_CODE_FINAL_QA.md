# Public code release QA

Status: **pre-release QA for the requested public repository; GitHub Release and Zenodo DOI are pending**.

## Source and completeness

- Source: `Scientific_Reports_R1_Final_Correction_Results.zip`, using the embedded latest Public Code ZIP verified against the final reproducibility manifest.
- Phase 4 Public Code ZIP SHA-256: `05308120aa2271ae93fa8d26c4796265f32aebbcc1dc34d72996ad089ac78109`.
- Source code provenance file hashes verified: 53.
- Required original manuscript, R1-01–R1-15, corrected Phase 3 R1-13, corrected Phase 4 R1-14, MIMIC pipeline, and eICU E2 files present.
- Python files syntax-compiled with Python AST/compile checks: 54; failures: 0.

## Security and data

- Patient-level/database file formats: 0.
- Patient/admission/stay identifier columns in CSV files: 0.
- Personal absolute paths detected: 0.
- Credential/token patterns detected: 0.
- `.gitignore` covers database extracts, patient-level files, local credentials, caches, outputs, and temporary logs while retaining required code and mapping CSVs.
- Review comments, reviewer correspondence, analysis-result datasets, and database credentials are not included.

## Metadata and limits

- README title, data versions, execution order, access restrictions, and “not one-command end-to-end reproduction” limitation checked.
- Citation authors and order were checked against the final submission manuscript: Haiyan Liu, Xiangdong Shen, Qin Lu; no ORCID was invented. The manuscript-listed corresponding-author email is included in CITATION.cff and `.zenodo.json` as specified for this repository.
- The user confirmed that all authors/rights holders agree to public code distribution under the MIT License. The standard MIT text is included in `LICENSE`, `CITATION.cff` uses SPDX identifier `MIT`, and `.zenodo.json` uses Zenodo's lowercase license identifier `mit`. No DOI is prefilled.
- GitHub CLI 2.106.0 is installed and `gh auth status` verified account `dbbzsss`. The repository is https://github.com/dbbzsss/cefepime-thrombocytopenia; all 72 tracked files are on `main`, and the pushed branch was verified to match local `main`. No force-push was used. Live repository visibility and release/Zenodo status are recorded in the external release report.
- Syntax checks and code/file scans do not demonstrate end-to-end statistical reproduction.

## Repository formatting

- Text line endings were normalized to LF for Git consistency. Three shared `phase2_common.py` files also had only their final extra blank line removed. All 53 provenance-listed Python files have AST-equivalent content to the Phase 4 source after these formatting-only changes; statistical and analysis logic was not edited. `public_config.py` is covered by the repository file manifest.
