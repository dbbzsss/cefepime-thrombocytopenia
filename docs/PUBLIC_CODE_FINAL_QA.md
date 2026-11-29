# Public code preview QA

Status: **pushed to a Private GitHub repository for pre-publication review; not Public; no Release or DOI**.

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
- License choice is pending written author confirmation. `LICENSE` remains a no-redistribution placeholder; `.zenodo.json` and CITATION.cff omit a license and DOI until confirmed/created.
- GitHub CLI 2.106.0 is installed and `gh auth status` verified account `dbbzsss`. The candidate path returned 404 before creation. The repository is now Private at https://github.com/dbbzsss/cefepime-thrombocytopenia; 72 files were pushed to `main` at commit `7603ad9eb672cf9c90ca7b03f7885b6477018115`, matching the local commit. No force-push was used. The repository is not Public and has no Release or Zenodo record.
- Syntax checks and code/file scans do not demonstrate end-to-end statistical reproduction.

## Repository formatting

- Text line endings were normalized to LF for Git consistency. Three shared `phase2_common.py` files also had only their final extra blank line removed. All 53 provenance-listed Python files have AST-equivalent content to the Phase 4 source after these formatting-only changes; statistical and analysis logic was not edited. `public_config.py` is covered by the repository file manifest.
