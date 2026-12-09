# Aggregate figure data

The figure code uses group-level summaries from the MIMIC-IV and eICU analyses. The input manifest records the included files, roles, dimensions and SHA-256 checksums. `DERIVED_INPUT_PROVENANCE.csv` identifies the aggregate analysis-result sources for the optional input preparation script; `historical_metadata/INPUT_PROVENANCE.csv` documents upstream summary files. Some inputs are derived from these upstream summaries and therefore have different file hashes.

No patient-level records or raw databases are included. Data access and use remain subject to the [MIMIC-IV](https://physionet.org/content/mimiciv/view-dua/3.1/) and [eICU](https://physionet.org/content/eicu-crd/view-dua/2.0/) data-use agreements.
