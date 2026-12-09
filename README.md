# Platelet phenotype definition influences comparative safety estimates for cefepime in hospitalized adults

Analysis code for a comparative platelet-safety study using MIMIC-IV v3.1 and eICU-CRD v2.0 (version 1.1.1).

## Data access

Obtain authorized access to [MIMIC-IV v3.1](https://physionet.org/content/mimiciv/3.1/) and [eICU-CRD v2.0](https://physionet.org/content/eicu-crd/2.0/) through PhysioNet. Patient-level data, identifiers, and credentials are not distributed. Run statistical analyses in an authorized environment.

## Contents

- `original_submission/` and `scripts/`: cohort construction, statistical analysis and sensitivity analyses, including the final R1-13 (Phase 3) and R1-14 (Phase 4) specifications.
- `publication_figures/`: submitted figures, aggregate plotting inputs and figure generation code.
- `publication_tables/`: analysis source map for Supplementary Tables S1–S7.
- `docs/`: statistical methods, data requirements and analysis workflow.
- `CODE_TO_PAPER_MAP.csv`: analysis source map.
- `PUBLIC_CODE_FILE_MANIFEST.csv`: file sizes and SHA-256 checksums.

## Usage

For statistical analysis, install the dependencies in `requirements.txt`, configure `public_config.py` or the environment variables documented in `docs/data_requirements.md`, and follow `docs/analysis_workflow.md`.

For figure generation, use a separate Python environment and run from the repository root:

```bash
python -m pip install -r publication_figures/requirements.txt
python publication_figures/scripts/render_figures.py
python publication_figures/scripts/verify_figures.py
```

The figure code uses the included aggregate data and writes to `publication_figures/rendered_outputs/`. Submitted figures are preserved separately; generated figures may differ in layout. The optional input-preparation script requires separately available aggregate analysis results. Figure generation and checks do not establish end-to-end reproduction of the statistical analyses. The supplementary table map identifies analysis sources; workbook formatting is not automated here.

## Citation and license

Version 1.1.1 DOI: [10.5281/zenodo.25016244](https://doi.org/10.5281/zenodo.25016244). Concept DOI: [10.5281/zenodo.24654872](https://doi.org/10.5281/zenodo.24654872). See `CITATION.cff` for citation metadata. Code is licensed under MIT. Access to the underlying clinical databases remains subject to their respective data-use agreements.
