# Cefepime Thrombocytopenia Publication Figures

This package contains publication redraws of Figures 1–3 and Supplementary Figures S1–S5 for the study *Platelet phenotype definition influences comparative safety estimates for cefepime in hospitalized adults*.

## Scope

The figures were rendered from frozen aggregate analysis outputs. No statistical model was refit and no patient-level rows were exported. The package includes eight figures in PDF, EPS, 600-dpi TIFF, and PNG preview formats; the aggregate plotting tables; the Python preparation, rendering, and QA scripts; captions; provenance; and this README.

The requested `Cefepime_R1_Integrated_Figures_and_Code.zip` was not present in the checked local release directories. Inputs were therefore traced to the verified frozen aggregate figure tables and Phase 1/Phase 2 R1 result tables listed by filename and SHA-256 in `FIGURE_DATA_MANIFEST.csv`. The precise intended S4/S5 manuscript mapping was not confirmed in an authoritative crosswalk; S4 is mapped to the R1-01 PS-bootstrap results and S5 to the R1-15 platelet-monitoring results. That mapping is explicitly marked as inferred in the QA and mapping files.

## Data access

The underlying MIMIC-IV v3.1 and eICU-CRD v2.0 databases are not included. Access, use, and redistribution of those databases remain subject to the applicable PhysioNet training, credentialing, and data-use agreements. This figure package contains summary plotting values only. It excludes patient identifiers, patient-level data, database credentials, and exact patient-specific event times.

## Software

The pinned Python dependencies are listed in `requirements.txt`. The rendering and QA steps were run with the fixed project Python launcher on the authorized workstation; versions actually recorded by the QA run are included in `FIGURE_FINAL_QA.md`.

## Reproduction workflow

To rebuild the aggregate plotting inputs, set the four environment variables below to the local, verified aggregate figure and R1 results directories. These folders are not bundled because they remain in the authorized research environment.

```powershell
$env:CEF_R1_LEGACY_AGGREGATES = "<verified aggregate figure tables directory>"
$env:CEF_R1_PHASE1_RESULTS = "<verified Phase 1 R1 results directory>"
$env:CEF_R1_PHASE2_RESULTS = "<verified Phase 2 corrected results directory>"
$env:CEF_R1_FIGURE_DATA_OUT = ".\data"
powershell -ExecutionPolicy Bypass -File "<configured Python launcher>" ".\scripts\prepare_figure_data.py"
```

To redraw the figures from the packaged aggregate CSVs:

```powershell
$env:CEF_R1_FIGURE_DATA = ".\data"
$env:CEF_R1_FIGURE_OUTPUT = ".\figures"
powershell -ExecutionPolicy Bypass -File "<configured Python launcher>" ".\scripts\render_publication_figures.py"
powershell -ExecutionPolicy Bypass -File "<configured Python launcher>" ".\scripts\qa_package.py"
```

The preparation script reads aggregate CSV outputs only. It evaluates the already-computed Aalen–Johansen step curves on an hourly grid for display; exact source event-time coordinates remain in memory and are not written to the package. The rendering script performs no statistical estimation. A complete raw-database-to-manuscript one-command reproduction has not been tested and is not claimed.

## Figure interval definitions and data notes

- Figure 2A uses the source observed risks and Wilson 95% confidence intervals. Figure 2B shows the available 24–168-hour event-time bins and median. Figure 2C uses the frozen median platelet trajectory and IQR; a trajectory 95% CI was not present in the frozen source and is not represented as one.
- Figure 3 uses the frozen weighted Aalen–Johansen point curves. Bootstrap pointwise risk intervals are displayed at Days 3, 5, and 7 only; no continuous confidence ribbon was inferred.
- Figure 1 displays Step 2 eligible initiators separately from Step 4B final counts. The combined cefepime/piperacillin–tazobactam counts differ by seven after final timestamp validation. The figure does not attribute those records to individual arms.
- Figures S4 and S5 use the frozen R1-01 and R1-15 aggregate outputs, respectively; their precise mapping to the missing integrated figure/code archive remains inferred.

## Files

- `figures/`: eight figure redraws in PDF, EPS, TIFF, and PNG.
- `data/`: aggregate plotting inputs and a source/output SHA-256 manifest.
- `scripts/prepare_figure_data.py`: extraction and disclosure-reviewed preparation from frozen aggregate CSV outputs.
- `scripts/render_publication_figures.py`: Matplotlib/Agg vector and raster rendering.
- `scripts/qa_package.py`: syntax, format, resolution, aggregate-data, arithmetic crosswalk, disclosure, credential, and local-path checks.
- `FIGURE_CAPTIONS.md`: panel-level captions.
- `FIGURE_MANUSCRIPT_MAPPING.csv`: panel-to-source mapping with confirmation status.
- `FIGURE_FINAL_QA.md`: executed checks and scientific interval limitations.
