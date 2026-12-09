# Final revised manuscript analysis map

*Platelet phenotype definition influences comparative safety estimates for cefepime in hospitalized adults*

Submitted figure files are stored separately from generated plots. Input sources and per-file hashes are listed in `publication_figures/FIGURE_RENDERER_INPUTS_MANIFEST.csv`.

| Final output | Analysis source | Renderer inputs |
|---|---|---|
| Table S1 | Original cohort builders; R1-03 and R1-11 | — |
| Table S2 | Original PS analyses; R1-08, R1-11, R1-12, corrected R1-13 | — |
| Table S3 | Original comparator analyses; R1-01, R1-11, R1-12 | — |
| Table S4 | R1-02, R1-03, R1-04, R1-08, R1-10 | — |
| Table S5 | R1-05, R1-06, corrected R1-13, corrected R1-14 | — |
| Table S6 | R1-07 | — |
| Table S7 | Original eICU analyses, R1-09 and R1-15 | — |
| Figure 1 | Cohort flow and R1-11 landmark counts | `figure1_flow_aggregate.csv`; `landmark_counts.csv` |
| Figure 2 | Platelet phenotype, event timing, and platelet trajectory summaries | Four Figure 2 CSV inputs |
| Figure 3 | Original estimates and R1-01 PS-refit summaries | Day-7 effects, hourly curves, and pointwise CI CSVs |
| Figure S1 | Clinical-factor model and spline summaries | Forest and restricted cubic spline CSVs |
| Figure S2 | PS balance summaries | Balance and maximum-SMD CSVs |
| Figure S3 | Sensitivity estimates | `sensitivity.csv` |
| Figure S4 | Post-discontinuation platelet recovery | `recovery.csv` |
| Figure S5 | Platelet monitoring and eICU observation summaries | Daily monitoring and `coverage.csv` |

The renderer reads 17 aggregate CSVs. Two additional aggregate CSVs support the optional input preparation script. The final submitted 24 PDF/EPS/TIFF assets are separately preserved under `publication_figures/figures/`; generated plots do not replace them. No statistical model is rerun by the figure scripts.
