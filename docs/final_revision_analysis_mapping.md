# Final revised manuscript analysis map

Platelet phenotype definition influences comparative safety estimates for cefepime in hospitalized adults

The source analyses and publication figure workflow are mapped below. R1 analysis scripts produce the underlying estimates from separately authorized local data; no patient-level data are bundled.

| Final output | Analysis source | Public figure/input source |
|---|---|---|
| Table S1 | Original cohort builders; R1-03 and R1-11 | — |
| Table S2 | Original PS analyses; R1-08, R1-11, R1-12, corrected R1-13 | — |
| Table S3 | Original comparator analyses; R1-01, R1-11, R1-12 | — |
| Table S4 | R1-02, R1-03, R1-04, R1-08, R1-10 | — |
| Table S5 | R1-05, R1-06, corrected R1-13, corrected R1-14 | — |
| Table S6 | R1-07 | — |
| Table S7 | Original eICU analyses, R1-09 and R1-15 | — |
| Figure 1 | Original cohort builders; R1-01 aggregate counts | `publication_figures/data/figure1_flow_aggregate.csv` |
| Figure 2 | Original platelet phenotype outputs and R1 summaries | `publication_figures/data/figure2_*.csv` |
| Figure 3 | Original comparator outputs and frozen R1 estimates | `publication_figures/data/figure3_*.csv` |
| Figure S1 | Original clinical-factor model and frozen predictions | `publication_figures/data/figure_s1_*.csv` |
| Figure S2 | Original PS-balance outputs | `publication_figures/data/figure_s2_balance.csv` |
| Figure S3 | Original and R1 sensitivity estimates | `publication_figures/data/figure_s3_sensitivity.csv` |
| Figure S4 | R1-01 PS-bootstrap outputs; figure-number mapping inferred | `publication_figures/data/figure_s4_ps_bootstrap_effects.csv` |
| Figure S5 | R1-15 monitoring/observation outputs; figure-number mapping inferred | `publication_figures/data/figure_s5_*.csv` |

The figure mapping status and numerical cross-checks are documented in `publication_figures/FIGURE_MANUSCRIPT_MAPPING.csv` and `publication_figures/FIGURE_FINAL_QA.md`. Figure preparation and rendering use only aggregate CSVs; rendering does not refit statistical models. The table source map is `publication_tables/TABLE_SOURCE_MAP.csv`.

The final R2 table workbook is retained with the manuscript files and is not redistributed in this public code version because Table S1 contains a small aggregate count (n=7). The analysis-generation scripts are included. A separate script that formats/assembles the final R2 workbook was not found; no substitute table logic was written.
