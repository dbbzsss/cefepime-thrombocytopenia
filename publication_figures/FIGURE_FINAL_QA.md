# Figure Package QA

## Automated checks

- Python syntax compilation: 3 script(s); PASS
- Software versions: Python 3.11.5, NumPy 1.26.4, pandas 2.3.3, Matplotlib 3.11.1, Pillow 9.4.0
- Figure file set: 32 expected exports; PASS
- Raster verification: 16 TIFF/PNG files; PASS
- Vector format headers: PASS
- Aggregate CSV scan: 16 CSV(s), 1582 rows; no identifier columns: PASS
- Figure 2 event bins and median/IQR cross-check against frozen aggregate source: PASS
- Figure 3 Day 3/5/7 curve points match frozen risk estimates: PASS
- Figure 3 Day 7 strict RR/RD arithmetic cross-check: PASS
- Small-count scan on plotted counts: PASS
- Credential scan: PASS
- Personal/local absolute path scan: PASS

## Scientific provenance and interval limits

- No statistical model was refit for figure production. Plot inputs were extracted from frozen aggregate outputs and their source hashes are listed in `FIGURE_DATA_MANIFEST.csv`.
- Figure 1 preserves Step 2 eligible counts and Step 4B final counts as separate stages. Their combined cefepime/piperacillin–tazobactam count differs by seven after final timestamp validation; the figure does not assign those seven records to individual arms.
- Figure 2A uses the frozen observed risks and Wilson intervals. Figure 2B shows the frozen 24–168-hour event-time bins and median. Figure 2C shows the original median and IQR; the frozen source did not contain trajectory 95% confidence intervals, so the IQR is labeled accurately.
- Figure 3 shows frozen Aalen–Johansen point curves. Bootstrap pointwise risk intervals are drawn only at Days 3, 5, and 7; no continuous confidence band was inferred.
- Figure S1 uses the frozen adjusted odds ratios, restricted cubic spline predictions, confidence intervals, and reference values. Figures S4 and S5 are mapped to the frozen PS bootstrap and monitoring-process outputs, respectively; this supplementary mapping is inferred because the named integrated ZIP and an authoritative S4/S5 figure crosswalk were not located in the checked local release directories.
- The 2026-09-02 Scientific Reports submission manuscript and Supplementary Tables S1–S4 were located and read-only checked. Figure 1 flow counts agree with Table S2; Figure 2 outcome counts, risks, and median event time agree with the Results and Table 1 at published precision; the nine Day-7 rows in Figure 3 agree with Table 3 at published precision; Figure S1 linear ORs and intervals/nonlinearity values agree with Table 2; Figure S2 weighted maximum SMDs agree with Table S3 at displayed precision; and overlapping sensitivity/observation rows agree with Table S4.
- Figures S4 and S5 represent analyses added during R1 and therefore have no corresponding original-submission figure/table values for a manuscript text check. Their R1-01 and R1-15 plot values were instead checked against the frozen R1 result tables. Their supplementary figure-number assignment remains inferred because the named integrated archive and a final R1 manuscript crosswalk were not located.

## Read-only submission references used for the numeric cross-check

| Reference | File | Bytes | SHA-256 |
|---|---|---:|---|
| Original Scientific Reports submission manuscript | `Cefepime_Scientific_Reports_Manuscript.docx` | 55647 | `bb39960dd3863b4103e0da91ef3e33786b5c49401309408109fac5bf37697a66` |
| Original submission Supplementary Tables S1-S2 | `Supplementary_Tables_S1_S2.xlsx` | 11183 | `49a7b297d5f64541349162943840518fa6987fe5b0339be80f143c321ee9260f` |
| Original submission Supplementary Tables S3-S4 | `Supplementary_Tables_S3_S4.xlsx` | 12860 | `1c14c42f6630c6ed8f6a971cb5585eaa8daad4e1454746c0873004dffd873e98` |

## Rendered raster dimensions and hashes

| Figure | Format | Pixels | DPI | Bytes | SHA-256 |
|---|---|---:|---:|---:|---|
| Figure_1 | TIFF | 4389 × 4749 | 600 × 600 | 1245746 | `64557fc2f71f86232e43867d0cc2c5f562d20c20301c82662689df31b3c1aec7` |
| Figure_1 | PNG | 2194 × 2374 | 300 × 300 | 224728 | `3dadb6bc5730787bc0e51e6a6d770513341af5bdaa510975ed71d550c47ca9ef` |
| Figure_2 | TIFF | 4389 × 3489 | 600 × 600 | 1412044 | `8d22097167e24d60fd443984289c6c37a2eb9e795e23eda912d03e0e80c12714` |
| Figure_2 | PNG | 2194 × 1744 | 300 × 300 | 196002 | `c018a19f425822c6463d690efa71784371fd809cfd6287ee456c206711387a5e` |
| Figure_3 | TIFF | 4389 × 5589 | 600 × 600 | 1739084 | `1b5ccc6c615dfe93f84ba813751a8d2b3e4b3cb9fb247df851dff55982aae742` |
| Figure_3 | PNG | 2194 × 2794 | 300 × 300 | 291613 | `ee4af386683765af1302f62618e7549764e3c941654084665f5767ed9d6603d7` |
| Figure_S1 | TIFF | 4747 × 6249 | 600 × 600 | 2171018 | `194742e993612f994b924d1413a402975543d054f0bb0ba267687e522541d8f9` |
| Figure_S1 | PNG | 2370 × 3124 | 300 × 300 | 317527 | `5dd1519c3f1a29199d9b2c91f035e5637ab0b0331400a1e28b753ea1e652b185` |
| Figure_S2 | TIFF | 4389 × 9714 | 600 × 600 | 4041678 | `b223ec96936a63117a8ef9d56b1260aad6cf26a080b3eadfa395ec6bda081b98` |
| Figure_S2 | PNG | 2194 × 4857 | 300 × 300 | 960653 | `732269eb62e6bc63cf64147028f17e7a1a7468c8f0dd29ce4acbf9d27c18d39b` |
| Figure_S3 | TIFF | 4389 × 5169 | 600 × 600 | 1604860 | `c2fead4c0c00afab231b54781df1369a4eb8e46b58f3f470cd8eaaec2b4efb3a` |
| Figure_S3 | PNG | 2194 × 2584 | 300 × 300 | 306463 | `b3cc3f977be83ae77c609764b898eda93814fd8f72bcedaffdc2aa06f07760fa` |
| Figure_S4 | TIFF | 4389 × 10389 | 600 × 600 | 2605932 | `4951f46f2379516c3d250705f78b0321d43dba31fe259e037b7fb85ebfeb0724` |
| Figure_S4 | PNG | 2194 × 5194 | 300 × 300 | 404241 | `7237b2675ba574c8a432bce93b68c93757f49ec999091f26921f3c4d4d6f554d` |
| Figure_S5 | TIFF | 4389 × 4269 | 600 × 600 | 1527550 | `b6747e1dfc753b3a67fcc911d8dc6d3166c7f0be7067fb1eb90e34784a8f68ab` |
| Figure_S5 | PNG | 2194 × 2134 | 300 × 300 | 311802 | `55a747018bac9f4634f86906f39e875f51ec59584f6c06c23671078e0c2bf09b` |

## Result

PASS.
