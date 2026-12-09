# Figure captions

## Figure 1 | Study cohort flow

**A, MIMIC-IV cohorts.** Separate cefepime risk-factor cohort and four-drug eligible initiator counts are shown alongside the final Step 4B cefepime versus piperacillin/tazobactam and Step 4C cefepime versus ceftazidime cohorts. Step 2 counts and final Step 4B counts are shown as distinct stages. Seven records were removed at final timestamp validation in the paired cefepime/piperacillin–tazobactam cohort; the figure does not assign these removals to individual treatment arms. **B, eICU-CRD external cohort.** Aggregate cefepime and piperacillin/tazobactam counts are shown at each documented treatment-start, ICU observation, common-hospital, baseline platelet, baseline platelet threshold, and final analytic-cohort stage. CEF, cefepime; PTZ, piperacillin/tazobactam; CAZ, ceftazidime; MEM, meropenem.

## Figure 2 | Phenotype spectrum, event timing, and platelet trajectory

**A, Phenotype spectrum.** Observed risks for the broad platelet <100 × 10⁹/L phenotype, strict phenotype (platelet <100 × 10⁹/L plus ≥50% decline), and severe phenotype (platelet <50 × 10⁹/L) are shown with the frozen Wilson 95% confidence intervals; event/eligible counts are printed beside each estimate. **B, First strict events, 24–168 hours.** Bars show aggregate first strict-event counts in the source time bins, and the dashed line marks the frozen median event time. **C, Platelet trajectory.** Median platelet count as a percentage of baseline is shown for patients with and without an observed strict phenotype by Day 7. Shaded regions represent the source interquartile range (IQR), not a confidence interval.

## Figure 3 | Comparative effects and weighted cumulative incidence

**A, Day-7 risk ratios. B, Day-7 risk differences.** Frozen estimates and 95% confidence intervals are shown for the broad, strict, and severe phenotypes in MIMIC-IV cefepime-versus-piperacillin/tazobactam and cefepime-versus-ceftazidime comparisons and in the eICU-CRD cefepime-versus-piperacillin/tazobactam comparison. The dashed reference lines mark RR = 1 and RD = 0. **C, MIMIC-IV. D, eICU-CRD.** Weighted Aalen–Johansen cumulative incidence curves for the strict phenotype compare cefepime with piperacillin/tazobactam. Points and whiskers show frozen bootstrap pointwise 95% risk intervals at Days 3, 5, and 7; intervals are not drawn between those prespecified time points.

## Supplementary Figure S1 | Adjusted risk-factor associations

**A, Adjusted odds ratios.** Frozen adjusted odds ratios (ORs) and 95% confidence intervals from the risk-factor model are plotted on a logarithmic scale; the dashed line marks OR = 1. **B, Age. C, Creatinine. D, White blood cell count.** Frozen restricted cubic spline predictions are shown with their 95% confidence intervals. Vertical dotted lines indicate each model's reference value and horizontal dashed lines indicate OR = 1. The displayed nonlinearity P values and reference values are taken from the frozen source table.

## Supplementary Figure S2 | Covariate balance before and after weighting

Absolute standardized mean differences (SMDs) for all modeled covariates are shown before and after overlap weighting for **A**, MIMIC-IV cefepime versus piperacillin/tazobactam; **B**, MIMIC-IV cefepime versus ceftazidime; and **C**, eICU-CRD cefepime versus piperacillin/tazobactam. The vertical dashed line marks |SMD| = 0.10. For categorical variables, the plotted value is the maximum absolute SMD across modeled levels.

## Supplementary Figure S3 | Sensitivity-analysis effects

Frozen relative effects (risk ratios, top panel) and absolute effects (risk differences in percentage points, bottom panel) are shown for the reported sensitivity analyses across MIMIC-IV cefepime-versus-piperacillin/tazobactam, MIMIC-IV cefepime-versus-ceftazidime, and eICU-CRD cefepime-versus-piperacillin/tazobactam. Intervals are the corresponding frozen 95% confidence intervals. Reference lines mark RR = 1 and RD = 0.

## Supplementary Figure S4 | Propensity-score bootstrap sensitivity

Risk ratios and bootstrap 95% confidence intervals are shown for the primary strict, broad, strict-late, strict-any-time, and severe phenotypes at Days 3, 5, and 7. **A**, fixed original weights; **B**, propensity-score refit with the original imputation values held fixed; **C**, propensity-score refit with imputation recomputed. The dashed line marks RR = 1. The figure's assignment to Supplementary Figure S4 is inferred from the R1-01 frozen bootstrap outputs because the named integrated figure/code archive and an authoritative S4 crosswalk were not located.

## Supplementary Figure S5 | Platelet monitoring and observation process

**A, Observed testing rate.** Aggregate platelet tests per 24 observed hours by study day and treatment group. **B, Model-predicted monitoring probability.** Mean predicted probability of any platelet test within 24 hours. **C, MIMIC-IV. D, eICU-CRD.** Continuous inpatient or ICU coverage, as available from the frozen analysis, and the proportion with at least one platelet test by Days 3, 5, and 7. The assignment to Supplementary Figure S5 is inferred from the R1-15 frozen monitoring outputs because the named integrated figure/code archive and an authoritative S5 crosswalk were not located.
