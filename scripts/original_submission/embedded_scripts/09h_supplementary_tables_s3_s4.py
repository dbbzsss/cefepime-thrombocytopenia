from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_supplement_tables_s3_s4.py; SHA256: 449489B95E0492EED31A6A8E12A85CE81DD78A59A149E61DE29FF7A9E0E1FEA4.
# Manuscript scope: Final Supplementary Tables S3-S4 source tables.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
from pathlib import Path

import pandas as pd


OUTPUT = Path(r"/path/to/output/manuscript/Supplement/Tables_S3_S4")
BALANCE = Path(r"/path/to/output/manuscript/Supplement/Step_S2_Figure_S2/Figure_S2_variable_level_max_balance_source_data.csv")
SENSITIVITY = Path(r"/path/to/output/manuscript/Supplement/Step_S3_Figure_S3_REVISED/Figure_S3_sensitivity_source_data.csv")
STEP3 = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP/STEP3_CORE_OVERLAP_METRICS.csv")
STEP3_PIP_SUPPORT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP/_DIAGNOSTICS_PIPTAZO_COMMON_SUPPORT.csv")
STEP4B = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/_STEP4B_WEIGHT_DIAGNOSTICS.csv")
STEP4C_DIAG = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR/_STEP4C_WEIGHT_DIAGNOSTICS.csv")
STEP4C_SUPPORT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR/_STEP4C_OVERLAP_SUPPORT.csv")
EICU_PS = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/ps_overlap_ess.csv")
EICU_OBS = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/observation_censoring.csv")
EICU_REPEAT = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/repeat_patient_audit.csv")
EICU_CROSS = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/treatment_crossover_description.csv")
EICU_LOHO = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/leave_one_hospital_out_summary.csv")
DECH_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_STEP5A_DECHALLENGE/_STEP5A_COHORT_FLOW.csv")
DECH_RECOVERY = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_STEP5A_DECHALLENGE/_STEP5A_RECOVERY_THRESHOLDS.csv")
DECH_SLOPE = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_STEP5A_DECHALLENGE/_STEP5A_SLOPE_FEASIBILITY.csv")
DECH_CONFOUND = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_STEP5A_DECHALLENGE/_STEP5A_CONFOUNDING_AUDIT.csv")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fmt_n(value: float) -> str:
    return f"{int(round(float(value))):,}"


def fmt_num(value: float, digits: int = 3) -> str:
    return f"{float(value):.{digits}f}"


def fmt_pct(n: float, pct: float) -> str:
    return f"{int(round(float(n))):,} ({float(pct):.1f}%)"


def build_table_s3() -> list[dict]:
    balance = pd.read_csv(BALANCE)
    step3 = pd.read_csv(STEP3).set_index("comparison")
    step3_pip_support = pd.read_csv(STEP3_PIP_SUPPORT).iloc[0]
    step4b = pd.read_csv(STEP4B).set_index("index_drug")
    step4c_diag = pd.read_csv(STEP4C_DIAG).set_index("index_drug")
    step4c_support = pd.read_csv(STEP4C_SUPPORT).iloc[0]
    eicu = pd.read_csv(EICU_PS).set_index("treatment")

    specs = [
        {
            "section": "A. MIMIC-IV: cefepime vs piperacillin/tazobactam",
            "comparison": "MIMIC: cefepime vs piperacillin/tazobactam",
            "cef_n": step4b.loc["cefepime", "raw_n"],
            "comp_n": step4b.loc["piperacillin_tazobactam", "raw_n"],
            "diag_cef_n": step3.loc["piptazo", "cefepime_n"],
            "diag_comp_n": step3.loc["piptazo", "comparator_n"],
            "overlap": step3.loc["piptazo", "PS_overlap"],
            "support_interval": f"{step3_pip_support['common_support_lower']:.3f}–{step3_pip_support['common_support_upper']:.3f}",
            "cef_support": step3.loc["piptazo", "cef_support_pct"],
            "comp_support": step3.loc["piptazo", "comp_support_pct"],
            "cef_ess": step4b.loc["cefepime", "ESS"],
            "comp_ess": step4b.loc["piperacillin_tazobactam", "ESS"],
            "max_before": balance.loc[balance.comparison.eq("MIMIC: cefepime vs piperacillin/tazobactam"), "absolute_smd_before"].max(),
            "max_after": step4b.loc["cefepime", "max_weighted_absolute_SMD"],
            "support_note": "Group-specific common-support proportions; overlap/support calculated in the frozen PS diagnostic cohort before seven time-consistency exclusions.",
        },
        {
            "section": "B. MIMIC-IV: cefepime vs ceftazidime",
            "comparison": "MIMIC: cefepime vs ceftazidime",
            "cef_n": step4c_diag.loc["cefepime", "raw_n"],
            "comp_n": step4c_diag.loc["ceftazidime", "raw_n"],
            "diag_cef_n": step4c_diag.loc["cefepime", "raw_n"],
            "diag_comp_n": step4c_diag.loc["ceftazidime", "raw_n"],
            "overlap": step4c_support["PS_overlap_coefficient"],
            "support_interval": f"{step4c_support['common_support_lower']:.3f}–{step4c_support['common_support_upper']:.3f}",
            "cef_support": step4c_support["cefepime_common_support_pct"],
            "comp_support": step4c_support["ceftazidime_common_support_pct"],
            "cef_ess": step4c_diag.loc["cefepime", "ESS"],
            "comp_ess": step4c_diag.loc["ceftazidime", "ESS"],
            "max_before": balance.loc[balance.comparison.eq("MIMIC: cefepime vs ceftazidime"), "absolute_smd_before"].max(),
            "max_after": step4c_diag.loc["cefepime", "max_absolute_SMD_after"],
            "support_note": "Group-specific common-support proportions in the final analytic cohort.",
        },
        {
            "section": "C. eICU: cefepime vs piperacillin/tazobactam",
            "comparison": "eICU: cefepime vs piperacillin/tazobactam",
            "cef_n": eicu.loc["cefepime", "raw_n"],
            "comp_n": eicu.loc["piptazo", "raw_n"],
            "diag_cef_n": eicu.loc["cefepime", "raw_n"],
            "diag_comp_n": eicu.loc["piptazo", "raw_n"],
            "overlap": eicu.loc["cefepime", "overlap_coefficient"],
            "support_interval": f"{eicu.loc['cefepime', 'common_support_lower']:.3f}–{eicu.loc['cefepime', 'common_support_upper']:.3f}",
            "cef_support": None,
            "comp_support": None,
            "cef_ess": eicu.loc["cefepime", "overlap_weight_ess"],
            "comp_ess": eicu.loc["piptazo", "overlap_weight_ess"],
            "max_before": balance.loc[balance.comparison.eq("eICU: cefepime vs piperacillin/tazobactam"), "absolute_smd_before"].max(),
            "max_after": eicu.loc["cefepime", "max_abs_weighted_smd"],
            "support_note": f"Overall common-support proportion: {eicu.loc['cefepime', 'common_support_proportion'] * 100:.1f}%.",
        },
    ]
    key_covariates = [
        "Age", "Baseline platelet count", "Creatinine", "White blood cell count",
        "ICU at treatment initiation", "ICU stay type", "Vasopressor use",
        "Mechanical ventilation", "Renal replacement therapy", "Chronic liver disease",
        "Solid malignancy", "Hematologic malignancy", "Vancomycin", "Heparin or LMWH",
    ]
    rows: list[dict] = []
    for spec in specs:
        rows.extend([
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Final analytic sample size", "cefepime": fmt_n(spec["cef_n"]), "comparator": fmt_n(spec["comp_n"]), "design_value": "", "before_weighting": "", "after_weighting": "", "details": "Unweighted treatment-group counts."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "PS overlap/support cohort size", "cefepime": fmt_n(spec["diag_cef_n"]), "comparator": fmt_n(spec["diag_comp_n"]), "design_value": "", "before_weighting": "", "after_weighting": "", "details": "Cohort used for the comparison-specific frozen overlap/support diagnostics."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Propensity-score overlap coefficient", "cefepime": "", "comparator": "", "design_value": fmt_num(spec["overlap"]), "before_weighting": "", "after_weighting": "", "details": "Coefficient ranges from 0 to 1; larger values indicate greater distributional overlap."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Common-support interval", "cefepime": "", "comparator": "", "design_value": spec["support_interval"], "before_weighting": "", "after_weighting": "", "details": "Intersection of the observed propensity-score support used for the comparison-specific overlap diagnostic."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Overall within common support, %" if spec["cef_support"] is None else "Within common support, %", "cefepime": "" if spec["cef_support"] is None else f"{spec['cef_support']:.1f}%", "comparator": "" if spec["comp_support"] is None else f"{spec['comp_support']:.1f}%", "design_value": f"{eicu.loc['cefepime', 'common_support_proportion'] * 100:.1f}%" if spec["cef_support"] is None else "", "before_weighting": "", "after_weighting": "", "details": "Overall proportion within the support interval; treatment-specific proportions were not reported in the frozen source." if spec["cef_support"] is None else "Group-specific proportions within that support interval."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Effective sample size", "cefepime": f"{spec['cef_ess']:.1f}", "comparator": f"{spec['comp_ess']:.1f}", "design_value": "", "before_weighting": "", "after_weighting": "", "details": "Overlap-weighted effective sample size in the final analytic cohort."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Maximum absolute standardized mean difference", "cefepime": "", "comparator": "", "design_value": "", "before_weighting": fmt_num(spec["max_before"]), "after_weighting": fmt_num(spec["max_after"]), "details": "Maximum across all covariates and encoded levels."},
        ])
        subset = balance[balance.comparison.eq(spec["comparison"]) & balance.display_name.isin(key_covariates)].copy()
        subset = subset.drop_duplicates("display_name").sort_values("display_name")
        for item in subset.itertuples(index=False):
            rows.append({"section": spec["section"], "row_type": "Selected covariate", "metric_or_covariate": item.display_name, "cefepime": "", "comparator": "", "design_value": "", "before_weighting": f"{item.absolute_smd_before:.3f}", "after_weighting": f"{item.absolute_smd_after:.3f}", "details": "Absolute standardized mean difference."})
    return rows


def build_table_s4() -> list[dict]:
    sensitivity = pd.read_csv(SENSITIVITY)
    obs = pd.read_csv(EICU_OBS)
    repeat = pd.read_csv(EICU_REPEAT)
    crossover = pd.read_csv(EICU_CROSS)
    loho = pd.read_csv(EICU_LOHO)
    flow = pd.read_csv(DECH_FLOW)
    recovery = pd.read_csv(DECH_RECOVERY)
    slopes = pd.read_csv(DECH_SLOPE)
    confound = pd.read_csv(DECH_CONFOUND)
    rows: list[dict] = []

    for item in sensitivity[sensitivity.group.str.startswith("MIMIC")].itertuples(index=False):
        rows.append({
            "section": "A. MIMIC-IV sensitivity analyses", "domain": item.group.replace("MIMIC-IV: ", ""),
            "analysis_or_metric": item.analysis, "cefepime_or_all": f"{fmt_n(item.cefepime_events)}/{fmt_n(item.cefepime_n)}",
            "comparator_or_clean": f"{fmt_n(item.comparator_events)}/{fmt_n(item.comparator_n)}",
            "effect_estimate": f"RR {item.risk_ratio:.2f} ({item.rr_ci_low:.2f}–{item.rr_ci_high:.2f})",
            "interval_or_detail": f"RD {item.risk_difference_pp:.2f} pp ({item.rd_ci_low_pp:.2f}–{item.rd_ci_high_pp:.2f})",
        })

    for item in sensitivity[sensitivity.group.str.startswith("eICU")].itertuples(index=False):
        cef = "" if pd.isna(item.cefepime_n) else f"{fmt_n(item.cefepime_events)}/{fmt_n(item.cefepime_n)}"
        comp = "" if pd.isna(item.comparator_n) else f"{fmt_n(item.comparator_events)}/{fmt_n(item.comparator_n)}"
        rows.append({
            "section": "B. eICU observation and sensitivity diagnostics", "domain": "Sensitivity analysis",
            "analysis_or_metric": "Harmonized strict-phenotype analysis (>24 h–Day 7)" if item.analysis == "Primary analysis" else item.analysis, "cefepime_or_all": cef, "comparator_or_clean": comp,
            "effect_estimate": f"RR {item.risk_ratio:.2f} ({item.rr_ci_low:.2f}–{item.rr_ci_high:.2f})",
            "interval_or_detail": f"RD {item.risk_difference_pp:.2f} pp ({item.rd_ci_low_pp:.2f}–{item.rd_ci_high_pp:.2f})",
        })

    summary = obs[obs.patient_n.notna()].set_index("treatment")
    rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Observation", "analysis_or_metric": "Follow-up duration, median (IQR), h", "cefepime_or_all": f"{summary.loc['cefepime','median_followup_hours']:.1f} ({summary.loc['cefepime','iqr25_followup_hours']:.1f}–{summary.loc['cefepime','iqr75_followup_hours']:.1f})", "comparator_or_clean": f"{summary.loc['piptazo','median_followup_hours']:.1f} ({summary.loc['piptazo','iqr25_followup_hours']:.1f}–{summary.loc['piptazo','iqr75_followup_hours']:.1f})", "effect_estimate": "", "interval_or_detail": "Comparator is piperacillin/tazobactam."})
    for hours in (24, 48, 72, 120, 168):
        n_col = f"continuous_observation_ge{hours}h_n"
        pct_col = f"continuous_observation_ge{hours}h_pct"
        rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Observation", "analysis_or_metric": f"Continuous observation ≥{hours} h", "cefepime_or_all": fmt_pct(summary.loc['cefepime', n_col], summary.loc['cefepime', pct_col]), "comparator_or_clean": fmt_pct(summary.loc['piptazo', n_col], summary.loc['piptazo', pct_col]), "effect_estimate": "", "interval_or_detail": "n (%)."})
    reasons = ["eICU coverage end", "administrative day7", "hospital discharge", "death", "strict event", "early strict event"]
    reason_rows = obs[obs.followup_end_reason.notna()]
    for reason in reasons:
        cef = reason_rows[(reason_rows.treatment == "cefepime") & (reason_rows.followup_end_reason == reason)].iloc[0]
        comp = reason_rows[(reason_rows.treatment == "piptazo") & (reason_rows.followup_end_reason == reason)].iloc[0]
        rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Follow-up end", "analysis_or_metric": reason, "cefepime_or_all": fmt_pct(cef.reason_n, cef.reason_pct), "comparator_or_clean": fmt_pct(comp.reason_n, comp.reason_pct), "effect_estimate": "", "interval_or_detail": "Mutually exclusive follow-up end reason, n (%)."})

    repeat_row = repeat.iloc[0]
    rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Clustering", "analysis_or_metric": "Stays contributed by patients with repeated eligible stays", "cefepime_or_all": "", "comparator_or_clean": "", "effect_estimate": fmt_pct(repeat_row["hospital_stays_from_repeated_patients_n"], repeat_row["hospital_stays_from_repeated_patients_pct"]), "interval_or_detail": f"{fmt_n(repeat_row['analytic_hospital_stay_n'])} stays from {fmt_n(repeat_row['unique_patient_n'])} unique patients; one-stay-per-patient sensitivity analysis retained."})
    cross = crossover.set_index("treatment")
    for hours in (24, 48, 168):
        col = f"cross{hours}"
        rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Treatment crossover", "analysis_or_metric": f"Comparator crossover within {hours} h", "cefepime_or_all": fmt_n(cross.loc['cefepime', col]), "comparator_or_clean": fmt_n(cross.loc['piptazo', col]), "effect_estimate": "", "interval_or_detail": "Unweighted count."})
    loho_row = loho.iloc[0]
    rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Hospital influence", "analysis_or_metric": "Leave-one-hospital-out range", "cefepime_or_all": "", "comparator_or_clean": "", "effect_estimate": f"RR {loho_row['rr_min']:.2f}–{loho_row['rr_max']:.2f}", "interval_or_detail": f"RD {loho_row['rd_min']*100:.2f}–{loho_row['rd_max']*100:.2f} pp; {int(loho_row['hospital_n'])} hospitals; direction concordance {loho_row['direction_concordance_pct']:.0f}%."})

    flow_map = flow.set_index("stage")["strict_phenotype_n"]
    rows.extend([
        {"section": "C. Dechallenge evidence", "domain": "Cohort", "analysis_or_metric": "Strict phenotype after 24 h", "cefepime_or_all": fmt_n(flow_map["phenotype >24h"]), "comparator_or_clean": "", "effect_estimate": "", "interval_or_detail": "Starting strict-phenotype cohort."},
        {"section": "C. Dechallenge evidence", "domain": "Cohort", "analysis_or_metric": "Event before cefepime course end", "cefepime_or_all": fmt_n(flow_map["event before course end"]), "comparator_or_clean": "", "effect_estimate": "", "interval_or_detail": "Primary dechallenge-evaluable cohort."},
        {"section": "C. Dechallenge evidence", "domain": "Cohort", "analysis_or_metric": "Clean dechallenge subset", "cefepime_or_all": "", "comparator_or_clean": fmt_n(flow_map["clean dechallenge subset"]), "effect_estimate": "", "interval_or_detail": "Restricted clean subset designed to reduce transfusion and observation ambiguity."},
    ])
    recovery = recovery[recovery.threshold.isin([">=100", ">=80% baseline"])]
    for threshold in (">=100", ">=80% baseline"):
        for horizon in (72, 168):
            all_row = recovery[(recovery.subgroup == "all_dechallenge_evaluable") & (recovery.threshold == threshold) & (recovery.horizon_hours == horizon)].iloc[0]
            clean_row = recovery[(recovery.subgroup == "clean_dechallenge_subset") & (recovery.threshold == threshold) & (recovery.horizon_hours == horizon)].iloc[0]
            label = threshold.replace(">=", "≥")
            rows.append({"section": "C. Dechallenge evidence", "domain": "Platelet recovery", "analysis_or_metric": f"Reached {label} by {horizon} h", "cefepime_or_all": fmt_pct(all_row.numerator, all_row.percentage), "comparator_or_clean": fmt_pct(clean_row.numerator, clean_row.percentage), "effect_estimate": "", "interval_or_detail": f"Evaluable denominators: {fmt_n(all_row.evaluable_denominator)} and {fmt_n(clean_row.evaluable_denominator)}; median time {all_row.median_time_to_threshold_hours:.1f} h."})
    slope_map = slopes.set_index("metric")
    for metric, label in [("pre-stop slope per hour", "Pre-stop platelet slope"), ("post-stop slope per hour", "Post-stop platelet slope"), ("post-minus-pre slope per hour", "Change in platelet slope")]:
        row = slope_map.loc[metric]
        rows.append({"section": "C. Dechallenge evidence", "domain": "Slope", "analysis_or_metric": f"{label}, ×10⁹/L per h", "cefepime_or_all": f"{row['value']:.3f}", "comparator_or_clean": "", "effect_estimate": "", "interval_or_detail": row["interpretation"]})
    selected_confounders = ["platelet transfusion", "RBC transfusion", "vancomycin co-discontinuation 24h", "heparin/LMWH co-discontinuation 24h", "replacement piptazo", "replacement meropenem", "replacement ceftazidime", "death within 7d", "discharge before 72h"]
    for metric in selected_confounders:
        all_row = confound[(confound.subgroup == "all_dechallenge_evaluable") & (confound.metric == metric)].iloc[0]
        clean_row = confound[(confound.subgroup == "clean_dechallenge_subset") & (confound.metric == metric)].iloc[0]
        labels = {
            "platelet transfusion": "Platelet transfusion",
            "RBC transfusion": "RBC transfusion",
            "vancomycin co-discontinuation 24h": "Vancomycin co-discontinuation within 24 h",
            "heparin/LMWH co-discontinuation 24h": "Heparin/LMWH co-discontinuation within 24 h",
            "replacement piptazo": "Replacement piperacillin/tazobactam",
            "replacement meropenem": "Replacement meropenem",
            "replacement ceftazidime": "Replacement ceftazidime",
            "death within 7d": "Death within 7 d",
            "discharge before 72h": "Discharge before 72 h",
        }
        rows.append({"section": "C. Dechallenge evidence", "domain": "Concurrent event", "analysis_or_metric": labels[metric], "cefepime_or_all": fmt_pct(all_row.n, all_row.percentage), "comparator_or_clean": fmt_pct(clean_row.n, clean_row.percentage), "effect_estimate": "", "interval_or_detail": "All dechallenge-evaluable vs clean subset, n (%)."})
    return rows


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    table_s3 = build_table_s3()
    table_s4 = build_table_s4()
    pd.DataFrame(table_s3).to_csv(OUTPUT / "Table_S3_propensity_score_overlap_and_balance_diagnostics.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(table_s4).to_csv(OUTPUT / "Table_S4_sensitivity_observation_and_dechallenge.csv", index=False, encoding="utf-8-sig")
    source_files = [BALANCE, SENSITIVITY, STEP3, STEP3_PIP_SUPPORT, STEP4B, STEP4C_DIAG, STEP4C_SUPPORT, EICU_PS, EICU_OBS, EICU_REPEAT, EICU_CROSS, EICU_LOHO, DECH_FLOW, DECH_RECOVERY, DECH_SLOPE, DECH_CONFOUND]
    registry = [{"file_name": path.name, "path": str(path), "sha256": sha256(path)} for path in source_files]
    qa = {
        "table_s3_sections": sorted({row["section"] for row in table_s3}),
        "table_s3_row_n": len(table_s3),
        "table_s4_sections": sorted({row["section"] for row in table_s4}),
        "table_s4_row_n": len(table_s4),
        "mimic_piptazo_final_n": [6362, 3895],
        "mimic_ceftazidime_final_n": [6362, 950],
        "eicu_final_n": [836, 2093],
        "dechallenge_counts": {"strict": 213, "evaluable": 97, "clean": 61},
        "new_models_run": False,
        "patient_identifiers_exported": False,
        "reexposure_analysis_included": False,
    }
    payload = {"table_s3": table_s3, "table_s4": table_s4, "registry": registry, "qa": qa}
    (OUTPUT / "Tables_S3_S4_workbook_payload.json").write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    pd.DataFrame(registry).to_csv(OUTPUT / "source_registry.csv", index=False, encoding="utf-8-sig", lineterminator="\n")
    (OUTPUT / "QA_checks.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
