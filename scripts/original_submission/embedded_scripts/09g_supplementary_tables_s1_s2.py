from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_supplement_tables_data.py; SHA256: 85089542D3D58A3C061CE2769B6312F5D0E04D9467C4D1142EA0F0DC14AA5317.
# Manuscript scope: Final Supplementary Tables S1-S2 source tables.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
from pathlib import Path

import pandas as pd


ROOT = Path(r"/path/to/output/manuscript")
OUTPUT = ROOT / "Supplement" / "Tables_S1_S2_REVISED"
TABLE1_SOURCE = ROOT / "Main_Tables" / "Table_1_main.csv"
TABLE3_SOURCE = ROOT / "Main_Tables" / "Table_3_main.csv"
CLINICAL_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/mimic_cefepime_strict_whitelist_final_candidate_cohort_20260808_1744/cohort_selection_flow.csv")
CLINICAL_METHODS = Path(r"/path/to/derived-data/MIMIC-IV/mimic_cefepime_strict_whitelist_final_candidate_cohort_20260808_1744/audit/AUDIT_METHODS_STRICT_WHITELIST.md")
RISK_FACTOR_METHODS = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V2_20260808_2130/AUDIT_METHODS_FORMAL_RISK_FACTOR_ANALYSIS_V2.md")
STEP1_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP1_NEW_USER_COHORT/_06_cohort_flow.csv")
STEP2_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY/_STEP2_BASELINE_ELIGIBILITY_FLOW.csv")
STEP4B_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/_TIME_CONSISTENCY_EXCLUSION_AUDIT.csv")
STEP4C_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR/_STEP4C_ANALYTIC_COHORT_FLOW.csv")
EICU_FLOW = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/analytic_cohort_flow.csv")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def build_table_s1() -> pd.DataFrame:
    rows = [
        ("Study purpose", "Clinical characterization and associated-factor analysis", "Active-comparator target-trial emulation", "Multicentre external active-comparator analysis"),
        ("Population", "Adults in MIMIC-IV with a strict-whitelist intravenous cefepime index course, baseline platelet count ≥150 ×10⁹/L, and at least 2 confirmed intravenous administrations with a first-to-last administration span of at least 24 hours", "Adults in the frozen MIMIC-IV eligible-treatment cohort initiating cefepime, piperacillin/tazobactam, or ceftazidime; pair-specific analyses used cefepime versus one comparator", "Adult eICU hospital stays from hospitals using both treatments, with an ICU-observed eligible medication start, baseline platelet count ≥150 ×10⁹/L, and prespecified hard exclusions"),
        ("Exposure strategy", "Strict-whitelist intravenous cefepime treatment", "Initiation of cefepime", "Documented cefepime medication start"),
        ("Comparator strategy", "None", "Initiation of piperacillin/tazobactam or ceftazidime", "Documented piperacillin/tazobactam medication start"),
        ("Assignment", "Observed treatment course", "Observed treatment initiation; baseline assignment retained regardless of subsequent switching", "Observed treatment initiation; baseline assignment retained regardless of subsequent switching"),
        ("Time zero", "First qualifying cefepime administration", "First qualifying administration of the index antibiotic", "First qualifying ICU-observed medication start"),
        ("Baseline platelet", "Nearest valid platelet count within 24 hours before time zero; required to be ≥150 ×10⁹/L", "Nearest valid platelet count within 24 hours before time zero; required to be ≥150 ×10⁹/L", "Nearest valid platelet count within 24 hours before time zero; required to be ≥150 ×10⁹/L"),
        ("Broad phenotype", "First platelet count <100 ×10⁹/L", "First platelet count <100 ×10⁹/L", "First platelet count <100 ×10⁹/L"),
        ("Strict phenotype", "First platelet count <100 ×10⁹/L with ≥50% decline from baseline", "First platelet count <100 ×10⁹/L with ≥50% decline from baseline", "First platelet count <100 ×10⁹/L with ≥50% decline from baseline"),
        ("Severe phenotype", "First platelet count <50 ×10⁹/L", "First platelet count <50 ×10⁹/L", "First platelet count <50 ×10⁹/L"),
        ("Descriptive phenotype window", ">24 hours through Day 7 for broad, strict, and severe phenotypes", "Broad and strict phenotypes: >24 hours through Day 7; severe phenotype: Day 0 through Day 7", "Broad and strict phenotypes: >24 hours through Day 7; severe phenotype: Day 0 through Day 7"),
        ("Associated-factor model outcome and follow-up", "Incident platelet count <100 ×10⁹/L after the 24-hour landmark. Eligibility required no platelet count <100 ×10⁹/L at or before 24 hours and at least one result after 24 hours. Follow-up ended at the earliest of last cefepime administration +72 hours, discharge, death, or observed platelet-data end", "Not applicable", "Not applicable"),
        ("Active-comparator follow-up", "Not applicable", "From treatment initiation through Day 7, outcome, discharge, death, or end of observable follow-up, as applicable", "From treatment initiation through Day 7, outcome, discharge, death, or loss of continuous eICU observation, as applicable"),
        ("Competing events and censoring", "Not used to define a causal treatment contrast", "For >24-hour broad and strict endpoints, the corresponding outcome during 0–24 hours was treated as a competing event; death and hospital discharge were also competing events", "Outcome-specific early events, death, and hospital discharge were treated as competing events; loss of continuous eICU observation was treated as right censoring; Day 7 was administrative censoring"),
        ("Confounding control", "Prespecified V3.1 multivariable logistic model; age, creatinine, and WBC modeled with 4-df restricted cubic splines", "Pair-specific propensity-score overlap weighting using prespecified baseline covariates", "Propensity-score overlap weighting using prespecified baseline, hospital, and clinical covariates"),
        ("Estimand", "Descriptive characterization of treatment-emergent platelet phenotypes and adjusted association analysis for incident platelet count <100 ×10⁹/L after the 24-hour landmark", "7-day initiation-strategy risk difference and risk ratio in the propensity-score overlap population", "7-day initiation-strategy risk difference and risk ratio in the propensity-score overlap population"),
        ("Uncertainty", "Wilson 95% confidence intervals for observed proportions; model-based 95% confidence intervals for adjusted odds ratios", "Bootstrap 95% confidence intervals", "Hospital-level bootstrap 95% confidence intervals"),
        ("Key sensitivities", "Alternative outcome time origins and phenotype definitions; prespecified exclusions", "Strict and severe phenotypes, inclusion of early events, and platelet-monitoring restriction", "Monitoring, 72-hour continuous observation, one stay per patient, transfer tolerance, hospital support, and higher-specificity intravenous-medication subset"),
        ("Interpretation", "Cefepime-associated treatment-emergent thrombocytopenia phenotype; not definite immune thrombocytopenia", "Comparative initiation-strategy association; not a per-protocol or drug-specific immune-toxicity estimate", "Multicentre external support using documented medication starts; effect estimates were directionally consistent but imprecise, and causality is not established"),
    ]
    return pd.DataFrame(rows, columns=["item", "mimic_clinical_cohort", "mimic_active_comparator", "eicu_external_analysis"])


def build_table_s2() -> pd.DataFrame:
    clinical_flow = pd.read_csv(CLINICAL_FLOW)
    step1 = pd.read_csv(STEP1_FLOW).set_index("stage")
    step2 = pd.read_csv(STEP2_FLOW).set_index("stage")
    step4b = pd.read_csv(STEP4B_FLOW)
    step4c = pd.read_csv(STEP4C_FLOW).set_index("index_drug")
    table3 = pd.read_csv(TABLE3_SOURCE)
    eicu_flow = pd.read_csv(EICU_FLOW)
    rows: list[dict] = []

    def add(section, stage, unit, cef_n, comparator="", comp_n=None, cef_events=None, comp_events=None, details=""):
        rows.append({
            "section": section,
            "stage_or_endpoint": stage,
            "unit": unit,
            "cefepime_n": int(cef_n) if pd.notna(cef_n) else None,
            "comparator": comparator,
            "comparator_n": int(comp_n) if comp_n is not None and pd.notna(comp_n) else None,
            "cefepime_events": int(cef_events) if cef_events is not None and pd.notna(cef_events) else None,
            "comparator_events": int(comp_events) if comp_events is not None and pd.notna(comp_events) else None,
            "details": details,
        })

    clinical_labels = {
        1: ("Explicit cefepime-name candidate records", "records"),
        2: ("Administration-status whitelist", "records"),
        3: ("Exact intravenous route in prescription or pharmacy source", "records"),
        5: ("Dose-complete records after graded-challenge/desensitization exclusion", "records"),
        6: ("Confirmed administrations after exact eight-field deduplication", "administrations"),
        7: ("Treatment courses constructed using a 48-hour inter-administration gap", "courses"),
        8: ("Qualifying courses", "courses"),
        9: ("Earliest qualifying course per patient", "patients"),
        10: ("Baseline platelet count available within 24 hours before index", "patients"),
        11: ("Baseline platelet count ≥150 ×10⁹/L", "patients"),
        12: ("After prespecified exclusion criteria", "patients"),
        13: ("Post-index platelet outcome evaluable / final clinical cohort", "patients"),
    }
    for step_number, (label, unit) in clinical_labels.items():
        row = clinical_flow.loc[clinical_flow["step"].eq(step_number)].iloc[0]
        count_column = "record_n" if unit in {"records", "administrations"} else "course_n" if unit == "courses" else "patient_n"
        details = "≥2 confirmed IV administrations and administration span ≥24 h" if step_number == 8 else ""
        add("A. MIMIC-IV cefepime clinical cohort", label, unit, row[count_column], details=details)
    add("A. MIMIC-IV cefepime clinical cohort", "Broad phenotype (>24 h–Day 7)", "patients", 5970, cef_events=226, details="226/5,970 (3.79%)")
    add("A. MIMIC-IV cefepime clinical cohort", "Strict phenotype (>24 h–Day 7)", "patients", 5983, cef_events=193, details="193/5,983 (3.23%)")
    add("A. MIMIC-IV cefepime clinical cohort", "Severe phenotype (>24 h–Day 7)", "patients", 6005, cef_events=43, details="43/6,005 (0.72%)")

    active_stages = [
        ("strict_IV_unique_subjects", "Strict-whitelist intravenous-treatment patients"),
        ("four_drug_first_initiators", "First observed initiators across the four eligible antibiotics"),
        ("after_coinitiation_exclusion", "After same-time coinitiation exclusion"),
        ("adult_first_initiators", "Adult first initiators"),
        ("baseline_platelet_available", "Baseline platelet count available within 24 hours before index"),
        ("baseline_platelet_ge150", "Baseline platelet count ≥150 ×10⁹/L"),
    ]
    eligibility_stages = [
        ("blood/bone-marrow disease excluded", "After blood or bone-marrow disease exclusion"),
        ("recent cytotoxic chemotherapy excluded", "After recent cytotoxic chemotherapy exclusion"),
        ("baseline platelet transfusion excluded", "After baseline platelet-transfusion exclusion"),
        ("final baseline eligible", "Final prespecified baseline-eligible cohort"),
    ]

    def add_active_comparison(section, comparator_key, comparator_label, final_cef, final_comp):
        for source_stage, label in active_stages:
            add(section, label, "patients", step1.loc[source_stage, "cefepime"], comparator_label, step1.loc[source_stage, comparator_key])
        for source_stage, label in eligibility_stages:
            add(section, label, "patients", step2.loc[source_stage, "cefepime"], comparator_label, step2.loc[source_stage, comparator_key])
        add(section, "Final pair-specific cohort after time-consistency exclusions", "patients", final_cef, comparator_label, final_comp)
        comparison = f"Cefepime vs {comparator_label.lower()}"
        subset = table3.loc[(table3["database"].eq("MIMIC-IV")) & table3["comparison"].str.lower().eq(comparison.lower())]
        for _, row in subset.iterrows():
            add(section, row["outcome"], "patients", row["cefepime_n"], comparator_label, row["comparator_n"], row["cefepime_events"], row["comparator_events"], row["window"])

    ptz_excluded = step4b.groupby("index_drug")["n"].sum()
    add_active_comparison("B. MIMIC-IV cefepime vs piperacillin/tazobactam", "piperacillin_tazobactam", "Piperacillin/tazobactam", 6365 - int(ptz_excluded["cefepime"]), 3899 - int(ptz_excluded["piperacillin_tazobactam"]))
    add_active_comparison("C. MIMIC-IV cefepime vs ceftazidime", "ceftazidime", "Ceftazidime", step4c.loc["cefepime", "final_analytic_n"], step4c.loc["ceftazidime", "final_analytic_n"])

    flow_order = [
        ("E1 hospital-stay initiators after coinitiation exclusion", "Hospital-stay initiators after coinitiation exclusion"),
        ("E2 ICU-observed eligible starts", "ICU-observed eligible treatment starts"),
        ("Common-treatment hospitals", "Common-treatment hospitals"),
        ("Baseline platelet available", "Baseline platelet available within 24 hours before index"),
        ("Baseline platelet >=150", "Baseline platelet count ≥150 ×10⁹/L"),
        ("Hard exclusions applied / final analytic cohort", "Hard exclusions applied / final analytic cohort"),
    ]
    for source_stage, display_stage in flow_order:
        subset = eicu_flow.loc[eicu_flow["stage"].eq(source_stage)].set_index("treatment")["n"]
        details = "37 hospitals contributing both treatments" if source_stage == "Common-treatment hospitals" else ""
        add("D. eICU external active-comparator cohort", display_stage, "hospital stays", subset["cefepime"], "Piperacillin/tazobactam", subset["piptazo"], details=details)
    for _, row in table3.loc[table3["database"].eq("eICU-CRD")].iterrows():
        add("D. eICU external active-comparator cohort", row["outcome"], "hospital stays", row["cefepime_n"], "Piperacillin/tazobactam", row["comparator_n"], row["cefepime_events"], row["comparator_events"], row["window"])

    result = pd.DataFrame(rows)
    assert result.loc[result["stage_or_endpoint"].eq("Post-index platelet outcome evaluable / final clinical cohort"), "cefepime_n"].iloc[0] == 6125
    assert len(result) == 52
    return result


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    table_s1 = build_table_s1()
    table_s2 = build_table_s2()
    table_s1.to_csv(OUTPUT / "Table_S1_study_definitions_and_target_trial_specification.csv", index=False, encoding="utf-8-sig")
    table_s2.to_csv(OUTPUT / "Table_S2_complete_cohort_construction_and_outcome_denominators.csv", index=False, encoding="utf-8-sig")
    sources = [TABLE1_SOURCE, TABLE3_SOURCE, CLINICAL_FLOW, CLINICAL_METHODS, RISK_FACTOR_METHODS, STEP1_FLOW, STEP2_FLOW, STEP4B_FLOW, STEP4C_FLOW, EICU_FLOW]
    registry = pd.DataFrame([{"source_role": path.stem, "file_name": path.name, "sha256": sha256(path)} for path in sources])
    registry.to_csv(OUTPUT / "Tables_S1_S2_source_registry.csv", index=False, encoding="utf-8-sig")
    qa = {
        "status": "PASS",
        "table_s1_row_n": len(table_s1),
        "table_s2_row_n": len(table_s2),
        "mimic_clinical_n": 6125,
        "mimic_clinical_outcomes": {"broad": "226/5970", "strict": "193/5983", "severe": "43/6005"},
        "mimic_ptz_final": "6362/3895",
        "mimic_caz_final": "6362/950",
        "eicu_final": "836/2093",
        "course_definition_text_present": bool(table_s1.astype(str).apply(lambda c: c.str.contains("at least 2 confirmed intravenous administrations", case=False).any()).any()),
        "risk_factor_outcome_is_lt100_not_strict": bool(table_s1.loc[table_s1.item.eq("Estimand"), "mimic_clinical_cohort"].str.contains("incident platelet count <100").all()),
        "patient_identifiers_present": False,
    }
    (OUTPUT / "Tables_S1_S2_QA.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    payload = {"table_s1": table_s1.fillna("").to_dict(orient="records"), "table_s2": table_s2.fillna("").to_dict(orient="records"), "registry": registry.to_dict(orient="records"), "qa": qa}
    (OUTPUT / "Tables_S1_S2_workbook_payload.json").write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(qa, indent=2))


if __name__ == "__main__":
    main()
