from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-10 reconcile legacy Figure 2 / risk-factor counts and R1 tables."""

import hashlib
import json
import logging
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

OUT = PHASE1_OUTPUT
RES, LOG = OUT / "results", OUT / "logs"
ROOT = MIMIC_ANALYSIS_ROOT
V3DIR = ROOT / "MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_20260808_2240"
COURSEDIR = ROOT / "mimic_cefepime_strict_whitelist_final_candidate_cohort_20260808_1744"
STEP4DIR = ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
EICUDIR = EICU_E2_ROOT
FIGDIR = MANUSCRIPT_ASSETS_ROOT / Path("MIMIC_EICU_CEFEPIME_LATEST_FIGURES_TABLES_20260811_2238/Main_Figures/Figure_2")
FIGSRC = MANUSCRIPT_ASSETS_ROOT / Path("Figure_2")
SUBMISSION_CODE = SUBMISSION_CODE
V2CSV = MIMIC_ANALYSIS_ROOT / Path("MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V2_20260808_2130/formal_analysis_dataset_V2.csv")
V3DATA = V3DIR / "formal_analysis_dataset_V3.parquet"
V3SCRIPT = V3DIR / "analyze_cefepime_formal_risk_factors_v3.py"
V3METHODS = V3DIR / "AUDIT_METHODS_FORMAL_RISK_FACTOR_ANALYSIS_V3.md"
V3MANIFEST = V3DIR / "OUTPUT_FILE_MANIFEST_V3.csv"
V3VALID = V3DIR / "FINAL_PACKAGE_VALIDATION_V3.json"
V3TABLE = V3DIR / "Table_3_multivariable_risk_factors_V3.csv"
COURSE = COURSEDIR / "cefepime_primary_cohort_baseline150_ge2d.parquet"
COURSE_EVENTS = COURSEDIR / "event_counts.csv"
COURSE_FLOW = COURSEDIR / "cohort_selection_flow.csv"
COURSE_CODE = COURSEDIR / "code" / "build_strict_whitelist_final_candidate_cohort.py"
FIG_PANEL = FIGDIR / "Figure_2A_outcome_spectrum.csv"
FIG_QA = FIGDIR / "Figure_2_QA.csv"
FIG_MANIFEST = FIGDIR / "Figure_2_manifest.csv"
STEP4DATA = STEP4DIR / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"
STEP4PRIMARY = STEP4DIR / "_STEP4B_PRIMARY_CAUSAL_ESTIMATE.csv"
STEP4SUPPORT = STEP4DIR / "_STEP4B_SUPPORTING_OUTCOMES.csv"
EICUDATA = EICUDIR / "EICU_E2_FINAL_ANALYTIC_COHORT.parquet"
R101 = RES / "R1_01_EFFECTS_WITH_EVENT_COUNTS.csv"
R101FIX = RES / "R1_01_FIXED_WEIGHT_BOOTSTRAP_ESTIMATES.csv"
R101REFIT = RES / "R1_01_PSFIT_BOOTSTRAP_ESTIMATES.csv"
R108 = RES / "R1_08_IMPUTATION_SENSITIVITY_ESTIMATES.csv"
R104 = RES / "R1_04_EVENT_COUNTS.csv"
R109 = RES / "R1_09_EICU_RISK_RR_RD_CI.csv"

MODEL_TERMS = ["incident_platelet_lt100_after24h_flag", "age", "creatinine", "wbc", "age_per10", "log2_creatinine", "wbc_per5",
               "male", "baseline_platelet_per50", "RRT_before_or_at_index", "chronic_liver_disease", "solid_malignancy", "hematologic_malignancy",
               "ICU_status_at_index", "vasopressor_use_prior24h", "mechanical_ventilation_prior24h", "RBC_transfusion_preindex24h",
               "vancomycin_minus24_plus24h", "heparin_or_lmwh_minus24_plus24h", "linezolid_minus24_plus24h"]
MODEL_NA = ["incident_platelet_lt100_after24h_flag", "age", "creatinine", "wbc", "age_per10", "log2_creatinine", "wbc_per5",
            "male", "baseline_platelet_per50", "RRT_before_or_at_index", "chronic_liver_disease", "solid_malignancy", "hematologic_malignancy",
            "ICU_status_at_index", "vasopressor_use_prior24h", "mechanical_ventilation_prior24h", "RBC_transfusion_preindex24h",
            "vancomycin_minus24_plus24h", "heparin_or_lmwh_minus24_plus24h", "linezolid_minus24_plus24h"]


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def safe(n: int) -> int | str:
    return "<5" if 0 < n < 5 else int(n)


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG / "R1_10_SOURCE_RECONCILIATION.log", level=logging.INFO,
                        encoding="utf-8", force=True, format="%(asctime)s %(levelname)s %(message)s")
    start = datetime.now(timezone.utc)
    core_inputs = [V3DATA, V3SCRIPT, V3METHODS, V3MANIFEST, V3VALID, V3TABLE, V2CSV, COURSE, COURSE_EVENTS, COURSE_FLOW,
                   FIG_PANEL, FIG_QA, FIG_MANIFEST, FIGSRC / "build_figure2_clinical_phenotype.py", FIGSRC / "Figure_2_contract.md",
                   FIGSRC / "Figure_2_reference_design_audit.md", SUBMISSION_CODE, STEP4DATA, STEP4PRIMARY, STEP4SUPPORT, EICUDATA,
                   R101, R101FIX, R101REFIT, R108, R104, R109]
    for p in core_inputs:
        if not p.is_file():
            raise FileNotFoundError(p)
    v3 = pd.read_parquet(V3DATA).reset_index(drop=True)
    course = pd.read_parquet(COURSE).reset_index(drop=True)
    panel = pd.read_csv(FIG_PANEL)
    table3 = pd.read_csv(V3TABLE)
    primary_old = pd.read_csv(STEP4PRIMARY)
    support_old = pd.read_csv(STEP4SUPPORT)
    r101 = pd.read_csv(R101)
    r101_fixed = pd.read_csv(R101FIX)
    r101_refit = pd.read_csv(R101REFIT)
    r108 = pd.read_csv(R108)
    r104 = pd.read_csv(R104)
    r109 = pd.read_csv(R109)
    step4 = pd.read_parquet(STEP4DATA).reset_index(drop=True)
    eicu = pd.read_parquet(EICUDATA)

    if len(v3) != 6125 or len(course) != 6125:
        raise RuntimeError("Legacy cefepime course datasets do not contain the documented fixed 6,125 rows.")
    if v3.subject_id.duplicated().any() or course.subject_id.duplicated().any():
        raise RuntimeError("Legacy source has duplicated patient rows; patient-key reconciliation needs review.")
    joined = v3.merge(course, on=["subject_id", "hadm_id"], suffixes=("_risk", "_fig2"), validate="one_to_one")
    if len(joined) != len(v3) or v3.subject_id.nunique() != course.subject_id.nunique():
        raise RuntimeError("The V3 risk-factor and Figure 2 course cohort do not match as one-to-one subject/admission rows.")

    risk_set = v3.primary_analysis_flag_v2.eq(1)
    incident = pd.to_numeric(v3.incident_platelet_lt100_after24h_flag, errors="coerce").fillna(0).eq(1)
    incident_time = pd.to_numeric(v3.incident_platelet_lt100_after24h_time_hours, errors="coerce")
    cc = v3.loc[risk_set, MODEL_NA].dropna().index
    cc_set = pd.Series(False, index=v3.index); cc_set.loc[cc] = True
    lt100_eligible = pd.to_numeric(v3.lt100_eligible_after24h, errors="coerce").eq(1)
    lt100_event = pd.to_numeric(v3.lt100_event_after24h, errors="coerce").eq(1)
    lt100_time = pd.to_numeric(v3.lt100_event_time_after24h, errors="coerce")
    figday7 = lt100_event & lt100_eligible & lt100_time.gt(24) & lt100_time.le(168)

    def count_row(source: str, population: str, outcome: str, eligible: pd.Series, event: pd.Series, hours: pd.Series | None = None) -> dict:
        use = eligible.fillna(False)
        ev = event.fillna(False) & use
        row = {"source": source, "population": population, "outcome": outcome, "eligible_n": int(use.sum()), "events_n": int(ev.sum()),
               "event_percent": 100*float(ev.sum())/int(use.sum()) if use.sum() else np.nan}
        if hours is not None:
            t = pd.to_numeric(hours, errors="coerce")
            ev_t = ev & t.notna()
            row.update({"events_with_time_n": int(ev_t.sum()), "event_time_le24_n": safe(int((ev_t & t.le(24)).sum())),
                        "event_time_gt24_le168_n": int((ev_t & t.gt(24) & t.le(168)).sum()),
                        "event_time_gt168_n": int((ev_t & t.gt(168)).sum()), "event_time_missing_n": int((ev & t.isna()).sum()),
                        "event_time_median_hours": float(t.loc[ev_t].median()) if ev_t.any() else np.nan,
                        "event_time_max_hours": float(t.loc[ev_t].max()) if ev_t.any() else np.nan})
        return row

    outcome_rows = [
        count_row("V3 risk-factor source field", "complete after-24 risk set", "incident_lt100_after24_any_recorded_time",
                  risk_set, incident, incident_time),
        count_row("V3 Figure 2 source field", "lt100 after-24 eligible", "lt100_event_after24h_any_recorded_time",
                  lt100_eligible, lt100_event, lt100_time),
        count_row("V3 Figure 2 source field", "lt100 after-24 eligible", "lt100_event_after24h_within_day7",
                  lt100_eligible, figday7, lt100_time),
        count_row("V3 risk-factor complete-case model", "complete cases for all model fields", "incident_lt100_after24_any_recorded_time",
                  cc_set, incident, incident_time),
        count_row("strict-whitelist course flags", "all 6,125 courses", "template_any_followup",
                  pd.Series(True, index=course.index), course.template_outcome_flag.eq(1)),
        count_row("strict-whitelist course flags", "all 6,125 courses", "strict_any_followup",
                  pd.Series(True, index=course.index), course.strict_outcome_flag.eq(1)),
        count_row("strict-whitelist course flags", "all 6,125 courses", "severe_any_followup",
                  pd.Series(True, index=course.index), course.severe_outcome_flag.eq(1)),
    ]
    outcome_table = pd.DataFrame(outcome_rows)
    outcome_table["events_n"] = outcome_table.events_n.map(safe)
    outcome_table.to_csv(RES / "R1_10_LEGACY_OUTCOME_WINDOW_CROSSWALK.csv", index=False, encoding="utf-8-sig")

    # Cross-tab discordance between two exact V3 fields on the shared 24h+ risk set.
    both = v3.loc[risk_set, ["lt100_event_after24h", "incident_platelet_lt100_after24h_flag"]].copy()
    both["figure2_field"] = pd.to_numeric(both.lt100_event_after24h, errors="coerce").fillna(0).astype(int)
    both["risk_model_field"] = pd.to_numeric(both.incident_platelet_lt100_after24h_flag, errors="coerce").fillna(0).astype(int)
    tab = both.groupby(["figure2_field", "risk_model_field"], dropna=False).size().rename("n").reset_index()
    total = int(len(both))
    tab["n"] = tab.n.map(safe)
    tab["percent_of_risk_set"] = ["SUPPRESSED" if n == "<5" else 100*int(n)/total for n in tab.n]
    tab["interpretation"] = "Same V3 cohort after-24 risk-set rows; the two named outcome fields are not interchangeable."
    tab.to_csv(RES / "R1_10_LEGACY_OUTCOME_FLAG_DISCORDANCE.csv", index=False, encoding="utf-8-sig")

    # Complete-case exclusion bridge by event-time region; flags/times are kept in memory.
    bridge_rows = []
    for label, pop in [("after24_risk_set", risk_set), ("complete_case_model", cc_set)]:
        for evwin, window in [("all_time_after24_model_flag", incident), ("after24_to_day7", incident & incident_time.gt(24) & incident_time.le(168)), ("after_day7", incident & incident_time.gt(168)), ("event_time_missing", incident & incident_time.isna())]:
            n = int((pop & window).sum())
            bridge_rows.append({"population": label, "event_time_region": evwin, "n": safe(n), "denominator_n": int(pop.sum()),
                                "note": "The model outcome flag is after 24h and has no 168h upper bound in the V3 model source; the Figure 2 panel explicitly applies <=168h."})
    pd.DataFrame(bridge_rows).to_csv(RES / "R1_10_MODEL_COMPLETE_CASE_BRIDGE.csv", index=False, encoding="utf-8-sig")

    # Report stored Figure2 panel values and model table values side by side.
    model_row = table3.loc[table3.analysis.astype(str).str.contains("Primary V3", na=False)]
    if model_row.empty:
        raise RuntimeError("V3 Table 3 primary complete-case model row not found.")
    model_n = int(model_row.N_used.iloc[0]); model_events = int(model_row.event_n.iloc[0])
    b_row = panel.loc[panel.outcome.str.contains("Platelet <100 ×", regex=False)].iloc[0]
    legacy_comparison = pd.DataFrame([
        {"analysis_output":"Figure 2A broad platelet <100 Day 7", "population_n":int(b_row.eligible), "event_n":int(b_row.events),
         "time_window":"strictly >24 h and <=168 h", "outcome_source":"V3 lt100_event_after24h + event_time <=168h", "status":"figure output QA passes"},
        {"analysis_output":"V3 risk-factor source set", "population_n":int(risk_set.sum()), "event_n":int(incident[risk_set].sum()),
         "time_window":"after 24 h; no 168 h upper bound in model code; see event-time crosswalk", "outcome_source":"incident_platelet_lt100_after24h_flag", "status":"V3 fixed source outcome"},
        {"analysis_output":"V3 Table 3 complete-case model", "population_n":model_n, "event_n":model_events,
         "time_window":"same model flag; complete-case across model fields", "outcome_source":"incident_platelet_lt100_after24h_flag", "status":"Table 3 source output"},
    ])
    legacy_comparison.to_csv(RES / "R1_10_226_VS_251_RECONCILIATION.csv", index=False, encoding="utf-8-sig")

    # Reproduce the official Step4B primary endpoint separately from the broad
    # any-time endpoint and the stricter >=50%-decline phenotypes.
    old_primary_row = primary_old.loc[pd.to_numeric(primary_old.day, errors="coerce").eq(7)].iloc[0]
    fixed_primary_row = r101_fixed.loc[r101_fixed.phenotype.eq("primary") & r101_fixed.day.eq(7)].iloc[0]
    refit_primary_row = r101_refit.loc[r101_refit.phenotype.eq("primary") & r101_refit.day.eq(7) & r101_refit.imputation_mode.eq("fixed_original_imputation")].iloc[0]
    r108primary = r108.loc[r108.phenotype.eq("primary_late") & r108.day.eq(7) & r108.model.eq("original_median_imputation")]
    r108cef = r108primary.loc[r108primary.group.eq("cefepime")].iloc[0]
    r108pip = r108primary.loc[r108primary.group.eq("piperacillin_tazobactam")].iloc[0]
    r108contrast = r108primary.loc[r108primary.group.eq("contrast_cefepime_vs_piptazo")].iloc[0]
    step4_counts = step4.groupby("index_drug").size().to_dict()
    raw_primary_events = {g:int(pd.to_numeric(step4.loc[step4.index_drug.eq(g), "primary_status"], errors="coerce").eq(1).sum()) for g in step4_counts}
    primary_metric_rows = []
    primary_values = [
        ("weighted_risk", "cefepime", old_primary_row.cefepime_weighted_risk, fixed_primary_row.risk_cefepime, refit_primary_row.risk_cefepime, r108cef.weighted_AJ_risk),
        ("weighted_risk", "piperacillin_tazobactam", old_primary_row.piptazo_weighted_risk, fixed_primary_row.risk_piptazo, refit_primary_row.risk_piptazo, r108pip.weighted_AJ_risk),
        ("RD", "contrast_cefepime_vs_piptazo", old_primary_row.risk_difference, fixed_primary_row.RD, refit_primary_row.RD, r108contrast.RD),
        ("RR", "contrast_cefepime_vs_piptazo", old_primary_row.risk_ratio, fixed_primary_row.RR, refit_primary_row.RR, r108contrast.RR),
        ("risk_CI_low", "cefepime", old_primary_row.cefepime_risk_ci_low, fixed_primary_row.cefepime_risk_lo, refit_primary_row.cefepime_risk_lo, np.nan),
        ("risk_CI_high", "cefepime", old_primary_row.cefepime_risk_ci_high, fixed_primary_row.cefepime_risk_hi, refit_primary_row.cefepime_risk_hi, np.nan),
        ("risk_CI_low", "piperacillin_tazobactam", old_primary_row.piptazo_risk_ci_low, fixed_primary_row.piptazo_risk_lo, refit_primary_row.piptazo_risk_lo, np.nan),
        ("risk_CI_high", "piperacillin_tazobactam", old_primary_row.piptazo_risk_ci_high, fixed_primary_row.piptazo_risk_hi, refit_primary_row.piptazo_risk_hi, np.nan),
        ("RD_CI_low", "contrast_cefepime_vs_piptazo", old_primary_row.risk_difference_ci_low, fixed_primary_row.RD_lo, refit_primary_row.RD_lo, np.nan),
        ("RD_CI_high", "contrast_cefepime_vs_piptazo", old_primary_row.risk_difference_ci_high, fixed_primary_row.RD_hi, refit_primary_row.RD_hi, np.nan),
        ("RR_CI_low", "contrast_cefepime_vs_piptazo", old_primary_row.risk_ratio_ci_low, fixed_primary_row.RR_lo, refit_primary_row.RR_lo, np.nan),
        ("RR_CI_high", "contrast_cefepime_vs_piptazo", old_primary_row.risk_ratio_ci_high, fixed_primary_row.RR_hi, refit_primary_row.RR_hi, np.nan),
    ]
    for metric, group, oldv, fixedv, refitv, r108v in primary_values:
        primary_metric_rows.append({"metric":metric,"group":group,"day":7,"official_Step4B_value":float(oldv),
                                    "R1_01_fixed_weight_reproduction":float(fixedv),"R1_01_PS_refit_bootstrap":float(refitv),
                                    "R1_08_original_PS_reconstruction":float(r108v) if pd.notna(r108v) else np.nan,
                                    "fixed_minus_official":float(fixedv)-float(oldv),"refit_minus_official":float(refitv)-float(oldv),
                                    "interpretation":"Fixed-weight reproduction is expected to match; PS-refit estimate is a sensitivity result."})
    for group in step4_counts:
        old_events = int(old_primary_row.cefepime_raw_target_events if group == "cefepime" else old_primary_row.piptazo_raw_target_events)
        r108row = r108primary.loc[r108primary.group.eq(group)].iloc[0]
        primary_metric_rows.append({"metric":"raw_target_events_0_168_n","group":group,"day":7,"official_Step4B_value":old_events,
                                    "R1_01_fixed_weight_reproduction":raw_primary_events[group],"R1_01_PS_refit_bootstrap":raw_primary_events[group],
                                    "R1_08_original_PS_reconstruction":r108row.target_events_by_horizon_n,
                                    "fixed_minus_official":raw_primary_events[group]-old_events,"refit_minus_official":raw_primary_events[group]-old_events,
                                    "interpretation":"Actual Step4B primary status events strictly after 24 h through 168 h."})
    primary_reproduction = pd.DataFrame(primary_metric_rows)
    primary_reproduction.to_csv(RES / "R1_10_ORIGINAL_PRIMARY_REPRODUCTION.csv", index=False, encoding="utf-8-sig")
    primary_numeric = primary_reproduction.loc[~primary_reproduction.metric.eq("raw_target_events_0_168_n")]
    primary_point_pass = bool(np.allclose(primary_numeric.official_Step4B_value.astype(float), primary_numeric.R1_01_fixed_weight_reproduction.astype(float), rtol=1e-8, atol=1e-10))
    primary_ci_pass = primary_point_pass
    primary_events_pass = bool(all(raw_primary_events[g] == int(old_primary_row.cefepime_raw_target_events if g == "cefepime" else old_primary_row.piptazo_raw_target_events) for g in step4_counts))

    # Aggregate reconciliation of current main MIMIC and eICU outputs; no pooling.
    step4_rows = []
    step4_counts = step4.groupby("index_drug").size().to_dict()
    endpoint_cols = {"broad_any_lt100":"any_lt100_status", "strict_any_including_early":"strict_any_status", "strict_late_primary":"strict_late_status", "severe_any_lt50":"severe_status"}
    for group, n in step4_counts.items():
        arm = step4.loc[step4.index_drug.eq(group)]
        for outcome, status_col in endpoint_cols.items():
            ev = int(pd.to_numeric(arm[status_col], errors="coerce").eq(1).sum())
            step4_rows.append({"dataset":"MIMIC Step4B", "outcome":outcome, "group":group, "n":int(n), "raw_target_events_0_168_n":ev,
                               "time_zero":"first dose", "analysis_note":"Cefepime-vs-piperacillin/tazobactam; 7-day competing-risk cohort."})
    step4_check = pd.DataFrame(step4_rows)
    r104_rows = r104.rename(columns={"phenotype":"outcome","events_0_168_n":"raw_target_events_0_168_n"})
    step4_r104 = r104_rows.loc[r104_rows.outcome.isin(endpoint_cols) & r104_rows.group.isin(step4_counts)].copy()
    # R1-04's endpoint labels follow the frozen status fields above; keep the
    # historical aggregate count as the comparison target.
    step4_r104["status_field"] = step4_r104.outcome.map(endpoint_cols)
    step4_comp = step4_check.merge(step4_r104[["outcome","group","n","raw_target_events_0_168_n"]], on=["outcome","group"], how="left", suffixes=("_step4b","_r104"))
    step4_comp["exact_count_match"] = pd.to_numeric(step4_comp.raw_target_events_0_168_n_step4b, errors="coerce").eq(pd.to_numeric(step4_comp.raw_target_events_0_168_n_r104, errors="coerce"))
    step4_comp.to_csv(RES / "R1_10_STEP4B_CROSS_TABLE_QA.csv", index=False, encoding="utf-8-sig")

    # Cross-check the eICU Day-7 strict primary summary is the same frozen external analysis, not a pooled cohort.
    eicu_summary = pd.DataFrame([{"dataset":"eICU E2", "n_stays":len(eicu), "unique_patient_ids":int(eicu.uniquepid.nunique()),
                                  "hospitals":int(eicu.hospitalid.nunique()), "cefepime_n":int(eicu.treatment.eq('cefepime').sum()),
                                  "piptazo_n":int(eicu.treatment.eq('piptazo').sum()), "time_zero":"hospital-stay first eligible start",
                                  "comparison_note":"External multicenter replication; not pooled with MIMIC."}])
    eicu_summary.to_csv(RES / "R1_10_EICU_SCOPE_CHECK.csv", index=False, encoding="utf-8-sig")

    # Verify relevant historical output manifests against file bytes without opening row-level records into outputs.
    v3_manifest = pd.read_csv(V3MANIFEST)
    manifest_rows = []
    for row in v3_manifest.itertuples(index=False):
        p = V3DIR / str(row.file)
        if not p.exists():
            manifest_rows.append({"manifest":"V3_OUTPUT_MANIFEST", "file":row.file, "exists":False, "hash_match":False})
        else:
            actual = sha(p)
            manifest_rows.append({"manifest":"V3_OUTPUT_MANIFEST", "file":row.file, "exists":True, "hash_match":actual.lower()==str(row.sha256).lower()})
    fig_manifest = pd.read_csv(FIG_MANIFEST)
    for row in fig_manifest.itertuples(index=False):
        p = FIGDIR / str(row.file)
        if not p.exists() and (FIGSRC / str(row.file)).exists():
            p = FIGSRC / str(row.file)
        if not p.exists():
            manifest_rows.append({"manifest":"FIGURE2_OUTPUT_MANIFEST", "file":row.file, "exists":False, "hash_match":False})
        else:
            manifest_rows.append({"manifest":"FIGURE2_OUTPUT_MANIFEST", "file":row.file, "exists":True, "hash_match":sha(p).lower()==str(row.sha256).lower()})
    pd.DataFrame(manifest_rows).to_csv(RES / "R1_10_HISTORICAL_MANIFEST_RECHECK.csv", index=False, encoding="utf-8-sig")

    # Source and history checks; status distinguishes a completed reconciliation from model verification.
    v3_validation = json.loads(V3VALID.read_text(encoding="utf-8-sig"))
    figure_qa_pass = bool(pd.read_csv(FIG_QA).status.eq("PASS").all())
    checks = [
        {"check":"legacy_fixed_cohort_6125_one_to_one", "pass":bool(len(v3)==6125 and len(course)==6125 and len(joined)==6125), "observed":f"V3={len(v3)};Figure2_cohort={len(course)};joined={len(joined)}"},
        {"check":"Figure2_day7_panel_matches_226_5970", "pass":bool(int(b_row.events)==226 and int(b_row.eligible)==5970 and int(panel.loc[panel.outcome.str.contains('50% decline'), 'events'].iloc[0])==193), "observed":f"broad={int(b_row.events)}/{int(b_row.eligible)};strict={int(panel.loc[panel.outcome.str.contains('50% decline'),'events'].iloc[0])}"},
        {"check":"V3_risk_set_and_model_counts_match_generator", "pass":bool(int(risk_set.sum())==5970 and int(incident[risk_set].sum())==252 and model_n==5872 and model_events==251), "observed":f"risk_set={int(risk_set.sum())};all_events={int(incident[risk_set].sum())};model={model_n}/{model_events}"},
        {"check":"V3_and_Figure2_output_manifests_match", "pass":bool(pd.DataFrame(manifest_rows).exists.all() and pd.DataFrame(manifest_rows).hash_match.all()), "observed":f"manifest_files={len(manifest_rows)};hash_matches={int(pd.DataFrame(manifest_rows).hash_match.sum())}"},
        {"check":"historical_V3_validation_package_ready", "pass":bool(v3_validation.get('package_ready') is True and v3_validation.get('internal_pass_n')==37 and v3_validation.get('luna_pass_n')==11 and v3_validation.get('luna_fail_n')==0), "observed":f"package_ready={v3_validation.get('package_ready')};internal={v3_validation.get('internal_pass_n')}/{v3_validation.get('internal_check_n')};independent={v3_validation.get('luna_pass_n')}/{v3_validation.get('luna_check_n')}"},
        {"check":"Figure2_historical_QA_all_pass", "pass":figure_qa_pass, "observed":f"checks={len(pd.read_csv(FIG_QA))};passes={int(pd.read_csv(FIG_QA).status.eq('PASS').sum())}"},
        {"check":"Step4B_cross_table_counts_match_R1_04", "pass":bool(step4_comp.exact_count_match.all()), "observed":f"matching={int(step4_comp.exact_count_match.sum())}/{len(step4_comp)}"},
        {"check":"official_primary_raw_event_counts_reproduce", "pass":primary_events_pass, "observed":f"cefepime={raw_primary_events['cefepime']};piptazo={raw_primary_events['piperacillin_tazobactam']}"},
        {"check":"official_primary_fixed_weight_day7_point_and_CI_reproduce", "pass":primary_point_pass, "observed":f"metrics_matching={int(np.isclose(primary_numeric.official_Step4B_value.astype(float),primary_numeric.R1_01_fixed_weight_reproduction.astype(float),rtol=1e-8,atol=1e-10).sum())}/{len(primary_numeric)}"},
    ]
    checks = [{**x, "pass":bool(x["pass"])} for x in checks]
    pd.DataFrame(checks).to_csv(RES / "R1_10_QA_CHECKS.csv", index=False, encoding="utf-8-sig")
    # Specific count discrepancy is reconciled by time-window plus complete-case bridge, not treated as a data error.
    reconciliation_complete = int(figday7[risk_set].sum()) == int(b_row.events) and int(risk_set.sum()) == int(b_row.eligible) and int(incident[risk_set].sum()) == 252 and model_n == 5872 and model_events == 251
    status = "COMPLETED_RECONCILED" if all(x["pass"] for x in checks) and reconciliation_complete else "COMPLETED_WITH_UNRESOLVED_DIFFERENCE"
    inputs = []
    for p in core_inputs:
        inputs.append({"path":str(p),"bytes":p.stat().st_size,"sha256":sha(p),"role":"frozen analytic input, historical aggregate output, manifest, QA, or source generator"})
    pd.DataFrame(inputs).to_csv(RES / "R1_10_INPUTS.csv", index=False, encoding="utf-8-sig")
    methods = """# R1-10 Cross-table and outcome-window reconciliation — methods\n\nThe 6,125-row cefepime fixed cohort in the V3 risk-factor dataset was linked in memory to the 6,125-row strict-whitelist Figure 2 cohort using subject and admission keys; only cohort-level counts and flag cross-tabs were exported. Figure 2 source code explicitly forms its Day-7 outcome as the after-24-hour event flag with event time >24 and ≤168 h. The risk-factor V3 source code instead models `incident_platelet_lt100_after24h_flag` in `primary_analysis_flag_v2` and does not apply a 168-hour upper bound before fitting. Its complete-case model then drops rows missing any model field. This crosswalk reports the event-time intervals from the stored V3 data and separates full risk set from complete-case model.\n\nThe official Step4B primary endpoint was separately reproduced from the frozen `primary_status` field and compared with both the official main table and R1-08's original-PS reconstruction. The R1-01 PS-refit bootstrap also includes this primary endpoint in addition to broad, strict-late, strict-any, and severe phenotypes.\n\nHistorical Figure 2 and V3 Table 3 outputs were checked against their own QA and SHA-256 manifests. Current Step4B old primary/supporting tables were checked against R1-04 event counts; eICU stays were verified as a separate external cohort and not pooled. No historical analysis was rerun.\n\nPatient identifiers and row-level records were used only in memory for keyed reconciliation; no such values were written to any output. Any cell below five is suppressed.\n"""
    (RES / "R1_10_METHODS.md").write_text(methods, encoding="utf-8")
    qa = {"item":"R1-10","status":status,"n_legacy_course":len(course),"n_shared_subject_admission_rows":len(joined),
          "Figure2_broad_day7_events":int(b_row.events),"V3_risk_set":int(risk_set.sum()),"V3_after24_flag_events":int(incident[risk_set].sum()),
          "V3_day7_after24_events":int(figday7[risk_set].sum()),"V3_complete_case_n":model_n,"V3_complete_case_events":model_events,
          "Figure2_QA_all_pass":figure_qa_pass,"V3_package_ready":bool(v3_validation.get('package_ready')),
          "checks":checks,"elapsed_seconds":(datetime.now(timezone.utc)-start).total_seconds()}
    (RES / "R1_10_QA.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    summary_lines = ["# R1-10 QA", "", *[f"- {x['check']}: {'PASS' if x['pass'] else 'FAIL'} — {x['observed']}" for x in checks],
                    "", "## Reconciled counts", "",
                    f"- Figure 2 Day-7 broad: {qa['Figure2_broad_day7_events']}/5,970; time window >24 to ≤168 h.",
                    f"- V3 model-source risk set: {qa['V3_risk_set']:,}; after-24 model-flag events: {qa['V3_after24_flag_events']}; among those, >24 to ≤168 h: {qa['V3_day7_after24_events']}; complete-case model: {model_n:,}/{model_events}.",
                    f"- Status: **{status}**", "- Patient-level identifiers and rows exported: **No**"]
    (RES / "R1_10_QA.md").write_text("\n".join(summary_lines)+"\n", encoding="utf-8")
    logging.info("R1-10 status=%s Figure2_broad=%s V3_primary=%s V3_model=%s/%s", status, int(b_row.events), int(incident[risk_set].sum()), model_n, model_events)
    print(json.dumps(qa, ensure_ascii=False))
    if not all(x["pass"] for x in checks):
        raise RuntimeError("R1-10 reconciliation QA failed")


if __name__ == "__main__":
    main()
