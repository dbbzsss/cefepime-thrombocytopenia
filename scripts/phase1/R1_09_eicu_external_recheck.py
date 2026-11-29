from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-09 eICU external cohort, monitoring, and archived hospital-bootstrap recheck."""

import hashlib
import json
import logging
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

OUT = PHASE1_OUTPUT
RES, LOG = OUT / "results", OUT / "logs"
ROOT = EICU_E2_ROOT
DATA = ROOT / "EICU_E2_FINAL_ANALYTIC_COHORT.parquet"
BOOT = ROOT / "BOOTSTRAP_REPLICATES_EICU_E2.parquet"
BOOT_LOG = ROOT / "BOOTSTRAP_LOG_EICU_E2.csv"
OLD = ROOT / "audit_data" / "weighted_estimates.csv"
RUN_LOG = ROOT / "EXECUTION_LOG_EICU_E2_MODEL.json"
CODE_MODEL = ROOT / "code" / "run_eicu_e2_models.py"
CODE_COHORT = ROOT / "code" / "build_eicu_e2_cohort.py"
GROUPS = ["cefepime", "piptazo"]
HOURS = {3: 72.0, 5: 120.0, 7: 168.0}
OUTCOMES = {
    "strict_primary_late": ("primary_time_hours", "primary_status", "main_primary"),
    "broad_lt100_late": ("broad_time_hours", "broad_status", "main_broad"),
    "strict_any_0_7d": ("strict0_time_hours", "strict0_status", "main_strict_0_7d"),
    "severe_lt50": ("severe_time_hours", "severe_status", "main_severe"),
}
TEST_BINS = {
    3: ["platelet_test_n_0_24h", "platelet_test_n_24_48h", "platelet_test_n_48_72h"],
    5: ["platelet_test_n_0_24h", "platelet_test_n_24_48h", "platelet_test_n_48_72h", "platelet_test_n_72_120h"],
    7: ["platelet_test_n_0_24h", "platelet_test_n_24_48h", "platelet_test_n_48_72h", "platelet_test_n_72_120h", "platelet_test_n_120_168h"],
}


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def aj(t: np.ndarray, s: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(t, kind="mergesort")
    t, s, w = t[order], s[order], w[order]
    u, starts = np.unique(t, return_index=True)
    risk = np.add.reduceat(w, starts)[::-1].cumsum()[::-1]
    all_event = np.add.reduceat(w*(s != 0), starts)
    target = np.add.reduceat(w*(s == 1), starts)
    hazard = np.divide(all_event, risk, out=np.zeros_like(all_event), where=risk > 0)
    survival = np.r_[1.0, np.cumprod(1-hazard)[:-1]]
    return u, np.cumsum(survival*np.divide(target, risk, out=np.zeros_like(target), where=risk > 0))


def at(t: np.ndarray, c: np.ndarray, h: float) -> float:
    ix = np.flatnonzero(t <= h)
    return float(c[ix[-1]]) if len(ix) else 0.0


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG / "R1_09_EICU_EXTERNAL.log", level=logging.INFO,
                        encoding="utf-8", force=True, format="%(asctime)s %(levelname)s %(message)s")
    start = datetime.now(timezone.utc)
    inputs = [DATA, BOOT, BOOT_LOG, OLD, RUN_LOG, CODE_MODEL, CODE_COHORT]
    for p in inputs:
        if not p.is_file():
            raise FileNotFoundError(p)
    data = pd.read_parquet(DATA).reset_index(drop=True)
    boot = pd.read_parquet(BOOT)
    blog = pd.read_csv(BOOT_LOG)
    old = pd.read_csv(OLD)
    exec_log = json.loads(RUN_LOG.read_text(encoding="utf-8"))
    if len(data) != 2929 or data.hospitalid.nunique() != 37:
        raise RuntimeError("Frozen eICU analytic cohort or common-hospital count differs from the verified locator.")
    if data.patienthealthsystemstayid.duplicated().any():
        raise RuntimeError("Repeated hospital-stay analytic unit detected.")
    if set(data.treatment.unique()) != set(GROUPS):
        raise RuntimeError("Unexpected eICU treatment labels.")

    repeat = data.groupby("uniquepid").agg(rows=("patienthealthsystemstayid", "size"), hospitals=("hospitalid", "nunique"))
    repeated_people = repeat.loc[repeat.rows.gt(1)]
    repeat_patient_rows = int(data.uniquepid.duplicated(keep=False).sum())
    repeat_people_cross_hospital = int(repeated_people.hospitals.gt(1).sum())
    cohort_summary = pd.DataFrame([
        {"analytic_stay_rows_n": len(data), "unique_patient_ids_n": int(data.uniquepid.nunique()),
         "unique_hospital_stays_n": int(data.patienthealthsystemstayid.nunique()), "common_hospitals_n": int(data.hospitalid.nunique()),
         "rows_from_repeat_patient_ids_n": repeat_patient_rows, "repeat_patient_ids_n": len(repeated_people),
         "repeat_patient_ids_spanning_multiple_hospitals_n": repeat_people_cross_hospital,
         "bootstrap_cluster_unit": "hospitalid; 37 hospital clusters"}
    ])
    cohort_summary.to_csv(RES / "R1_09_EICU_COHORT_RECHECK.csv", index=False, encoding="utf-8-sig")

    coverage_rows = []
    for treatment in GROUPS:
        arm = data.loc[data.treatment.eq(treatment)]
        for day, hour in HOURS.items():
            reached = int(pd.to_numeric(arm.observation_end_hours, errors="coerce").ge(hour).sum())
            tests = arm[TEST_BINS[day]].apply(pd.to_numeric, errors="coerce").fillna(0)
            cumulative_tests = tests.sum(axis=1)
            any_test = int(cumulative_tests.gt(0).sum())
            coverage_rows.append({"group": treatment, "day": day, "horizon_hours": hour, "n": len(arm),
                                  "continuous_unit_observation_reached_horizon_n": reached,
                                  "continuous_unit_observation_reached_horizon_percent": 100*reached/len(arm),
                                  "patients_with_any_platelet_test_through_horizon_n": any_test,
                                  "platelet_test_patient_rate_percent": 100*any_test/len(arm),
                                  "platelet_tests_through_horizon_total": int(cumulative_tests.sum()),
                                  "mean_platelet_tests_per_stay_through_horizon": float(cumulative_tests.mean()),
                                  "monitoring_note": "Any measured platelet count from 0 through the day horizon; repeated test count is also shown."})
    pd.DataFrame(coverage_rows).to_csv(RES / "R1_09_EICU_COVERAGE_AND_MONITORING.csv", index=False, encoding="utf-8-sig")

    # Point estimates are recomputed from final frozen cohort. Bootstrap CIs use the verified historical 1,000 hospital-cluster refits.
    point_rows = []
    for outcome, (time_col, status_col, analysis) in OUTCOMES.items():
        arm_est = {}
        for treatment in GROUPS:
            arm = data.loc[data.treatment.eq(treatment)]
            t = pd.to_numeric(arm[time_col], errors="coerce").to_numpy(float)
            s = pd.to_numeric(arm[status_col], errors="coerce").to_numpy(int)
            w = pd.to_numeric(arm.overlap_weight, errors="coerce").to_numpy(float)
            curve_t, curve = aj(t, s, w)
            for day, horizon in HOURS.items():
                risk = at(curve_t, curve, horizon)
                n_events = int(((s == 1) & (t <= horizon)).sum())
                early_status = int(((s == 2) & (t <= horizon)).sum())
                arm_est[(treatment, day)] = risk
                point_rows.append({"outcome": outcome, "bootstrap_analysis": analysis, "day": day, "group": treatment,
                                   "n": len(arm), "raw_target_events_by_horizon_n": n_events,
                                   "raw_early_competing_events_by_horizon_n": early_status if outcome in {"strict_primary_late", "broad_lt100_late"} else "not_applicable",
                                   "weighted_AJ_risk": risk, "weighted_AJ_risk_percent": 100*risk})
        for day in HOURS:
            a, b = arm_est[("cefepime", day)], arm_est[("piptazo", day)]
            point_rows.append({"outcome": outcome, "bootstrap_analysis": analysis, "day": day, "group": "cefepime_vs_piptazo",
                               "n": "arm-specific above", "raw_target_events_by_horizon_n": "", "weighted_AJ_risk": np.nan,
                               "weighted_AJ_risk_percent": np.nan, "RR": a/b if b else np.nan,
                               "RD": a-b, "RD_percentage_points": 100*(a-b)})
    points = pd.DataFrame(point_rows)
    points.to_csv(RES / "R1_09_EICU_POINT_ESTIMATES.csv", index=False, encoding="utf-8-sig")

    main_boot = boot.loc[boot.analysis.isin([v[2] for v in OUTCOMES.values()])].copy()
    boot_rows = []
    for outcome, (_, _, analysis) in OUTCOMES.items():
        for day in HOURS:
            sub = main_boot.loc[main_boot.analysis.eq(analysis) & main_boot.day.eq(day)]
            if sub.replicate.nunique() != 1000:
                raise RuntimeError(f"Expected 1000 archived hospital-bootstrap replicates for {analysis} day {day}, got {sub.replicate.nunique()}.")
            result = {"outcome": outcome, "bootstrap_analysis": analysis, "day": day,
                      "valid_replicates_n": int(sub.replicate.nunique()), "bootstrap_method": "archived 37-hospital cluster bootstrap; each draw refits PS, overlap weights and AJ risk"}
            for metric in ["risk_cefepime", "risk_piptazo", "risk_difference", "risk_ratio"]:
                vals = pd.to_numeric(sub[metric], errors="coerce").replace([np.inf, -np.inf], np.nan).dropna()
                result[f"{metric}_ci_low"] = float(vals.quantile(.025)) if len(vals) else np.nan
                result[f"{metric}_ci_high"] = float(vals.quantile(.975)) if len(vals) else np.nan
                result[f"{metric}_valid_n"] = len(vals)
            boot_rows.append(result)
    ci = pd.DataFrame(boot_rows)
    point_con = points.loc[points.group.eq("cefepime_vs_piptazo")].copy()
    output_rows = []
    for _, p in point_con.iterrows():
        cirow = ci.loc[ci.outcome.eq(p.outcome) & ci.day.eq(p.day)].iloc[0]
        risk_cef = points.loc[points.outcome.eq(p.outcome) & points.day.eq(p.day) & points.group.eq("cefepime"), "weighted_AJ_risk"].iloc[0]
        risk_pip = points.loc[points.outcome.eq(p.outcome) & points.day.eq(p.day) & points.group.eq("piptazo"), "weighted_AJ_risk"].iloc[0]
        output_rows.append({"outcome": p.outcome, "day": p.day, "n_cefepime": int(data.treatment.eq("cefepime").sum()),
                            "events_cefepime_n": int(points.loc[points.outcome.eq(p.outcome) & points.day.eq(p.day) & points.group.eq("cefepime"), "raw_target_events_by_horizon_n"].iloc[0]),
                            "weighted_risk_cefepime": risk_cef, "risk_cefepime_ci_low": cirow.risk_cefepime_ci_low, "risk_cefepime_ci_high": cirow.risk_cefepime_ci_high,
                            "n_piptazo": int(data.treatment.eq("piptazo").sum()),
                            "events_piptazo_n": int(points.loc[points.outcome.eq(p.outcome) & points.day.eq(p.day) & points.group.eq("piptazo"), "raw_target_events_by_horizon_n"].iloc[0]),
                            "weighted_risk_piptazo": risk_pip, "risk_piptazo_ci_low": cirow.risk_piptazo_ci_low, "risk_piptazo_ci_high": cirow.risk_piptazo_ci_high,
                            "RR": risk_cef/risk_pip if risk_pip else np.nan, "RR_ci_low": cirow.risk_ratio_ci_low, "RR_ci_high": cirow.risk_ratio_ci_high,
                            "RD": risk_cef-risk_pip, "RD_percentage_points": 100*(risk_cef-risk_pip),
                            "RD_ci_low": cirow.risk_difference_ci_low, "RD_ci_high": cirow.risk_difference_ci_high,
                            "hospital_bootstrap_valid_replicates_n": int(cirow.valid_replicates_n),
                            "precision_interpretation": "Limited precision when 95% CI includes no effect and spans clinically relevant benefit/harm; external directional consistency is not validation."})
    summary = pd.DataFrame(output_rows)
    summary.to_csv(RES / "R1_09_EICU_RISK_RR_RD_CI.csv", index=False, encoding="utf-8-sig")

    # Archived estimate consistency check for all effects, plus confidence interval consistency.
    old_main = old.loc[old.analysis.isin([v[2] for v in OUTCOMES.values()])]
    compare_rows = []
    for outcome, (_, _, analysis) in OUTCOMES.items():
        for day in HOURS:
            pold = old_main.loc[old_main.analysis.eq(analysis) & old_main.day.eq(day)]
            pnew = points.loc[points.outcome.eq(outcome) & points.group.eq("cefepime_vs_piptazo") & points.day.eq(day)]
            if len(pold) != 1 or len(pnew) != 1:
                raise RuntimeError(f"Missing or duplicate historical comparison row for {analysis}/{day}.")
            oldrow, newrow = pold.iloc[0], pnew.iloc[0]
            compare_rows.append({"outcome": outcome, "day": day,
                                 "old_RR": float(oldrow.risk_ratio), "new_RR": float(newrow.RR), "RR_abs_difference": abs(float(oldrow.risk_ratio)-float(newrow.RR)),
                                 "old_RD": float(oldrow.risk_difference), "new_RD": float(newrow.RD), "RD_abs_difference": abs(float(oldrow.risk_difference)-float(newrow.RD)),
                                 "old_RR_ci_low": float(oldrow.risk_ratio_ci_low), "new_RR_ci_low": float(ci.loc[ci.outcome.eq(outcome)&ci.day.eq(day), "risk_ratio_ci_low"].iloc[0]),
                                 "old_RR_ci_high": float(oldrow.risk_ratio_ci_high), "new_RR_ci_high": float(ci.loc[ci.outcome.eq(outcome)&ci.day.eq(day), "risk_ratio_ci_high"].iloc[0]),
                                 "old_RD_ci_low": float(oldrow.risk_difference_ci_low), "new_RD_ci_low": float(ci.loc[ci.outcome.eq(outcome)&ci.day.eq(day), "risk_difference_ci_low"].iloc[0]),
                                 "old_RD_ci_high": float(oldrow.risk_difference_ci_high), "new_RD_ci_high": float(ci.loc[ci.outcome.eq(outcome)&ci.day.eq(day), "risk_difference_ci_high"].iloc[0])})
    pd.DataFrame(compare_rows).to_csv(RES / "R1_09_OLD_VS_NEW_EICU.csv", index=False, encoding="utf-8-sig")

    blog_ok = bool(blog.status.eq("success").sum() == 1000 and blog.replicate.nunique() == 1000 and blog.sampled_cluster_n.eq(37).all())
    interval_diffs = []
    for row in compare_rows:
        for old_key, new_key in [("old_RR_ci_low", "new_RR_ci_low"), ("old_RR_ci_high", "new_RR_ci_high"), ("old_RD_ci_low", "new_RD_ci_low"), ("old_RD_ci_high", "new_RD_ci_high")]:
            interval_diffs.append(abs(row[old_key]-row[new_key]))
    archive_interval_diff = float(max(interval_diffs, default=0.0))
    max_est_diff = float(pd.DataFrame(compare_rows)[["RR_abs_difference", "RD_abs_difference"]].to_numpy().max())
    qa_checks = [
        {"check":"verified_cohort_2929_rows_37_hospitals", "pass":len(data)==2929 and data.hospitalid.nunique()==37, "observed":f"rows={len(data)};hospitals={data.hospitalid.nunique()}"},
        {"check":"hospital_stay_unit_unique", "pass":data.patienthealthsystemstayid.nunique()==len(data), "observed":f"unique_stays={data.patienthealthsystemstayid.nunique()}"},
        {"check":"archived_hospital_cluster_bootstrap_1000_of_1000", "pass":blog_ok and int(exec_log.get("bootstrap_success", -1))==1000 and int(exec_log.get("bootstrap_failed", -1))==0, "observed":f"success={int(blog.status.eq('success').sum())};failed={int(blog.status.eq('failed').sum())};requested={exec_log.get('bootstrap_requested')}"},
        {"check":"bootstrap_replicates_complete_for_4_outcomes_3_days", "pass":len(main_boot)==12000 and main_boot.groupby(["analysis","day"]).replicate.nunique().eq(1000).all(), "observed":f"rows={len(main_boot)}"},
        {"check":"point_estimates_match_archive_within_1e-10", "pass":max_est_diff<=1e-10, "observed":f"max_RR_or_RD_difference={max_est_diff:.12g}"},
        {"check":"hospital_bootstrap_CIs_match_archived_output_within_1e-10", "pass":archive_interval_diff<=1e-10, "observed":f"max_CI_endpoint_difference={archive_interval_diff:.12g}"},
        {"check":"fixed_weight_formula_identity", "pass":bool(np.allclose(np.where(data.treatment_cefepime.eq(1),1-data.propensity_score,data.propensity_score),data.overlap_weight,rtol=1e-10,atol=1e-12)), "observed":"recomputed from frozen PS and OW weights"},
    ]
    qa_checks = [{**x, "pass": bool(x["pass"])} for x in qa_checks]
    pd.DataFrame(qa_checks).to_csv(RES / "R1_09_QA_CHECKS.csv", index=False, encoding="utf-8-sig")
    status = "COMPLETED" if all(x["pass"] for x in qa_checks) else "INCOMPLETE_QA_FAILURE"
    pd.DataFrame([{"path":str(p),"bytes":p.stat().st_size,"sha256":sha(p),"role":"frozen analytic input, bootstrap summary, historical output, or generator code"} for p in inputs]).to_csv(RES / "R1_09_INPUTS.csv", index=False, encoding="utf-8-sig")
    methods = """# R1-09 eICU external evaluation — methods\n\nThe frozen E2 final analytic cohort was rechecked at the hospital-stay analytic unit. Cohort reporting distinguishes analytic stay rows from unique patient identifiers because some patients contribute multiple stays. All 37 common-treatment hospitals were retained. The archived 1,000 hospital-cluster bootstrap was independently checked against its run log and replicate table; each resample sampled 37 hospitals with replacement, refit the penalized PS, recomputed overlap weights, and recalculated weighted Aalen–Johansen risks. The present report recomputes point estimates from the final cohort and recomputes percentile 95% intervals from the archived valid bootstrap replicates; it does not launch another 1,000 PS refits.\n\nObservation coverage is the number with continuous unit-observation coverage to each 72/120/168-hour horizon. Platelet testing rate is the number with at least one test recorded from index through that horizon; cumulative test counts are also summarized. Outcomes use the frozen E2 definitions and competing/censoring status fields. Point risk estimates and raw endpoint events are reported by arm; RRs, RDs and all 95% intervals use hospital-cluster bootstrap replicates.\n\nPrecision is judged from the interval width and whether the interval includes the null, not by directional agreement alone. No pooling with MIMIC or claim of successful statistical validation is made. No patient or hospital identifiers are exported.\n"""
    (RES / "R1_09_METHODS.md").write_text(methods, encoding="utf-8")
    qa = {"item":"R1-09","status":status,"n_stays":len(data),"n_unique_patient_ids":int(data.uniquepid.nunique()),"n_hospitals":int(data.hospitalid.nunique()),
          "repeat_patient_rows":repeat_patient_rows,"repeat_patients_cross_hospital":repeat_people_cross_hospital,"max_point_estimate_difference":max_est_diff,
          "max_bootstrap_CI_endpoint_difference":archive_interval_diff,"checks":qa_checks,"elapsed_seconds":(datetime.now(timezone.utc)-start).total_seconds()}
    (RES / "R1_09_QA.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    (RES / "R1_09_QA.md").write_text("# R1-09 QA\n\n"+"\n".join(f"- {x['check']}: {'PASS' if x['pass'] else 'FAIL'} — {x['observed']}" for x in qa_checks)+
                                     f"\n\n- Unique patient IDs: {qa['n_unique_patient_ids']:,}; analytic stays: {qa['n_stays']:,}; hospitals: {qa['n_hospitals']}\n- Status: **{status}**\n- Patient-level identifiers and rows exported: **No**\n",encoding="utf-8")
    logging.info("R1-09 status=%s rows=%s hospitals=%s", status, len(data), data.hospitalid.nunique())
    print(json.dumps(qa, ensure_ascii=False))
    if status != "COMPLETED":
        raise RuntimeError(status)


if __name__ == "__main__":
    main()
