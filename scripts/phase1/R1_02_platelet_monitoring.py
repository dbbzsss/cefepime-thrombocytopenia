from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-02. Platelet monitoring frequency and post-treatment monitoring sensitivity."""

import hashlib
import json
import logging
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd


OUT = PHASE1_OUTPUT
RESULTS = OUT / "results"
LOGS = OUT / "logs"
ROOT = MIMIC_ANALYSIS_ROOT
STEP4 = ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY" / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"
EVENTS = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY" / "STEP2_PLATELET_FOLLOWUP_EVENTS.parquet"
STEP3 = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP" / "STEP3_PS_DATA_CEFEPIME_VS_PIPTAZO.parquet"
ORIGINAL_MONITOR = ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY" / "_STEP4B_MONITORING_SENSITIVITY.csv"
ORIGINAL_CODE = ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY" / "code" / "build_cefepime_piptazo_step4b_primary.py"
STEP2_CODE = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY" / "code" / "build_four_drug_tte_step2.py"
GROUPS = ["cefepime", "piperacillin_tazobactam"]
WINDOWS = [("0_24h", 0, 24), ("24_48h", 24, 48), ("48_72h", 48, 72), ("72_168h", 72, 168)]
OUTCOME_PREFIX = {
    "primary_late": ("primary_time_hours", "primary_status"),
    "broad": ("any_lt100_time_hours", "any_lt100_status"),
    "strict_late": ("strict_late_time_hours", "strict_late_status"),
    "strict_any": ("strict_any_time_hours", "strict_any_status"),
    "severe": ("severe_time_hours", "severe_status"),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def weighted_mean(x: np.ndarray, w: np.ndarray) -> float:
    ok = np.isfinite(x) & np.isfinite(w) & (w > 0)
    return float(np.sum(x[ok] * w[ok]) / np.sum(w[ok])) if ok.any() else np.nan


def weighted_quantile(x: np.ndarray, w: np.ndarray, q: float) -> float:
    ok = np.isfinite(x) & np.isfinite(w) & (w > 0)
    x, w = x[ok], w[ok]
    if not len(x):
        return np.nan
    order = np.argsort(x, kind="mergesort")
    x, w = x[order], w[order]
    cdf = (np.cumsum(w) - .5*w) / np.sum(w)
    return float(np.interp(q, cdf, x, left=x[0], right=x[-1]))


def weighted_prop(x: np.ndarray, w: np.ndarray) -> float:
    return weighted_mean(x.astype(float), w)


def aj_risk(frame: pd.DataFrame, time_col: str, status_col: str, hours: float) -> float:
    t = frame[time_col].to_numpy(float)
    s = frame[status_col].to_numpy(int)
    w = frame.overlap_weight.to_numpy(float)
    order = np.argsort(t, kind="mergesort")
    t, s, w = t[order], s[order], w[order]
    u, starts = np.unique(t, return_index=True)
    risk = np.add.reduceat(w, starts)[::-1].cumsum()[::-1]
    all_events = np.add.reduceat(w*(s != 0), starts)
    target_events = np.add.reduceat(w*(s == 1), starts)
    haz = np.divide(all_events, risk, out=np.zeros_like(all_events), where=risk > 0)
    surv = np.r_[1.0, np.cumprod(1-haz)[:-1]]
    cif = np.cumsum(surv * np.divide(target_events, risk, out=np.zeros_like(target_events), where=risk > 0))
    ii = np.flatnonzero(u <= hours)
    return float(cif[ii[-1]]) if len(ii) else 0.0


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOGS / "R1_02_PLATELET_MONITORING.log", level=logging.INFO, encoding="utf-8", force=True, format="%(asctime)s %(levelname)s %(message)s")
    started = datetime.now(timezone.utc)
    for p in [STEP4, EVENTS, STEP3, ORIGINAL_MONITOR, ORIGINAL_CODE, STEP2_CODE]:
        if not p.is_file():
            raise FileNotFoundError(p)
    cohort = pd.read_parquet(STEP4)
    events = pd.read_parquet(EVENTS)
    if cohort.subject_id.duplicated().any():
        raise RuntimeError("Repeated subject_id in Step4B cohort")
    cohort_ids = set(cohort.subject_id.astype(int))
    events = events.loc[events.subject_id.astype(int).isin(cohort_ids)].copy()
    events["hours"] = pd.to_numeric(events.hours, errors="coerce")
    # Step2 already deduplicated specimen key plus collection time; preserve its record count exactly.
    events = events.loc[events.hours.gt(0) & events.hours.le(168)].copy()
    merge_cols = ["subject_id", "index_drug", "treatment_cefepime", "overlap_weight", "baseline_platelet_available", "baseline_platelet_hours_before_index", "observed_inpatient_hours"]
    data = cohort[merge_cols].copy()
    event_summary = []
    for subject_id, sub in events.groupby("subject_id", sort=False):
        hs = sub.hours.to_numpy(float)
        row = {"subject_id": int(subject_id), "n_0_168h": int(len(sub)), "first_recheck_h": float(np.min(hs)) if len(hs) else np.nan}
        for name, lower, upper in WINDOWS:
            if lower == 0:
                mask = (hs > lower) & (hs <= upper)
            else:
                mask = (hs > lower) & (hs <= upper)
            row[f"n_{name}"] = int(mask.sum())
        for cutoff in [24, 48, 72, 168]:
            row[f"any_by_{cutoff}h"] = int(np.any(hs <= cutoff))
            row[f"n_by_{cutoff}h"] = int(np.sum(hs <= cutoff))
        event_summary.append(row)
    em = pd.DataFrame(event_summary)
    data = data.merge(em, on="subject_id", how="left", validate="one_to_one")
    for col in ["n_0_168h", *[f"n_{w[0]}" for w in WINDOWS], *[f"any_by_{h}h" for h in [24, 48, 72, 168]], *[f"n_by_{h}h" for h in [24, 48, 72, 168]]]:
        data[col] = data[col].fillna(0)
    data["no_followup_platelet"] = data.n_0_168h.eq(0).astype(int)
    data["any_followup_platelet"] = data.n_0_168h.gt(0).astype(int)
    data["monitoring_after24"] = data[["n_24_48h", "n_48_72h", "n_72_168h"]].sum(axis=1).gt(0).astype(int)
    data["observed_days"] = pd.to_numeric(data.observed_inpatient_hours, errors="coerce").clip(lower=0, upper=168) / 24
    data["tests_per_24_observed_hours_recalc"] = data.n_0_168h / data.observed_days.replace(0, np.nan)

    # Per-patient and pooled summaries; no patient-level table is exported.
    summary_rows: list[dict[str, object]] = []
    metric_specs = [
        ("baseline_test_available", "baseline_platelet_available", "binary"),
        ("baseline_hours_before_index", "baseline_platelet_hours_before_index", "continuous"),
        ("observed_inpatient_hours", "observed_inpatient_hours", "continuous"),
        ("observed_followup_days", "observed_days", "continuous"),
        ("tests_per_24_observed_hours", "tests_per_24_observed_hours_recalc", "continuous"),
        ("no_followup_platelet", "no_followup_platelet", "binary"),
        ("any_followup_platelet", "any_followup_platelet", "binary"),
        ("platelet_tests_total_0_168h", "n_0_168h", "continuous"),
    ]
    for name, col, kind in metric_specs:
        for group in GROUPS:
            sub = data.loc[data.index_drug.eq(group)]
            x = pd.to_numeric(sub[col], errors="coerce").to_numpy(float)
            w = sub.overlap_weight.to_numpy(float)
            row: dict[str, object] = {"metric": name, "group": group, "n": int(len(sub)), "missing_n": int(np.isnan(x).sum()), "unweighted_mean_or_proportion": float(np.nanmean(x)) if np.isfinite(x).any() else np.nan, "weighted_mean_or_proportion": weighted_mean(x, w)}
            if kind == "continuous":
                row.update({"unweighted_median": float(np.nanmedian(x)), "weighted_median": weighted_quantile(x, w, .5), "unweighted_p25": float(np.nanquantile(x, .25)), "unweighted_p75": float(np.nanquantile(x, .75)), "weighted_p25": weighted_quantile(x, w, .25), "weighted_p75": weighted_quantile(x, w, .75)})
            summary_rows.append(row)
    # Window counts and at-least-one testing at each horizon.
    for name, lower, upper in WINDOWS:
        col = f"n_{name}"
        any_col = f"any_by_{upper}h" if lower == 0 else None
        for group in GROUPS:
            sub = data.loc[data.index_drug.eq(group)]
            x, w = sub[col].to_numpy(float), sub.overlap_weight.to_numpy(float)
            summary_rows.append({"metric": f"tests_{name}", "group": group, "n": len(sub), "missing_n": 0, "unweighted_mean_or_proportion": float(np.mean(x)), "weighted_mean_or_proportion": weighted_mean(x, w), "unweighted_median": float(np.median(x)), "weighted_median": weighted_quantile(x, w, .5), "unweighted_p25": float(np.quantile(x, .25)), "unweighted_p75": float(np.quantile(x, .75)), "weighted_p25": weighted_quantile(x, w, .25), "weighted_p75": weighted_quantile(x, w, .75)})
    for cutoff in [24, 48, 72, 168]:
        col = f"any_by_{cutoff}h"
        for group in GROUPS:
            sub = data.loc[data.index_drug.eq(group)]
            x, w = sub[col].to_numpy(float), sub.overlap_weight.to_numpy(float)
            summary_rows.append({"metric": f"any_test_by_{cutoff}h", "group": group, "n": len(sub), "missing_n": 0, "unweighted_mean_or_proportion": float(np.mean(x)), "weighted_mean_or_proportion": weighted_prop(x, w)})
    # First recheck time is reported among patients with at least one follow-up draw; selection is explicit.
    has = data.loc[data.any_followup_platelet.eq(1)]
    for group in GROUPS:
        sub = has.loc[has.index_drug.eq(group)]
        x, w = sub.first_recheck_h.to_numpy(float), sub.overlap_weight.to_numpy(float)
        summary_rows.append({"metric": "time_to_first_recheck_hours_among_tested", "group": group, "n": len(sub), "missing_n": int(np.isnan(x).sum()), "unweighted_mean_or_proportion": float(np.nanmean(x)), "weighted_mean_or_proportion": weighted_mean(x, w), "unweighted_median": float(np.nanmedian(x)), "weighted_median": weighted_quantile(x, w, .5), "unweighted_p25": float(np.nanquantile(x, .25)), "unweighted_p75": float(np.nanquantile(x, .75)), "weighted_p25": weighted_quantile(x, w, .25), "weighted_p75": weighted_quantile(x, w, .75)})
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(RESULTS / "R1_02_MONITORING_GROUP_SUMMARIES.csv", index=False, encoding="utf-8-sig")
    # Two-group contrasts: raw and overlap weighted mean/proportion differences; ratios for proportions.
    contrasts = []
    for metric, part in summary.groupby("metric", sort=False):
        lookup = part.set_index("group")
        if not all(g in lookup.index for g in GROUPS):
            continue
        a, b = lookup.loc[GROUPS[0]], lookup.loc[GROUPS[1]]
        for scale, col in [("unweighted", "unweighted_mean_or_proportion"), ("overlap_weighted", "weighted_mean_or_proportion")]:
            av, bv = float(a[col]), float(b[col])
            contrasts.append({"metric": metric, "scale": scale, "cefepime": av, "piptazo": bv, "difference_cefepime_minus_piptazo": av-bv, "ratio_cefepime_over_piptazo": av/bv if bv != 0 else np.nan})
    pd.DataFrame(contrasts).to_csv(RESULTS / "R1_02_MONITORING_GROUP_DIFFERENCES.csv", index=False, encoding="utf-8-sig")

    # Actual-time monitoring rate, pooled across follow-up: tests per 24 observed inpatient hours.
    rate_rows = []
    for group in GROUPS:
        sub = data.loc[data.index_drug.eq(group)]
        w = sub.overlap_weight.to_numpy(float)
        count = sub.n_0_168h.to_numpy(float)
        hours = sub.observed_inpatient_hours.to_numpy(float)
        rate_rows.append({"group": group, "n": len(sub), "total_test_occasions": int(count.sum()), "total_observed_hours": float(hours.sum()), "unweighted_pooled_tests_per_24h": 24*float(count.sum())/float(hours.sum()), "weighted_pooled_tests_per_24h": 24*float(np.sum(w*count))/float(np.sum(w*hours)), "mean_patient_level_unweighted_tests_per_24h": float(sub.tests_per_24_observed_hours_recalc.mean()), "mean_patient_level_weighted_tests_per_24h": weighted_mean(sub.tests_per_24_observed_hours_recalc.to_numpy(float), w)})
    rates = pd.DataFrame(rate_rows)
    rate_diff = {"metric": "pooled_tests_per_24_observed_hours", "unweighted_difference": float(rates.loc[0, "unweighted_pooled_tests_per_24h"]-rates.loc[1, "unweighted_pooled_tests_per_24h"]), "weighted_difference": float(rates.loc[0, "weighted_pooled_tests_per_24h"]-rates.loc[1, "weighted_pooled_tests_per_24h"])}
    rates.to_csv(RESULTS / "R1_02_OBSERVED_TIME_TESTING_RATES.csv", index=False, encoding="utf-8-sig")
    # Validate the Step4B stored monitoring counts against raw Step2 follow-up records.
    checks = []
    column_map = {"n_0_24h": "platelet_test_n_0_24h", "n_24_48h": "platelet_test_n_24_48h", "n_48_72h": "platelet_test_n_48_72h", "n_72_168h": "platelet_test_n_72_168h", "n_0_168h": "platelet_test_n_0_168h"}
    for derived, stored in column_map.items():
        # Cumulative 0-168 count is the sum of the prespecified disjoint bins.
        if derived == "n_0_168h":
            actual = data[[f"n_{w[0]}" for w in WINDOWS]].sum(axis=1).to_numpy(int)
        else:
            actual = data[derived].to_numpy(int)
        saved = cohort[stored].to_numpy(int)
        checks.append({"check": f"recomputed_{derived}_matches_{stored}", "n": len(actual), "mismatch_n": int(np.sum(actual != saved)), "max_abs_difference": int(np.max(np.abs(actual-saved)))})
    checks.append({"check": "recomputed_testing_rate_matches_step4b", "n": len(data), "mismatch_n": int(np.sum(~np.isclose(data.tests_per_24_observed_hours_recalc.to_numpy(float), cohort.platelet_tests_per_24_observed_hours.to_numpy(float), rtol=1e-10, atol=1e-12, equal_nan=True))), "max_abs_difference": float(np.nanmax(np.abs(data.tests_per_24_observed_hours_recalc.to_numpy(float)-cohort.platelet_tests_per_24_observed_hours.to_numpy(float))))})
    followup_missing_n = int((data.n_0_168h == 0).sum())
    checks.extend([
        {"check": "baseline_platelet_test_available", "n": len(data), "mismatch_n": int((cohort.baseline_platelet_available != 1).sum()), "max_abs_difference": np.nan},
        {"check": "distinct_subject_id_cohort", "n": len(data), "mismatch_n": int(cohort.subject_id.duplicated().sum()), "max_abs_difference": np.nan},
        {"check": "event_count_no_followup", "n": len(data), "mismatch_n": int(followup_missing_n != int((cohort.platelet_test_n_0_168h == 0).sum())), "max_abs_difference": abs(followup_missing_n-int((cohort.platelet_test_n_0_168h == 0).sum()))},
    ])
    qa_checks = pd.DataFrame(checks)
    qa_checks.to_csv(RESULTS / "R1_02_MONITORING_QA_CHECKS.csv", index=False, encoding="utf-8-sig")
    if qa_checks.mismatch_n.fillna(0).gt(0).any():
        logging.warning("One or more source monitoring counts did not exactly reproduce.")

    # Exploratory endpoint sensitivity among post-index-tested patients, with fixed Step3 weights.
    sensitivity_rows = []
    day_hours = {3: 72.0, 5: 120.0, 7: 168.0}
    for subset_name, mask in [("any_postindex_test", data.any_followup_platelet.eq(1)), ("test_after24h", data.monitoring_after24.eq(1))]:
        subset_ids = set(data.loc[mask, "subject_id"].astype(int))
        sub_all = cohort.loc[cohort.subject_id.astype(int).isin(subset_ids)].copy()
        for phenotype, (time_col, status_col) in OUTCOME_PREFIX.items():
            for day, horizon in day_hours.items():
                for group in GROUPS:
                    sub = sub_all.loc[sub_all.index_drug.eq(group)]
                    risk = aj_risk(sub, time_col, status_col, horizon)
                    sensitivity_rows.append({"subset": subset_name, "phenotype": phenotype, "day": day, "timepoint_hours": horizon, "group": group, "n": len(sub), "events": int(sub[status_col].eq(1).sum()), "weighted_risk": risk})
    sens = pd.DataFrame(sensitivity_rows)
    diffs = []
    for (subset, phenotype, day), part in sens.groupby(["subset", "phenotype", "day"], sort=False):
        a = part.set_index("group").loc[GROUPS[0]]
        b = part.set_index("group").loc[GROUPS[1]]
        diffs.append({"subset": subset, "phenotype": phenotype, "day": day, "cefepime_n": int(a.n), "piptazo_n": int(b.n), "cefepime_events": int(a.events), "piptazo_events": int(b.events), "cefepime_weighted_risk": a.weighted_risk, "piptazo_weighted_risk": b.weighted_risk, "RD": a.weighted_risk-b.weighted_risk, "RR": a.weighted_risk/b.weighted_risk if b.weighted_risk > 0 else np.nan, "selection_bias_note": "Conditioned on a post-treatment platelet test; selection may depend on treatment, clinical state, discharge, and evolving platelet values."})
    sens.to_csv(RESULTS / "R1_02_MONITORED_PATIENT_SENSITIVITY_BY_GROUP.csv", index=False, encoding="utf-8-sig")
    sensitivity_diff = pd.DataFrame(diffs)
    sensitivity_diff.to_csv(RESULTS / "R1_02_MONITORED_PATIENT_SENSITIVITY_DIFFERENCES.csv", index=False, encoding="utf-8-sig")
    old_monitor = pd.read_csv(ORIGINAL_MONITOR)
    old_primary = old_monitor.loc[old_monitor.definition.eq("monitoring_after24_primary")].copy()
    old_primary = old_primary.rename(columns={
        "cefepime_raw_n": "old_cefepime_n", "piptazo_raw_n": "old_piptazo_n",
        "cefepime_raw_target_events": "old_cefepime_events", "piptazo_raw_target_events": "old_piptazo_events",
        "cefepime_weighted_risk": "old_cefepime_weighted_risk", "piptazo_weighted_risk": "old_piptazo_weighted_risk",
        "risk_difference": "old_RD", "risk_ratio": "old_RR",
    })
    broad_compare = sensitivity_diff.loc[(sensitivity_diff.subset == "test_after24h") & (sensitivity_diff.phenotype == "primary_late")].merge(
        old_primary[["day", "old_cefepime_n", "old_piptazo_n", "old_cefepime_events", "old_piptazo_events", "old_cefepime_weighted_risk", "old_piptazo_weighted_risk", "old_RD", "old_RR"]],
        on="day", how="left", validate="one_to_one"
    )
    broad_compare["n_match"] = broad_compare.cefepime_n.eq(broad_compare.old_cefepime_n) & broad_compare.piptazo_n.eq(broad_compare.old_piptazo_n)
    broad_compare["events_match"] = broad_compare.cefepime_events.eq(broad_compare.old_cefepime_events) & broad_compare.piptazo_events.eq(broad_compare.old_piptazo_events)
    broad_compare["max_abs_risk_RD_RR_difference"] = np.max(np.abs(broad_compare[["cefepime_weighted_risk", "piptazo_weighted_risk", "RD", "RR"]].to_numpy(float)-broad_compare[["old_cefepime_weighted_risk", "old_piptazo_weighted_risk", "old_RD", "old_RR"]].to_numpy(float)), axis=1)
    broad_compare.to_csv(RESULTS / "R1_02_OLD_NEW_MONITORING_SENSITIVITY.csv", index=False, encoding="utf-8-sig")
    old_new_reproduction_pass = bool(broad_compare.n_match.all() and broad_compare.events_match.all() and broad_compare.max_abs_risk_RD_RR_difference.lt(1e-8).all())

    source_rows = []
    for role, path in [("Step4B analysis cohort", STEP4), ("Step2 specimen follow-up events", EVENTS), ("Step3 PS/overlap data", STEP3), ("Original Step4B monitoring sensitivity output", ORIGINAL_MONITOR), ("Original Step4B generator", ORIGINAL_CODE), ("Step2 follow-up event generator", STEP2_CODE)]:
        source_rows.append({"role": role, "path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(source_rows).to_csv(RESULTS / "R1_02_INPUTS.csv", index=False, encoding="utf-8-sig")

    methods = """# R1-02 — Platelet monitoring bias audit

The cohort is the frozen Step4B final set. We joined the Step2 specimen-level platelet follow-up table by subject within the local environment and retained unique platelet collection times. Follow-up tests were counted from >0 through 168 hours, using disjoint windows (0–24, >24–48, >48–72, >72–168 hours) and cumulative cutoffs at 24, 48, 72, and 168 hours. Baseline availability and time before index use the frozen Step4B selected baseline platelet record. First-recheck time is summarized among patients with an observed post-index test, with the restricted denominator stated.

Group summaries are unweighted and overlap-weighted using the archived Step3 weights. We report mean/median test counts, proportions with any test, no-follow-up proportions, first-recheck times, and test frequency per 24 hours actually observed in the inpatient record. Pooled frequency is calculated as total weighted test occasions divided by total weighted observed hours; a patient-level rate is also summarized. Observation time is the archived Step4B `observed_inpatient_hours` (capped at 168 hours).

The stored Step4B counts are re-derived from Step2 events as a QA check. The exploratory endpoint analysis is restricted to any post-index platelet test or (separately) a test after 24 hours, applies fixed overlap weights, and reports Day 3, 5, and 7 weighted competing-risk CIFs for all four requested phenotypes. Because test availability occurs after treatment initiation and can be affected by clinical course and discharge, conditioning on this group can introduce selection bias; it is supportive only and is not a causal correction for monitoring.

The test-after-24-hour subset is re-estimated for the original primary-late endpoint (platelet <100 with the original 24-hour early-event competing state) and compared at Days 3, 5, and 7 with the archived Step4B monitoring sensitivity output. The broad any-time outcome remains a distinct exploratory endpoint. Both arm sizes, target-event counts, and point estimates are checked; this is a source-reproduction check, not a separate confirmatory analysis.
"""
    (RESULTS / "R1_02_METHODS.md").write_text(methods, encoding="utf-8")
    qa = {
        "item": "R1-02", "status": "COMPLETED" if not qa_checks.mismatch_n.fillna(0).gt(0).any() and old_new_reproduction_pass else "COMPLETED_WITH_QA_DIFFERENCES",
        "n": int(len(data)), "baseline_tests_available_n": int((cohort.baseline_platelet_available == 1).sum()), "no_followup_n": followup_missing_n,
        "any_postindex_test_n": int(data.any_followup_platelet.sum()), "test_after24_n": int(data.monitoring_after24.sum()),
        "recomputed_count_mismatches": int(qa_checks.mismatch_n.fillna(0).sum()), "event_rows_after_filter": int(len(events)),
        "old_monitoring_endpoint_reproduction_pass": old_new_reproduction_pass,
        "events_with_duplicate_subject_time_before_dedup": int(pd.read_parquet(EVENTS).loc[lambda x: x.subject_id.astype(int).isin(cohort_ids) & pd.to_numeric(x.hours, errors="coerce").gt(0) & pd.to_numeric(x.hours, errors="coerce").le(168)].duplicated(["subject_id", "charttime"]).sum()),
        "pooled_testing_rate_difference": rate_diff,
        "selection_bias_note": "Endpoint sensitivity among tested patients is conditioned on a post-treatment event and is exploratory.",
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    (RESULTS / "R1_02_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    (RESULTS / "R1_02_QA.md").write_text("# R1-02 QA\n\n"+f"- Status: {qa['status']}\n- Step4B N: {qa['n']}; baseline sample available: {qa['baseline_tests_available_n']}; no post-index test through 168h: {qa['no_followup_n']}; any post-index test: {qa['any_postindex_test_n']}; test after 24h: {qa['test_after24_n']}.\n- Recomputed Step4B count mismatch total: {qa['recomputed_count_mismatches']}.\n- Like-for-like archived 24h monitoring primary endpoint reproduction: {'PASS' if old_new_reproduction_pass else 'CHECK DIFFERENCES'}.\n- Endpoint sensitivity is post-treatment conditioned and exploratory.\n", encoding="utf-8")
    logging.info("R1-02 completed at %s", datetime.now(timezone.utc).isoformat())
    print(json.dumps({"item": "R1-02", "status": qa["status"], "n": qa["n"], "no_followup": qa["no_followup_n"], "count_mismatches": qa["recomputed_count_mismatches"], "rate_difference": rate_diff}, ensure_ascii=False))


if __name__ == "__main__":
    main()
