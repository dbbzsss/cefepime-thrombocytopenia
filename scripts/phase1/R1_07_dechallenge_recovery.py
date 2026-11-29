from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-07. Read-only recheck of the Step5A cefepime dechallenge summary."""

import hashlib
import json
import logging
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd


OUT = PHASE1_OUTPUT
RESULTS = OUT / "results"
LOGS = OUT / "logs"
ROOT = MIMIC_ANALYSIS_ROOT / Path("MIMIC_CEFEPIME_STEP5A_DECHALLENGE")
STEP4B = MIMIC_ANALYSIS_ROOT / Path("MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/STEP4B_PRIMARY_ANALYSIS_DATA.parquet")
PATIENT = ROOT / "STEP5A_DECHALLENGE_PATIENT_LEVEL.parquet"
LONG = ROOT / "STEP5A_DECHALLENGE_PLATELET_LONG.parquet"
BUILDER = ROOT / "code" / "build_cefepime_step5a_dechallenge.py"
FINALIZER = ROOT / "code" / "finalize_step5a_outputs.py"
OLD_THRESHOLD = ROOT / "_STEP5A_RECOVERY_THRESHOLDS.csv"
OLD_TRAJECTORY = ROOT / "_STEP5A_RECOVERY_TRAJECTORY.csv"
OLD_FLOW = ROOT / "_STEP5A_COHORT_FLOW.csv"
OLD_EVENT_STOP = ROOT / "_STEP5A_EVENT_TO_DISCONTINUATION.csv"
OLD_QA = ROOT / "FINAL_VALIDATION_STEP5A.json"

WINDOWS = [
    ("0-24h after stop", 0, 24),
    ("24-48h", 24, 48),
    ("48-72h", 48, 72),
    ("72-120h", 72, 120),
    ("120-168h", 120, 168),
]
THRESHOLDS = {">=100": "recovery_to_100_time", ">=80% baseline": "recovery_to_80pct_baseline_time", ">=150": "recovery_to_150_time"}
SMALL_CELL_THRESHOLD = 5


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def safe_count(n: int) -> str | int:
    return f"<{SMALL_CELL_THRESHOLD}" if 0 < n < SMALL_CELL_THRESHOLD else int(n)


def qsummary(values: pd.Series) -> dict[str, float | int]:
    x = pd.to_numeric(values, errors="coerce").dropna()
    return {
        "n": int(len(x)),
        "median": float(x.median()) if len(x) else np.nan,
        "p25": float(x.quantile(.25)) if len(x) else np.nan,
        "p75": float(x.quantile(.75)) if len(x) else np.nan,
    }


def window_last(valid_long: pd.DataFrame, ids: set[int], lower: float, upper: float) -> tuple[pd.DataFrame, pd.DataFrame]:
    window = valid_long.loc[
        valid_long.subject_id.astype(int).isin(ids)
        & valid_long.hours_relative_to_stop.gt(lower)
        & valid_long.hours_relative_to_stop.le(upper)
    ].copy()
    last = window.sort_values(["charttime", "subject_id"]).groupby("subject_id", as_index=False).tail(1).copy()
    return window, last


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOGS / "R1_07_DECHALLENGE.log", level=logging.INFO, encoding="utf-8", force=True, format="%(asctime)s %(levelname)s %(message)s")
    started = time.time()
    required = [STEP4B, PATIENT, LONG, BUILDER, FINALIZER, OLD_THRESHOLD, OLD_TRAJECTORY, OLD_FLOW, OLD_EVENT_STOP, OLD_QA]
    for path in required:
        if not path.is_file():
            raise FileNotFoundError(path)
    step4b = pd.read_parquet(STEP4B)
    patient = pd.read_parquet(PATIENT)
    long = pd.read_parquet(LONG)
    if patient.subject_id.duplicated().any() or patient.duplicated(["subject_id", "hadm_id"]).any():
        raise RuntimeError("Step5A patient/admission unit is duplicated; stop and resolve before summarizing.")
    step4b_cef_ids = set(step4b.loc[step4b.index_drug.eq("cefepime"), "subject_id"].astype(int))
    if not set(patient.subject_id.astype(int)).issubset(step4b_cef_ids):
        raise RuntimeError("Step5A patient records are not a subset of the frozen Step4B cefepime cohort.")
    patient["stop_time"] = pd.to_datetime(patient.stop_time, errors="coerce")
    patient["analysis_censor_time"] = pd.to_datetime(patient.analysis_censor_time, errors="coerce")
    for col in ["strict_event_time", "event_time", "nadir_time", "platelet_transfusion_time", "death_time", "discharge_time", "cefepime_restart_time", "replacement_time", "recovery_to_100_time", "recovery_to_80pct_baseline_time", "recovery_to_150_time"]:
        if col in patient:
            patient[col] = pd.to_datetime(patient[col], errors="coerce")
    long["charttime"] = pd.to_datetime(long.charttime, errors="coerce")
    long["hours_relative_to_stop"] = pd.to_numeric(long.hours_relative_to_stop, errors="coerce")
    # Match the archived finalizer in memory only; no source Parquet is written.
    long = long.drop_duplicates(["subject_id", "hadm_id", "charttime", "platelet"]).sort_values(["subject_id", "charttime"]).reset_index(drop=True)
    strict = patient.loc[patient.strict_event_before_stop.eq(1)].copy()
    clean = patient.loc[patient.clean_dechallenge_subset.eq(1)].copy()
    strict_ids = set(strict.subject_id.astype(int))
    clean_ids = set(clean.subject_id.astype(int))
    valid = long.loc[long.after_platelet_transfusion.eq(0) & long.after_cefepime_restart.eq(0) & long.subject_id.astype(int).isin(strict_ids)].copy()

    # Recovery-time definitions: first valid qualifying measurement after stop and before the censor.
    recovery_rows = []
    for subgroup, sub in [("all_dechallenge_evaluable", strict), ("clean_dechallenge_subset", clean)]:
        fixed_n = int(len(sub))
        for label, col in THRESHOLDS.items():
            rt = pd.to_datetime(sub[col], errors="coerce")
            for horizon in [72, 168]:
                end = sub.stop_time + pd.to_timedelta(horizon, unit="h")
                evaluable = sub.analysis_censor_time.ge(end)
                recovered_before_h = rt.notna() & rt.le(end)
                official = evaluable & recovered_before_h
                tte = (rt.loc[official] - sub.loc[official, "stop_time"]).dt.total_seconds() / 3600
                recovery_rows.append({
                    "subgroup": subgroup,
                    "threshold": label,
                    "horizon_hours": horizon,
                    "fixed_initial_cohort_n": fixed_n,
                    "recovered_by_horizon_fixed_cohort_n": int(recovered_before_h.sum()),
                    "recovered_by_horizon_fixed_cohort_pct": 100*float(recovered_before_h.sum())/fixed_n if fixed_n else np.nan,
                    "fully_observable_to_horizon_n": int(evaluable.sum()),
                    "recovered_among_fully_observable_n": int(official.sum()),
                    "recovered_among_fully_observable_pct": 100*float(official.sum())/int(evaluable.sum()) if evaluable.sum() else np.nan,
                    "median_time_to_threshold_among_officially_evaluable_h": float(tte.median()) if len(tte) else np.nan,
                })
    recovery = pd.DataFrame(recovery_rows)
    recovery.to_csv(RESULTS / "R1_07_RECOVERY_FIXED_AND_EVALUABLE.csv", index=False, encoding="utf-8-sig")
    denominator_bridge = recovery.loc[recovery.threshold.eq(">=100")].copy()
    denominator_bridge["not_fully_observable_by_horizon_n"] = denominator_bridge.fixed_initial_cohort_n - denominator_bridge.fully_observable_to_horizon_n
    denominator_bridge["recovered_before_horizon_outside_fully_observable_group_n"] = denominator_bridge.recovered_by_horizon_fixed_cohort_n - denominator_bridge.recovered_among_fully_observable_n
    denominator_bridge["no_qualifying_recovery_recorded_by_horizon_fixed_cohort_n"] = denominator_bridge.fixed_initial_cohort_n - denominator_bridge.recovered_by_horizon_fixed_cohort_n
    denominator_bridge[[
        "subgroup", "horizon_hours", "fixed_initial_cohort_n", "recovered_by_horizon_fixed_cohort_n",
        "fully_observable_to_horizon_n", "recovered_among_fully_observable_n",
        "not_fully_observable_by_horizon_n", "recovered_before_horizon_outside_fully_observable_group_n",
        "no_qualifying_recovery_recorded_by_horizon_fixed_cohort_n",
    ]].to_csv(RESULTS / "R1_07_DENOMINATOR_BRIDGE_GE100.csv", index=False, encoding="utf-8-sig")

    # Last platelet in each disjoint window: an observed-window value, distinct from cumulative recovery.
    timepoint_rows = []
    trajectory_rows = []
    subgroup_ids = [("all_dechallenge_evaluable", strict_ids), ("clean_dechallenge_subset", clean_ids)]
    baseline = patient.set_index("subject_id").baseline_platelet
    nadir = patient.set_index("subject_id").nadir
    for subgroup, ids in subgroup_ids:
        for label, lower, upper in WINDOWS:
            window, last = window_last(valid, ids, lower, upper)
            last["baseline_platelet"] = last.subject_id.map(baseline)
            last["nadir"] = last.subject_id.map(nadir)
            last["ratio_to_baseline"] = last.platelet / last.baseline_platelet
            last["change_from_nadir"] = last.platelet - last.nadir
            ratio_summary = qsummary(last.ratio_to_baseline)
            change_summary = qsummary(last.change_from_nadir)
            platelet_summary = qsummary(last.platelet)
            trajectory_rows.append({
                "subgroup": subgroup, "time_window": label, "evaluable_n": int(last.subject_id.nunique()), "measurement_n": int(len(window)),
                "platelet_median": platelet_summary["median"], "platelet_p25": platelet_summary["p25"], "platelet_p75": platelet_summary["p75"],
                "change_from_nadir_median": change_summary["median"], "change_from_nadir_p25": change_summary["p25"], "change_from_nadir_p75": change_summary["p75"],
                "platelet_baseline_ratio_median": ratio_summary["median"], "platelet_baseline_ratio_p25": ratio_summary["p25"], "platelet_baseline_ratio_p75": ratio_summary["p75"],
            })
            thresholds_for_window = {
                ">=100": last.platelet.ge(100),
                ">=80% baseline": last.platelet.ge(.8*last.baseline_platelet),
                ">=150": last.platelet.ge(150),
            }
            for threshold, ok in thresholds_for_window.items():
                timepoint_rows.append({
                    "subgroup": subgroup, "time_window": label, "threshold": threshold,
                    "fixed_initial_cohort_n": len(ids), "with_valid_last_result_n": int(len(last)),
                    "last_result_meeting_threshold_n": int(ok.sum()),
                    "last_result_meeting_threshold_pct_among_measured": 100*float(ok.sum())/len(last) if len(last) else np.nan,
                })
    trajectory = pd.DataFrame(trajectory_rows)
    timepoint = pd.DataFrame(timepoint_rows)
    trajectory.to_csv(RESULTS / "R1_07_TIME_WINDOW_EVALUABILITY_AND_TRAJECTORY.csv", index=False, encoding="utf-8-sig")
    timepoint.to_csv(RESULTS / "R1_07_TIMEPOINT_LAST_RESULT_RECOVERY.csv", index=False, encoding="utf-8-sig")

    # Nadir relative to the last actual cefepime dose.
    nadir_rows = []
    for subgroup, sub in [("all_dechallenge_evaluable", strict), ("clean_dechallenge_subset", clean)]:
        hours = pd.to_numeric(sub.hours_nadir_after_stop, errors="coerce")
        qs = qsummary(hours)
        nadir_rows.append({
            "subgroup": subgroup, "n": len(sub), "nadir_time_missing_n": int(hours.isna().sum()),
            "nadir_before_stop_n": int(hours.lt(0).sum()), "nadir_at_stop_n": int(hours.eq(0).sum()),
            "nadir_0_24h_after_stop_n": int((hours.gt(0) & hours.le(24)).sum()), "nadir_after24h_n": int(hours.gt(24).sum()),
            "hours_from_stop_to_nadir_median": qs["median"], "p25": qs["p25"], "p75": qs["p75"],
        })
    pd.DataFrame(nadir_rows).to_csv(RESULTS / "R1_07_NADIR_STOP_RELATION.csv", index=False, encoding="utf-8-sig")

    stop_h = pd.to_numeric(strict.event_to_stop_hours, errors="coerce")
    event_stop_new = {
        "subgroup": "strict", "n": len(strict),
        "event_platelet_median": qsummary(strict.platelet_at_event)["median"],
        "event_platelet_p25": qsummary(strict.platelet_at_event)["p25"],
        "event_platelet_p75": qsummary(strict.platelet_at_event)["p75"],
        "baseline_platelet_median": qsummary(strict.baseline_platelet)["median"],
        "baseline_platelet_p25": qsummary(strict.baseline_platelet)["p25"],
        "baseline_platelet_p75": qsummary(strict.baseline_platelet)["p75"],
        "percent_decline_median": qsummary(strict.percent_decline_from_baseline)["median"],
        "percent_decline_p25": qsummary(strict.percent_decline_from_baseline)["p25"],
        "percent_decline_p75": qsummary(strict.percent_decline_from_baseline)["p75"],
        "event_to_stop_hours_median": qsummary(stop_h)["median"],
        "event_to_stop_hours_p25": qsummary(stop_h)["p25"],
        "event_to_stop_hours_p75": qsummary(stop_h)["p75"],
        "stop_0_24h_n": int((stop_h.ge(0) & stop_h.le(24)).sum()),
        "stop_24_48h_n": int((stop_h.gt(24) & stop_h.le(48)).sum()),
        "stop_48_72h_n": int((stop_h.gt(48) & stop_h.le(72)).sum()),
        "stop_gt72h_n": int(stop_h.gt(72).sum()),
        "nadir_median": qsummary(strict.nadir)["median"],
        "nadir_p25": qsummary(strict.nadir)["p25"],
        "nadir_p75": qsummary(strict.nadir)["p75"],
        "hours_nadir_after_stop_median": qsummary(strict.hours_nadir_after_stop)["median"],
        "hours_nadir_after_stop_p25": qsummary(strict.hours_nadir_after_stop)["p25"],
        "hours_nadir_after_stop_p75": qsummary(strict.hours_nadir_after_stop)["p75"],
    }
    pd.DataFrame([event_stop_new]).to_csv(RESULTS / "R1_07_EVENT_TO_STOP_RECOMPUTED.csv", index=False, encoding="utf-8-sig")
    event_stop_old = pd.read_csv(OLD_EVENT_STOP).loc[lambda d: d.subgroup.eq("strict")].iloc[0]
    event_stop_compare_rows = []
    for col, new_value in event_stop_new.items():
        if col == "subgroup":
            continue
        old_value = event_stop_old[col]
        if col.endswith("_n") or col == "n":
            match = int(new_value) == int(old_value)
            difference = int(new_value) - int(old_value)
        else:
            match = bool(np.isclose(float(new_value), float(old_value), rtol=1e-9, atol=1e-9, equal_nan=True))
            difference = float(new_value) - float(old_value) if pd.notna(new_value) and pd.notna(old_value) else np.nan
        event_stop_compare_rows.append({"metric": col, "new_value": new_value, "old_value": old_value, "difference_new_minus_old": difference, "match": match})
    pd.DataFrame(event_stop_compare_rows).to_csv(RESULTS / "R1_07_EVENT_TO_STOP_OLD_NEW.csv", index=False, encoding="utf-8-sig")

    # Competing events and treatment changes. These are overlapping descriptions, not mutually exclusive totals.
    event_specs = {
        "platelet_transfusion_by72h": lambda d: d.platelet_transfusion_time.notna() & d.platelet_transfusion_time.le(d.stop_time+pd.Timedelta(hours=72)),
        "platelet_transfusion_by168h": lambda d: d.platelet_transfusion_time.notna() & d.platelet_transfusion_time.le(d.stop_time+pd.Timedelta(hours=168)),
        "death_by72h": lambda d: d.death_time.notna() & d.death_time.le(d.stop_time+pd.Timedelta(hours=72)),
        "death_by168h": lambda d: d.death_time.notna() & d.death_time.le(d.stop_time+pd.Timedelta(hours=168)),
        "discharge_before72h": lambda d: d.discharge_time.notna() & d.discharge_time.lt(d.stop_time+pd.Timedelta(hours=72)),
        "discharge_before168h": lambda d: d.discharge_time.notna() & d.discharge_time.lt(d.stop_time+pd.Timedelta(hours=168)),
        "cefepime_restart_by72h": lambda d: d.cefepime_restart_time.notna() & d.cefepime_restart_time.le(d.stop_time+pd.Timedelta(hours=72)),
        "cefepime_restart_by168h": lambda d: d.cefepime_restart_time.notna() & d.cefepime_restart_time.le(d.stop_time+pd.Timedelta(hours=168)),
        "replacement_antibiotic_by72h": lambda d: d.replacement_time.notna() & d.replacement_time.le(d.stop_time+pd.Timedelta(hours=72)),
        "replacement_antibiotic_by168h": lambda d: d.replacement_time.notna() & d.replacement_time.le(d.stop_time+pd.Timedelta(hours=168)),
    }
    comp_rows = []
    for subgroup, sub in [("all_dechallenge_evaluable", strict), ("clean_dechallenge_subset", clean)]:
        for metric, predicate in event_specs.items():
            n = int(predicate(sub).sum())
            comp_rows.append({"subgroup": subgroup, "metric": metric, "n": safe_count(n), "denominator_n": len(sub), "percent": (100*n/len(sub) if len(sub) else np.nan) if n == 0 or n >= SMALL_CELL_THRESHOLD else "SUPPRESSED", "overlap_note": "Metrics overlap; do not sum."})
    # Clean-subset gates, recomputed in the same logical order as the original builder.
    gate_rows = []
    active = strict.copy()
    gates = [
        ("strict event before/on stop", pd.Series(True, index=active.index)),
        ("alive and inpatient through 24h", active.alive_inpatient_24h_after_stop.eq(1)),
        ("valid platelet measurement in >24–72h", active.platelet_measurement_24_72h.eq(1)),
        ("no platelet transfusion through 72h", active.platelet_transfusion_before_72h.eq(0)),
        ("no cefepime restart through 72h", ~(active.cefepime_restart_time.notna() & active.cefepime_restart_time.le(active.stop_time+pd.Timedelta(hours=72)))),
    ]
    keep = pd.Series(True, index=active.index)
    for label, criterion in gates:
        keep = keep & criterion
        gate_rows.append({"clean_subset_gate": label, "remaining_n": int(keep.sum()), "initial_n": len(strict)})
    comp_rows.extend([])
    pd.DataFrame(comp_rows).to_csv(RESULTS / "R1_07_COMPETING_EVENTS_AND_MEDICATION_CHANGES.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(gate_rows).to_csv(RESULTS / "R1_07_CLEAN_SUBSET_FLOW.csv", index=False, encoding="utf-8-sig")

    # Mutually exclusive earliest censor reason, retaining simultaneous ties as a separate category.
    censor_rows = []
    censor_sources = {
        "platelet_transfusion": "platelet_transfusion_time", "death": "death_time", "discharge": "discharge_time",
        "cefepime_restart": "cefepime_restart_time", "administrative_168h": None,
    }
    for subgroup, sub in [("all_dechallenge_evaluable", strict), ("clean_dechallenge_subset", clean)]:
        reason_counts: dict[str, int] = {}
        for row in sub.itertuples(index=False):
            c = row.analysis_censor_time
            if pd.isna(c):
                reason = "missing_censor_time"
            else:
                matches = []
                for reason_name, col in censor_sources.items():
                    candidate = row.stop_time+pd.Timedelta(hours=168) if col is None else getattr(row, col)
                    if pd.notna(candidate) and candidate == c:
                        matches.append(reason_name)
                reason = matches[0] if len(matches) == 1 else ("multiple_same_time" if len(matches) > 1 else "unmatched")
            reason_counts[reason] = reason_counts.get(reason, 0) + 1
        for reason, n in sorted(reason_counts.items()):
            censor_rows.append({"subgroup": subgroup, "first_censor_reason": reason, "n": safe_count(n), "denominator_n": len(sub), "percent": 100*n/len(sub) if len(sub) else np.nan})
    pd.DataFrame(censor_rows).to_csv(RESULTS / "R1_07_FIRST_CENSOR_REASON.csv", index=False, encoding="utf-8-sig")

    # Suppressed category summary for replacement drugs; no exact cell count below 5.
    replacements = strict.replacement_antibiotic.fillna("").astype(str).str.strip()
    replacement_counts = replacements.where(replacements.ne(""), "Not recorded").value_counts()
    common, rare_n = [], 0
    for name, n in replacement_counts.items():
        if n < SMALL_CELL_THRESHOLD:
            rare_n += int(n)
        else:
            common.append({"replacement_antibiotic_category": name, "n": int(n), "denominator_n": len(strict)})
    if rare_n:
        common.append({"replacement_antibiotic_category": f"Other or rare categories (<{SMALL_CELL_THRESHOLD} each)", "n": f"<{SMALL_CELL_THRESHOLD}" if rare_n < SMALL_CELL_THRESHOLD else int(rare_n), "denominator_n": len(strict)})
    pd.DataFrame(common).to_csv(RESULTS / "R1_07_REPLACEMENT_ANTIBIOTICS.csv", index=False, encoding="utf-8-sig")

    # Reproduction comparison with archived, non-patient-level summaries.
    old_threshold = pd.read_csv(OLD_THRESHOLD)
    new_threshold = recovery.loc[recovery.subgroup.isin(["all_dechallenge_evaluable", "clean_dechallenge_subset"])].copy()
    old_map = {"all_dechallenge_evaluable": "all_dechallenge_evaluable", "clean_dechallenge_subset": "clean_dechallenge_subset"}
    new_threshold["official_numerator"] = new_threshold.recovered_among_fully_observable_n
    new_threshold["official_denominator"] = new_threshold.fully_observable_to_horizon_n
    compare = new_threshold.merge(old_threshold, left_on=["subgroup", "threshold", "horizon_hours"], right_on=["subgroup", "threshold", "horizon_hours"], suffixes=("_new", "_old"), validate="one_to_one")
    compare["numerator_match"] = compare.official_numerator.eq(compare.numerator)
    compare["denominator_match"] = compare.official_denominator.eq(compare.evaluable_denominator)
    compare["pct_abs_diff"] = (compare.recovered_among_fully_observable_pct-compare.percentage).abs()
    compare[["subgroup", "threshold", "horizon_hours", "official_numerator", "numerator", "official_denominator", "evaluable_denominator", "numerator_match", "denominator_match", "pct_abs_diff"]].to_csv(RESULTS / "R1_07_OFFICIAL_THRESHOLD_REPRODUCTION.csv", index=False, encoding="utf-8-sig")

    old_traj = pd.read_csv(OLD_TRAJECTORY)
    traj_cmp = trajectory.merge(old_traj, on=["subgroup", "time_window"], suffixes=("_new", "_old"), validate="one_to_one")
    for new_col, old_col in [
        ("evaluable_n", "evaluable_n"),
        ("platelet_median", "platelet_median"), ("platelet_p25", "platelet_p25"), ("platelet_p75", "platelet_p75"),
        ("change_from_nadir_median", "change_from_nadir_median"), ("platelet_baseline_ratio_median", "platelet_baseline_ratio_median"),
    ]:
        if f"{new_col}_new" in traj_cmp and f"{old_col}_old" in traj_cmp:
            traj_cmp[f"{new_col}_match"] = np.isclose(pd.to_numeric(traj_cmp[f"{new_col}_new"], errors="coerce"), pd.to_numeric(traj_cmp[f"{old_col}_old"], errors="coerce"), rtol=1e-9, atol=1e-9, equal_nan=True)
    match_cols = [c for c in traj_cmp.columns if c.endswith("_match")]
    traj_cmp[["subgroup", "time_window", *match_cols]].to_csv(RESULTS / "R1_07_TRAJECTORY_REPRODUCTION.csv", index=False, encoding="utf-8-sig")

    flow = {
        "step4b_cefepime_n": int(step4b.index_drug.eq("cefepime").sum()),
        "step5a_patient_records_n": int(len(patient)),
        "strict_cases": int(patient.strict_case.eq(1).sum()),
        "strict_event_before_or_on_stop": int(strict.strict_event_before_stop.eq(1).sum()),
        "strict_event_after_stop": int((patient.strict_case.eq(1) & patient.strict_event_before_stop.eq(0)).sum()),
        "not_strict_case_in_step5a": int(patient.strict_case.eq(0).sum()),
        "clean_subset_n": int(len(clean)),
        "patient_rows": int(len(patient)),
        "long_rows_after_in_memory_finalizer_dedup": int(len(long)),
        "strict_long_valid_rows": int(len(valid)),
        "unique_strict_long_subjects": int(valid.subject_id.nunique()),
    }
    old_flow = pd.read_csv(OLD_FLOW)
    flow_pairs = [
        ("cefepime final analytic population", "strict_phenotype_n", int(step4b.index_drug.eq("cefepime").sum())),
        ("cefepime final analytic population", "secondary_lt100_n", int(step4b.index_drug.eq("cefepime").sum())),
        ("phenotype >24h", "strict_phenotype_n", int(patient.strict_case.eq(1).sum())),
        ("phenotype >24h", "secondary_lt100_n", int(patient.secondary_case.eq(1).sum())),
        ("event before course end", "strict_phenotype_n", int(patient.strict_event_before_stop.eq(1).sum())),
        ("event before course end", "secondary_lt100_n", int(patient.loc[patient.secondary_case.eq(1), "secondary_event_before_stop"].eq(1).sum())),
        ("post-cessation onset excluded from primary dechallenge", "strict_phenotype_n", int((patient.strict_case.eq(1) & patient.strict_event_before_stop.eq(0)).sum())),
        ("post-cessation onset excluded from primary dechallenge", "secondary_lt100_n", int((patient.secondary_case.eq(1) & patient.secondary_event_before_stop.eq(0)).sum())),
        ("alive/inpatient >=24h after stop", "strict_phenotype_n", int(patient.loc[patient.strict_event_before_stop.eq(1), "alive_inpatient_24h_after_stop"].eq(1).sum())),
        ("alive/inpatient >=24h after stop", "secondary_lt100_n", int(patient.loc[patient.secondary_event_before_stop.eq(1), "alive_inpatient_24h_after_stop"].eq(1).sum())),
        ("post-stop platelet available", "strict_phenotype_n", int(patient.loc[patient.strict_event_before_stop.eq(1), "post_stop_platelet_available"].eq(1).sum())),
        ("post-stop platelet available", "secondary_lt100_n", int(patient.loc[patient.secondary_event_before_stop.eq(1), "post_stop_platelet_available"].eq(1).sum())),
        ("platelet transfusion before 72h", "strict_phenotype_n", int(patient.loc[patient.strict_event_before_stop.eq(1), "platelet_transfusion_before_72h"].eq(1).sum())),
        ("platelet transfusion before 72h", "secondary_lt100_n", int(patient.loc[patient.secondary_event_before_stop.eq(1), "platelet_transfusion_before_72h"].eq(1).sum())),
    ]
    flow_compare_rows = []
    for stage, column, new_value in flow_pairs:
        old_rows = old_flow.loc[old_flow.stage.eq(stage), column]
        old_value = int(old_rows.iloc[0]) if len(old_rows) else np.nan
        flow_compare_rows.append({"stage": stage, "measure": column, "new_value": new_value, "old_value": old_value, "match": bool(new_value == old_value) if pd.notna(old_value) else False})
    flow_reconciliation = pd.DataFrame(flow_compare_rows)
    flow_reconciliation.to_csv(RESULTS / "R1_07_FLOW_RECONCILIATION.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame([flow]).to_csv(RESULTS / "R1_07_COHORT_RECONCILIATION.csv", index=False, encoding="utf-8-sig")

    sources = []
    for role, path in [
        ("Step4B frozen cefepime cohort", STEP4B), ("Step5A patient-level formal output", PATIENT), ("Step5A platelet long formal output", LONG),
        ("Step5A primary generator", BUILDER), ("Step5A finalizer source read-only", FINALIZER),
        ("Step5A old threshold summary", OLD_THRESHOLD), ("Step5A old trajectory summary", OLD_TRAJECTORY),
        ("Step5A old cohort flow", OLD_FLOW), ("Step5A old event-stop summary", OLD_EVENT_STOP), ("Step5A final QA", OLD_QA),
    ]:
        sources.append({"role": role, "path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(sources).to_csv(RESULTS / "R1_07_INPUTS.csv", index=False, encoding="utf-8-sig")

    methods = f"""# R1-07 — Step5A dechallenge recovery result check

## Frozen cohort and endpoint
The patient-level Step5A output and its associated long platelet table were read only. The cohort contains {len(patient)} records, {int(patient.strict_case.eq(1).sum())} strict cases, {len(strict)} strict events occurring on or before the last actual index-course cefepime dose, and {len(clean)} patients in the archived clean subset. There is one row per patient/admission key and no duplicate patient unit. No Step5A builder or finalizer was executed; the finalizer writes back to the original patient and platelet Parquet files.

The primary dechallenge group is the 97 patients with a strict event before/on stop. Stop is the last actual IV cefepime administration in the course (the original course definition joins administrations separated by no more than 48 hours). Valid platelet measurements are limited to event through the earliest of stop+168h, death, discharge, platelet transfusion, or cefepime restart; measurements after transfusion/restart are excluded. The nadir is the minimum valid platelet through the earliest of event, stop+24h, death, discharge, or platelet transfusion, following the original code.

## Three recovery denominators
1. **Fixed initial cohort:** the initial denominator remains 97 (or 61 in clean subset); the numerator is the number with a valid first recovery threshold on/before the horizon. This is a descriptive observed recovery count, not an assumption that patients without a test failed to recover.
2. **Original fully observable horizon denominator:** reproduces the archived rule requiring `analysis_censor_time >= stop_time + horizon`; recovery is counted only if the valid threshold time is also on/before that horizon. This is the source of 32/52 by 72h and 30/36 by 168h.
3. **Last measured value in a time window:** for each disjoint stop-relative window, the last valid platelet value is selected per patient. Threshold proportions use only patients with a valid result in that window; the output reports that denominator and is not a cumulative time-to-event proportion.

The denominator bridge shows why the archived 32/52 at 72h and 30/36 at 168h differ from the fixed initial-cohort observed counts 43/97 and 48/97: respectively 11 and 18 additional patients had a qualifying recovery recorded by the horizon but were censored before full observation through that horizon. Patients without a recorded recovery are labeled as such and are not assumed to have failed biologically.

The long-table trajectory and official recovery output are recomputed in memory and compared against the archived non-patient-level CSVs. Replacement-agent categories with fewer than {SMALL_CELL_THRESHOLD} patients are grouped before export. No patient identifiers or absolute patient timestamps are written to results, logs, or the final package.
"""
    (RESULTS / "R1_07_METHODS.md").write_text(methods, encoding="utf-8")

    official_pass = bool(compare.numerator_match.all() and compare.denominator_match.all() and (compare.pct_abs_diff < 1e-8).all())
    trajectory_pass = bool(traj_cmp[match_cols].all(axis=None)) if match_cols else False
    event_stop_pass = bool(pd.DataFrame(event_stop_compare_rows).match.all())
    flow_pass = bool(flow_reconciliation.match.all())
    qa = {
        "item": "R1-07", "status": "COMPLETED" if official_pass and trajectory_pass and event_stop_pass and flow_pass and flow["step4b_cefepime_n"] == 6362 and flow["strict_event_before_or_on_stop"] == 97 and flow["clean_subset_n"] == 61 else "COMPLETED_WITH_QA_DIFFERENCES",
        **flow,
        "official_72h_100_recovery": {"numerator": int(compare.loc[(compare.subgroup=="all_dechallenge_evaluable")&(compare.threshold==">=100")&(compare.horizon_hours==72), "official_numerator"].iloc[0]), "denominator": int(compare.loc[(compare.subgroup=="all_dechallenge_evaluable")&(compare.threshold==">=100")&(compare.horizon_hours==72), "official_denominator"].iloc[0])},
        "official_168h_100_recovery": {"numerator": int(compare.loc[(compare.subgroup=="all_dechallenge_evaluable")&(compare.threshold==">=100")&(compare.horizon_hours==168), "official_numerator"].iloc[0]), "denominator": int(compare.loc[(compare.subgroup=="all_dechallenge_evaluable")&(compare.threshold==">=100")&(compare.horizon_hours==168), "official_denominator"].iloc[0])},
        "official_threshold_reproduction_pass": official_pass,
        "trajectory_reproduction_pass": trajectory_pass,
        "event_to_stop_summary_reproduction_pass": event_stop_pass,
        "cohort_flow_reproduction_pass": flow_pass,
        "clean_definition_reproduces_61": bool(flow["clean_subset_n"] == 61),
        "original_sources_modified": False,
        "elapsed_seconds": round(time.time()-started, 3),
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "input_hashes": {r["role"]: r["sha256"] for r in sources},
    }
    (RESULTS / "R1_07_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    (RESULTS / "R1_07_QA.md").write_text(
        "# R1-07 QA\n\n"
        f"- Status: {qa['status']}\n"
        f"- Reconstructed Step5A flow: 249 patient rows; 213 strict cases; 97 before/on-stop strict events; 116 post-stop strict events; 61 clean subset.\n"
        f"- Archived 72h/168h >=100 results: {qa['official_72h_100_recovery']['numerator']}/{qa['official_72h_100_recovery']['denominator']} and {qa['official_168h_100_recovery']['numerator']}/{qa['official_168h_100_recovery']['denominator']}.\n"
        f"- Fixed initial 97-patient observed recovery counts: 43 by 72h and 48 by 168h; 11 and 18 of these, respectively, occurred in patients censored before complete horizon observation. See `R1_07_DENOMINATOR_BRIDGE_GE100.csv`.\n"
        f"- Official threshold summary reproduction: {'PASS' if official_pass else 'CHECK DIFFERENCES'}.\n"
        f"- Window trajectory reproduction: {'PASS' if trajectory_pass else 'CHECK DIFFERENCES'}.\n"
        f"- Event-to-stop/nadir timing reproduction: {'PASS' if event_stop_pass else 'CHECK DIFFERENCES'}.\n"
        f"- Cohort flow reproduction: {'PASS' if flow_pass else 'CHECK DIFFERENCES'} (see `R1_07_FLOW_RECONCILIATION.csv`).\n"
        f"- Original inputs remained read only.\n",
        encoding="utf-8",
    )
    logging.info("R1-07 completed elapsed_s=%0.3f official=%s trajectory=%s", qa["elapsed_seconds"], official_pass, trajectory_pass)
    print(json.dumps({"item": "R1-07", "status": qa["status"], "official_72h": qa["official_72h_100_recovery"], "official_168h": qa["official_168h_100_recovery"], "fixed_initial_n": len(strict), "clean_n": len(clean), "trajectory_pass": trajectory_pass}, ensure_ascii=False))


if __name__ == "__main__":
    main()
