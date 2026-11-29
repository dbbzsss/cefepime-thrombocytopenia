from __future__ import annotations

from public_config import *  # portable path configuration

"""Aggregate temporal-order QA for R1-14 first actual cefepime dose."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from phase2_common import RES, LOG, S4_PATH, ADM_PATH, sha256, safe_count


ENDPOINTS = {
    "strict_late": ("strict_late_time_hours", "strict_late_status"),
    "strict_any": ("strict_any_time_hours", "strict_any_status"),
    "broad_any_lt100": ("any_lt100_time_hours", "any_lt100_status"),
    "severe_lt50": ("severe_time_hours", "severe_status"),
}


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    cohort = pd.read_parquet(S4_PATH)
    cef = cohort.loc[cohort.index_drug.eq("cefepime")].copy()
    cef["index_time"] = pd.to_datetime(cef.index_time, errors="coerce")

    admin = pd.read_parquet(ADM_PATH)
    admin = admin.loc[admin.study_drug.eq("cefepime")].copy()
    admin["charttime"] = pd.to_datetime(admin.charttime, errors="coerce")
    merged = cef[["subject_id", "hadm_id", "index_time"]].merge(
        admin, on=["subject_id", "hadm_id"], how="left", validate="one_to_many"
    )
    merged["admin_hours"] = (merged.charttime - merged.index_time).dt.total_seconds() / 3600.0
    selected = merged.loc[merged.admin_hours.ge(0) & merged.admin_hours.le(168)].copy()
    selected = selected.sort_values(["subject_id", "charttime", "emar_id", "emar_seq"], kind="mergesort")
    first = selected.groupby("subject_id", sort=False).head(1).copy()

    rows: list[dict[str, object]] = []
    dose_hours = first.set_index("subject_id").admin_hours
    n_cohort = int(cef.subject_id.nunique())
    n_dose = int(first.subject_id.nunique())
    finite = pd.to_numeric(first.admin_hours, errors="coerce").dropna().to_numpy(float)
    rows.append({
        "domain": "first_actual_cefepime_administration_time",
        "endpoint": "not_applicable",
        "cefepime_step4b_n": n_cohort,
        "matched_first_administration_n": n_dose,
        "no_matched_administration_n": safe_count(n_cohort - n_dose),
        "first_admin_hours_min": float(np.min(finite)) if len(finite) else np.nan,
        "first_admin_hours_median": float(np.median(finite)) if len(finite) else np.nan,
        "first_admin_hours_max": float(np.max(finite)) if len(finite) else np.nan,
        "exactly_at_index_n": safe_count(int(np.isclose(finite, 0.0, rtol=0, atol=1e-9).sum())) if len(finite) else 0,
        "first_admin_after_index_n": safe_count(int((finite > 1e-9).sum())) if len(finite) else 0,
        "events_or_transitions_before_first_admin_n": "not_applicable",
        "same_time_as_first_admin_n": "not_applicable",
        "events_or_transitions_after_first_admin_n": "not_applicable",
        "status": "first dose should coincide with the Step1 actual-administration time zero; checked independently from frozen Step4B and Step1 administration records",
    })

    for name, (time_col, status_col) in ENDPOINTS.items():
        time = pd.to_numeric(cef[time_col], errors="coerce")
        status = pd.to_numeric(cef[status_col], errors="coerce").fillna(0).astype(int)
        first_h = cef.subject_id.map(dose_hours)
        valid = first_h.notna() & time.notna() & status.ne(0)
        delta = time[valid] - first_h[valid]
        before = int((delta < -1e-9).sum())
        tie = int(np.isclose(delta.to_numpy(float), 0.0, rtol=0, atol=1e-9).sum())
        after = int((delta > 1e-9).sum())
        event_before = int(((status.eq(1)) & (time < first_h - 1e-9)).sum())
        rows.append({
            "domain": "endpoint_transition_order",
            "endpoint": name,
            "cefepime_step4b_n": n_cohort,
            "matched_first_administration_n": n_dose,
            "no_matched_administration_n": safe_count(n_cohort - n_dose),
            "first_admin_hours_min": np.nan,
            "first_admin_hours_median": np.nan,
            "first_admin_hours_max": np.nan,
            "exactly_at_index_n": np.nan,
            "first_admin_after_index_n": np.nan,
            "events_or_transitions_before_first_admin_n": safe_count(before),
            "same_time_as_first_admin_n": safe_count(tie),
            "events_or_transitions_after_first_admin_n": safe_count(after),
            "target_events_before_first_admin_n": safe_count(event_before),
            "status": "target events and competing/censor transitions counted from the frozen endpoint status/time; aggregate only",
        })

    out_path = RES / "R1_14_TEMPORAL_ORDER_QA.csv"
    pd.DataFrame(rows).to_csv(out_path, index=False, encoding="utf-8-sig")
    inputs = [S4_PATH, ADM_PATH]
    qa = {
        "Step4B_cefepime_n": n_cohort,
        "first_actual_administration_n": n_dose,
        "all_first_doses_at_index": bool(len(finite) == n_dose and np.isclose(finite, 0.0, rtol=0, atol=1e-9).all()),
        "all_endpoint_transitions_after_first_dose": bool(all(
            int(r["events_or_transitions_before_first_admin_n"]) == 0
            and int(r["same_time_as_first_admin_n"]) == 0
            for r in rows[1:]
        )),
        "patient_level_output": False,
        "input_sha256": {str(p): sha256(p) for p in inputs},
    }
    (RES / "R1_14_TEMPORAL_ORDER_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(qa, ensure_ascii=False))


if __name__ == "__main__":
    main()
