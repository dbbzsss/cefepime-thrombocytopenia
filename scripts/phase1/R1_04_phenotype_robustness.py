from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-04 phenotype robustness audit; patient-level inputs remain in memory."""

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
STEP2 = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY"
STEP3 = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP"
STEP4 = ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
DATA = STEP4 / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"
EVENTS = STEP2 / "STEP2_PLATELET_FOLLOWUP_EVENTS.parquet"
PS = STEP3 / "STEP3_PS_DATA_CEFEPIME_VS_PIPTAZO.parquet"
STEP4_CODE = STEP4 / "code" / "build_cefepime_piptazo_step4b_primary.py"
STEP2_CODE = STEP2 / "code" / "build_four_drug_tte_step2.py"
GROUPS = ["cefepime", "piperacillin_tazobactam"]
HORIZONS = {3: 72.0, 5: 120.0, 7: 168.0}
ORIGINAL = {
    "broad_any_lt100": ("any_lt100_time_hours", "any_lt100_status", "any_lt100_platelet_hours"),
    "strict_late_primary": ("strict_late_time_hours", "strict_late_status", "strict_late_platelet_hours"),
    "strict_any_including_early": ("strict_any_time_hours", "strict_any_status", "strict_any_platelet_hours"),
    "severe_any_lt50": ("severe_time_hours", "severe_status", "severe_platelet_hours"),
}
THRESHOLDS = {
    "absolute_drop_ge50": lambda x: x.drop_abs.ge(50),
    "absolute_drop_ge100": lambda x: x.drop_abs.ge(100),
    "relative_drop_ge50pct": lambda x: x.drop_pct.ge(0.50),
    "relative_drop_ge75pct": lambda x: x.drop_pct.ge(0.75),
}


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def aj(times: np.ndarray, status: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(times, kind="mergesort")
    t, s, w = times[order], status[order], weights[order]
    unique, starts = np.unique(t, return_index=True)
    risk = np.add.reduceat(w, starts)[::-1].cumsum()[::-1]
    all_events = np.add.reduceat(w * (s != 0), starts)
    target = np.add.reduceat(w * (s == 1), starts)
    hazard = np.divide(all_events, risk, out=np.zeros_like(all_events), where=risk > 0)
    surv = np.r_[1.0, np.cumprod(1 - hazard)[:-1]]
    increments = surv * np.divide(target, risk, out=np.zeros_like(target), where=risk > 0)
    return unique, np.cumsum(increments)


def at(times: np.ndarray, curve: np.ndarray, horizon: float) -> float:
    ix = np.flatnonzero(times <= horizon)
    return float(curve[ix[-1]]) if len(ix) else 0.0


def assign_custom(data: pd.DataFrame, event_time: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    # Mirrors Step4B competing-state rules and exact-time priority: platelet, death, discharge, admin end.
    death = pd.to_numeric(data.death_hours, errors="coerce").to_numpy(float)
    discharge = pd.to_numeric(data.discharge_hours, errors="coerce").to_numpy(float)
    candidates = np.column_stack([
        np.where(np.isfinite(event_time), event_time, np.inf),
        np.where(np.isfinite(death) & (death >= 0), death, np.inf),
        np.where(np.isfinite(discharge) & (discharge >= 0), discharge, np.inf),
        np.full(len(data), 168.0),
    ])
    earliest = np.minimum(candidates.min(axis=1), 168.0)
    status = np.zeros(len(data), dtype=np.int8)
    event_wins = np.isfinite(event_time) & (event_time <= candidates.min(axis=1)) & (event_time <= 168.0)
    status[event_wins] = 1
    death_wins = (status == 0) & np.isfinite(death) & (death >= 0) & (death <= candidates.min(axis=1)) & (death <= 168.0)
    status[death_wins] = 3
    discharge_wins = (status == 0) & np.isfinite(discharge) & (discharge >= 0) & (discharge <= candidates.min(axis=1)) & (discharge <= 168.0)
    status[discharge_wins] = 4
    return earliest, status


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG / "R1_04_PHENOTYPE_ROBUSTNESS.log", level=logging.INFO,
                        encoding="utf-8", force=True, format="%(asctime)s %(levelname)s %(message)s")
    started = datetime.now(timezone.utc)
    for p in [DATA, EVENTS, PS, STEP4_CODE, STEP2_CODE]:
        if not p.is_file():
            raise FileNotFoundError(p)
    data = pd.read_parquet(DATA).reset_index(drop=True)
    ev = pd.read_parquet(EVENTS)
    ps = pd.read_parquet(PS)
    if data.subject_id.duplicated().any() or len(data) != 10257:
        raise RuntimeError("Step4B analytic unit or frozen cohort size differs from the verified locator.")
    if not np.allclose(np.where(data.treatment_cefepime.eq(1), 1-data.propensity_score, data.propensity_score), data.overlap_weight, rtol=1e-10, atol=1e-12):
        raise RuntimeError("Step4B overlap-weight identity failed.")
    if data.subject_id.nunique() != len(data) or ps.subject_id.nunique() != len(ps):
        raise RuntimeError("Repeated patient IDs detected; patient-level analysis unit requires reconciliation.")
    # Follow-up platelet rows are constrained to the frozen Step4B cohort and follow-up window.
    follow = ev.loc[ev.subject_id.isin(data.subject_id)].copy()
    follow["hours"] = pd.to_numeric(follow.hours, errors="coerce")
    follow["platelet_value"] = pd.to_numeric(follow.platelet_value, errors="coerce")
    follow = follow.loc[follow.hours.between(0, 168, inclusive="both") & follow.platelet_value.notna()].copy()
    base = data.set_index("subject_id").baseline_platelet.astype(float)
    follow["baseline"] = follow.subject_id.map(base)
    follow["drop_abs"] = follow.baseline - follow.platelet_value
    follow["drop_pct"] = follow.drop_abs / follow.baseline

    # Raw event overlap: distinct patients with at least one observed platelet measurement meeting each definition.
    detected = {
        "broad_any_lt100": follow.platelet_value.lt(100),
        "strict_any_including_early": follow.platelet_value.lt(100) & follow.drop_pct.ge(0.50),
        "strict_late_after24h": follow.hours.gt(24) & follow.platelet_value.lt(100) & follow.drop_pct.ge(0.50),
        "severe_any_lt50": follow.platelet_value.lt(50),
        **{name: pred(follow) for name, pred in THRESHOLDS.items()},
    }
    per_id = pd.DataFrame({"subject_id": data.subject_id})
    for name, mask in detected.items():
        ids = set(follow.loc[mask, "subject_id"].tolist())
        per_id[name] = per_id.subject_id.isin(ids)
    overlap_rows = []
    labels = list(detected)
    for i, left in enumerate(labels):
        for right in labels[i:]:
            n = int((per_id[left] & per_id[right]).sum())
            overlap_rows.append({"phenotype_a": left, "phenotype_b": right,
                                 "overlapping_patients_n": "<5" if 0 < n < 5 else n,
                                 "suppression_applied": bool(0 < n < 5),
                                 "definition_note": "Any qualifying measured platelet value within 0-168 h; detection overlap, not competing-risk event count."})
    pd.DataFrame(overlap_rows).to_csv(RES / "R1_04_PHENOTYPE_OVERLAP.csv", index=False, encoding="utf-8-sig")

    # Patient-level descriptive platelet decline summary is reduced in-memory; only aggregate quantiles are written.
    idx = follow.groupby("subject_id", sort=False).platelet_value.idxmin()
    nadirs = follow.loc[idx, ["subject_id", "hours", "platelet_value", "baseline", "drop_abs", "drop_pct"]].copy()
    nadirs["index_drug"] = nadirs.subject_id.map(data.set_index("subject_id").index_drug)
    decline_rows = []
    for group in GROUPS + ["all"]:
        s = nadirs if group == "all" else nadirs.loc[nadirs.index_drug.eq(group)]
        for measure in ["platelet_value", "drop_abs", "drop_pct", "hours"]:
            x = pd.to_numeric(s[measure], errors="coerce").dropna()
            decline_rows.append({"group": group, "measure": measure, "patients_with_followup_n": int(len(s)),
                                 "median": float(x.median()) if len(x) else np.nan,
                                 "q1": float(x.quantile(.25)) if len(x) else np.nan,
                                 "q3": float(x.quantile(.75)) if len(x) else np.nan,
                                 "unit": {"platelet_value": "10^9/L", "drop_abs": "10^9/L", "drop_pct": "proportion", "hours": "hours since first dose"}[measure]})
    pd.DataFrame(decline_rows).to_csv(RES / "R1_04_NADIR_AND_DECLINE_SUMMARY.csv", index=False, encoding="utf-8-sig")

    # Endpoints: original frozen Step4B states plus alternative baseline-decline thresholds using the same competing events.
    endpoint_map = {}
    for name, (tc, sc, _) in ORIGINAL.items():
        endpoint_map[name] = (pd.to_numeric(data[tc], errors="coerce").to_numpy(float), pd.to_numeric(data[sc], errors="coerce").to_numpy(int))
    for name, predicate in THRESHOLDS.items():
        selected = follow.loc[predicate(follow)].groupby("subject_id").hours.min()
        ev_time = data.subject_id.map(selected).to_numpy(float)
        endpoint_map[name] = assign_custom(data, ev_time)

    # Baseline platelet strata were set without outcome inspection: 150-199, 200-299, and >=300.
    b = pd.to_numeric(data.baseline_platelet, errors="coerce")
    data["baseline_platelet_stratum"] = pd.cut(b, bins=[150, 200, 300, np.inf], right=False,
                                               labels=["150_to_lt200", "200_to_lt300", "300_or_more"])
    risk_rows = []
    selected_for_subgroups = {"broad_any_lt100", "strict_late_primary", "strict_any_including_early", "severe_any_lt50",
                              "absolute_drop_ge50", "absolute_drop_ge100", "relative_drop_ge50pct", "relative_drop_ge75pct"}
    strata = [("all", data)] + [(str(k), g) for k, g in data.groupby("baseline_platelet_stratum", observed=True)]
    for phenotype in selected_for_subgroups:
        times, statuses = endpoint_map[phenotype]
        data[f"_time_{phenotype}"] = times
        data[f"_status_{phenotype}"] = statuses
        group_list = [("all", data)] if phenotype.startswith(("absolute_", "relative_")) else strata
        for stratum, frame in group_list:
            for group in GROUPS:
                ix = frame.index[frame.index_drug.eq(group)].to_numpy()
                if not len(ix):
                    continue
                tt, ss, ww = times[ix], statuses[ix], frame.loc[ix, "overlap_weight"].to_numpy(float)
                curve_t, curve = aj(tt, ss, ww)
                for day, horizon in HORIZONS.items():
                    raw_n = int(((statuses[ix] == 1) & (times[ix] <= horizon)).sum())
                    risk_rows.append({"phenotype": phenotype, "baseline_stratum": stratum, "day": day, "group": group,
                                      "n": int(len(ix)), "target_events_by_horizon_n": "<5" if 0 < raw_n < 5 else raw_n,
                                      "raw_event_suppressed": bool(0 < raw_n < 5),
                                      "weighted_AJ_risk": at(curve_t, curve, horizon),
                                      "weighted_AJ_risk_percent": 100*at(curve_t, curve, horizon),
                                      "weight_note": "Frozen original Step3 overlap weights; within-stratum estimates are conditional descriptive contrasts."})
    pd.DataFrame(risk_rows).to_csv(RES / "R1_04_STRATIFIED_WEIGHTED_RISKS.csv", index=False, encoding="utf-8-sig")

    # Event-count comparison, separating early target events and the strict-late early competing state.
    event_rows = []
    for group in GROUPS:
        arm = data.loc[data.index_drug.eq(group)]
        for name, (times, status) in endpoint_map.items():
            ix = arm.index.to_numpy()
            total = int((status[ix] == 1).sum())
            early = int((((status[ix] == 1) | (status[ix] == 2)) & (times[ix] <= 24)).sum())
            late = int(((status[ix] == 1) & (times[ix] > 24)).sum())
            event_rows.append({"phenotype": name, "group": group, "n": int(len(arm)),
                               "events_0_168_n": "<5" if 0 < total < 5 else total,
                               "events_0_24_n": "<5" if 0 < early < 5 else early,
                               "events_gt24_168_n": "<5" if 0 < late < 5 else late,
                               "suppression_applied": any(0 < x < 5 for x in [total, early, late]),
                               "definition": "Step4B frozen endpoint" if name in ORIGINAL else "First observed value crossing threshold in follow-up; competing death/discharge; exploratory"})
    pd.DataFrame(event_rows).to_csv(RES / "R1_04_EVENT_COUNTS.csv", index=False, encoding="utf-8-sig")

    # QA: original endpoint counts are checked against the frozen state columns; every target event time in range.
    qa = []
    for name, (tc, sc, _) in ORIGINAL.items():
        t = pd.to_numeric(data[tc], errors="coerce")
        s = pd.to_numeric(data[sc], errors="coerce")
        qa.append({"check": f"{name}_status_distribution_present", "pass": bool(s.notna().all()), "observed": json.dumps({str(k): int(v) for k, v in s.value_counts().items()}, sort_keys=True)})
        qa.append({"check": f"{name}_times_bounded_0_168", "pass": bool(t.between(0, 168).all()), "observed": f"min={t.min():.6f};max={t.max():.6f}"})
    qa.extend([
        {"check": "Step4B_N_10257_and_unique_subject", "pass": bool(len(data) == 10257 and data.subject_id.nunique() == 10257), "observed": f"n={len(data)};unique={data.subject_id.nunique()}"},
        {"check": "all_data_weights_match_overlap_identity", "pass": bool(np.allclose(np.where(data.treatment_cefepime.eq(1), 1-data.propensity_score, data.propensity_score), data.overlap_weight, rtol=1e-10, atol=1e-12)), "observed": "identity recomputed"},
        {"check": "events_confined_to_frozen_cohort", "pass": bool(follow.subject_id.isin(data.subject_id).all()), "observed": f"followup_measurements={len(follow)}"},
        {"check": "baseline_platelet_all_ge150", "pass": bool(b.ge(150).all()), "observed": f"min={b.min():.6f}"},
    ])
    qa_df = pd.DataFrame(qa)
    qa_df.to_csv(RES / "R1_04_QA_CHECKS.csv", index=False, encoding="utf-8-sig")
    status = "COMPLETED" if qa_df["pass"].all() else "INCOMPLETE_QA_FAILURE"
    inputs = []
    for p in [DATA, EVENTS, PS, STEP2_CODE, STEP4_CODE]:
        inputs.append({"path": str(p), "bytes": p.stat().st_size, "sha256": sha(p), "role": "frozen analytic input" if p.suffix == ".parquet" else "source generator code"})
    pd.DataFrame(inputs).to_csv(RES / "R1_04_INPUTS.csv", index=False, encoding="utf-8-sig")
    methods = """# R1-04 Phenotype robustness — methods\n\nThe frozen Step4B first-dose cohort, index time, treatment groups, and Step3 overlap weights were retained. The original definitions were broad any platelet <100 ×10^9/L at 0–168 h, strict platelet <100 with ≥50% decline at 0–168 h, the same strict definition after 24 h, and severe platelet <50 at 0–168 h.\n\nThe predeclared descriptive baseline strata were 150–<200, 200–<300, and ≥300 ×10^9/L. Alternative exploratory thresholds were maximum absolute decline ≥50 or ≥100 ×10^9/L, and relative decline ≥50% or ≥75%, each defined from baseline to the first qualifying follow-up measurement. New threshold endpoints used first crossing time and the Step4B competing-state convention: platelet event, death, discharge, administrative end; exact-time priority follows the Step4B generator. Original endpoint status/time fields were not regenerated.\n\nFor each group and Day 3/5/7, weighted Aalen–Johansen cumulative incidence was calculated with the unchanged Step3 overlap weights. Raw event counts are shown alongside weighted risks. Within-baseline-stratum estimates are descriptive conditional summaries; no propensity model was refit within strata, and no causal subgroup interpretation is intended. Patient overlap between definitions uses any measured qualifying value within 0–168 h and is a detection-overlap table, distinct from competing-risk event counts. Nadir summaries reduce patient-level rows in memory; no patient-level record or identifier is exported. No multiplicity adjustment or new inferential claim is made.\n"""
    (RES / "R1_04_METHODS.md").write_text(methods, encoding="utf-8")
    qa_obj = {"item": "R1-04", "status": status, "n": len(data), "followup_measurements": len(follow),
              "baseline_strata": {str(k): int(v) for k, v in data.baseline_platelet_stratum.value_counts(dropna=False).items()},
              "failed_checks": qa_df.loc[~qa_df["pass"], "check"].tolist(),
              "elapsed_seconds": (datetime.now(timezone.utc)-started).total_seconds()}
    (RES / "R1_04_QA.json").write_text(json.dumps(qa_obj, indent=2), encoding="utf-8")
    md = "# R1-04 QA\n\n" + "\n".join(f"- {row['check']}: {'PASS' if row['pass'] else 'FAIL'} — {row['observed']}" for _, row in qa_df.iterrows()) + f"\n\n- Overall status: **{status}**\n- Patient-level identifiers and rows exported: **No**\n"
    (RES / "R1_04_QA.md").write_text(md, encoding="utf-8")
    logging.info("R1-04 finished status=%s n=%s followup_measurements=%s", status, len(data), len(follow))
    print(json.dumps(qa_obj, ensure_ascii=False))
    if status != "COMPLETED":
        raise RuntimeError(status)


if __name__ == "__main__":
    main()
