from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-11: 24-hour landmark sensitivity with treatment-stratified PS bootstrap."""

import json
import logging
import multiprocessing as mp
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

# Bootstrap fits are independent; cap numerical-library threads so workers do not
# oversubscribe the machine when process-level parallelism is used.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import statsmodels.api as sm

from phase2_common import (
    OUT, RES, LOG, STEP1, STEP2, STEP3, STEP4, S3_PATH, S4_PATH, ADM_PATH,
    S2_BASE_PATH, HORIZONS, GROUPS, OUTCOMES, make_design, fit_frequency_glm,
    aj_curve, cif_at, weighted_ess, weighted_smd, sha256, safe_count,
)

SEED = 20261128
LANDMARK = 24.0
END_OF_STUDY = 168.0
N_VALID = 1000
MAX_ATTEMPTS = 1800
BOOTSTRAP_WORKERS = 8
BOOTSTRAP_BATCH_SIZE = 32

_BOOT_Y: np.ndarray | None = None
_BOOT_X: np.ndarray | None = None
_BOOT_TIME: np.ndarray | None = None
_BOOT_STATUS: np.ndarray | None = None


def _init_bootstrap_worker(x: np.ndarray, y: np.ndarray, times: np.ndarray, status: np.ndarray) -> None:
    global _BOOT_X, _BOOT_Y, _BOOT_TIME, _BOOT_STATUS
    _BOOT_X, _BOOT_Y, _BOOT_TIME, _BOOT_STATUS = x, y, times, status


def _bootstrap_one(task: tuple[int, np.ndarray]) -> tuple[int, list[dict[str, object]], str | None]:
    attempt_id, counts = task
    if _BOOT_X is None or _BOOT_Y is None or _BOOT_TIME is None or _BOOT_STATUS is None:
        raise RuntimeError("bootstrap_worker_not_initialized")
    y, x = _BOOT_Y, _BOOT_X
    try:
        _, weights, fit_qa = fit_frequency_glm(y.astype(float), x, y, counts)
        arm_risks: dict[int, dict[int, float]] = {}
        for flag in (1, 0):
            ix = y == flag
            ut, cif = aj_curve(_BOOT_TIME[ix], _BOOT_STATUS[ix], weights[ix] * counts[ix])
            arm_risks[flag] = {day: cif_at(ut, cif, horizon - LANDMARK) for day, horizon in HORIZONS.items()}
        rows = []
        for day in HORIZONS:
            risk_cef = arm_risks[1][day]
            risk_ptz = arm_risks[0][day]
            rows.append({"attempt_id": attempt_id, "day": day, "risk_cefepime": risk_cef, "risk_piptazo": risk_ptz,
                         "RD": risk_cef - risk_ptz, "RR": risk_cef / risk_ptz if risk_ptz > 0 else np.nan,
                         "max_abs_coefficient": fit_qa["max_abs_coefficient"], "design_columns": fit_qa["design_columns"]})
        return attempt_id, rows, None
    except Exception as exc:  # return sanitized failure labels only
        label = str(exc).split(":", 1)[0][:80] or type(exc).__name__
        return attempt_id, [], label


def prepare_admin_flags(s4: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    admin = pd.read_parquet(ADM_PATH)
    admin = admin.loc[admin.study_drug.isin(GROUPS)].copy()
    admin["charttime"] = pd.to_datetime(admin.charttime, errors="coerce")
    keys = s4[["subject_id", "hadm_id", "index_time", "index_drug"]].copy()
    keys["index_time"] = pd.to_datetime(keys.index_time, errors="coerce")
    joined = keys.merge(admin[["subject_id", "hadm_id", "study_drug", "charttime"]], on=["subject_id", "hadm_id"], how="left", validate="one_to_many")
    joined["hours"] = (joined.charttime - joined.index_time).dt.total_seconds() / 3600.0
    in24 = joined.hours.ge(0) & joined.hours.le(LANDMARK)
    same = in24 & joined.study_drug.eq(joined.index_drug)
    other = in24 & joined.study_drug.ne(joined.index_drug)
    counts = joined.assign(same=same, other=other).groupby(["subject_id", "hadm_id", "index_drug"], as_index=False).agg(
        same_admin_n_0_24=("same", "sum"), other_study_drug_admin_n_0_24=("other", "sum"),
        last_same_admin_hour_0_24=("hours", lambda x: float(x[(same.loc[x.index])].max()) if (same.loc[x.index]).any() else np.nan),
    )
    counts["strategy_B_persistent_by24"] = ((counts.same_admin_n_0_24 >= 2) & (counts.other_study_drug_admin_n_0_24 == 0)).astype(int)
    s4 = s4.merge(counts, on=["subject_id", "hadm_id", "index_drug"], how="left", validate="one_to_one")
    s4[["same_admin_n_0_24", "other_study_drug_admin_n_0_24"]] = s4[["same_admin_n_0_24", "other_study_drug_admin_n_0_24"]].fillna(0).astype(int)
    s4["strategy_B_persistent_by24"] = s4.strategy_B_persistent_by24.fillna(0).astype(int)
    return s4, admin


def status_early(frame: pd.DataFrame, phenotype: str) -> np.ndarray:
    if phenotype == "strict_late":
        t = pd.to_numeric(frame.strict_late_time_hours, errors="coerce").to_numpy(float)
        s = pd.to_numeric(frame.strict_late_status, errors="coerce").fillna(0).to_numpy(int)
        return (s == 2) & (t <= LANDMARK)
    time_col, status_col = OUTCOMES[phenotype]
    t = pd.to_numeric(frame[time_col], errors="coerce").to_numpy(float)
    s = pd.to_numeric(frame[status_col], errors="coerce").fillna(0).to_numpy(int)
    return (s == 1) & (t <= LANDMARK)


def landmark_transform(frame: pd.DataFrame, phenotype: str, early_as_competing: bool = False) -> pd.DataFrame:
    time_col, status_col = OUTCOMES[phenotype]
    t = pd.to_numeric(frame[time_col], errors="coerce").to_numpy(float)
    s = pd.to_numeric(frame[status_col], errors="coerce").fillna(0).to_numpy(int)
    out = frame.copy()
    tl = t - LANDMARK
    sl = s.copy()
    if early_as_competing:
        if phenotype != "strict_late":
            raise ValueError("early competing state is defined only for strict_late")
        early = (s == 2) & (t <= LANDMARK)
        tl[early] = 0.0
        sl[early] = 2
    else:
        if np.any(t <= LANDMARK):
            raise RuntimeError("risk set unexpectedly contains a pre-landmark transition")
    out["landmark_time_hours"] = np.maximum(tl, 0.0)
    out["landmark_status"] = sl
    return out


def point_effect(frame: pd.DataFrame, weights: np.ndarray, key: str) -> tuple[pd.DataFrame, dict[str, float]]:
    arm_risks: dict[str, dict[int, float]] = {}
    group_rows: list[dict[str, object]] = []
    for group, flag in ((GROUPS[0], 1), (GROUPS[1], 0)):
        arm = frame.treatment_cefepime.to_numpy(int) == flag
        t = frame.loc[arm, "landmark_time_hours"].to_numpy(float)
        s = frame.loc[arm, "landmark_status"].to_numpy(int)
        w = np.asarray(weights, dtype=float)[arm]
        ut, cif = aj_curve(t, s, w)
        arm_risks[group] = {d: cif_at(ut, cif, h - LANDMARK) for d, h in HORIZONS.items()}
        for day, horizon0 in HORIZONS.items():
            horizon = horizon0 - LANDMARK
            group_rows.append({
                "analysis": key, "phenotype": frame.attrs["phenotype"], "day_from_first_dose": day,
                "landmark_followup_h": int(horizon), "group": group, "n": len(t),
                "target_events_by_horizon_n": int(((s == 1) & (t <= horizon)).sum()),
                "death_competing_by_horizon_n": int(((s == 3) & (t <= horizon)).sum()),
                "discharge_competing_by_horizon_n": int(((s == 4) & (t <= horizon)).sum()),
                "early_strict_competing_at_landmark_n": int(((s == 2) & (t == 0)).sum()),
                "weighted_AJ_risk": arm_risks[group][day],
            })
    contrasts: dict[str, float] = {}
    for day in HORIZONS:
        r1 = arm_risks[GROUPS[0]][day]
        r0 = arm_risks[GROUPS[1]][day]
        horizon = HORIZONS[day] - LANDMARK
        y = frame.treatment_cefepime.to_numpy(int)
        t = frame.landmark_time_hours.to_numpy(float)
        s = frame.landmark_status.to_numpy(int)
        group_rows.append({
            "analysis": key, "phenotype": frame.attrs["phenotype"], "day_from_first_dose": day,
            "landmark_followup_h": int(horizon), "group": "contrast_cefepime_vs_piptazo",
            "n_cefepime": int((y == 1).sum()), "n_piptazo": int((y == 0).sum()),
            "cefepime_target_events_by_horizon_n": int(((y == 1) & (s == 1) & (t <= horizon)).sum()),
            "piptazo_target_events_by_horizon_n": int(((y == 0) & (s == 1) & (t <= horizon)).sum()),
            "risk_cefepime": r1, "risk_piptazo": r0, "RD": r1 - r0, "RR": r1 / r0 if r0 > 0 else np.nan,
            "weighted_AJ_risk": np.nan,
        })
        contrasts[f"risk_cef_d{day}"] = r1
        contrasts[f"risk_ptz_d{day}"] = r0
        contrasts[f"rd_d{day}"] = r1 - r0
        contrasts[f"rr_d{day}"] = r1 / r0 if r0 > 0 else np.nan
    return pd.DataFrame(group_rows), contrasts


def run_bootstrap(data: pd.DataFrame, x: np.ndarray, key: str, seed_offset: int) -> tuple[pd.DataFrame, dict[str, object]]:
    y = data.treatment_cefepime.to_numpy(int)
    gidx = {1: np.flatnonzero(y == 1), 0: np.flatnonzero(y == 0)}
    if any(len(ix) == 0 for ix in gidx.values()):
        raise RuntimeError(f"empty treatment arm in {key}")
    rng = np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(seed_offset,)))
    boot_rows: list[dict[str, object]] = []
    failures: dict[str, int] = {}
    attempts = valid = 0
    started = time.time()
    times = data.landmark_time_hours.to_numpy(float)
    status = data.landmark_status.to_numpy(int)
    last_logged = 0
    context = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=BOOTSTRAP_WORKERS, mp_context=context,
                             initializer=_init_bootstrap_worker, initargs=(x, y, times, status)) as pool:
        while valid < N_VALID and attempts < MAX_ATTEMPTS:
            batch_n = min(BOOTSTRAP_BATCH_SIZE, MAX_ATTEMPTS - attempts)
            tasks = []
            for offset in range(batch_n):
                counts = np.zeros(len(data), dtype=np.int64)
                for flag, idx in gidx.items():
                    counts[idx] = rng.multinomial(len(idx), np.full(len(idx), 1 / len(idx)))
                tasks.append((attempts + offset + 1, counts))
            # Ordered results preserve deterministic attempt acceptance and replicate labels.
            for _, rows, error in pool.map(_bootstrap_one, tasks, chunksize=1):
                attempts += 1
                if error is not None:
                    failures[error] = failures.get(error, 0) + 1
                else:
                    valid += 1
                    for row in rows:
                        row["analysis"] = key
                        row["replicate"] = valid
                        row.pop("attempt_id", None)
                        boot_rows.append(row)
                if attempts - last_logged >= 100:
                    logging.info("bootstrap key=%s attempts=%d valid=%d failures=%s workers=%d", key, attempts, valid,
                                 json.dumps(failures, sort_keys=True), BOOTSTRAP_WORKERS)
                    last_logged = attempts
    qa = {"analysis": key, "target_valid": N_VALID, "valid_replicates": valid, "attempts": attempts, "failed_attempts": attempts - valid,
          "convergence_rate": valid / attempts if attempts else 0.0, "failure_counts": json.dumps(failures, sort_keys=True), "seed_root": SEED, "seed_offset": seed_offset,
          "unit": "subject_id; one row per patient verified", "elapsed_seconds": round(time.time() - started, 1),
          "workers": BOOTSTRAP_WORKERS, "batch_size": BOOTSTRAP_BATCH_SIZE,
          "resampling_design": "treatment-stratified multinomial patient bootstrap; PS refit in each resample"}
    if valid < N_VALID:
        logging.error("bootstrap shortfall key=%s qa=%s", key, json.dumps(qa, sort_keys=True))
    return pd.DataFrame(boot_rows), qa


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG / "R1_11_LANDMARK_8WORKER.log", level=logging.INFO, encoding="utf-8", force=True,
                        format="%(asctime)s %(levelname)s %(message)s")
    inputs = [S3_PATH, S4_PATH, ADM_PATH, S2_BASE_PATH,
              STEP3 / "code" / "build_four_drug_tte_step3_ps_overlap.py",
              STEP4 / "code" / "build_cefepime_piptazo_step4b_primary.py"]
    for path in inputs:
        if not path.is_file():
            raise FileNotFoundError(path)
    s3 = pd.read_parquet(S3_PATH).reset_index(drop=True)
    s4 = pd.read_parquet(S4_PATH).reset_index(drop=True)
    s2 = pd.read_parquet(S2_BASE_PATH)
    if len(s3) != 10264 or len(s4) != 10257 or s3.subject_id.duplicated().any() or s4.subject_id.duplicated().any():
        raise RuntimeError("Frozen Step3/Step4B cohort count or patient-level unit changed")
    expected = {"cefepime": 6362, "piperacillin_tazobactam": 3895}
    if s4.groupby("index_drug").size().to_dict() != expected:
        raise RuntimeError("Step4B treatment-specific counts differ from the validated cohort")
    x_all, design_info, kept, stored_ps_delta = make_design(s3, s4)
    if not np.isfinite(stored_ps_delta) or stored_ps_delta > 1e-7:
        raise RuntimeError(f"Exact Step3 PS reconstruction failed: {stored_ps_delta}")
    s4, admin = prepare_admin_flags(s4)
    s4["death_hours"] = pd.to_numeric(s4.death_hours, errors="coerce")
    s4["discharge_hours"] = pd.to_numeric(s4.discharge_hours, errors="coerce")
    alive_inpatient = ~(s4.death_hours.le(LANDMARK).fillna(False) | s4.discharge_hours.le(LANDMARK).fillna(False))
    for group, n in expected.items():
        if int(s4.index_drug.eq(group).sum()) != n:
            raise RuntimeError("Treatment count changed after admin join")

    # Source flow is computed without retaining IDs in any output.
    step1 = pd.read_parquet(STEP1 / "05_FOUR_DRUG_FIRST_INITIATOR_MASTER.parquet")
    step2 = s2
    step3 = s3
    flow_rows: list[dict[str, object]] = []
    for group in GROUPS:
        for stage, frame in (("Step1_first_initiator", step1), ("Step2_clinical_eligible", step2), ("Step3_PS", step3), ("Step4B_primary", s4)):
            n = int(frame.index_drug.eq(group).sum()) if "index_drug" in frame.columns else int(frame.loc[frame.index_drug.eq(group)].shape[0])
            flow_rows.append({"strategy": "all", "phenotype": "all", "group": group, "flow_stage": stage, "n": safe_count(n)})

    audit_rows: list[dict[str, object]] = []
    effect_points: list[pd.DataFrame] = []
    balance_rows: list[dict[str, object]] = []
    bootstrap_qa: list[dict[str, object]] = []
    bootstrap_frames: list[pd.DataFrame] = []
    model_rows: list[dict[str, object]] = []
    # Primary outcome-specific risk sets: first-dose strategy A and pre-landmark persistence strategy B.
    phenotypes = ["broad_any_lt100", "strict_late", "severe_lt50"]
    analysis_items: list[tuple[str, str, pd.DataFrame, bool]] = []
    for phen in phenotypes:
        early = status_early(s4, phen)
        base = s4.loc[alive_inpatient & ~early].copy().reset_index(drop=True)
        for group in GROUPS:
            arm = s4.loc[s4.index_drug.eq(group)]
            audit_rows.append({"phenotype": phen, "group": group, "Step4B_n": len(arm),
                "death_by24_n": safe_count(int(arm.death_hours.le(24).sum())),
                "discharge_by24_n": safe_count(int(arm.discharge_hours.le(24).sum())),
                "target_or_early_strict_event_by24_n": safe_count(int(status_early(arm, phen).sum())),
                "alive_inpatient_at24_n": safe_count(int((alive_inpatient.loc[arm.index]).sum())),
                "no_platelet_test_0_24_n": safe_count(int(arm.platelet_test_n_0_24h.fillna(0).eq(0).sum())),
                "at_least_one_platelet_test_0_24_n": safe_count(int(arm.platelet_test_n_0_24h.fillna(0).gt(0).sum())),
                "stop_switch_admin_counts_source": "confirmed strict-IV administrations through 24h only"})
        # All first-dose initiators who meet the event-free, alive/inpatient landmark risk set.
        a = landmark_transform(base, phen)
        a.attrs["phenotype"] = phen
        analysis_items.append(("A_first_dose", phen, a, False))
        # B uses only administrations <=24h; no post-landmark medication record enters eligibility.
        b = a.loc[a.strategy_B_persistent_by24.eq(1)].copy().reset_index(drop=True)
        b.attrs["phenotype"] = phen
        analysis_items.append(("B_persistent_by24", phen, b, False))
        for strategy, d in (("A_first_dose", a), ("B_persistent_by24", b)):
            for group in GROUPS:
                g = d.loc[d.index_drug.eq(group)]
                flow_rows.append({"strategy": strategy, "phenotype": phen, "group": group, "flow_stage": "landmark_alive_inpatient_event_free_risk_set", "n": safe_count(len(g))})
                flow_rows.append({"strategy": strategy, "phenotype": phen, "group": group, "flow_stage": "no_platelet_test_0_24_within_risk_set", "n": safe_count(int(g.platelet_test_n_0_24h.fillna(0).eq(0).sum()))})
                flow_rows.append({"strategy": strategy, "phenotype": phen, "group": group, "flow_stage": "pre24_persistence_criterion_met", "n": safe_count(int(g.strategy_B_persistent_by24.sum()))})
        # Sensitivity: retain early strict events as an original-rule competing state at t=0.
        if phen == "strict_late":
            sens = s4.loc[alive_inpatient].copy().reset_index(drop=True)
            sens = landmark_transform(sens, phen, early_as_competing=True)
            sens.attrs["phenotype"] = phen
            analysis_items.append(("A_early_strict_competing_at_landmark", phen, sens, True))

    base_seed_offsets = {("A_first_dose", p): i + 1 for i, p in enumerate(phenotypes)}
    base_seed_offsets[("B_persistent_by24", "broad_any_lt100")] = 11
    base_seed_offsets[("B_persistent_by24", "strict_late")] = 12
    base_seed_offsets[("B_persistent_by24", "severe_lt50")] = 13
    base_seed_offsets[("A_early_strict_competing_at_landmark", "strict_late")] = 14
    for strategy, phen, frame, is_sensitivity in analysis_items:
        key = f"{strategy}__{phen}"
        if len(frame) < 100 or frame.treatment_cefepime.nunique() != 2:
            model_rows.append({"analysis": key, "n": len(frame), "model_converged": False, "status": "not_fitted_insufficient_or_single_arm"})
            continue
        ix = frame.index.to_numpy()
        # frame index is newly reset; map to source Step4B matrix by subject ID.
        s4_pos = pd.Series(np.arange(len(s4)), index=s4.subject_id.astype(int))
        loc = s4_pos.loc[frame.subject_id.astype(int)].to_numpy(int)
        x = x_all[loc]
        y = frame.treatment_cefepime.to_numpy(int)
        counts = np.ones(len(frame), dtype=np.int64)
        ps, weights, fitqa = fit_frequency_glm(y.astype(float), x, y, counts)
        maxcoef = float(fitqa["max_abs_coefficient"])
        smd_pre = weighted_smd(frame, y)
        smd_post = weighted_smd(frame, y, weights)
        for _, rr in smd_pre.iterrows():
            balance_rows.append({"analysis": key, "phenotype": phen, "strategy": strategy, "phase": "unweighted", "variable": rr.variable, "SMD": rr.SMD, "abs_SMD": rr.abs_SMD})
        for _, rr in smd_post.iterrows():
            balance_rows.append({"analysis": key, "phenotype": phen, "strategy": strategy, "phase": "overlap_weighted", "variable": rr.variable, "SMD": rr.SMD, "abs_SMD": rr.abs_SMD})
        model_rows.append({"analysis": key, "n": len(frame), "cefepime_n": int((y == 1).sum()), "piptazo_n": int((y == 0).sum()),
            "model_converged": bool(fitqa["converged"]), "design_columns": fitqa["design_columns"], "zero_variance_dropped": fitqa["zero_variance_dropped"],
            "max_abs_coefficient": maxcoef, "warning_n": fitqa["n_warnings"], "baseline_Step3_PS_max_abs_delta": stored_ps_delta,
            "max_abs_SMD_unweighted": float(smd_pre.abs_SMD.max()), "max_abs_SMD_overlap_weighted": float(smd_post.abs_SMD.max()),
            "ESS_cefepime": weighted_ess(weights[y == 1]), "ESS_piptazo": weighted_ess(weights[y == 0]),
            "PS_min": float(ps.min()), "PS_median": float(np.median(ps)), "PS_max": float(ps.max()),
            "weight_min": float(weights.min()), "weight_median": float(np.median(weights)), "weight_max": float(weights.max()),
            "model_status": "fit"})
        point, contrast = point_effect(frame, weights, key)
        effect_points.append(point)
        for day in HORIZONS:
            contrast["analysis"] = key
            contrast["phenotype"] = phen
            contrast["strategy"] = strategy
            contrast["day_from_first_dose"] = day
        boot, bootqa = run_bootstrap(frame, x, key, base_seed_offsets[(strategy, phen)])
        bootstrap_frames.append(boot)
        bootstrap_qa.append(bootqa)

    # Early strict-competing sensitivity has a separate strategy name and was bootstrapped independently.
    points = pd.concat(effect_points, ignore_index=True) if effect_points else pd.DataFrame()
    boots = pd.concat(bootstrap_frames, ignore_index=True) if bootstrap_frames else pd.DataFrame()
    if not boots.empty:
        ci = boots.groupby(["analysis", "day"], as_index=False).agg(
            risk_cefepime_lo=("risk_cefepime", lambda v: v.quantile(.025)), risk_cefepime_hi=("risk_cefepime", lambda v: v.quantile(.975)),
            risk_piptazo_lo=("risk_piptazo", lambda v: v.quantile(.025)), risk_piptazo_hi=("risk_piptazo", lambda v: v.quantile(.975)),
            RD_lo=("RD", lambda v: v.quantile(.025)), RD_hi=("RD", lambda v: v.quantile(.975)),
            RR_lo=("RR", lambda v: v.quantile(.025)), RR_hi=("RR", lambda v: v.quantile(.975)), valid_replicates=("replicate", "nunique"))
        points = points.merge(ci, left_on=["analysis", "day_from_first_dose"], right_on=["analysis", "day"], how="left", validate="many_to_one").drop(columns=["day"])
        points["landmark_CI_method"] = "patient-level treatment-stratified PS-refit bootstrap percentile 95%"
    points.to_csv(RES / "R1_11_LANDMARK_EFFECTS.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(flow_rows + audit_rows).to_csv(RES / "R1_11_LANDMARK_FLOW.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(balance_rows).to_csv(RES / "R1_11_LANDMARK_BALANCE.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(bootstrap_qa).to_csv(RES / "R1_11_LANDMARK_BOOTSTRAP_QA.csv", index=False, encoding="utf-8-sig")
    if not boots.empty:
        boots.to_csv(RES / "R1_11_LANDMARK_BOOTSTRAP_REPLICATES_AGGREGATE.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(model_rows).to_csv(RES / "R1_11_LANDMARK_PS_WEIGHT_QA.csv", index=False, encoding="utf-8-sig")

    # Source provenance. The manifest contains file metadata only, no record contents.
    manifest_rows = []
    for p in inputs:
        manifest_rows.append({"analysis": "R1-11", "path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p), "role": "frozen_input_or_original_generator"})
    pd.DataFrame(manifest_rows).to_csv(RES / "R1_11_INPUTS.csv", index=False, encoding="utf-8-sig")
    # QA uses aggregate checks only.
    qa = {
        "frozen_Step3_n": int(len(s3)), "frozen_Step4B_n": int(len(s4)), "Step4B_unique_subject": bool(not s4.subject_id.duplicated().any()),
        "Step4B_group_n": expected, "stored_PS_reconstruction_max_abs_delta": stored_ps_delta,
        "all_main_PS_models_converged": bool(all(r.get("model_converged", False) for r in model_rows if r.get("model_status") == "fit")),
        "landmark_time_origin_hours": LANDMARK, "primary_followup_end_from_index_hours": END_OF_STUDY,
        "strategy_B_uses_only_admin_times_le24h": True, "no_test_not_coded_no_event": True,
        "tie_rule": "inherits Step4B event priority platelet > death > discharge; events/death/discharge at <=24h excluded from landmark risk set; event at exactly 24h is pre-landmark",
        "bootstrap_target_valid_each_estimand": N_VALID, "bootstrap_qa_rows": len(bootstrap_qa),
        "bootstrap_all_targets_met": bool(len(bootstrap_qa) == 7 and all(q["valid_replicates"] >= N_VALID for q in bootstrap_qa)),
    }
    (RES / "R1_11_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    (RES / "R1_11_QA.md").write_text(
        "# R1-11 QA\n\n" + "\n".join(f"- {k}: `{v}`" for k, v in qa.items()) + "\n", encoding="utf-8")
    methods = f"""# R1-11 — 24-hour landmark analysis\n\nThe original Step1/Step2/Step3/Step4B chain was rechecked against the frozen Step4B totals (6,362 cefepime; 3,895 piperacillin/tazobactam; 10,257 overall). The landmark is exactly 24 hours after first administration. The main conditional cohort requires no recorded death or hospital discharge at or before 24 hours and no endpoint-defining event before or at the landmark. A missing platelet measurement by 24 hours is retained as unknown event status and is not treated as absence of thrombocytopenia. The tie convention follows the Step4B generator (platelet event before death, before discharge); observations at exactly 24 hours are pre-landmark and are excluded from the post-landmark event-free risk set.\n\nStrategy A assigns treatment from the first study antibiotic and does not condition on later treatment. Strategy B is exploratory and requires at least two confirmed administrations of the assigned study drug within 0–24 hours and no administration of the other study drug through 24 hours. Only medication records at or before the landmark determine B eligibility. Stop, repeat-dose, and crossover counts are reported from confirmed strict-IV administrations.\n\nFor each endpoint, patients with an observed endpoint before/at 24 hours are excluded from the endpoint-specific post-landmark risk set. This is a conditional, selected estimand among patients event-free, alive, and hospitalized at the landmark. The primary follow-up closes at 168 hours after first dose (144 hours after landmark); day 3/5/7 from first dose therefore correspond to 48/96/144 hours after landmark. Death and discharge after landmark remain competing events. A separate strict-late sensitivity keeps early strict events as a competing state at landmark time 0, matching the archived early-competing-state convention.\n\nThe archived PS formula was checked against Step3, then the same baseline-covariate design, original median imputations/missing indicators, categorical rare-level mapping, and spline basis were used to refit a binomial GLM in each landmark risk set. Overlap weights are 1−PS for cefepime and PS for piperacillin/tazobactam without trimming. Balance, propensity-score overlap, and effective sample size are reported. Confidence intervals are percentile 95% intervals from {N_VALID} valid treatment-stratified, patient-level bootstrap samples per reported estimand with PS and weights refit in every resample. There is one row per subject in the frozen cohort, verified before resampling.\n\nThis landmark analysis cannot prove the original first-dose cohort was free of selection bias, and it does not recover platelet events that were not measured. It is a conditional sensitivity analysis. No post-landmark dose is used to define eligibility and no statistical-significance-based model selection was performed.\n"""
    (RES / "R1_11_METHODS.md").write_text(methods, encoding="utf-8")
    logging.info("completed R1-11 n_flow=%d n_effect_rows=%d n_bootstrap=%d", len(flow_rows) + len(audit_rows), len(points), len(boots))
    print(json.dumps({"analysis": "R1-11", "effects_rows": len(points), "bootstrap_qa_rows": len(bootstrap_qa), "all_bootstrap_targets_met": qa["bootstrap_all_targets_met"], "max_abs_ps_delta": stored_ps_delta}, ensure_ascii=False))


if __name__ == "__main__":
    main()
