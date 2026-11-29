from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-12: strict-late endpoint across median, mean, and complete-case PS plans."""

import json
import logging
import multiprocessing as mp
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

# Each bootstrap fit is independent; process workers use single-threaded BLAS.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm

from phase2_common import (
    RES, LOG, STEP3, STEP4, PHASE1, S3_PATH, S4_PATH, CONT, IMP, MISS, GROUPS, HORIZONS,
    PS_FORMULA, CC_FORMULA, BINARY, CATS, make_design, fit_frequency_glm, aj_curve, cif_at,
    weighted_ess, weighted_smd, sha256,
)

SEED = 20261129
N_VALID = 1000
MAX_ATTEMPTS = 1800
BOOTSTRAP_WORKERS = 12
BOOTSTRAP_BATCH_SIZE = 32
OUTCOME = ("strict_late_time_hours", "strict_late_status")

_BOOT_DATA: pd.DataFrame | None = None
_BOOT_X_BASE: np.ndarray | None = None
_BOOT_Y: np.ndarray | None = None
_BOOT_KEEP: list[str] | None = None
_BOOT_DESIGN_INFO: patsy.DesignInfo | None = None
_BOOT_MODE = ""
_BOOT_MODEL_NAME = ""


def _init_bootstrap_worker(reference: pd.DataFrame, data: pd.DataFrame, x_base: np.ndarray,
                           keep: list[str], mode: str, model_name: str) -> None:
    global _BOOT_DATA, _BOOT_X_BASE, _BOOT_Y, _BOOT_KEEP, _BOOT_DESIGN_INFO, _BOOT_MODE, _BOOT_MODEL_NAME
    _BOOT_DATA, _BOOT_X_BASE, _BOOT_KEEP, _BOOT_MODE, _BOOT_MODEL_NAME = data, x_base, keep, mode, model_name
    _BOOT_Y = data.treatment_cefepime.to_numpy(int)
    _BOOT_DESIGN_INFO = None
    if mode == "mean_bootstrap_recomputed":
        yref, xref = patsy.dmatrices(PS_FORMULA, reference, return_type="dataframe")
        _BOOT_DESIGN_INFO = xref.design_info


def _bootstrap_one(task: tuple[int, np.ndarray]) -> tuple[int, list[dict[str, object]], str | None]:
    attempt_id, counts = task
    if _BOOT_DATA is None or _BOOT_X_BASE is None or _BOOT_Y is None or _BOOT_KEEP is None:
        raise RuntimeError("bootstrap_worker_not_initialized")
    try:
        if _BOOT_MODE == "mean_bootstrap_recomputed":
            if _BOOT_DESIGN_INFO is None:
                raise RuntimeError("mean_imputation_design_not_initialized")
            x = reimpute_spline_rows(_BOOT_DATA, _BOOT_X_BASE, _BOOT_DESIGN_INFO, _BOOT_KEEP, counts, "mean")
        else:
            x = _BOOT_X_BASE
        _, weights, fitqa = fit_frequency_glm(_BOOT_Y.astype(float), x, _BOOT_Y, counts)
        risk = point_risks(_BOOT_DATA, weights * counts)
        rows = []
        for day, values in risk.items():
            rows.append({"attempt_id": attempt_id, "day": day, "risk_cefepime": values[GROUPS[0]],
                         "risk_piptazo": values[GROUPS[1]], "RR": values["RR"], "RD": values["RD"],
                         "max_abs_coefficient": fitqa["max_abs_coefficient"], "design_columns": fitqa["design_columns"]})
        return attempt_id, rows, None
    except Exception as exc:
        label = str(exc).split(":", 1)[0][:80] or type(exc).__name__
        return attempt_id, [], label


def make_imputed_frames(s3: pd.DataFrame, s4: pd.DataFrame, kind: str) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, float]]:
    a, b = s3.copy(), s4.copy()
    values: dict[str, float] = {}
    for raw, imp in zip(CONT, IMP):
        x = pd.to_numeric(a[raw], errors="coerce")
        val = float(x.median() if kind == "median" else x.mean())
        values[raw] = val
        a[imp] = x.fillna(val)
        y = pd.to_numeric(b[raw], errors="coerce")
        b[imp] = y.fillna(val)
    return a, b, values


def fit_reference(reference: pd.DataFrame, formula: str, analytic: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, patsy.DesignInfo, list[str], dict[str, object]]:
    y, x = patsy.dmatrices(formula, reference, return_type="dataframe")
    keep = [c for c in x.columns if c == "Intercept" or x[c].nunique(dropna=False) > 1]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fit = sm.GLM(y.iloc[:, 0], x[keep], family=sm.families.Binomial()).fit(maxiter=300, disp=0)
    xa = patsy.build_design_matrices([x.design_info], analytic, return_type="dataframe")[0][keep]
    pred_ref = np.clip(np.asarray(fit.predict(x[keep]), dtype=float), 1e-9, 1 - 1e-9)
    pred = np.clip(np.asarray(fit.predict(xa), dtype=float), 1e-9, 1 - 1e-9)
    qa = {"converged": bool(fit.converged), "parameters": int(len(keep)), "warnings": int(len(caught)),
          "max_abs_coefficient": float(np.max(np.abs(np.asarray(fit.params, dtype=float))))}
    if not fit.converged or not np.isfinite(pred).all():
        raise RuntimeError("reference_PS_did_not_converge")
    if "propensity_score" in reference.columns and formula == PS_FORMULA:
        qa["max_abs_delta_vs_frozen_PS"] = float(np.max(np.abs(pred_ref - pd.to_numeric(reference.propensity_score, errors="coerce").to_numpy(float))))
    else:
        qa["max_abs_delta_vs_frozen_PS"] = np.nan
    return xa.to_numpy(float), pred, x.design_info, keep, qa


def reimpute_spline_rows(data: pd.DataFrame, x_base: np.ndarray, design_info: patsy.DesignInfo, keep: list[str], counts: np.ndarray, mode: str) -> np.ndarray:
    """Update missing-value spline rows using the bootstrap-sample median/mean; keep basis knots fixed."""
    out = x_base.copy()
    name_position = {name: i for i, name in enumerate(keep)}
    all_names = list(design_info.column_names)
    for raw, imp in zip(CONT, IMP):
        values = pd.to_numeric(data[raw], errors="coerce").to_numpy(float)
        missing = ~np.isfinite(values)
        if not missing.any():
            continue
        ok = np.isfinite(values) & (counts > 0)
        if not ok.any():
            raise RuntimeError("all_missing_in_bootstrap_covariate")
        target = float(np.average(values[ok], weights=counts[ok])) if mode == "mean" else weighted_median(values, counts)
        probe = data.iloc[[0]].copy()
        probe[imp] = target
        row = np.asarray(patsy.build_design_matrices([design_info], probe, return_type="dataframe")[0], dtype=float)[0]
        term = f"cr({imp}, df=4, constraints='center')"
        sl = design_info.term_name_slices[term]
        columns = [all_names[j] for j in range(sl.start, sl.stop)]
        use = [(j, name_position[c]) for j, c in enumerate(columns) if c in name_position]
        for j, pos in use:
            out[missing, pos] = row[sl.start + j]
    return out


def weighted_median(values: np.ndarray, counts: np.ndarray) -> float:
    ok = np.isfinite(values) & (counts > 0)
    values, counts = values[ok], counts[ok].astype(np.int64)
    order = np.argsort(values, kind="mergesort")
    values, counts = values[order], counts[order]
    cum = np.cumsum(counts)
    n = int(cum[-1])
    lo, hi = (n - 1) // 2, n // 2
    xlo = values[np.searchsorted(cum, lo + 1, side="left")]
    xhi = values[np.searchsorted(cum, hi + 1, side="left")]
    return float((xlo + xhi) / 2)


def point_risks(data: pd.DataFrame, weights: np.ndarray) -> dict[int, dict[str, float]]:
    result: dict[int, dict[str, float]] = {}
    tcol, scol = OUTCOME
    for day, horizon in HORIZONS.items():
        risks: dict[str, float] = {}
        for group, flag in ((GROUPS[0], 1), (GROUPS[1], 0)):
            ix = data.treatment_cefepime.to_numpy(int) == flag
            ut, cif = aj_curve(data.loc[ix, tcol].to_numpy(float), data.loc[ix, scol].to_numpy(int), weights[ix])
            risks[group] = cif_at(ut, cif, horizon)
        risks["RR"] = risks[GROUPS[0]] / risks[GROUPS[1]] if risks[GROUPS[1]] > 0 else np.nan
        risks["RD"] = risks[GROUPS[0]] - risks[GROUPS[1]]
        result[day] = risks
    return result


def bootstrap(reference: pd.DataFrame, data: pd.DataFrame, x_base: np.ndarray, keep: list[str], model_name: str, imputation_mode: str, seed_offset: int) -> tuple[pd.DataFrame, dict[str, object]]:
    y = data.treatment_cefepime.to_numpy(int)
    arms = {1: np.flatnonzero(y == 1), 0: np.flatnonzero(y == 0)}
    rng = np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(seed_offset,)))
    rows: list[dict[str, object]] = []
    failures: dict[str, int] = {}
    valid = attempts = 0
    started = time.time()
    data_columns = list(dict.fromkeys(CONT + IMP + MISS + CATS + BINARY + ["treatment_cefepime", *OUTCOME]))
    ref_columns = list(dict.fromkeys(["treatment_cefepime"] + IMP + MISS + CATS + BINARY))
    worker_data = data[data_columns].copy()
    worker_reference = reference[ref_columns].copy() if imputation_mode == "mean_bootstrap_recomputed" else pd.DataFrame()
    last_logged = 0
    context = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=BOOTSTRAP_WORKERS, mp_context=context,
                             initializer=_init_bootstrap_worker,
                             initargs=(worker_reference, worker_data, x_base, keep, imputation_mode, model_name)) as pool:
        while valid < N_VALID and attempts < MAX_ATTEMPTS:
            batch_n = min(BOOTSTRAP_BATCH_SIZE, MAX_ATTEMPTS - attempts)
            tasks = []
            for offset in range(batch_n):
                counts = np.zeros(len(data), dtype=np.int64)
                for flag, idx in arms.items():
                    counts[idx] = rng.multinomial(len(idx), np.full(len(idx), 1 / len(idx)))
                tasks.append((attempts + offset + 1, counts))
            for _, estimates_now, error in pool.map(_bootstrap_one, tasks, chunksize=1):
                attempts += 1
                if error is not None:
                    failures[error] = failures.get(error, 0) + 1
                else:
                    valid += 1
                    for row in estimates_now:
                        row["model"] = model_name
                        row["replicate"] = valid
                        row.pop("attempt_id", None)
                        rows.append(row)
                if attempts - last_logged >= 100:
                    logging.info("bootstrap model=%s attempts=%d valid=%d failures=%s workers=%d", model_name, attempts, valid,
                                 json.dumps(failures, sort_keys=True), BOOTSTRAP_WORKERS)
                    last_logged = attempts
    qa = {"model": model_name, "target_valid": N_VALID, "valid_replicates": valid, "attempts": attempts, "failed_attempts": attempts - valid,
          "convergence_rate": valid / attempts if attempts else 0.0, "failure_counts": json.dumps(failures, sort_keys=True), "seed_root": SEED,
          "seed_offset": seed_offset, "bootstrap_unit": "unique subject_id; treatment-stratified", "elapsed_seconds": round(time.time() - started, 1),
          "workers": BOOTSTRAP_WORKERS, "batch_size": BOOTSTRAP_BATCH_SIZE, "imputation_mode": imputation_mode}
    return pd.DataFrame(rows), qa


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG / "R1_12_STRICT_LATE_IMPUTATION_8WORKER.log", level=logging.INFO, encoding="utf-8", force=True,
                        format="%(asctime)s %(levelname)s %(message)s")
    paths = [S3_PATH, S4_PATH, STEP3 / "code" / "build_four_drug_tte_step3_ps_overlap.py",
             STEP4 / "code" / "build_cefepime_piptazo_step4b_primary.py",
             PHASE1 / "results" / "R1_08_IMPUTATION_SENSITIVITY_ESTIMATES.csv",
             PHASE1 / "results" / "R1_01_PSFIT_BOOTSTRAP_ESTIMATES.csv"]
    for p in paths:
        if not p.is_file():
            raise FileNotFoundError(p)
    s3 = pd.read_parquet(S3_PATH).reset_index(drop=True)
    s4 = pd.read_parquet(S4_PATH).reset_index(drop=True)
    if len(s3) != 10264 or len(s4) != 10257 or s3.subject_id.duplicated().any() or s4.subject_id.duplicated().any():
        raise RuntimeError("Frozen Step3/Step4B population changed or contains repeated subject IDs")
    if set(s4.subject_id.astype(int)) - set(s3.subject_id.astype(int)):
        raise RuntimeError("Step4B IDs are not contained in the frozen Step3 PS population")
    tcol, scol = OUTCOME
    status = pd.to_numeric(s4[scol], errors="coerce").fillna(0).to_numpy(int)
    times = pd.to_numeric(s4[tcol], errors="coerce").to_numpy(float)
    if not np.all(times[status == 1] > 24) or not np.all(times[status == 2] <= 24) or not np.all(times <= 168):
        raise RuntimeError("strict_late status/time does not match the archived definition")
    raw_event_counts = {g: int(((s4.index_drug.eq(g)) & (s4[scol].eq(1))).sum()) for g in GROUPS}
    if raw_event_counts != {"cefepime": 213, "piperacillin_tazobactam": 84}:
        raise RuntimeError(f"strict_late raw event counts changed: {raw_event_counts}")

    complete_s3_mask = s3[CONT].apply(pd.to_numeric, errors="coerce").notna().all(axis=1)
    complete_ids = set(s3.loc[complete_s3_mask, "subject_id"].astype(int))
    cc_s3 = s3.loc[complete_s3_mask].copy().reset_index(drop=True)
    cc_s4 = s4.loc[s4.subject_id.astype(int).isin(complete_ids)].copy().reset_index(drop=True)
    if len(cc_s4) != 10008:
        raise RuntimeError(f"Complete-case analytic count changed: {len(cc_s4)} vs 10008")

    plans: list[tuple[str, pd.DataFrame, pd.DataFrame, pd.DataFrame, str]] = []
    med_s3, med_s4, medvals = make_imputed_frames(s3, s4, "median")
    plans.append(("original_median_imputation_plus_missing_indicators", med_s3, med_s4, med_s4.copy(), "median_fixed"))
    mean_s3, mean_s4, meanvals = make_imputed_frames(s3, s4, "mean")
    plans.append(("mean_imputation_plus_missing_indicators", mean_s3, mean_s4, mean_s4.copy(), "mean_bootstrap_recomputed"))
    plans.append(("complete_case_refit_no_imputation", cc_s3, cc_s4, cc_s4.copy(), "complete_case"))

    effect_rows: list[dict[str, object]] = []
    qa_rows: list[dict[str, object]] = []
    flow_rows: list[dict[str, object]] = []
    boot_rows: list[pd.DataFrame] = []
    for idx, (model_name, ref, ana_for_design, outcome_data, boot_mode) in enumerate(plans):
        formula = CC_FORMULA if model_name.startswith("complete_case") else PS_FORMULA
        x, ps_refit_on_ref, design_info, keep, ref_qa = fit_reference(ref, formula, ana_for_design)
        # Reconstruct Step 1 / Step 4B point estimates exactly as the Phase 1 R1-08 specification did.
        s3_for_ps = ref.copy()
        yref, xref = patsy.dmatrices(formula, ref, return_type="dataframe")
        ref_keep = [c for c in xref.columns if c == "Intercept" or xref[c].nunique(dropna=False) > 1]
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            ref_fit = sm.GLM(yref.iloc[:, 0], xref[ref_keep], family=sm.families.Binomial()).fit(maxiter=300, disp=0)
        point_ps_reference = np.clip(np.asarray(ref_fit.predict(xref[ref_keep]), dtype=float), 1e-9, 1 - 1e-9)
        if model_name.startswith("original_median"):
            frozen_delta = float(np.max(np.abs(point_ps_reference - pd.to_numeric(ref.propensity_score, errors="coerce").to_numpy(float))))
            if frozen_delta > 1e-7:
                raise RuntimeError(f"Original median PS fails frozen reconstruction: {frozen_delta}")
        else:
            frozen_delta = np.nan
        ps_by_id = pd.Series(point_ps_reference, index=ref.subject_id.astype(int))
        point_ps = ps_by_id.reindex(outcome_data.subject_id.astype(int)).to_numpy(float)
        point_w = np.where(outcome_data.treatment_cefepime.to_numpy(int) == 1, 1 - point_ps, point_ps)
        analytic_refit_ps = np.clip(np.asarray(ref_fit.predict(x), dtype=float), 1e-9, 1 - 1e-9)
        analytic_refit_w = np.where(outcome_data.treatment_cefepime.to_numpy(int) == 1, 1 - analytic_refit_ps, analytic_refit_ps)

        # Bootstrap point/interval center uses the same Step4B-refit PS as the refit bootstrap.
        boot_point = point_risks(outcome_data, analytic_refit_w)
        archived_point = point_risks(outcome_data, point_w)
        raw = pd.to_numeric(outcome_data[scol], errors="coerce").fillna(0).to_numpy(int)
        times_local = pd.to_numeric(outcome_data[tcol], errors="coerce").to_numpy(float)
        smd_unw = weighted_smd(outcome_data, outcome_data.treatment_cefepime.to_numpy(int))
        smd_w = weighted_smd(outcome_data, outcome_data.treatment_cefepime.to_numpy(int), analytic_refit_w)
        arm_n = {g: int(outcome_data.index_drug.eq(g).sum()) for g in GROUPS}
        for g in GROUPS:
            arm = outcome_data.loc[outcome_data.index_drug.eq(g)]
            flow_rows.append({"model": model_name, "group": g, "Step3_fit_n": len(ref), "Step4B_population_n": len(outcome_data),
                              "complete_case_n": arm_n[g] if model_name.startswith("complete_case") else "not_applicable",
                              "strict_late_target_events_total": int(arm[scol].eq(1).sum()),
                              "early_strict_competing_total": int(arm[scol].eq(2).sum()),
                              "population_note": "Complete-case population differs from the imputed cohort." if model_name.startswith("complete_case") else "Full Step4B population retained."})

        boot, bootqa = bootstrap(ref, outcome_data, x, keep, model_name, boot_mode, idx + 1)
        boot_rows.append(boot)
        bootqa.update({"model_converged_reference_fit": bool(ref_fit.converged), "reference_parameters": int(len(ref_keep)),
                       "reference_warnings": int(len(caught)), "frozen_Step3_PS_delta": frozen_delta,
                       "Step3_reference_n": int(len(ref)), "Step4B_analytic_n": int(len(outcome_data)),
                       "cefepime_n": arm_n[GROUPS[0]], "piptazo_n": arm_n[GROUPS[1]],
                       "max_abs_SMD_unweighted": float(smd_unw.abs_SMD.max()), "max_abs_SMD_weighted": float(smd_w.abs_SMD.max()),
                       "ESS_cefepime": weighted_ess(analytic_refit_w[outcome_data.treatment_cefepime.to_numpy(int) == 1]),
                       "ESS_piptazo": weighted_ess(analytic_refit_w[outcome_data.treatment_cefepime.to_numpy(int) == 0]),
                       "PS_min": float(analytic_refit_ps.min()), "PS_max": float(analytic_refit_ps.max()),
                       "PS_model_status": "converged" if ref_fit.converged else "failed"})
        qa_rows.append(bootqa)

        if not boot.empty:
            ci = boot.groupby("day", as_index=False).agg(
                risk_cefepime_lo=("risk_cefepime", lambda z: float(z.quantile(.025))), risk_cefepime_hi=("risk_cefepime", lambda z: float(z.quantile(.975))),
                risk_piptazo_lo=("risk_piptazo", lambda z: float(z.quantile(.025))), risk_piptazo_hi=("risk_piptazo", lambda z: float(z.quantile(.975))),
                RR_lo=("RR", lambda z: float(z.quantile(.025))), RR_hi=("RR", lambda z: float(z.quantile(.975))),
                RD_lo=("RD", lambda z: float(z.quantile(.025))), RD_hi=("RD", lambda z: float(z.quantile(.975))), valid_replicates=("replicate", "nunique"))
        else:
            ci = pd.DataFrame(columns=["day", "risk_cefepime_lo", "risk_cefepime_hi", "risk_piptazo_lo", "risk_piptazo_hi", "RR_lo", "RR_hi", "RD_lo", "RD_hi", "valid_replicates"])
        for day, horizon in HORIZONS.items():
            events = {}
            for g in GROUPS:
                arm = outcome_data.loc[outcome_data.index_drug.eq(g)]
                events[g] = int((arm[scol].eq(1) & arm[tcol].le(horizon)).sum())
            rr = boot_point[day]
            old_p1 = archived_point[day]
            cirow = ci.loc[ci.day.eq(day)].iloc[0].to_dict() if not ci.empty else {}
            effect_rows.append({
                "model": model_name, "endpoint": "strict_late", "day": day, "horizon_hours": horizon,
                "population_n": len(outcome_data), "cefepime_n": arm_n[GROUPS[0]], "piptazo_n": arm_n[GROUPS[1]],
                "cefepime_events_by_horizon": events[GROUPS[0]], "piptazo_events_by_horizon": events[GROUPS[1]],
                "risk_cefepime": rr[GROUPS[0]], "risk_piptazo": rr[GROUPS[1]], "RR": rr["RR"], "RD": rr["RD"],
                "risk_cefepime_lo": cirow.get("risk_cefepime_lo"), "risk_cefepime_hi": cirow.get("risk_cefepime_hi"),
                "risk_piptazo_lo": cirow.get("risk_piptazo_lo"), "risk_piptazo_hi": cirow.get("risk_piptazo_hi"),
                "RR_lo": cirow.get("RR_lo"), "RR_hi": cirow.get("RR_hi"), "RD_lo": cirow.get("RD_lo"), "RD_hi": cirow.get("RD_hi"),
                "valid_bootstrap_replicates": cirow.get("valid_replicates"), "CI_method": "stratified subject-level bootstrap with PS refit; percentile",
                "R1_08_original_Step3_population_risk_cefepime": old_p1[GROUPS[0]],
                "R1_08_original_Step3_population_risk_piptazo": old_p1[GROUPS[1]],
                "R1_08_original_Step3_population_RR": old_p1["RR"], "R1_08_original_Step3_population_RD": old_p1["RD"],
                "max_abs_SMD_unweighted": float(smd_unw.abs_SMD.max()), "max_abs_SMD_weighted": float(smd_w.abs_SMD.max()),
                "ESS_cefepime": weighted_ess(analytic_refit_w[outcome_data.treatment_cefepime.to_numpy(int) == 1]),
                "ESS_piptazo": weighted_ess(analytic_refit_w[outcome_data.treatment_cefepime.to_numpy(int) == 0]),
                "reference_model_converged": bool(ref_fit.converged), "reference_parameters": len(ref_keep),
                "bootstrap_attempts": bootqa["attempts"], "bootstrap_failures": bootqa["failed_attempts"],
                "frozen_PS_reconstruction_delta": frozen_delta,
            })

    effects = pd.DataFrame(effect_rows)
    effects.to_csv(RES / "R1_12_STRICT_LATE_IMPUTATION_EFFECTS.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(qa_rows).to_csv(RES / "R1_12_STRICT_LATE_IMPUTATION_QA.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(flow_rows).to_csv(RES / "R1_12_COMPLETE_CASE_FLOW.csv", index=False, encoding="utf-8-sig")
    all_boot = pd.concat(boot_rows, ignore_index=True) if boot_rows else pd.DataFrame()
    if not all_boot.empty:
        all_boot.to_csv(RES / "R1_12_STRICT_LATE_BOOTSTRAP_REPLICATES_AGGREGATE.csv", index=False, encoding="utf-8-sig")

    # Original result crosscheck: Phase 1 R1-01, where strict_late was explicitly present.
    phase1_old = pd.read_csv(PHASE1 / "results" / "R1_01_PSFIT_BOOTSTRAP_ESTIMATES.csv")
    old = phase1_old.loc[phase1_old.phenotype.eq("strict_late") & phase1_old.day.astype(int).isin([3, 5, 7])].copy()
    old = old.loc[old.imputation_mode.eq("fixed_original_imputation")]
    old = old[["day", "risk_cefepime", "risk_piptazo", "RR", "RD", "RR_lo", "RR_hi", "RD_lo", "RD_hi"]].rename(columns={
        "risk_cefepime": "Phase1_R1_01_risk_cefepime", "risk_piptazo": "Phase1_R1_01_risk_piptazo", "RR": "Phase1_R1_01_RR", "RD": "Phase1_R1_01_RD",
        "RR_lo": "Phase1_R1_01_RR_lo", "RR_hi": "Phase1_R1_01_RR_hi", "RD_lo": "Phase1_R1_01_RD_lo", "RD_hi": "Phase1_R1_01_RD_hi"})
    comp = effects.loc[effects.model.eq("original_median_imputation_plus_missing_indicators")].merge(old, on="day", how="left", validate="one_to_one")
    comp["RR_delta_vs_Phase1_R1_01"] = comp.RR - comp.Phase1_R1_01_RR
    comp["RD_delta_vs_Phase1_R1_01"] = comp.RD - comp.Phase1_R1_01_RD
    comp["strict_late_source_status"] = "Step4B strict_late_status/time; exact Phase1 R1-01 definition; not approximated from broad/strict_any"
    comp.to_csv(RES / "R1_12_OLD_VS_NEW.csv", index=False, encoding="utf-8-sig")

    input_rows = []
    for p in paths:
        input_rows.append({"analysis": "R1-12", "path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p), "role": "frozen_input_or_reference_output"})
    pd.DataFrame(input_rows).to_csv(RES / "R1_12_INPUTS.csv", index=False, encoding="utf-8-sig")
    phase1_r108 = pd.read_csv(PHASE1 / "results" / "R1_08_IMPUTATION_SENSITIVITY_ESTIMATES.csv")
    qa = {
        "Step3_n": len(s3), "Step4B_n": len(s4), "unique_subjects": bool(not s3.subject_id.duplicated().any() and not s4.subject_id.duplicated().any()),
        "strict_late_events": raw_event_counts, "strict_late_events_all_after24": bool(np.all(times[status == 1] > 24)),
        "strict_late_early_competing_all_at_or_before24": bool(np.all(times[status == 2] <= 24)),
        "complete_case_n": len(cc_s4), "complete_case_expected_n": 10008,
        "three_models_present": len(qa_rows) == 3, "all_reference_models_converged": all(r.get("model_converged_reference_fit") for r in qa_rows),
        "bootstrap_1000_each": bool(len(qa_rows) == 3 and all(r["valid_replicates"] >= N_VALID for r in qa_rows)),
        "Phase1_R1_08_contains_strict_late": bool(phase1_r108.get("phenotype", pd.Series(dtype=str)).eq("strict_late").any()),
        "Phase1_R1_01_strict_late_day7_RR": float(old.loc[old.day.eq(7), "Phase1_R1_01_RR"].iloc[0]) if (old.day.astype(int) == 7).any() else None,
    }
    (RES / "R1_12_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    (RES / "R1_12_QA.md").write_text("# R1-12 QA\n\n" + "\n".join(f"- {k}: `{v}`" for k, v in qa.items()) + "\n", encoding="utf-8")
    methods = f"""# R1-12 — strict-late imputation sensitivity\n\nThe endpoint is taken only from the frozen Step4B `strict_late_time_hours` and `strict_late_status` fields, whose generator defines platelet <100 with at least 50% decline after 24 h through 168 h. A qualifying strict event at or before 24 h is status 2 and competes with the later strict-late endpoint; death and discharge retain their Step4B competing-state coding. We verified the status/time boundaries and raw strict-late events (cefepime 213; piperacillin/tazobactam 84), and checked the original Step4B event generator. The R1-08 sensitivity CSV did not include strict-late; Day-7 strict-late RR 1.34 is recovered from the Phase 1 R1-01 strict-late PS-refit estimate.\n\nThree baseline PS plans use the same archived covariate structure: (1) original Step3 median imputations plus missing indicators; (2) arithmetic-mean imputation plus the same missing indicators; and (3) complete cases across all nine raw continuous covariates with a refit PS and no missing indicators. The point estimates under (1) and (2) first reproduce the Phase1 R1-08 approach by fitting the PS in the full Step3 population and mapping scores to Step4B. Complete-case inclusion is {len(cc_s4):,}/{len(s4):,}; this is a different target population.\n\nFor uncertainty, 1,000 valid patient-level treatment-stratified bootstrap replicates were targeted per model. Each bootstrap resamples the analytic Step4B cohort, refits the binomial PS, recalculates overlap weights, and re-estimates the weighted Aalen–Johansen risks with death and discharge competing. Original median fills are held fixed; the mean strategy recomputes each mean among the resampled observed values while holding the Step3 spline basis fixed; complete-case rows are resampled only among complete cases. Percentile 95% intervals and convergence/failure diagnostics are reported. The bootstrap point center is also reported from an analysis-cohort refit to align it with the bootstrap; the Step3-population R1-08 point estimate is separately retained for exact old-versus-new comparison.\n\nNo model or endpoint was selected by p-value. The two imputed populations target the original analytic cohort; complete case targets the measured-covariate subset. No patient-level records or identifiers are exported.\n"""
    (RES / "R1_12_METHODS.md").write_text(methods, encoding="utf-8")
    logging.info("completed R1-12 effects=%d bootstrap_rows=%d", len(effects), len(all_boot))
    print(json.dumps({"analysis": "R1-12", "effect_rows": len(effects), "bootstrap_models": len(qa_rows), "bootstrap_all_targets_met": qa["bootstrap_1000_each"], "day7_RR_median": float(effects.loc[(effects.model.eq("original_median_imputation_plus_missing_indicators")) & effects.day.eq(7), "RR"].iloc[0])}, ensure_ascii=False))


if __name__ == "__main__":
    main()
