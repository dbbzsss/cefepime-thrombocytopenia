from __future__ import annotations

"""R1-14: baseline-confounder-adjusted first administered cefepime dose comparison."""

import json
import logging
import multiprocessing as mp
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

# The independent bootstrap fits use process-level parallelism with BLAS capped.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm

from phase2_common import (
    RES, LOG, STEP1, STEP2, STEP3, STEP4, S4_PATH, ADM_PATH, GROUPS, HORIZONS,
    aj_curve, cif_at, weighted_ess, sha256, safe_count,
)

SEED = 20261201
N_VALID = 1000
MAX_ATTEMPTS = 1800
BOOTSTRAP_WORKERS = 12
BOOTSTRAP_BATCH_SIZE = 32
DOSE_GROUPS = ["lower_or_renal_adjusted_le1000mg", "standard_2000mg"]
MG_UNITS = {"mg": 1.0, "milligram": 1.0, "milligrams": 1.0, "g": 1000.0, "gram": 1000.0,
            "grams": 1000.0, "mcg": .001, "ug": .001, "microgram": .001, "micrograms": .001}
CONT = ["age", "baseline_platelet", "creatinine", "BUN", "WBC", "hemoglobin", "lactate", "total_bilirubin", "hospital_day_at_index"]
CATS = ["sex_ps", "hospital_service_ps", "careunit_ps", "ANC_status"]
EXCLUDED_UNTIMED_DIAGNOSES = ["dx_sepsis_or_bacteremia", "dx_pneumonia_or_lower_respiratory_infection", "dx_urinary_tract_infection",
                              "dx_intraabdominal_or_biliary_infection", "dx_skin_soft_tissue_or_wound_infection", "dx_febrile_neutropenia"]
BINARY = ["RRT_prior24h", "ICU_status_at_index", "vasopressor_prior24h", "invasive_mechanical_ventilation_prior24h",
          "prior_CKD", "vancomycin_prior24h", "linezolid_prior24h", "heparin_or_LMWH_prior24h"]
FORMULA = "dose_2g ~ " + " + ".join([f"cr({x}_dose_imp, df=3, constraints='center')" for x in CONT] + [f"{x}_dose_missing" for x in CONT] + [f"C({x})" for x in CATS] + BINARY)
ENDPOINTS = {
    "strict_late": ("strict_late_time_hours", "strict_late_status"),
    "strict_any": ("strict_any_time_hours", "strict_any_status"),
    "broad_any_lt100": ("any_lt100_time_hours", "any_lt100_status"),
    "severe_lt50": ("severe_time_hours", "severe_status"),
}

_BOOT_DOSE_Y: np.ndarray | None = None
_BOOT_DOSE_X: np.ndarray | None = None
_BOOT_OUTCOMES: dict[str, tuple[np.ndarray, np.ndarray]] | None = None


def _init_dose_bootstrap_worker(x: np.ndarray, y: np.ndarray, outcomes: dict[str, tuple[np.ndarray, np.ndarray]]) -> None:
    global _BOOT_DOSE_X, _BOOT_DOSE_Y, _BOOT_OUTCOMES
    _BOOT_DOSE_X, _BOOT_DOSE_Y, _BOOT_OUTCOMES = x, y, outcomes


def _dose_bootstrap_one(task: tuple[int, np.ndarray]) -> tuple[int, list[dict[str, object]], str | None]:
    attempt_id, counts = task
    if _BOOT_DOSE_X is None or _BOOT_DOSE_Y is None or _BOOT_OUTCOMES is None:
        raise RuntimeError("dose_bootstrap_worker_not_initialized")
    y, x = _BOOT_DOSE_Y, _BOOT_DOSE_X
    try:
        _, weights, _ = fit_ps(x, y, counts)
        rows = []
        for endpoint, (times, status) in _BOOT_OUTCOMES.items():
            risks = {}
            for flag in (1, 0):
                ix = y == flag
                ut, cif = aj_curve(times[ix], status[ix], (weights * counts)[ix])
                risks[flag] = {day: cif_at(ut, cif, horizon) for day, horizon in HORIZONS.items()}
            for day, horizon in HORIZONS.items():
                a, b = risks[1][day], risks[0][day]
                rows.append({"attempt_id": attempt_id, "endpoint": endpoint, "day": day,
                             "risk_2000mg": a, "risk_le1000mg": b,
                             "RR_2000_vs_le1000": a / b if b > 0 else np.nan,
                             "RD_2000_minus_le1000": a - b,
                             "events_2000mg": int(((y == 1) & (status == 1) & (times <= horizon)).sum()),
                             "events_le1000mg": int(((y == 0) & (status == 1) & (times <= horizon)).sum())})
        if not np.isfinite(pd.DataFrame(rows)[["risk_2000mg", "risk_le1000mg", "RD_2000_minus_le1000"]].to_numpy(float)).all():
            raise RuntimeError("nonfinite_dose_effect")
        return attempt_id, rows, None
    except Exception as exc:
        label = str(exc).split(":", 1)[0][:80] or type(exc).__name__
        return attempt_id, [], label


def dose_factor(unit: object) -> float:
    u = str(unit or "").strip().lower().replace("μ", "u").replace("µ", "u").replace(" ", "")
    return MG_UNITS.get(u, np.nan)


def prepare_data(s4: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    admin = pd.read_parquet(ADM_PATH)
    admin = admin.loc[admin.study_drug.eq("cefepime")].copy()
    admin["charttime"] = pd.to_datetime(admin.charttime, errors="coerce")
    cef = s4.loc[s4.index_drug.eq("cefepime")].copy().reset_index(drop=True)
    cef["index_time"] = pd.to_datetime(cef.index_time, errors="coerce")
    merged = cef[["subject_id", "hadm_id", "index_time"]].merge(admin, on=["subject_id", "hadm_id"], how="left", validate="one_to_many")
    merged["admin_hours"] = (merged.charttime - merged.index_time).dt.total_seconds() / 3600.0
    merged = merged.loc[merged.admin_hours.ge(0) & merged.admin_hours.le(168)].copy()
    merged["dose_numeric"] = pd.to_numeric(merged.dose_given, errors="coerce")
    merged["factor_to_mg"] = merged.dose_given_unit.map(dose_factor)
    merged["dose_mg"] = merged.dose_numeric * merged.factor_to_mg
    merged["valid_mg"] = merged.dose_mg.gt(0) & np.isfinite(merged.dose_mg)
    merged = merged.sort_values(["subject_id", "charttime", "emar_id", "emar_seq"], kind="mergesort")
    first = merged.groupby("subject_id", sort=False).head(1).copy()
    first = first[["subject_id", "charttime", "admin_hours", "dose_given", "dose_given_unit", "dose_numeric", "dose_mg", "valid_mg", "route_prescription", "route_pharmacy", "route_source"]].rename(columns={
        "charttime": "first_admin_time", "admin_hours": "first_admin_hours", "dose_given": "first_dose_raw", "dose_given_unit": "first_dose_unit", "dose_numeric": "first_dose_numeric", "dose_mg": "first_dose_mg", "valid_mg": "first_dose_valid_mg"})
    dose = cef.merge(first, on="subject_id", how="left", validate="one_to_one")
    dose["dose_group"] = np.select([dose.first_dose_valid_mg & dose.first_dose_mg.le(1000), dose.first_dose_valid_mg & dose.first_dose_mg.eq(2000)], [DOSE_GROUPS[0], DOSE_GROUPS[1]], default="other_or_unavailable")
    dose = dose.loc[dose.dose_group.isin(DOSE_GROUPS)].copy().reset_index(drop=True)
    dose["dose_2g"] = dose.dose_group.eq(DOSE_GROUPS[1]).astype(int)
    for raw in CONT:
        values = pd.to_numeric(dose[raw], errors="coerce")
        median = float(values.median())
        dose[f"{raw}_dose_imp"] = values.fillna(median)
        dose[f"{raw}_dose_missing"] = values.isna().astype(int)
    for c in CATS:
        dose[c] = dose[c].fillna("Unknown").astype(str).replace("", "Unknown")
    for c in BINARY:
        dose[c] = pd.to_numeric(dose[c], errors="coerce").fillna(0)
    return dose, merged


def calc_smd(frame: pd.DataFrame, y: np.ndarray, weights: np.ndarray | None = None) -> pd.DataFrame:
    wt = np.ones(len(frame), float) if weights is None else np.asarray(weights, float)
    feats: dict[str, np.ndarray] = {x: pd.to_numeric(frame[f"{x}_dose_imp"], errors="coerce").to_numpy(float) for x in CONT}
    for x in BINARY:
        feats[x] = pd.to_numeric(frame[x], errors="coerce").fillna(0).to_numpy(float)
    for c in CATS:
        v = frame[c].astype(str)
        for lev in sorted(v.unique()):
            feats[f"{c}={lev}"] = v.eq(lev).to_numpy(float)
    rows = []
    for name, x in feats.items():
        means, vars_ = [], []
        for arm in (1, 0):
            ix = (np.asarray(y) == arm) & np.isfinite(x) & (wt > 0)
            mu = float(np.average(x[ix], weights=wt[ix])) if ix.any() else np.nan
            var = float(np.average(np.square(x[ix] - mu), weights=wt[ix])) if ix.any() else np.nan
            means.append(mu); vars_.append(var)
        den = np.sqrt((vars_[0] + vars_[1]) / 2)
        val = (means[0] - means[1]) / den if den > 0 else (0.0 if means[0] == means[1] else np.nan)
        rows.append({"covariate": name, "mean_2000mg": means[0], "mean_le1000mg": means[1], "SMD": val, "abs_SMD": abs(val) if np.isfinite(val) else np.nan})
    return pd.DataFrame(rows)


def covariate_time_audit() -> pd.DataFrame:
    rows = [
        {"variable": "dose_2g", "role": "dose exposure", "source": "Step1 strict-IV eMAR administration matched to frozen Step4B index_time", "time_rule": "first valid administered dose; all 6,362 observed first administrations are at index time", "status": "confirmed at time zero", "model_action": "retained; group definitions unchanged"},
        {"variable": "age", "role": "continuous", "source": "Step1 first-initiator master; MIMIC patient anchor age/year", "time_rule": "calculated at index calendar year", "status": "available at index", "model_action": "retained"},
        {"variable": "baseline_platelet", "role": "continuous", "source": "Step1 blood platelet labevents", "time_rule": "nearest valid measure in [index_time-24 h, index_time)", "status": "confirmed pre-index", "model_action": "retained"},
        {"variable": "creatinine; BUN; WBC; hemoglobin; lactate; total_bilirubin", "role": "continuous", "source": "Step2 same-admission blood labevents joined to d_labitems", "time_rule": "charttime in [index_time-24 h, index_time); latest value except lactate uses maximum in the same pre-index window", "status": "confirmed pre-index", "model_action": "retained"},
        {"variable": "hospital_day_at_index", "role": "continuous", "source": "Step2 admissions.admittime and frozen index_time", "time_rule": "index_time minus admission time", "status": "available at index", "model_action": "retained"},
        {"variable": "sex_ps", "role": "categorical", "source": "MIMIC patients.gender", "time_rule": "static demographic field", "status": "baseline", "model_action": "retained"},
        {"variable": "hospital_service_ps", "role": "categorical", "source": "MIMIC services.transfertime", "time_rule": "most recent service record with transfertime <= index_time", "status": "confirmed at index", "model_action": "retained"},
        {"variable": "careunit_ps", "role": "categorical", "source": "MIMIC transfers.intime/outtime", "time_rule": "latest transfer covering index_time (intime <= index_time <= outtime)", "status": "confirmed at index", "model_action": "retained"},
        {"variable": "ANC_status", "role": "categorical", "source": "Step2 pre-index ANC from blood labevents", "time_rule": "ANC charttime in [index_time-24 h, index_time); category derived from that value", "status": "confirmed pre-index", "model_action": "retained"},
        {"variable": "ICU_status_at_index", "role": "binary", "source": "MIMIC ICU icustays.intime/outtime", "time_rule": "ICU stay covers index_time", "status": "confirmed at index", "model_action": "retained"},
        {"variable": "vasopressor_prior24h; invasive_mechanical_ventilation_prior24h; RRT_prior24h", "role": "binary", "source": "Step2 ICU inputevents/procedureevents", "time_rule": "support starttime < index_time and endtime >= index_time-24 h; cancelled/rewrite/error rows excluded", "status": "confirmed pre-index", "model_action": "retained"},
        {"variable": "prior_CKD", "role": "binary", "source": "Step3 prior_diagnosis_flags from diagnoses_icd linked to admissions", "time_rule": "only admissions with dischtime < index_time contribute", "status": "confirmed from previously discharged admissions", "model_action": "retained"},
        {"variable": "vancomycin_prior24h; linezolid_prior24h; heparin_or_LMWH_prior24h", "role": "binary", "source": "Step2 eMAR confirmed administrations", "time_rule": "administration charttime in [index_time-24 h, index_time)", "status": "confirmed pre-index", "model_action": "retained"},
    ]
    rows.extend({"variable": variable, "role": "infection diagnosis", "source": "Step2 diagnoses_icd linked to index admission hadm_id", "time_rule": "same-admission code has no diagnosis-entry timestamp", "status": "pre-index availability not confirmable", "model_action": "excluded from corrected dose PS"} for variable in EXCLUDED_UNTIMED_DIAGNOSES)
    return pd.DataFrame(rows)


def fit_ps(x: np.ndarray, y: np.ndarray, counts: np.ndarray) -> tuple[np.ndarray, np.ndarray, dict[str, object]]:
    supported = counts > 0
    if np.unique(y[supported]).size != 2:
        raise RuntimeError("one_dose_group_absent")
    zero = np.ptp(x[supported], axis=0) == 0
    zero[0] = False
    keep = ~zero
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fit = sm.GLM(y.astype(float), x[:, keep], family=sm.families.Binomial(), freq_weights=counts).fit(maxiter=300, disp=0)
    ps = np.asarray(fit.predict(x[:, keep]), float)
    if not fit.converged or not np.isfinite(ps).all():
        raise RuntimeError("dose_PS_nonconvergence")
    ps = np.clip(ps, 1e-9, 1 - 1e-9)
    w = np.where(y == 1, 1 - ps, ps)
    return ps, w, {"converged": bool(fit.converged), "parameters": int(keep.sum()), "zero_dropped": int(zero.sum()), "warnings": len(caught), "max_abs_coefficient": float(np.max(np.abs(np.asarray(fit.params, float))))}


def estimates(frame: pd.DataFrame, weights: np.ndarray, multiplicity: np.ndarray | None = None) -> list[dict[str, object]]:
    y = frame.dose_2g.to_numpy(int)
    mult = np.ones(len(frame), float) if multiplicity is None else np.asarray(multiplicity, float)
    rows = []
    for ep, (tc, sc) in ENDPOINTS.items():
        risks = {}
        for group, flag in ((DOSE_GROUPS[1], 1), (DOSE_GROUPS[0], 0)):
            ix = y == flag
            ut, cif = aj_curve(frame.loc[ix, tc].to_numpy(float), frame.loc[ix, sc].to_numpy(int), (weights * mult)[ix])
            risks[group] = {d: cif_at(ut, cif, h) for d, h in HORIZONS.items()}
        for day, horizon in HORIZONS.items():
            a, b = risks[DOSE_GROUPS[1]][day], risks[DOSE_GROUPS[0]][day]
            rows.append({"endpoint": ep, "day": day, "risk_2000mg": a, "risk_le1000mg": b, "RR_2000_vs_le1000": a / b if b > 0 else np.nan, "RD_2000_minus_le1000": a - b,
                         "events_2000mg": int(((y == 1) & frame[sc].eq(1).to_numpy() & frame[tc].le(horizon).to_numpy()).sum()),
                         "events_le1000mg": int(((y == 0) & frame[sc].eq(1).to_numpy() & frame[tc].le(horizon).to_numpy()).sum())})
    return rows


def bootstrap(frame: pd.DataFrame, x: np.ndarray) -> tuple[pd.DataFrame, dict[str, object]]:
    y = frame.dose_2g.to_numpy(int)
    arms = {1: np.flatnonzero(y == 1), 0: np.flatnonzero(y == 0)}
    rng = np.random.default_rng(SEED)
    out = []
    failures: dict[str, int] = {}
    valid = attempts = 0
    started = time.time()
    outcomes = {name: (pd.to_numeric(frame[tc], errors="coerce").to_numpy(float),
                       pd.to_numeric(frame[sc], errors="coerce").fillna(0).to_numpy(int))
                for name, (tc, sc) in ENDPOINTS.items()}
    last_logged = 0
    context = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=BOOTSTRAP_WORKERS, mp_context=context,
                             initializer=_init_dose_bootstrap_worker, initargs=(x, y, outcomes)) as pool:
        while valid < N_VALID and attempts < MAX_ATTEMPTS:
            batch_n = min(BOOTSTRAP_BATCH_SIZE, MAX_ATTEMPTS - attempts)
            tasks = []
            for offset in range(batch_n):
                counts = np.zeros(len(frame), dtype=np.int64)
                for flag, ix in arms.items():
                    counts[ix] = rng.multinomial(len(ix), np.full(len(ix), 1 / len(ix)))
                tasks.append((attempts + offset + 1, counts))
            for _, estimates_now, error in pool.map(_dose_bootstrap_one, tasks, chunksize=1):
                attempts += 1
                if error is not None:
                    failures[error] = failures.get(error, 0) + 1
                else:
                    valid += 1
                    for row in estimates_now:
                        row["replicate"] = valid
                        row.pop("attempt_id", None)
                        out.append(row)
                if attempts - last_logged >= 100:
                    logging.info("dose bootstrap attempts=%d valid=%d failures=%s workers=%d", attempts, valid,
                                 json.dumps(failures, sort_keys=True), BOOTSTRAP_WORKERS)
                    last_logged = attempts
    qa = {"target_valid": N_VALID, "valid_replicates": valid, "attempts": attempts, "failed_attempts": attempts-valid,
          "convergence_rate": valid/attempts if attempts else 0.0, "failure_counts": json.dumps(failures, sort_keys=True), "seed": SEED,
          "unit": "subject_id, within first-dose category strata", "elapsed_seconds": round(time.time()-started, 1),
          "workers": BOOTSTRAP_WORKERS, "batch_size": BOOTSTRAP_BATCH_SIZE}
    return pd.DataFrame(out), qa


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG / "R1_14_DOSE_ANALYSIS_8WORKER.log", level=logging.INFO, encoding="utf-8", force=True,
                        format="%(asctime)s %(levelname)s %(message)s")
    inputs = [S4_PATH, ADM_PATH, STEP1 / "build_four_drug_tte_step1.py", STEP2 / "code" / "build_four_drug_tte_step2.py",
              STEP3 / "code" / "build_four_drug_tte_step3_ps_overlap.py", STEP4 / "code" / "build_cefepime_piptazo_step4b_primary.py",
              Path(__file__), Path(__file__).with_name("phase2_common.py")]
    for p in inputs:
        if not p.is_file(): raise FileNotFoundError(p)
    s4 = pd.read_parquet(S4_PATH).reset_index(drop=True)
    if len(s4) != 10257 or s4.subject_id.duplicated().any():
        raise RuntimeError("Frozen Step4B cohort changed or repeated subject_id")
    cef_all_n = int(s4.index_drug.eq("cefepime").sum())
    dose, pretrans = prepare_data(s4)
    if cef_all_n != 6362 or len(dose) < 1500 or dose.dose_group.nunique() != 2:
        raise RuntimeError("Dose cohort does not support two prespecified dose groups")
    if any(term in FORMULA for term in EXCLUDED_UNTIMED_DIAGNOSES):
        raise RuntimeError("An excluded same-admission diagnosis remains in the dose PS formula")
    time_audit = covariate_time_audit()
    if len(time_audit.loc[time_audit.status.str.startswith("pre-index availability not confirmable")]) != len(EXCLUDED_UNTIMED_DIAGNOSES):
        raise RuntimeError("Dose PS time-order audit does not account for all excluded diagnoses")
    time_audit.to_csv(RES / "R1_14_COVARIATE_TIME_AUDIT.csv", index=False, encoding="utf-8-sig")
    y, xdf = patsy.dmatrices(FORMULA, dose, return_type="dataframe")
    keep = [c for c in xdf.columns if c == "Intercept" or xdf[c].nunique(dropna=False) > 1]
    x = xdf[keep].to_numpy(float)
    y = dose.dose_2g.to_numpy(int)
    ps, w, fitqa = fit_ps(x, y, np.ones(len(dose), dtype=np.int64))
    if not fitqa["converged"]:
        raise RuntimeError("Dose propensity model did not converge")
    smd0, smd1 = calc_smd(dose, y), calc_smd(dose, y, w)
    balance = pd.concat([smd0.assign(phase="unweighted"), smd1.assign(phase="dose-OW-weighted")], ignore_index=True)
    balance.to_csv(RES / "R1_14_DOSE_COVARIATE_BALANCE.csv", index=False, encoding="utf-8-sig")

    flow = []
    for stage, n in [("cefepime Step4B cohort", cef_all_n), ("matched first actual cefepime administration 0-168h", int(pretrans.subject_id.nunique())),
                     ("actual first dose mg in prespecified categories", len(dose)), ("excluded other/missing dose categories", cef_all_n-len(dose))]:
        flow.append({"flow_stage": stage, "n": safe_count(n), "percent_of_cefepime_cohort": 100*n/cef_all_n})
    for group in DOSE_GROUPS:
        sub = dose.loc[dose.dose_group.eq(group)]
        flow.append({"flow_stage": "dose_group", "dose_group": group, "n": len(sub), "percent_of_cefepime_cohort": 100*len(sub)/cef_all_n,
                     "first_dose_median_mg": float(sub.first_dose_mg.median()), "first_dose_min_mg": float(sub.first_dose_mg.min()), "first_dose_max_mg": float(sub.first_dose_mg.max())})
    pd.DataFrame(flow).to_csv(RES / "R1_14_DOSE_COHORT_FLOW.csv", index=False, encoding="utf-8-sig")

    point = pd.DataFrame(estimates(dose, w))
    boot, bootqa = bootstrap(dose, x)
    ci = boot.groupby(["endpoint", "day"], as_index=False).agg(
        r1lo=("risk_2000mg", lambda v: v.quantile(.025)), r1hi=("risk_2000mg", lambda v: v.quantile(.975)),
        r0lo=("risk_le1000mg", lambda v: v.quantile(.025)), r0hi=("risk_le1000mg", lambda v: v.quantile(.975)),
        RRlo=("RR_2000_vs_le1000", lambda v: v.quantile(.025)), RRhi=("RR_2000_vs_le1000", lambda v: v.quantile(.975)),
        RDlo=("RD_2000_minus_le1000", lambda v: v.quantile(.025)), RDhi=("RD_2000_minus_le1000", lambda v: v.quantile(.975)), valid_replicates=("replicate", "nunique"))
    point = point.merge(ci, on=["endpoint", "day"], how="left", validate="one_to_one")
    point["dose_PS_model_converged"] = fitqa["converged"]
    point["model_parameters"] = fitqa["parameters"]
    point["max_abs_SMD_unweighted"] = float(smd0.abs_SMD.max())
    point["max_abs_SMD_weighted"] = float(smd1.abs_SMD.max())
    point["ESS_2000mg"] = weighted_ess(w[y == 1])
    point["ESS_le1000mg"] = weighted_ess(w[y == 0])
    point["dose_target_population"] = "cefepime users in 2000mg versus <=1000mg dose overlap population"
    point["interpretation"] = "exploratory baseline-adjusted weighted association; not a causal dose-response claim"
    point.to_csv(RES / "R1_14_ADJUSTED_FIRST_DOSE_EFFECTS.csv", index=False, encoding="utf-8-sig")
    if not boot.empty:
        boot.to_csv(RES / "R1_14_DOSE_BOOTSTRAP_REPLICATES_AGGREGATE.csv", index=False, encoding="utf-8-sig")

    # Renal-stratified estimates are transparent unweighted descriptive contrasts.
    renal_rows = []
    for renal_name, renal_flag in (("RRT_prior24h", pd.to_numeric(dose.RRT_prior24h, errors="coerce").fillna(0).eq(1)),
                                   ("coded_CKD", pd.to_numeric(dose.prior_CKD, errors="coerce").fillna(0).eq(1))):
        for stratum, mask in (("yes", renal_flag), ("no", ~renal_flag)):
            sub = dose.loc[mask].copy()
            if sub.dose_2g.nunique() < 2:
                renal_rows.append({"renal_stratifier": renal_name, "stratum": stratum, "status": "not_estimable_single_dose_group", "n": len(sub)})
                continue
            for ep, (tc, sc) in ENDPOINTS.items():
                rmap = {}
                for g, flag in (("2000mg", 1), ("<=1000mg", 0)):
                    ix = sub.dose_2g.eq(flag)
                    ut, cif = aj_curve(sub.loc[ix, tc].to_numpy(float), sub.loc[ix, sc].to_numpy(int), np.ones(int(ix.sum())))
                    rmap[g] = {d: cif_at(ut, cif, h) for d, h in HORIZONS.items()}
                    for day, horizon in HORIZONS.items():
                        ev = int((ix & sub[sc].eq(1) & sub[tc].le(horizon)).sum())
                        renal_rows.append({"renal_stratifier": renal_name, "stratum": stratum, "endpoint": ep, "day": day, "dose_group": g,
                            "n": safe_count(int(ix.sum())), "events": safe_count(ev), "unweighted_AJ_risk": rmap[g][day], "note": "descriptive only; no stratum-specific dose PS"})
                for day in HORIZONS:
                    r1, r0 = rmap["2000mg"][day], rmap["<=1000mg"][day]
                    renal_rows.append({"renal_stratifier": renal_name, "stratum": stratum, "endpoint": ep, "day": day, "dose_group": "contrast_2000mg_vs_le1000mg",
                        "risk_2000mg": r1, "risk_le1000mg": r0, "RR": r1/r0 if r0 > 0 else np.nan, "RD": r1-r0, "note": "crude stratified contrast; not a causal dose effect"})
    pd.DataFrame(renal_rows).to_csv(RES / "R1_14_RENAL_STRATIFIED_EFFECTS.csv", index=False, encoding="utf-8-sig")

    # Cumulative actual dose is summarized only strictly before first strict outcome/competing/censor time.
    joined = pretrans.merge(dose[["subject_id", "strict_any_time_hours"]], on="subject_id", how="inner", validate="many_to_one")
    joined = joined.loc[joined.admin_hours.lt(pd.to_numeric(joined.strict_any_time_hours, errors="coerce")) & joined.valid_mg].copy()
    cumulative = joined.groupby("subject_id").agg(cumulative_mg_before_first_strict_transition=("dose_mg", "sum"), administrations_before_transition=("dose_mg", "size")).reset_index()
    cumulative_out = pd.DataFrame([{"metric": "cumulative_actual_dose_before_strict_any_or_competing_transition", "n_with_valid_pretransition_admin": int(cumulative.subject_id.nunique()),
        "median_cumulative_mg": float(cumulative.cumulative_mg_before_first_strict_transition.median()), "q1_mg": float(cumulative.cumulative_mg_before_first_strict_transition.quantile(.25)),
        "q3_mg": float(cumulative.cumulative_mg_before_first_strict_transition.quantile(.75)), "interpretation": "descriptive only; cumulative exposure varies with follow-up time and was not used as baseline exposure"}])
    route = []
    for col in ["route_prescription", "route_pharmacy", "route_source"]:
        xroute = dose[col].fillna("").astype(str)
        route.append({"field": col, "available_n": int(xroute.ne("").sum()), "missing_n": int(xroute.eq("").sum()), "unique_nonmissing_category_n": int(xroute[xroute.ne("")].nunique()), "use_note": "route labels do not establish infusion duration or intermittent versus continuous infusion"})
    route.extend([
        {"field": "actual first dose", "available_n": int(dose.first_dose_valid_mg.sum()), "missing_n": int((~dose.first_dose_valid_mg).sum()), "unique_nonmissing_category_n": int(dose.first_dose_mg.nunique()), "use_note": "explicit mg/g/mcg unit conversion only"},
        {"field": "infusion start/end or duration", "available_n": 0, "missing_n": len(dose), "unique_nonmissing_category_n": 0, "use_note": "not present in the frozen strict IV administration file; not inferred"},
        {"field": "cefepime serum concentration", "available_n": 0, "missing_n": len(dose), "unique_nonmissing_category_n": 0, "use_note": "not present in these inputs"},
    ])
    pd.DataFrame(route).to_csv(RES / "R1_14_ADMINISTRATION_FEASIBILITY.csv", index=False, encoding="utf-8-sig")
    cumulative_out.to_csv(RES / "R1_14_CUMULATIVE_DOSE_PRETRANSITION.csv", index=False, encoding="utf-8-sig")

    inputs_out = [{"analysis": "R1-14", "path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p), "role": "frozen_input_or_generator"} for p in inputs]
    pd.DataFrame(inputs_out).to_csv(RES / "R1_14_INPUTS.csv", index=False, encoding="utf-8-sig")
    qa = {"Step4B_cefepime_n": cef_all_n, "analyzed_dose_n": len(dose), "dose_groups": {g: int(dose.dose_group.eq(g).sum()) for g in DOSE_GROUPS},
          "first_actual_admin_match": int(dose.subject_id.nunique()), "dose_PS_converged": bool(fitqa["converged"]), "bootstrap_valid": bootqa["valid_replicates"],
          "bootstrap_attempts": bootqa["attempts"], "bootstrap_failures": bootqa["failed_attempts"], "bootstrap_target_met": bootqa["valid_replicates"] >= N_VALID,
          "bootstrap_unit": bootqa["unit"], "bootstrap_seed": SEED, "bootstrap_workers": BOOTSTRAP_WORKERS,
          "not_using_Cef_vs_PTZ_OW": True, "dose_groups_predefined": "<=1000 mg versus exactly 2000 mg; other dose values excluded and counted",
           "postoutcome_cumulative_dose_not_used_as_baseline": True, "infusion_duration_available": False,
           "excluded_untimed_same_admission_diagnoses": EXCLUDED_UNTIMED_DIAGNOSES, "time_order_audit_rows": int(len(time_audit)),
           "retained_baseline_covariates_time_reviewed": True, "dose_PS_formula": FORMULA}
    (RES / "R1_14_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    (RES / "R1_14_QA.md").write_text("# R1-14 QA\n\n" + "\n".join(f"- {k}: `{v}`" for k, v in qa.items()) + "\n", encoding="utf-8")
    methods = f"""# R1-14 — time-ordered cefepime dose analysis\n\nThe cohort remains the 6,362 frozen Step4B cefepime initiators. The first actual strict-IV administration remains the time-zero dose; dose mass is converted only for explicit mg, g, and mcg/µg units. The prespecified groups remain exactly 2,000 mg and ≤1,000 mg; other or unavailable doses remain excluded from this pairwise contrast and counted in cohort flow. All observed first administrations coincide with Step4B index time.\n\nThe original dose-specific overlap-weighted design, endpoints, competing-risk status/time, 72/120/168-hour horizons, percentile bootstrap, dose strata, seed and batch implementation are retained. The binomial PS and overlap weights are re-fitted in every treatment-stratified patient bootstrap replicate. Six infection flags derived from same-admission ICD codes are removed because those codes have no diagnosis-entry timestamp. The remaining covariates were checked against their source-generation rules: labs and ANC use the 24-hour pre-index window; prior_CKD uses only previously discharged admissions; support and co-medications use pre-index windows; service/care unit and ICU status are evaluated at index; age and sex are baseline fields. Missing continuous values retain cohort-median imputation plus missing indicators, categorical missing values remain “Unknown,” and binary missing values remain coded as zero. Full field-level lineage is in R1_14_COVARIATE_TIME_AUDIT.csv.\n\nThe analysis reports weighted absolute risk, RR, RD, percentile 95% intervals, effective sample sizes and full pre/post-weighting SMDs for strict-late, strict-any, broad any-time <100 and severe <50 at Days 3, 5 and 7. The dose-overlap estimand applies only to cefepime users with covariate overlap between the prespecified dose categories. Results are exploratory associations, not causal dose-response effects. The dose bootstrap is treatment-stratified subject resampling with a refit dose PS and recomputed overlap weights on each replicate; original seed {SEED}, target {N_VALID} valid replicates, batch size {BOOTSTRAP_BATCH_SIZE}, maximum attempts {MAX_ATTEMPTS}, and {BOOTSTRAP_WORKERS} workers are unchanged.\n\nCumulative actual dose remains descriptive and is censored strictly before the first strict outcome/competing/censor transition; it is not used as a baseline exposure. The frozen administration source has no infusion duration/start-end fields or cefepime concentrations, so neither infusion mode nor serum exposure is inferred.\n"""
    (RES / "R1_14_METHODS.md").write_text(methods, encoding="utf-8")
    logging.info("R1-14 complete: n=%d bootstrap_valid=%d", len(dose), bootqa["valid_replicates"])
    print(json.dumps({"analysis": "R1-14", "dose_n": len(dose), "groups": qa["dose_groups"], "bootstrap_valid": bootqa["valid_replicates"], "target_met": qa["bootstrap_target_met"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
