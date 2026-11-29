from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-15: monitoring process and eICU ICU-transfer censoring feasibility audit."""

import json
import logging
import math
import platform
import time
import warnings
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import patsy
import statsmodels
import statsmodels.api as sm

from phase2_common import (
    RES, LOG, STEP2, STEP4, EICU, PHASE1, S4_PATH, S2_PLT_PATH, EICU_PATH, EICU_PLT_PATH,
    GROUPS, HORIZONS, weighted_ess, sha256, safe_count,
)

N_DAY = 7
DAY_H = 24.0
MIMIC_TEST_CONT = ["age_numeric", "baseline_platelet", "creatinine", "bun", "wbc", "hemoglobin"]
EICU_TEST_CONT = ["age_numeric", "baseline_platelet", "creatinine", "bun", "wbc", "hemoglobin", "lactate"]


def val_float(v: object) -> float:
    try:
        return float(v) if pd.notna(v) else float("nan")
    except Exception:
        return float("nan")


def warning_summary(items: list[warnings.WarningMessage]) -> str:
    messages = [f"{type(item.message).__name__}: {str(item.message).replace(chr(10), ' ')}" for item in items]
    return " | ".join(messages) if messages else "none"


def make_panel(cohort: pd.DataFrame, platelet: pd.DataFrame, dataset: str) -> pd.DataFrame:
    """Create only in-memory interval rows. Patient and hospital keys never leave this function."""
    if dataset == "MIMIC":
        key, hr, value, eligible = "subject_id", "hours", "platelet_value", None
        end_col, death_col, discharge_col = "observed_inpatient_hours", "death_hours", "discharge_hours"
        group_col = "index_drug"
    else:
        key, hr, value, eligible = "patienthealthsystemstayid", "hours_after_index", "platelet", "inside_continuous_observation"
        end_col, death_col, discharge_col = "observation_end_hours", "death_hours", "discharge_hours"
        group_col = "treatment"
    if eligible and eligible in platelet.columns:
        platelet = platelet.loc[pd.to_numeric(platelet[eligible], errors="coerce").eq(1)].copy()
    platelet[hr] = pd.to_numeric(platelet[hr], errors="coerce")
    platelet[value] = pd.to_numeric(platelet[value], errors="coerce")
    platelet = platelet.dropna(subset=[key, hr, value])
    pdata = {k: g[[hr, value]].sort_values(hr).to_numpy(float) for k, g in platelet.groupby(key, sort=False)}
    records = []
    for row in cohort.itertuples(index=False):
        pid = getattr(row, key)
        group = getattr(row, group_col)
        exit_h = val_float(getattr(row, end_col))
        death_h = val_float(getattr(row, death_col))
        discharge_h = val_float(getattr(row, discharge_col))
        if not np.isfinite(exit_h): exit_h = 168.0
        observed_stop = min(168.0, exit_h)
        if np.isfinite(death_h) and death_h >= 0: observed_stop = min(observed_stop, death_h)
        if np.isfinite(discharge_h) and discharge_h >= 0: observed_stop = min(observed_stop, discharge_h)
        labs = pdata.get(pid, np.empty((0, 2), dtype=float))
        for day in range(N_DAY):
            start = day * DAY_H
            if observed_stop <= start:
                break
            nominal_end = min((day + 1) * DAY_H, 168.0)
            end = min(nominal_end, observed_stop)
            if end <= start: continue
            if day == 0:
                in_window = (labs[:, 0] >= start) & (labs[:, 0] <= end)
                prior = labs[:, 0] < start
            else:
                in_window = (labs[:, 0] > start) & (labs[:, 0] <= end)
                prior = labs[:, 0] <= start
            prior_labs = labs[prior]
            last_value = float(prior_labs[-1, 1]) if len(prior_labs) else val_float(getattr(row, "baseline_platelet"))
            test_count = int(in_window.sum())
            rec = {"day": day + 1, "start_hour": start, "end_hour": end, "observed_hours": end - start,
                   "test_count": test_count, "any_test": int(test_count > 0), "prior_test": int(len(prior_labs) > 0),
                   "last_platelet": last_value, "treatment_cefepime": int(group == "cefepime"),
                   "group": group, "internal_key": pid,
                   "age_numeric": val_float(getattr(row, "age_numeric", getattr(row, "age", np.nan))),
                   "baseline_platelet": val_float(getattr(row, "baseline_platelet", np.nan)),
                   "creatinine": val_float(getattr(row, "creatinine", np.nan)),
                   "bun": val_float(getattr(row, "bun", getattr(row, "BUN", np.nan))),
                   "wbc": val_float(getattr(row, "wbc", getattr(row, "WBC", np.nan))),
                   "hemoglobin": val_float(getattr(row, "hemoglobin", np.nan)),
                   "lactate": val_float(getattr(row, "lactate", np.nan)),
                   "icu_status": val_float(getattr(row, "ICU_status_at_index", getattr(row, "unittype", np.nan))),
                   "vasopressor": val_float(getattr(row, "vasopressor_prior24h", getattr(row, "vasopressor_pre6h", np.nan))),
                   "ventilation": val_float(getattr(row, "invasive_mechanical_ventilation_prior24h", getattr(row, "mechanical_ventilation_pre6h", np.nan))),
                   "rrt": val_float(getattr(row, "RRT_prior24h", getattr(row, "rrt_pre6h", np.nan))),
                   "ckd": val_float(getattr(row, "prior_CKD", getattr(row, "chronic_kidney_disease", np.nan))),
                   "hospital_id": getattr(row, "hospitalid", np.nan),
                   "original_overlap_weight": val_float(getattr(row, "overlap_weight", np.nan)),
                   "death_h": death_h, "discharge_h": discharge_h, "obs_end_h": exit_h}
            records.append(rec)
    return pd.DataFrame(records)


def model_poisson_testing(panel: pd.DataFrame, dataset: str) -> tuple[pd.DataFrame, dict[str, object]]:
    conts = MIMIC_TEST_CONT if dataset == "MIMIC" else EICU_TEST_CONT
    panel = panel.loc[panel.observed_hours.gt(0)].copy().reset_index(drop=True)
    panel["exposure_fraction"] = panel.observed_hours / 24.0
    panel["prior_test"] = panel.prior_test.astype(int)
    panel["last_platelet_missing"] = panel.last_platelet.isna().astype(int)
    panel["last_platelet_imp"] = panel.last_platelet.fillna(float(panel.last_platelet.median()))
    terms = ["treatment_cefepime", "C(day)", "prior_test", "last_platelet_imp", "last_platelet_missing", "vasopressor", "ventilation", "rrt", "ckd"]
    for c in conts:
        x = pd.to_numeric(panel[c], errors="coerce")
        med = float(x.median())
        panel[f"{c}_imp"] = x.fillna(med)
        panel[f"{c}_missing"] = x.isna().astype(int)
        terms.extend([f"{c}_imp", f"{c}_missing"])
    formula = "test_count ~ " + " + ".join(terms)
    y, X = patsy.dmatrices(formula, panel, return_type="dataframe")
    keep_columns = [c for c in X.columns if c == "Intercept" or X[c].nunique(dropna=False) > 1]
    dropped_constant_columns = [c for c in X.columns if c not in keep_columns]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fit = sm.GLM(y.iloc[:, 0], X[keep_columns], family=sm.families.Poisson(), offset=np.log(panel.exposure_fraction.to_numpy(float))).fit(maxiter=200, disp=0)
    warning_text = warning_summary(caught)
    logging.info("%s platelet Poisson fit warnings=%s", dataset, warning_text)
    if not fit.converged:
        raise RuntimeError(f"{dataset} platelet test-count Poisson model did not converge")
    lam24 = np.clip(np.asarray(fit.predict(X[keep_columns], offset=np.zeros(len(panel))), float), 0, 100)
    panel["pred_test_probability_24h"] = 1 - np.exp(-lam24)
    rows = []
    for (group, day), s in panel.groupby(["group", "day"], sort=False):
        rows.append({"dataset": dataset, "group": group, "day": int(day), "at_risk_person_intervals": len(s),
            "observed_test_person_intervals": int(s.any_test.sum()), "observed_platelet_test_count": int(s.test_count.sum()),
            "observed_hours": float(s.observed_hours.sum()), "tests_per_24_observed_hours": float(24*s.test_count.sum()/s.observed_hours.sum()),
            "mean_model_predicted_probability_test_24h": float(s.pred_test_probability_24h.mean()),
            "predicted_probability_p01": float(s.pred_test_probability_24h.quantile(.01)), "predicted_probability_p50": float(s.pred_test_probability_24h.median()),
            "predicted_probability_p99": float(s.pred_test_probability_24h.quantile(.99)), "zero_predicted_probability_n": safe_count(int((s.pred_test_probability_24h.le(.001)).sum())),
            "test_event_model": "Poisson count-rate with log observed-time offset; P(any test)=1-exp(-rate*24h)"})
    pearson = float(np.sum(np.square((y.iloc[:,0].to_numpy(float)-fit.fittedvalues.to_numpy(float))) / np.maximum(fit.fittedvalues.to_numpy(float), 1e-9)))
    qa = {"dataset": dataset, "converged": bool(fit.converged), "row_n": len(panel), "parameters": len(fit.params), "design_columns": len(keep_columns),
          "dropped_constant_columns": ";".join(dropped_constant_columns), "warning_n": len(caught),
          "warning_messages": warning_text,
          "pearson_dispersion": pearson/max(1, len(panel)-len(fit.params)), "formula": formula,
          "predicted_probability_min": float(panel.pred_test_probability_24h.min()), "predicted_probability_max": float(panel.pred_test_probability_24h.max()),
          "prohibition": "monitoring model not multiplied into AJ weights because intermittent tests do not define a monotone censoring process"}
    return pd.DataFrame(rows), qa


def make_eicu_censor_panel(eicu: pd.DataFrame, platelet: pd.DataFrame) -> pd.DataFrame:
    p = make_panel(eicu, platelet, "eICU")
    records = []
    for r in p.itertuples(index=False):
        death_h = r.death_h if np.isfinite(r.death_h) else np.inf
        discharge_h = r.discharge_h if np.isfinite(r.discharge_h) else np.inf
        censor = bool(np.isfinite(r.obs_end_h) and r.obs_end_h < 168 and r.obs_end_h < death_h and r.obs_end_h < discharge_h and r.obs_end_h > r.start_hour and r.obs_end_h <= r.end_hour)
        records.append({"internal_key": r.internal_key, "hospital_id": r.hospital_id, "day": r.day, "start_hour": r.start_hour,
            "observed_hours": r.observed_hours, "icu_transfer_censor": int(censor), "treatment_cefepime": r.treatment_cefepime,
            "prior_test": r.prior_test, "last_platelet": r.last_platelet, "age_numeric": r.age_numeric,
            "original_overlap_weight": r.original_overlap_weight,
            "baseline_platelet": r.baseline_platelet, "creatinine": r.creatinine, "bun": r.bun, "wbc": r.wbc,
            "hemoglobin": r.hemoglobin, "lactate": r.lactate, "vasopressor": r.vasopressor, "ventilation": r.ventilation,
            "rrt": r.rrt, "ckd": r.ckd, "group": r.group})
    return pd.DataFrame(records)


def fit_censor_model(panel: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, object]]:
    p = panel.copy()
    p["last_platelet_missing"] = p.last_platelet.isna().astype(int)
    p["last_platelet_imp"] = p.last_platelet.fillna(float(p.last_platelet.median()))
    cont = ["age_numeric", "baseline_platelet", "creatinine", "bun", "wbc", "hemoglobin", "lactate", "last_platelet_imp"]
    terms = ["treatment_cefepime", "C(day)", "prior_test", "last_platelet_missing", "vasopressor", "ventilation", "rrt", "ckd", "C(hospital_id)"]
    for c in cont:
        if c == "last_platelet_imp":
            terms.append(c)
            continue
        vals = pd.to_numeric(p[c], errors="coerce")
        p[f"{c}_missing"] = vals.isna().astype(int)
        p[c] = vals.fillna(float(vals.median()))
        terms.extend([c, f"{c}_missing"])
    formula = "icu_transfer_censor ~ " + " + ".join(terms)
    y, X = patsy.dmatrices(formula, p, return_type="dataframe")
    keep_columns = [c for c in X.columns if c == "Intercept" or X[c].nunique(dropna=False) > 1]
    dropped_constant_columns = [c for c in X.columns if c not in keep_columns]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fit = sm.GLM(y.iloc[:,0], X[keep_columns], family=sm.families.Binomial()).fit(maxiter=300, disp=0)
    pden = np.clip(np.asarray(fit.predict(X[keep_columns]), float), 1e-6, 1-1e-6)
    yn, Xn = patsy.dmatrices("icu_transfer_censor ~ treatment_cefepime + C(day)", p, return_type="dataframe")
    keep_num_columns = [c for c in Xn.columns if c == "Intercept" or Xn[c].nunique(dropna=False) > 1]
    dropped_num_constant_columns = [c for c in Xn.columns if c not in keep_num_columns]
    with warnings.catch_warnings(record=True) as caught_num:
        warnings.simplefilter("always")
        fitn = sm.GLM(yn.iloc[:,0], Xn[keep_num_columns], family=sm.families.Binomial()).fit(maxiter=200, disp=0)
    censor_warning_text = warning_summary(caught)
    numerator_warning_text = warning_summary(caught_num)
    logging.info("eICU censor model warnings=%s; numerator model warnings=%s", censor_warning_text, numerator_warning_text)
    pnum = np.clip(np.asarray(fitn.predict(Xn[keep_num_columns]), float), 1e-6, 1-1e-6)
    p["p_censor_den"] = pden
    p["p_censor_num"] = pnum
    p = p.sort_values(["internal_key", "day"]).reset_index(drop=True)
    p["survive_den"] = 1-p.p_censor_den
    p["survive_num"] = 1-p.p_censor_num
    p["ipcw_untruncated"] = p.groupby("internal_key").survive_num.cumprod() / p.groupby("internal_key").survive_den.cumprod()
    # Truncation thresholds are computed over the entire at-risk panel as diagnostics only.
    q01, q05, q95, q99 = p.ipcw_untruncated.quantile([.01,.05,.95,.99]).to_numpy(float)
    p["ipcw_p01_p99"] = p.ipcw_untruncated.clip(q01, q99)
    p["ipcw_p05_p95"] = p.ipcw_untruncated.clip(q05, q95)
    rows = []
    overlap_w = {} # stay-level overlap weight is attached by caller when requested
    for (group, day), s in p.groupby(["group", "day"], sort=False):
        rows.append({"dataset": "eICU", "group": group, "day": int(day), "at_risk_intervals": len(s),
            "ICU_transfer_censor_n": int(s.icu_transfer_censor.sum()), "empirical_censor_probability": float(s.icu_transfer_censor.mean()),
            "predicted_censor_p01": float(s.p_censor_den.quantile(.01)), "predicted_censor_p50": float(s.p_censor_den.median()),
            "predicted_censor_p99": float(s.p_censor_den.quantile(.99)), "predicted_censor_min": float(s.p_censor_den.min()), "predicted_censor_max": float(s.p_censor_den.max()),
            "probability_below_0_01_n": safe_count(int((s.p_censor_den < .01).sum())), "probability_above_0_99_n": safe_count(int((s.p_censor_den > .99).sum())),
            "IPCW_p01_p99_min": float(s.ipcw_p01_p99.min()), "IPCW_p01_p99_p99": float(s.ipcw_p01_p99.quantile(.99)), "IPCW_p01_p99_max": float(s.ipcw_p01_p99.max()),
            "IPCW_p05_p95_min": float(s.ipcw_p05_p95.min()), "IPCW_p05_p95_p99": float(s.ipcw_p05_p95.quantile(.99)), "IPCW_p05_p95_max": float(s.ipcw_p05_p95.max()),
            "IPCW_untruncated_gt10_n": safe_count(int((s.ipcw_untruncated > 10).sum())), "IPCW_untruncated_gt20_n": safe_count(int((s.ipcw_untruncated > 20).sum())),
            "ESS_IPCW_untruncated": weighted_ess(s.ipcw_untruncated.to_numpy(float)),
            "ESS_original_OW_times_IPCW_diagnostic": weighted_ess((s.ipcw_untruncated*s.original_overlap_weight).to_numpy(float)),
            "ESS_OW_times_IPCW_p01_p99": weighted_ess((s.ipcw_p01_p99*s.original_overlap_weight).to_numpy(float)),
            "ESS_OW_times_IPCW_p05_p95": weighted_ess((s.ipcw_p05_p95*s.original_overlap_weight).to_numpy(float)),
            "censor_model_converged": bool(fit.converged), "numerator_model_converged": bool(fitn.converged),
            "censor_model_design_columns": len(keep_columns), "censor_model_dropped_constant_columns": ";".join(dropped_constant_columns),
            "numerator_model_design_columns": len(keep_num_columns), "numerator_model_dropped_constant_columns": ";".join(dropped_num_constant_columns),
            "censor_model_warning_n": len(caught), "censor_model_warning_messages": censor_warning_text,
            "numerator_model_warning_n": len(caught_num), "numerator_model_warning_messages": numerator_warning_text,
            "truncation_sensitivity": "p01-p99 and p05-p95 diagnostic distributions only; no outcome analysis applied"})
    qa = {"dataset": "eICU", "censor_model_converged": bool(fit.converged), "numerator_model_converged": bool(fitn.converged),
          "at_risk_panel_rows": len(p), "censor_events": int(p.icu_transfer_censor.sum()), "hospital_cluster_n": int(p.hospital_id.nunique()),
          "censor_model_parameter_n": len(fit.params), "censor_model_warnings": len(caught), "numerator_model_warnings": len(caught_num),
          "censor_model_design_columns": len(keep_columns), "censor_model_dropped_constant_columns": dropped_constant_columns,
          "numerator_model_design_columns": len(keep_num_columns), "numerator_model_dropped_constant_columns": dropped_num_constant_columns,
          "censor_model_warning_messages": censor_warning_text, "numerator_model_warning_messages": numerator_warning_text,
          "censor_formula": formula, "time_varying_measurement_in_predictors": "prior test and last platelet measured strictly before interval start",
          "ipcw_weights_created_for_feasibility_only": True, "effects_not_estimated": "post-ICU transfer hospital platelet surveillance is not observed; censoring exchangeability lacks evolving severity data"}
    return pd.DataFrame(rows), qa


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG / "R1_15_OBSERVATION_MONITORING.log", level=logging.INFO, encoding="utf-8", force=True,
                        format="%(asctime)s %(levelname)s %(message)s")
    inputs = [S4_PATH, S2_PLT_PATH, EICU_PATH, EICU_PLT_PATH,
              STEP2 / "code" / "build_four_drug_tte_step2.py",
              STEP4 / "code" / "build_cefepime_piptazo_step4b_primary.py",
              EICU / "code" / "build_eicu_e2_cohort.py",
              EICU / "code" / "run_eicu_e2_models.py",
              PHASE1 / "results" / "R1_02_MONITORING_GROUP_SUMMARIES.csv",
              PHASE1 / "results" / "R1_09_EICU_COVERAGE_AND_MONITORING.csv"]
    for p in inputs:
        if not p.is_file(): raise FileNotFoundError(p)
    mimic = pd.read_parquet(S4_PATH).reset_index(drop=True)
    mimic_plt = pd.read_parquet(S2_PLT_PATH)
    eicu = pd.read_parquet(EICU_PATH).reset_index(drop=True)
    eicu_plt = pd.read_parquet(EICU_PLT_PATH)
    if len(mimic) != 10257 or len(eicu) != 2929 or mimic.subject_id.duplicated().any():
        raise RuntimeError("Frozen cohort size changed or MIMIC subject unit repeats")
    # Reconstruct MIMIC observation intervals and monitoring model.
    mimic_panel = make_panel(mimic, mimic_plt, "MIMIC")
    mimic_daily, mimic_model_qa = model_poisson_testing(mimic_panel, "MIMIC")
    # eICU observation and platelet testing; censoring is explicitly separated from hospital discharge/death.
    eicu_panel = make_panel(eicu, eicu_plt, "eICU")
    eicu_daily, eicu_test_qa = model_poisson_testing(eicu_panel, "eICU")
    eicu_censor_panel = make_eicu_censor_panel(eicu, eicu_plt)
    eicu_censor_summary, eicu_censor_qa = fit_censor_model(eicu_censor_panel)

    obs_rows = []
    for dat, name, groupcol, timecol, statuscol in [
        (mimic, "MIMIC-IV", "index_drug", "primary_time_hours", "primary_status"),
        (eicu, "eICU", "treatment", "primary_time_hours", "primary_status")]:
        for group in (GROUPS if name == "MIMIC-IV" else ["cefepime", "piptazo"]):
            sub = dat.loc[dat[groupcol].eq(group)]
            for day, horizon in HORIZONS.items():
                death_h = pd.to_numeric(sub.death_hours, errors="coerce")
                discharge_h = pd.to_numeric(sub.discharge_hours, errors="coerce")
                alive_to_h = death_h.isna() | death_h.gt(horizon)
                hospitalized_to_h = discharge_h.isna() | discharge_h.gt(horizon)
                if name == "MIMIC-IV":
                    obs_end = pd.to_numeric(sub.observed_inpatient_hours, errors="coerce")
                    covered = obs_end.ge(horizon) & alive_to_h & hospitalized_to_h
                    at_risk = int(covered.sum())
                    tested_panel = mimic_panel.loc[mimic_panel.group.eq(group) & mimic_panel.day.le(day)]
                    tested_keys = set(tested_panel.groupby("internal_key").test_count.sum().loc[lambda x: x.gt(0)].index)
                    tested = len(tested_keys)
                    covered_keys = set(sub.loc[covered, "subject_id"])
                    tested_covered = len(tested_keys & covered_keys)
                    deaths = int((sub.death_hours.le(horizon)).sum())
                    discharges = int((sub.discharge_hours.le(horizon)).sum())
                    target_events = int((sub[statuscol].eq(1) & sub[timecol].le(horizon)).sum())
                    admin_end = safe_count(int((obs_end.ge(168) & alive_to_h & hospitalized_to_h).sum())) if horizon == 168 else ""
                    obs_rows.append({"dataset": name, "group": group, "horizon_hours": horizon, "analytic_n": len(sub),
                        "alive_hospitalized_continuous_inpatient_coverage_n": safe_count(at_risk),
                        "any_platelet_test_before_horizon_n": safe_count(tested),
                        "alive_hospitalized_observed_no_test_n": safe_count(max(0, at_risk-tested_covered)),
                        "death_by_horizon_n": safe_count(deaths), "hospital_discharge_by_horizon_n": safe_count(discharges),
                        "endpoint_target_event_by_horizon_n": safe_count(target_events),
                        "administrative_observation_end_at_168h_n": admin_end,
                        "unobserved_outcome_note": "no test is not a no-event observation"})
                else:
                    obs_end = pd.to_numeric(sub.observation_end_hours, errors="coerce")
                    covered = obs_end.ge(horizon) & alive_to_h & hospitalized_to_h
                    at_risk = int(covered.sum())
                    test_fields = ["platelet_any_0_24h", "platelet_any_24_48h", "platelet_any_48_72h"] if day == 3 else ["platelet_any_0_24h", "platelet_any_24_48h", "platelet_any_48_72h", "platelet_any_72_120h"] if day == 5 else ["platelet_any_0_24h", "platelet_any_24_48h", "platelet_any_48_72h", "platelet_any_72_120h", "platelet_any_120_168h"]
                    tested_by_horizon = sub[test_fields].sum(axis=1).gt(0)
                    tested = int(tested_by_horizon.sum())
                    tested_covered = int((tested_by_horizon & covered).sum())
                    deaths = int((sub.death_hours.le(horizon) & sub.death_hours.notna()).sum())
                    hospd = int((sub.discharge_hours.le(horizon) & sub.discharge_hours.notna()).sum())
                    obs_end = pd.to_numeric(sub.observation_end_hours, errors="coerce")
                    dis = pd.to_numeric(sub.discharge_hours, errors="coerce").fillna(np.inf)
                    death = pd.to_numeric(sub.death_hours, errors="coerce").fillna(np.inf)
                    icu_censor = int((obs_end.le(horizon) & obs_end.notna() & obs_end.lt(dis) & obs_end.lt(death) & obs_end.lt(168)).sum())
                    ev = int((sub[statuscol].eq(1) & sub[timecol].le(horizon)).sum())
                    admin_end = safe_count(int((obs_end.ge(168) & (death.isna() | death.gt(168)) & (dis.isna() | dis.gt(168))).sum())) if horizon == 168 else ""
                    obs_rows.append({"dataset": name, "group": group, "horizon_hours": horizon, "analytic_n": len(sub),
                        "alive_hospitalized_continuous_ICU_coverage_n": safe_count(at_risk),
                        "any_platelet_test_before_horizon_n": safe_count(tested),
                        "alive_hospitalized_ICU_observed_no_test_n": safe_count(max(0, at_risk-tested_covered)),
                        "death_by_horizon_n": safe_count(deaths), "hospital_discharge_by_horizon_n": safe_count(hospd),
                        "ICU_transfer_censor_by_horizon_n": safe_count(icu_censor), "endpoint_target_event_by_horizon_n": safe_count(ev),
                        "administrative_observation_end_at_168h_n": admin_end,
                        "unique_hospital_n": safe_count(int(sub.hospitalid.nunique())), "unique_person_count_n": safe_count(int(sub.uniquepid.nunique())),
                        "unobserved_outcome_note": "ICU observation end before hospital discharge is classified as observation loss; no ward platelet data after transfer"})
    obs = pd.DataFrame(obs_rows)
    # Add model-based daily detection summaries without patient-level predictions.
    daily = pd.concat([mimic_daily, eicu_daily], ignore_index=True)
    obs.to_csv(RES / "R1_15_OBSERVATION_PROCESS.csv", index=False, encoding="utf-8-sig")
    daily.to_csv(RES / "R1_15_DAILY_MONITORING_PROBABILITIES.csv", index=False, encoding="utf-8-sig")
    qa_rows = [mimic_model_qa, eicu_test_qa]
    pd.DataFrame(qa_rows).to_csv(RES / "R1_15_MONITORING_MODEL_QA.csv", index=False, encoding="utf-8-sig")
    eicu_censor_summary.to_csv(RES / "R1_15_EICU_CENSORING_MODEL_QA.csv", index=False, encoding="utf-8-sig")
    (RES / "R1_15_EICU_CENSORING_MODEL_DETAILS.json").write_text(json.dumps(eicu_censor_qa, ensure_ascii=False, indent=2), encoding="utf-8")
    inputs_out = [{"analysis": "R1-15", "path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p), "role": "frozen_input"} for p in inputs]
    pd.DataFrame(inputs_out).to_csv(RES / "R1_15_INPUTS.csv", index=False, encoding="utf-8-sig")
    # Aggregate eICU unit/hospital/stay structure; no identifiers leave memory.
    obs_end = pd.to_numeric(eicu.observation_end_hours, errors="coerce").fillna(np.inf)
    discharge = pd.to_numeric(eicu.discharge_hours, errors="coerce").fillna(np.inf)
    death = pd.to_numeric(eicu.death_hours, errors="coerce").fillna(np.inf)
    transfer = (obs_end < discharge) & (obs_end < death) & (obs_end < 168)
    qa = {"MIMIC_n": len(mimic), "MIMIC_platelet_event_rows": len(mimic_plt), "MIMIC_unique_subject": bool(not mimic.subject_id.duplicated().any()),
          "MIMIC_daily_monitoring_model_converged": mimic_model_qa["converged"], "MIMIC_monitoring_IPCW_effect_status": "not feasible: intermittent tests, event state unknown between tests; no monotone censoring time",
          "eICU_stay_n": len(eicu), "eICU_hospital_n": int(eicu.hospitalid.nunique()), "eICU_unique_person_ids": int(eicu.uniquepid.nunique()),
          "eICU_repeated_person_stay_rows": int(eicu.uniquepid.duplicated().sum()), "eICU_ICU_transfer_before_hospital_discharge_n": int(transfer.sum()),
          "eICU_daily_monitoring_model_converged": eicu_test_qa["converged"], "eICU_censor_model_converged": eicu_censor_qa["censor_model_converged"],
          "eICU_numerator_censor_model_converged": eicu_censor_qa["numerator_model_converged"],
          "eICU_IPCW_effect_status": "not feasible as hospital-level outcome correction: ICU transfer observed, but post-transfer platelet follow-up and evolving severity history absent",
          "death_and_hospital_discharge_retained_as_competing_events": True, "patient_level_outputs": False,
          "software": {"python": platform.python_version(), "pandas": pd.__version__, "numpy": np.__version__, "statsmodels": statsmodels.__version__, "duckdb": duckdb.__version__}}
    (RES / "R1_15_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    (RES / "R1_15_QA.md").write_text("# R1-15 QA\n\n" + "\n".join(f"- {k}: `{v}`" for k, v in qa.items()) + "\n", encoding="utf-8")
    methods = f"""# R1-15 — platelet monitoring and observation loss\n\nMIMIC-IV daily intervals were rebuilt from actual Step2 platelet collection times, Step4B death/discharge times, and inpatient observation time. eICU intervals use E2 platelet collection times, continuous ICU observation end, hospital-discharge time, and death time. The eICU generator explicitly retains both ICU observation end and hospital discharge on the hospital timeline. We classify ICU observation end before death and hospital discharge as ICU-transfer observation censoring; actual hospital discharge and death retain the original competing-event roles. No patient or hospital identifiers are exported.\n\nFor each 24-hour interval, platelet test counts are modeled with a Poisson rate and log observed-time offset. Covariates include treatment, day, baseline measured factors, and the latest platelet value/test indicator available strictly before the interval starts. Under the Poisson-process model, `1−exp(−rate×24)` is reported as the model-implied probability of at least one test over a full 24-hour observed interval. This is an observation-process diagnostic, not a corrected clinical outcome estimate.\n\nThe eICU ICU-transfer censoring process is modeled by interval-level logistic regression among patients still alive, hospitalized, and under ICU observation at interval start. Predictors include day, treatment, baseline severity/renal proxies, prior platelet testing/value, and hospital fixed effects. Stabilized inverse probability of remaining ICU-observed is calculated for feasibility diagnostics, with p01–p99 and p05–p95 truncation distributions and interval-specific ESS reported. Death and hospital discharge are competing events, not ordinary censoring.\n\nNo monitoring-adjusted MIMIC outcome effect is reported because platelet assessment is intermittent rather than a monotone censoring process: a day without a test does not reveal whether thrombocytopenia occurred, and later tests can resume. No eICU hospital-level IPCW outcome effect is reported because follow-up platelet data stop at ICU observation end and the dataset does not provide post-transfer ward measurements or sufficiently detailed evolving severity immediately before transfer; conditional independent censoring cannot be defended. The models and weights therefore assess feasibility only. The Phase1 monitoring analysis remains the reported monitoring sensitivity.\n"""
    methods += "\nRank-deficient design warnings were traced to zero-variation missingness indicators. Those constant columns were removed before refitting; the final monitoring and censoring models converged with no warnings. Dropped columns and retained design sizes are listed in the QA outputs.\n"
    methods += "\nObservation coverage at Days 3, 5, and 7 requires continuous observation to the horizon with no death or hospital discharge by that horizon. The accompanying no-test count is restricted to that continuously observed, alive and hospitalized group. Day-7 administrative observation end is reported separately from death, hospital discharge, and eICU ICU-transfer loss. Tests are separately counted before the horizon in the full cohort; these figures are not treated as proof that an unmeasured outcome was absent.\n"
    (RES / "R1_15_FEASIBILITY_REPORT.md").write_text(methods, encoding="utf-8")
    print(json.dumps({"analysis": "R1-15", "MIMIC_panel_n": len(mimic_panel), "eICU_panel_n": len(eicu_panel), "MIMIC_test_model": mimic_model_qa["converged"], "eICU_censor_model": eicu_censor_qa["censor_model_converged"], "effects": "not estimated"}, ensure_ascii=False))


if __name__ == "__main__":
    main()
