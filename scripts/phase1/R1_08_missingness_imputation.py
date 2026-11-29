from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-08 baseline missingness, imputation QA, and PS sensitivity analyses."""

import hashlib
import json
import logging
import warnings
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm

OUT = PHASE1_OUTPUT
RES, LOG = OUT / "results", OUT / "logs"
ROOT = MIMIC_ANALYSIS_ROOT
STEP3 = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP"
STEP4 = ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
S3 = STEP3 / "STEP3_PS_DATA_CEFEPIME_VS_PIPTAZO.parquet"
S4 = STEP4 / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"
CODE3 = STEP3 / "code" / "build_four_drug_tte_step3_ps_overlap.py"
CODE4 = STEP4 / "code" / "build_cefepime_piptazo_step4b_primary.py"
CONT = ["age", "index_year", "hospital_day_at_index", "baseline_platelet", "creatinine", "BUN", "WBC", "hemoglobin", "other_systemic_antibiotic_count_prior24h"]
IMPUTED = [f"{x}_imp" for x in CONT]
MISSING = [f"{x}_missing" for x in CONT]
PRIOR = ["prior_CKD", "prior_chronic_liver_disease", "prior_heart_failure", "prior_diabetes", "prior_chronic_pulmonary_disease", "prior_solid_malignancy", "prior_hematologic_malignancy", "prior_solid_organ_transplant", "prior_stem_cell_transplant_or_BMT"]
BINARY = PRIOR + ["ICU_status_at_index", "vasopressor_prior24h", "invasive_mechanical_ventilation_prior24h", "RRT_prior24h", "RBC_transfusion_prior24h", "plasma_transfusion_prior24h", "cryo_prior24h", "vancomycin_prior24h", "linezolid_prior24h", "metronidazole_prior24h", "aminoglycoside_prior24h", "fluoroquinolone_prior24h", "aztreonam_prior24h", "heparin_or_LMWH_prior24h", "baseline_culture_blood", "baseline_culture_respiratory", "baseline_culture_urine", "baseline_culture_abdominal_or_biliary", "baseline_culture_skin_wound", "baseline_culture_CSF", "baseline_culture_other", "baseline_no_culture", "prior_positive_culture", "prior_pseudomonas"]
CATS = ["sex_ps", "race_group_ps", "hospital_service_ps", "careunit_ps", "ANC_status"]
FORMULA = "treatment_cefepime ~ " + " + ".join([f"cr({x}, df=4, constraints='center')" for x in IMPUTED] + MISSING + [f"C({x})" for x in CATS] + BINARY)
GROUPS = ["cefepime", "piperacillin_tazobactam"]
DAYS = {3: 72.0, 5: 120.0, 7: 168.0}
OUTCOMES = {
    "primary_late": ("primary_time_hours", "primary_status"),
    "broad_any_lt100": ("any_lt100_time_hours", "any_lt100_status"),
    "strict_any": ("strict_any_time_hours", "strict_any_status"),
    "severe_lt50": ("severe_time_hours", "severe_status"),
}


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fit_predict(frame: pd.DataFrame, formula: str, ids: pd.Series) -> tuple[pd.Series, bool, int]:
    y, x = patsy.dmatrices(formula, frame, return_type="dataframe")
    keep = [c for c in x.columns if c == "Intercept" or x[c].nunique(dropna=False) > 1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model = sm.GLM(y.iloc[:, 0], x[keep], family=sm.families.Binomial()).fit(maxiter=300, disp=0)
    pred = pd.Series(np.clip(np.asarray(model.predict(x[keep]), dtype=float), 1e-9, 1-1e-9), index=frame.subject_id.astype(int))
    return pred.reindex(ids.astype(int)), bool(model.converged), int(len(keep))


def aj(t: np.ndarray, s: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    ix = np.argsort(t, kind="mergesort")
    t, s, w = t[ix], s[ix], w[ix]
    u, starts = np.unique(t, return_index=True)
    risk = np.add.reduceat(w, starts)[::-1].cumsum()[::-1]
    all_ev = np.add.reduceat(w*(s != 0), starts)
    target = np.add.reduceat(w*(s == 1), starts)
    h = np.divide(all_ev, risk, out=np.zeros_like(all_ev), where=risk > 0)
    surv = np.r_[1.0, np.cumprod(1-h)[:-1]]
    return u, np.cumsum(surv*np.divide(target, risk, out=np.zeros_like(target), where=risk > 0))


def get_at(t: np.ndarray, c: np.ndarray, horizon: float) -> float:
    ix = np.flatnonzero(t <= horizon)
    return float(c[ix[-1]]) if len(ix) else 0.0


def weighted_ess(w: np.ndarray) -> float:
    return float(np.square(w.sum()) / np.square(w).sum()) if np.square(w).sum() else 0.0


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG / "R1_08_MISSINGNESS_IMPUTATION.log", level=logging.INFO,
                        encoding="utf-8", force=True, format="%(asctime)s %(levelname)s %(message)s")
    start = datetime.now(timezone.utc)
    for p in [S3, S4, CODE3, CODE4]:
        if not p.is_file():
            raise FileNotFoundError(p)
    s3 = pd.read_parquet(S3).reset_index(drop=True)
    s4 = pd.read_parquet(S4).reset_index(drop=True)
    if len(s3) != 10264 or len(s4) != 10257 or s3.subject_id.duplicated().any() or s4.subject_id.duplicated().any():
        raise RuntimeError("Frozen Step3/Step4B rows or patient unit changed.")
    if not set(s4.subject_id).issubset(set(s3.subject_id)):
        raise RuntimeError("Step4B subset mismatch to Step3.")

    # Missingness by treatment, using raw pre-imputation fields in the Step3 cohort and Step4B analysis subset.
    miss_rows = []
    for name, frame in [("Step3_PS_population", s3), ("Step4B_primary_population", s4)]:
        for group in GROUPS:
            arm = frame.loc[frame.index_drug.eq(group)]
            for variable in CONT:
                x = pd.to_numeric(arm[variable], errors="coerce")
                nmiss = int(x.isna().sum())
                miss_rows.append({"population": name, "group": group, "variable": variable, "n": len(arm),
                                  "missing_n": nmiss, "missing_percent": 100*nmiss/len(arm)})
    pd.DataFrame(miss_rows).to_csv(RES / "R1_08_MISSINGNESS_BY_GROUP.csv", index=False, encoding="utf-8-sig")

    # Verify exact original median-imputation values and missing indicators in both Step3 and Step4B.
    imp_rows = []
    medians = {}
    for raw, imp, flag in zip(CONT, IMPUTED, MISSING):
        x = pd.to_numeric(s3[raw], errors="coerce")
        xi = pd.to_numeric(s3[imp], errors="coerce")
        missing = x.isna()
        median = float(x.median())
        medians[raw] = median
        available_delta = float((xi.loc[~missing] - x.loc[~missing]).abs().max()) if (~missing).any() else 0.0
        imputed_unique = sorted(set(np.round(xi.loc[missing].dropna().to_numpy(float), 12).tolist()))
        flag_match = bool(pd.to_numeric(s3[flag], errors="coerce").fillna(-1).eq(missing.astype(int)).all())
        imp_rows.append({"variable": raw, "missing_n": int(missing.sum()), "missing_percent": 100*float(missing.mean()),
                         "raw_median": median, "imputed_missing_value_unique_n": len(imputed_unique),
                         "imputed_missing_value": imputed_unique[0] if len(imputed_unique) == 1 else "NOT_SINGLE_VALUE",
                         "imputed_value_equals_raw_when_observed_max_abs_delta": available_delta,
                         "missing_indicator_exact_match": flag_match,
                         "imputed_missing_value_equals_median": bool((not missing.any()) or (len(imputed_unique) == 1 and np.isclose(imputed_unique[0], median, rtol=0, atol=1e-10)))})
    imputation_qa = pd.DataFrame(imp_rows)
    imputation_qa.to_csv(RES / "R1_08_IMPUTATION_IMPLEMENTATION_QA.csv", index=False, encoding="utf-8-sig")

    # Reconstruct the original Step3 propensity model; then fit mean-imputation and complete-case variants.
    y0, x0 = patsy.dmatrices(FORMULA, s3, return_type="dataframe")
    keep0 = [c for c in x0.columns if c == "Intercept" or x0[c].nunique(dropna=False) > 1]
    original_model = sm.GLM(y0.iloc[:, 0], x0[keep0], family=sm.families.Binomial()).fit(maxiter=300, disp=0)
    original_s3_ps = pd.Series(np.clip(np.asarray(original_model.predict(x0[keep0]), float), 1e-9, 1-1e-9), index=s3.subject_id.astype(int))
    stored_delta = float(np.max(np.abs(original_s3_ps.to_numpy() - s3.propensity_score.to_numpy(float))))
    id_step4 = s4.subject_id.astype(int)
    original_ps = original_s3_ps.reindex(id_step4).to_numpy(float)

    mean_frame = s3.copy()
    for raw, imp in zip(CONT, IMPUTED):
        vals = pd.to_numeric(mean_frame[raw], errors="coerce")
        mean = float(vals.mean())
        mean_frame[imp] = vals.fillna(mean)
    mean_ps_series, mean_converged, mean_k = fit_predict(mean_frame, FORMULA, id_step4)
    mean_ps = mean_ps_series.to_numpy(float)

    cc_mask_s3 = s3[CONT].apply(pd.to_numeric, errors="coerce").notna().all(axis=1)
    cc_s3 = s3.loc[cc_mask_s3].copy()
    cc_formula = "treatment_cefepime ~ " + " + ".join([f"cr({raw}, df=4, constraints='center')" for raw in CONT] + [f"C({x})" for x in CATS] + BINARY)
    ycc, xcc = patsy.dmatrices(cc_formula, cc_s3, return_type="dataframe")
    keepcc = [c for c in xcc.columns if c == "Intercept" or xcc[c].nunique(dropna=False) > 1]
    cc_model = sm.GLM(ycc.iloc[:, 0], xcc[keepcc], family=sm.families.Binomial()).fit(maxiter=300, disp=0)
    cc_s3_ps = pd.Series(np.clip(np.asarray(cc_model.predict(xcc[keepcc]), float), 1e-9, 1-1e-9), index=cc_s3.subject_id.astype(int))
    cc_ids = set(cc_s3.subject_id.astype(int))
    cc_s4 = s4.loc[s4.subject_id.astype(int).isin(cc_ids)].copy().reset_index(drop=True)
    cc_ps = cc_s3_ps.reindex(cc_s4.subject_id.astype(int)).to_numpy(float)
    cc_group_flow = []
    for group in GROUPS:
        full_n = int(s4.index_drug.eq(group).sum())
        cc_n = int(cc_s4.index_drug.eq(group).sum())
        cc_group_flow.append({"group": group, "Step4B_full_n": full_n, "complete_case_n": cc_n,
                              "excluded_for_missing_continuous_covariate_n": full_n-cc_n,
                              "retained_percent": 100*cc_n/full_n})
    pd.DataFrame(cc_group_flow).to_csv(RES / "R1_08_COMPLETE_CASE_FLOW.csv", index=False, encoding="utf-8-sig")

    model_rows = [
        {"model": "original_median_imputation_plus_missing_indicators", "converged": bool(original_model.converged), "Step3_fit_n": len(s3), "Step4B_prediction_n": len(s4), "parameter_n": len(keep0), "max_PS_abs_delta_vs_stored_Step3": stored_delta},
        {"model": "alternative_mean_imputation_plus_missing_indicators", "converged": mean_converged, "Step3_fit_n": len(s3), "Step4B_prediction_n": len(s4), "parameter_n": mean_k, "max_PS_abs_delta_vs_stored_Step3": np.nan},
        {"model": "complete_case_raw_covariates_no_imputation", "converged": bool(cc_model.converged), "Step3_fit_n": len(cc_s3), "Step4B_prediction_n": len(cc_s4), "parameter_n": len(keepcc), "max_PS_abs_delta_vs_stored_Step3": np.nan},
    ]
    pd.DataFrame(model_rows).to_csv(RES / "R1_08_PS_MODEL_QA.csv", index=False, encoding="utf-8-sig")

    # Assign overlap weights for each fitted treatment PS without trimming; outcomes and time zero stay frozen.
    s4["ps_original_rebuilt"] = original_ps
    s4["weight_original_rebuilt"] = np.where(s4.treatment_cefepime.eq(1), 1-original_ps, original_ps)
    s4["ps_mean_imputation"] = mean_ps
    s4["weight_mean_imputation"] = np.where(s4.treatment_cefepime.eq(1), 1-mean_ps, mean_ps)
    cc_s4["ps_complete_case"] = cc_ps
    cc_s4["weight_complete_case"] = np.where(cc_s4.treatment_cefepime.eq(1), 1-cc_ps, cc_ps)

    eff_rows = []
    model_sets = [
        ("original_median_imputation", s4, "weight_original_rebuilt"),
        ("alternative_mean_imputation", s4, "weight_mean_imputation"),
        ("complete_case", cc_s4, "weight_complete_case"),
    ]
    for model_name, frame, weight_col in model_sets:
        for group in GROUPS:
            arm = frame.loc[frame.index_drug.eq(group)]
            w = arm[weight_col].to_numpy(float)
            eff_rows.append({"model": model_name, "group": group, "n": len(arm), "PS_min": float(arm["ps_original_rebuilt" if model_name == "original_median_imputation" else "ps_mean_imputation" if model_name == "alternative_mean_imputation" else "ps_complete_case"].min()),
                             "PS_max": float(arm["ps_original_rebuilt" if model_name == "original_median_imputation" else "ps_mean_imputation" if model_name == "alternative_mean_imputation" else "ps_complete_case"].max()),
                             "weight_min": float(w.min()), "weight_median": float(np.median(w)), "weight_max": float(w.max()), "ESS": weighted_ess(w)})
    pd.DataFrame(eff_rows).to_csv(RES / "R1_08_WEIGHT_DIAGNOSTICS.csv", index=False, encoding="utf-8-sig")

    estimates = []
    for model_name, frame, weight_col in model_sets:
        for phenotype, (time_col, status_col) in OUTCOMES.items():
            arm_risk = {}
            for group in GROUPS:
                arm = frame.loc[frame.index_drug.eq(group)]
                tt = pd.to_numeric(arm[time_col], errors="coerce").to_numpy(float)
                ss = pd.to_numeric(arm[status_col], errors="coerce").to_numpy(int)
                ww = pd.to_numeric(arm[weight_col], errors="coerce").to_numpy(float)
                ct, cc = aj(tt, ss, ww)
                for day, horizon in DAYS.items():
                    risk = get_at(ct, cc, horizon)
                    ev = int(((ss == 1) & (tt <= horizon)).sum())
                    arm_risk[(group, day)] = risk
                    estimates.append({"model": model_name, "phenotype": phenotype, "day": day, "group": group,
                                      "n": len(arm), "target_events_by_horizon_n": "<5" if 0 < ev < 5 else ev,
                                      "weighted_AJ_risk": risk, "weighted_AJ_risk_percent": 100*risk})
            for day in DAYS:
                r1 = arm_risk.get((GROUPS[0], day), np.nan)
                r0 = arm_risk.get((GROUPS[1], day), np.nan)
                estimates.append({"model": model_name, "phenotype": phenotype, "day": day, "group": "contrast_cefepime_vs_piptazo",
                                  "n": "arm-specific above", "target_events_by_horizon_n": "", "weighted_AJ_risk": np.nan,
                                  "weighted_AJ_risk_percent": np.nan, "RR": r1/r0 if r0 else np.nan,
                                  "RD": r1-r0, "RD_percentage_points": 100*(r1-r0)})
    est = pd.DataFrame(estimates)
    est.to_csv(RES / "R1_08_IMPUTATION_SENSITIVITY_ESTIMATES.csv", index=False, encoding="utf-8-sig")
    contrast = est.loc[est.group.eq("contrast_cefepime_vs_piptazo")].copy()
    wide_rows = []
    for (phenotype, day), sub in contrast.groupby(["phenotype", "day"], sort=False):
        original = sub.loc[sub.model.eq("original_median_imputation")].iloc[0]
        for model_name in ["alternative_mean_imputation", "complete_case"]:
            new = sub.loc[sub.model.eq(model_name)].iloc[0]
            wide_rows.append({"phenotype": phenotype, "day": day, "comparison_model": model_name,
                              "original_RR": original.get("RR"), "comparison_RR": new.get("RR"), "RR_difference": new.get("RR")-original.get("RR"),
                              "original_RD_percentage_points": original.get("RD_percentage_points"), "comparison_RD_percentage_points": new.get("RD_percentage_points"),
                              "RD_difference_percentage_points": new.get("RD_percentage_points")-original.get("RD_percentage_points"),
                              "original_weighted_risk_cefepime": est.loc[(est.model.eq("original_median_imputation")) & (est.phenotype.eq(phenotype)) & (est.day.eq(day)) & (est.group.eq(GROUPS[0])), "weighted_AJ_risk"].iloc[0],
                              "comparison_weighted_risk_cefepime": est.loc[(est.model.eq(model_name)) & (est.phenotype.eq(phenotype)) & (est.day.eq(day)) & (est.group.eq(GROUPS[0])), "weighted_AJ_risk"].iloc[0],
                              "original_weighted_risk_piptazo": est.loc[(est.model.eq("original_median_imputation")) & (est.phenotype.eq(phenotype)) & (est.day.eq(day)) & (est.group.eq(GROUPS[1])), "weighted_AJ_risk"].iloc[0],
                              "comparison_weighted_risk_piptazo": est.loc[(est.model.eq(model_name)) & (est.phenotype.eq(phenotype)) & (est.day.eq(day)) & (est.group.eq(GROUPS[1])), "weighted_AJ_risk"].iloc[0],
                              "population_note": "Complete-case model uses only patients with all nine raw continuous covariates observed; target population changes." if model_name == "complete_case" else "Mean imputation changes only missing continuous fill values; original missing indicators and other model terms retained."})
    pd.DataFrame(wide_rows).to_csv(RES / "R1_08_OLD_VS_SENSITIVITY.csv", index=False, encoding="utf-8-sig")

    qa_checks = [
        {"check": "original_PS_reconstruction_max_abs_delta_le_1e-7", "pass": stored_delta <= 1e-7, "observed": f"{stored_delta:.12g}"},
        {"check": "median_imputation_and_missing_flags_match_frozen_data", "pass": bool(imputation_qa.missing_indicator_exact_match.all() and imputation_qa.imputed_value_equals_raw_when_observed_max_abs_delta.le(1e-10).all() and imputation_qa.imputed_missing_value_equals_median.all()), "observed": f"{int(imputation_qa.imputed_missing_value_equals_median.sum())}/{len(imputation_qa)} continuous variables exact"},
        {"check": "all_three_models_converged", "pass": bool(original_model.converged and mean_converged and cc_model.converged), "observed": f"original={original_model.converged};mean={mean_converged};complete_case={cc_model.converged}"},
        {"check": "complete_case_cohort_nonempty", "pass": len(cc_s4) > 0, "observed": f"n={len(cc_s4)}"},
    ]
    pd.DataFrame(qa_checks).to_csv(RES / "R1_08_QA_CHECKS.csv", index=False, encoding="utf-8-sig")
    status = "COMPLETED" if all(x["pass"] for x in qa_checks) else "INCOMPLETE_QA_FAILURE"
    inputs = []
    for p in [S3, S4, CODE3, CODE4]:
        inputs.append({"path": str(p), "bytes": p.stat().st_size, "sha256": sha(p), "role": "frozen analytic input" if p.suffix == ".parquet" else "source generator code"})
    pd.DataFrame(inputs).to_csv(RES / "R1_08_INPUTS.csv", index=False, encoding="utf-8-sig")
    methods = """# R1-08 Missingness and imputation — methods\n\nMissingness was tabulated by treatment group in both the full Step3 propensity-score population and the final Step4B analysis cohort for all nine continuous PS covariates. Frozen imputation implementation was checked: observed values must be unchanged in `*_imp`, missing flags must equal raw missingness, and missing values must equal the raw-variable median in the Step3 population. The full median-imputation-plus-indicator PS reconstruction was also compared with the stored Step3 PS.\n\nTwo prespecified sensitivity variants were fit using the same treatment, time-zero cohort and outcome definitions. The alternative-imputation model recomputed each continuous-variable mean in the full Step3 PS population and retained the original missing indicators and all other PS terms. The complete-case model used patients with all nine continuous raw covariates observed, refit the same spline/categorical/binary covariate structure without imputation indicators, and then estimated overlap-weighted cumulative incidence among complete cases only. Thus, the complete-case sensitivity changes the target population; it should be read as a robustness comparison rather than a like-for-like estimate. No model was selected based on statistical significance. Estimates use weighted Aalen–Johansen cumulative incidence and frozen outcome/time fields; no bootstrap was repeated for these imputation sensitivities.\n\nNo patient-level records or identifiers are exported.\n"""
    (RES / "R1_08_METHODS.md").write_text(methods, encoding="utf-8")
    qa = {"item": "R1-08", "status": status, "Step3_n": len(s3), "Step4B_n": len(s4), "complete_case_n": len(cc_s4),
          "stored_PS_max_abs_delta": stored_delta, "checks": qa_checks,
          "elapsed_seconds": (datetime.now(timezone.utc)-start).total_seconds()}
    (RES / "R1_08_QA.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    (RES / "R1_08_QA.md").write_text("# R1-08 QA\n\n" + "\n".join(f"- {x['check']}: {'PASS' if x['pass'] else 'FAIL'} — {x['observed']}" for x in qa_checks) +
                                    f"\n\n- Overall status: **{status}**\n- Complete-case analysis N: **{len(cc_s4):,}** of 10,257\n- Patient-level identifiers and rows exported: **No**\n", encoding="utf-8")
    logging.info("R1-08 status=%s n_step3=%s n_step4=%s n_cc=%s original_ps_delta=%s", status, len(s3), len(s4), len(cc_s4), stored_delta)
    print(json.dumps(qa, ensure_ascii=False))
    if status != "COMPLETED":
        raise RuntimeError(status)


if __name__ == "__main__":
    main()
