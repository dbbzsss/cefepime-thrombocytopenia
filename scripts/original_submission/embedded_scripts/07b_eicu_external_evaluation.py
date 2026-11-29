from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: run_eicu_e2_models.py; SHA256: CADF2432A5DFE204CDEEF189F2C2596C50A2122F54FDDC58567D4727B845007D.
# Manuscript scope: eICU propensity-score, weighted Aalen-Johansen, and clustered bootstrap models.
# Only local absolute path literals were replaced with generic placeholders.

import json
import os
import warnings
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.interpolate import CubicSpline
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression


OUTPUT = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2")
SEED = 20260809
BOOTSTRAP_REPLICATES = 1000
EVAL_HOURS = [72.0, 120.0, 168.0]

SPLINE_VARS = ["age_numeric", "hospital_day_at_index", "baseline_platelet", "creatinine", "wbc"]
LINEAR_CANDIDATES = ["bun", "hemoglobin", "bicarbonate", "bilirubin", "lactate", "number_other_antibiotics_pre24h"]
BINARY_CANDIDATES = [
    "chronic_kidney_disease", "chronic_liver_disease", "solid_malignancy", "hematologic_malignancy",
    "transplant", "diabetes", "heart_failure", "copd", "history_not_available",
    "mechanical_ventilation_pre6h", "vasopressor_pre6h", "rrt_pre6h",
    "vancomycin_pre24h", "linezolid_pre24h", "heparin_lmwh_pre24h",
    "other_systemic_antibiotic_pre24h",
]
CATEGORICAL_VARS = [
    "gender", "ethnicity", "hospitaldischargeyear", "unittype", "unitadmitsource", "unitstaytype",
    "admission_diagnosis_category", "specimen_category", "anc_category", "hospitalid",
]


@dataclass
class FeatureSpec:
    spline_knots: dict[str, list[float]]
    spline_bounds: dict[str, tuple[float, float]]
    category_levels: dict[str, list[str]]
    linear_vars: list[str]
    binary_vars: list[str]
    missing_indicator_vars: list[str]


def build_spec(data: pd.DataFrame) -> tuple[FeatureSpec, pd.DataFrame]:
    sparse_rows = []
    binary_vars = []
    for variable in BINARY_CANDIDATES:
        prevalence = float(pd.to_numeric(data[variable], errors="coerce").fillna(0).mean())
        included = prevalence >= 0.005
        sparse_rows.append({"variable": variable, "prevalence": prevalence, "included_main_ps": int(included), "reason": "included" if included else "overall prevalence <0.5%"})
        if included:
            binary_vars.append(variable)
    linear_vars = [variable for variable in LINEAR_CANDIDATES if data[variable].isna().mean() <= 0.50]
    for variable in LINEAR_CANDIDATES:
        if variable not in linear_vars:
            sparse_rows.append({"variable": variable, "prevalence": np.nan, "included_main_ps": 0, "reason": "continuous missingness >50%"})
    spline_knots, spline_bounds = {}, {}
    for variable in SPLINE_VARS:
        observed = pd.to_numeric(data[variable], errors="coerce").dropna()
        knots = observed.quantile([0.05, 0.35, 0.65, 0.95]).to_numpy(float)
        knots = np.unique(knots)
        if len(knots) < 4:
            knots = np.linspace(observed.min(), observed.max(), 4)
        spline_knots[variable] = knots.tolist()
        spline_bounds[variable] = (float(knots[0]), float(knots[-1]))
    category_levels = {}
    for variable in CATEGORICAL_VARS:
        category_levels[variable] = sorted(data[variable].fillna("Unknown").astype(str).unique().tolist())
    missing_indicator_vars = [variable for variable in [*SPLINE_VARS, *linear_vars] if data[variable].isna().any()]
    return FeatureSpec(spline_knots, spline_bounds, category_levels, linear_vars, binary_vars, missing_indicator_vars), pd.DataFrame(sparse_rows)


def natural_spline_basis(values: np.ndarray, knots: list[float]) -> np.ndarray:
    knots_array = np.asarray(knots, dtype=float)
    basis = []
    for index in range(len(knots_array)):
        target = np.zeros(len(knots_array))
        target[index] = 1.0
        spline = CubicSpline(knots_array, target, bc_type="natural", extrapolate=False)
        clipped = np.clip(values, knots_array[0], knots_array[-1])
        evaluated = spline(clipped)
        below = values < knots_array[0]
        above = values > knots_array[-1]
        evaluated[below] = spline(knots_array[0]) + spline(knots_array[0], 1) * (values[below] - knots_array[0])
        evaluated[above] = spline(knots_array[-1]) + spline(knots_array[-1], 1) * (values[above] - knots_array[-1])
        basis.append(evaluated)
    return np.column_stack(basis)


def design_matrix(data: pd.DataFrame, spec: FeatureSpec) -> tuple[np.ndarray, list[str], dict[str, float]]:
    blocks, names, medians = [], [], {}
    for variable in SPLINE_VARS:
        values = pd.to_numeric(data[variable], errors="coerce")
        median = float(values.median())
        medians[variable] = median
        imputed = values.fillna(median).to_numpy(float)
        basis = natural_spline_basis(imputed, spec.spline_knots[variable])
        basis_mean = basis.mean(axis=0)
        basis_scale = basis.std(axis=0)
        basis = (basis - basis_mean) / np.where(basis_scale > 0, basis_scale, 1)
        blocks.append(basis)
        names.extend([f"{variable}_natural_spline_{index + 1}" for index in range(basis.shape[1])])
    for variable in spec.linear_vars:
        values = pd.to_numeric(data[variable], errors="coerce")
        median = float(values.median())
        medians[variable] = median
        imputed = values.fillna(median).to_numpy(float)
        scale = float(np.std(imputed))
        blocks.append(((imputed - np.mean(imputed)) / (scale if scale > 0 else 1)).reshape(-1, 1))
        names.append(f"{variable}_standardized")
    for variable in spec.missing_indicator_vars:
        blocks.append(data[variable].isna().astype(float).to_numpy().reshape(-1, 1))
        names.append(f"{variable}_missing")
    for variable in spec.binary_vars:
        blocks.append(pd.to_numeric(data[variable], errors="coerce").fillna(0).to_numpy(float).reshape(-1, 1))
        names.append(variable)
    for variable in CATEGORICAL_VARS:
        categorical = pd.Categorical(data[variable].fillna("Unknown").astype(str), categories=spec.category_levels[variable])
        dummy = pd.get_dummies(categorical, prefix=variable, drop_first=True, dtype=float)
        blocks.append(dummy.to_numpy(float))
        names.extend(dummy.columns.tolist())
    matrix = np.column_stack(blocks)
    return matrix, names, medians


def fit_logistic(data: pd.DataFrame, spec: FeatureSpec, penalized: bool) -> tuple[np.ndarray, np.ndarray, dict]:
    matrix, names, medians = design_matrix(data, spec)
    treatment = data.treatment_cefepime.to_numpy(int)
    kwargs = dict(solver="newton-cg", max_iter=2000, tol=1e-9, fit_intercept=True)
    if penalized:
        model = LogisticRegression(C=1000.0, penalty="l2", **kwargs)
    else:
        model = LogisticRegression(penalty=None, **kwargs)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model.fit(matrix, treatment)
    ps = model.predict_proba(matrix)[:, 1]
    info = {
        "penalized": penalized,
        "feature_n": matrix.shape[1],
        "max_abs_coefficient": float(np.max(np.abs(model.coef_))),
        "ps_min": float(ps.min()), "ps_max": float(ps.max()),
        "convergence_warning_n": sum(issubclass(item.category, ConvergenceWarning) for item in caught),
        "n_iter": int(np.max(model.n_iter_)),
        "medians": medians,
        "feature_names": names,
    }
    return ps, model.coef_.ravel(), info


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    mask = np.isfinite(values) & np.isfinite(weights)
    return float(np.sum(values[mask] * weights[mask]) / np.sum(weights[mask])) if mask.any() and np.sum(weights[mask]) > 0 else np.nan


def weighted_var(values: np.ndarray, weights: np.ndarray) -> float:
    mean = weighted_mean(values, weights)
    mask = np.isfinite(values) & np.isfinite(weights)
    return float(np.sum(weights[mask] * np.square(values[mask] - mean)) / np.sum(weights[mask])) if mask.any() and np.sum(weights[mask]) > 0 else np.nan


def smd(values: pd.Series, treatment: pd.Series, weights: pd.Series) -> float:
    array = pd.to_numeric(values, errors="coerce").to_numpy(float)
    treated = treatment.to_numpy(int) == 1
    weight_array = weights.to_numpy(float)
    mean1, mean0 = weighted_mean(array[treated], weight_array[treated]), weighted_mean(array[~treated], weight_array[~treated])
    var1, var0 = weighted_var(array[treated], weight_array[treated]), weighted_var(array[~treated], weight_array[~treated])
    pooled = np.sqrt((var1 + var0) / 2)
    return float((mean1 - mean0) / pooled) if pooled > 0 else 0.0


def balance_table(data: pd.DataFrame, spec: FeatureSpec) -> pd.DataFrame:
    rows = []
    treatment = data.treatment_cefepime
    unit = pd.Series(np.ones(len(data)), index=data.index)
    weights = data.overlap_weight
    continuous = [*SPLINE_VARS, *spec.linear_vars]
    for variable in continuous:
        rows.append({"variable": variable, "level": "continuous", "unweighted_smd": smd(data[variable], treatment, unit), "weighted_smd": smd(data[variable], treatment, weights)})
        if variable in spec.missing_indicator_vars:
            missing = data[variable].isna().astype(int)
            rows.append({"variable": variable, "level": "missing", "unweighted_smd": smd(missing, treatment, unit), "weighted_smd": smd(missing, treatment, weights)})
    for variable in spec.binary_vars:
        rows.append({"variable": variable, "level": "Yes", "unweighted_smd": smd(data[variable], treatment, unit), "weighted_smd": smd(data[variable], treatment, weights)})
    for variable in CATEGORICAL_VARS:
        values = data[variable].fillna("Unknown").astype(str)
        for level in sorted(values.unique()):
            indicator = values.eq(level).astype(int)
            rows.append({"variable": variable, "level": level, "unweighted_smd": smd(indicator, treatment, unit), "weighted_smd": smd(indicator, treatment, weights)})
    result = pd.DataFrame(rows)
    result["abs_unweighted_smd"] = result.unweighted_smd.abs()
    result["abs_weighted_smd"] = result.weighted_smd.abs()
    return result.sort_values("abs_weighted_smd", ascending=False).reset_index(drop=True)


def aj_curve(times: np.ndarray, status: np.ndarray, weights: np.ndarray) -> pd.DataFrame:
    order = np.argsort(times, kind="mergesort")
    time_sorted, status_sorted, weight_sorted = times[order], status[order], weights[order]
    unique_times, starts = np.unique(time_sorted, return_index=True)
    risk = np.add.reduceat(weight_sorted, starts)[::-1].cumsum()[::-1]
    all_events = np.add.reduceat(weight_sorted * (status_sorted != 0), starts)
    target_events = np.add.reduceat(weight_sorted * (status_sorted == 1), starts)
    hazard_all = np.divide(all_events, risk, out=np.zeros_like(all_events), where=risk > 0)
    survival_before = np.r_[1.0, np.cumprod(1 - hazard_all)[:-1]]
    increment = survival_before * np.divide(target_events, risk, out=np.zeros_like(target_events), where=risk > 0)
    return pd.DataFrame({"time_hours": unique_times, "cif": np.cumsum(increment), "risk_weight": risk})


def cif_at(curve: pd.DataFrame, hours: float) -> float:
    eligible = curve.loc[curve.time_hours.le(hours), "cif"]
    return float(eligible.iloc[-1]) if len(eligible) else 0.0


def estimate(data: pd.DataFrame, prefix: str, days: list[int] = [3, 5, 7]) -> list[dict]:
    risks = {}
    for treatment in ["cefepime", "piptazo"]:
        subset = data.loc[data.treatment.eq(treatment)]
        if subset.empty:
            return []
        curve = aj_curve(subset[f"{prefix}_time_hours"].to_numpy(float), subset[f"{prefix}_status"].to_numpy(int), subset.overlap_weight.to_numpy(float))
        for day in days:
            risks[(treatment, day)] = cif_at(curve, day * 24)
    rows = []
    for day in days:
        cef, pip = risks[("cefepime", day)], risks[("piptazo", day)]
        rows.append({"day": day, "risk_cefepime": cef, "risk_piptazo": pip, "risk_difference": cef - pip, "risk_ratio": cef / pip if pip > 0 else np.nan})
    return rows


def ps_diagnostics(data: pd.DataFrame, balance: pd.DataFrame) -> pd.DataFrame:
    rows = []
    treated = data.treatment_cefepime.eq(1)
    lower = max(data.loc[treated, "propensity_score"].min(), data.loc[~treated, "propensity_score"].min())
    upper = min(data.loc[treated, "propensity_score"].max(), data.loc[~treated, "propensity_score"].max())
    bins = np.linspace(0, 1, 201)
    density1, _ = np.histogram(data.loc[treated, "propensity_score"], bins=bins, density=True)
    density0, _ = np.histogram(data.loc[~treated, "propensity_score"], bins=bins, density=True)
    overlap_coefficient = float(np.sum(np.minimum(density1, density0) * np.diff(bins)))
    for treatment in ["cefepime", "piptazo"]:
        subset = data.loc[data.treatment.eq(treatment)]
        ess = float(subset.overlap_weight.sum() ** 2 / np.square(subset.overlap_weight).sum())
        rows.append({"treatment": treatment, "raw_n": len(subset), "ps_min": subset.propensity_score.min(), "ps_q25": subset.propensity_score.quantile(.25), "ps_median": subset.propensity_score.median(), "ps_q75": subset.propensity_score.quantile(.75), "ps_max": subset.propensity_score.max(), "overlap_coefficient": overlap_coefficient, "common_support_lower": lower, "common_support_upper": upper, "common_support_proportion": data.propensity_score.between(lower, upper).mean(), "overlap_weight_ess": ess, "max_abs_weighted_smd": balance.abs_weighted_smd.max()})
    return pd.DataFrame(rows)


def select_one_stay_per_patient(data: pd.DataFrame) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    selected = []
    for _, frame in data.groupby("uniquepid", sort=True):
        selected.append(frame.index[int(rng.integers(0, len(frame)))])
    return data.loc[selected].copy()


def bootstrap_one(replicate: int, data: pd.DataFrame, spec: FeatureSpec, repeat_ids: set[int]) -> tuple[list[dict], dict]:
    rng = np.random.default_rng(SEED + replicate)
    hospitals = np.sort(data.hospitalid.unique())
    sampled = rng.choice(hospitals, size=len(hospitals), replace=True)
    parts = []
    for bootstrap_cluster_id, hospital in enumerate(sampled):
        part = data.loc[data.hospitalid.eq(hospital)].copy()
        part["bootstrap_cluster_id"] = bootstrap_cluster_id
        parts.append(part)
    boot = pd.concat(parts, ignore_index=True)
    try:
        ps, _, _ = fit_logistic(boot, spec, penalized=True)
        boot["propensity_score"] = ps
        boot["overlap_weight"] = np.where(boot.treatment_cefepime.eq(1), 1 - ps, ps)
        rows = []
        analyses = [
            ("main_primary", boot, "primary", [3, 5, 7]),
            ("main_broad", boot, "broad", [3, 5, 7]),
            ("main_strict_0_7d", boot, "strict0", [3, 5, 7]),
            ("main_severe", boot, "severe", [3, 5, 7]),
            ("monitored_gt24_primary", boot.loc[boot.platelet_any_gt24_168h.eq(1)], "primary", [7]),
            ("continuous_observation_72h_primary", boot.loc[boot.observation_end_hours.ge(72)], "primary", [3]),
            ("one_stay_per_patient_primary", boot.loc[boot.patienthealthsystemstayid.isin(repeat_ids)], "primary", [7]),
        ]
        for analysis, subset, prefix, days in analyses:
            for row in estimate(subset, prefix, days):
                rows.append({"replicate": replicate, "analysis": analysis, **row})
        return rows, {"replicate": replicate, "status": "success", "sampled_cluster_n": len(sampled), "unique_sampled_hospital_n": len(np.unique(sampled))}
    except Exception as error:
        return [], {"replicate": replicate, "status": "failed", "error": repr(error), "sampled_cluster_n": len(sampled), "unique_sampled_hospital_n": len(np.unique(sampled))}


def add_intervals(point: pd.DataFrame, bootstrap: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for row in point.itertuples(index=False):
        subset = bootstrap.loc[(bootstrap.analysis.eq(row.analysis)) & bootstrap.day.eq(row.day)]
        result = row._asdict()
        for metric in ["risk_cefepime", "risk_piptazo", "risk_difference", "risk_ratio"]:
            values = subset[metric].replace([np.inf, -np.inf], np.nan).dropna()
            result[f"{metric}_ci_low"] = values.quantile(.025) if len(values) else np.nan
            result[f"{metric}_ci_high"] = values.quantile(.975) if len(values) else np.nan
        result["bootstrap_success_n"] = subset.replicate.nunique()
        rows.append(result)
    return pd.DataFrame(rows)


def main() -> None:
    started = datetime.now().astimezone()
    data = pd.read_parquet(OUTPUT / "EICU_E2_COHORT_PRE_PS.parquet")
    spec, sparse_audit = build_spec(data)
    sparse_audit.to_csv(OUTPUT / "audit_data" / "sparse_covariate_audit.csv", index=False, encoding="utf-8-sig")
    (OUTPUT / "audit_data" / "ps_feature_spec.json").write_text(json.dumps(spec.__dict__, ensure_ascii=False, indent=2), encoding="utf-8")

    print("[E2 model] PS numerical preflight", flush=True)
    try:
        preflight_ps, _, preflight = fit_logistic(data, spec, penalized=False)
        unstable = preflight["convergence_warning_n"] > 0 or preflight["max_abs_coefficient"] > 20 or preflight["ps_min"] < 1e-6 or preflight["ps_max"] > 1 - 1e-6
    except Exception as error:
        preflight = {"error": repr(error)}
        unstable = True
    ps, coefficients, final_fit = fit_logistic(data, spec, penalized=unstable)
    data["propensity_score"] = ps
    data["overlap_weight"] = np.where(data.treatment_cefepime.eq(1), 1 - ps, ps)
    balance = balance_table(data, spec)
    diagnostics = ps_diagnostics(data, balance)
    numerical = pd.DataFrame([{"fit": "unpenalized_preflight", **{key: value for key, value in preflight.items() if key not in {"medians", "feature_names"}}}, {"fit": "final_main_ps", **{key: value for key, value in final_fit.items() if key not in {"medians", "feature_names"}}}])
    numerical.to_csv(OUTPUT / "audit_data" / "ps_numerical_stability.csv", index=False, encoding="utf-8-sig")
    balance.to_csv(OUTPUT / "audit_data" / "baseline_balance.csv", index=False, encoding="utf-8-sig")
    diagnostics.to_csv(OUTPUT / "audit_data" / "ps_overlap_ess.csv", index=False, encoding="utf-8-sig")
    data.to_parquet(OUTPUT / "EICU_E2_FINAL_ANALYTIC_COHORT.parquet", index=False)

    repeat = select_one_stay_per_patient(data)
    repeat_ids = set(repeat.patienthealthsystemstayid.tolist())
    repeat_share = float(data.duplicated("uniquepid", keep=False).mean())
    pd.DataFrame([{"analytic_hospital_stay_n": len(data), "unique_patient_n": data.uniquepid.nunique(), "hospital_stays_from_repeated_patients_n": int(data.duplicated('uniquepid', keep=False).sum()), "hospital_stays_from_repeated_patients_pct": 100 * repeat_share, "sensitivity_required": int(repeat_share >= .02), "selection_method": "fixed-seed one stay per patient; reliable chronology unavailable"}]).to_csv(OUTPUT / "audit_data" / "repeat_patient_audit.csv", index=False, encoding="utf-8-sig")

    print(f"[E2 model] balance max abs weighted SMD={balance.abs_weighted_smd.max():.4f}", flush=True)
    if balance.abs_weighted_smd.max() >= .10:
        raise RuntimeError("Outcome-blind PS balance failed: weighted SMD >=0.10")

    point_rows = []
    for analysis, subset, prefix, days in [
        ("main_primary", data, "primary", [3,5,7]),
        ("main_broad", data, "broad", [3,5,7]),
        ("main_strict_0_7d", data, "strict0", [3,5,7]),
        ("main_severe", data, "severe", [3,5,7]),
        ("monitored_gt24_primary", data.loc[data.platelet_any_gt24_168h.eq(1)], "primary", [7]),
        ("continuous_observation_72h_primary", data.loc[data.observation_end_hours.ge(72)], "primary", [3]),
        ("one_stay_per_patient_primary", repeat, "primary", [7]),
    ]:
        for row in estimate(subset, prefix, days):
            point_rows.append({"analysis": analysis, **row})
    point = pd.DataFrame(point_rows)

    print(f"[E2 model] {BOOTSTRAP_REPLICATES} hospital-cluster bootstrap replicates", flush=True)
    results = Parallel(n_jobs=6, prefer="threads", verbose=10)(delayed(bootstrap_one)(replicate, data, spec, repeat_ids) for replicate in range(1, BOOTSTRAP_REPLICATES + 1))
    bootstrap_rows = [row for rows, _ in results for row in rows]
    bootstrap_log = pd.DataFrame([log for _, log in results])
    bootstrap = pd.DataFrame(bootstrap_rows)
    bootstrap.to_parquet(OUTPUT / "BOOTSTRAP_REPLICATES_EICU_E2.parquet", index=False)
    bootstrap_log.to_csv(OUTPUT / "BOOTSTRAP_LOG_EICU_E2.csv", index=False, encoding="utf-8-sig")
    estimates = add_intervals(point, bootstrap)
    estimates.to_csv(OUTPUT / "audit_data" / "weighted_estimates.csv", index=False, encoding="utf-8-sig")
    log = {"started": started.isoformat(), "completed": datetime.now().astimezone().isoformat(), "bootstrap_requested": BOOTSTRAP_REPLICATES, "bootstrap_success": int(bootstrap_log.status.eq('success').sum()), "bootstrap_failed": int(bootstrap_log.status.eq('failed').sum()), "ps_penalized": bool(unstable), "max_abs_weighted_smd": float(balance.abs_weighted_smd.max()), "diagnostics": diagnostics.to_dict('records')}
    (OUTPUT / "EXECUTION_LOG_EICU_E2_MODEL.json").write_text(json.dumps(log, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(log, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
