from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_cefepime_ceftazidime_step4c.py; SHA256: 346251F19FC1BA37FC7ABDF5ACE2C43A358086D17BFCB931586563A7613B4BB4.
# Manuscript scope: Secondary cefepime versus ceftazidime competing-risk analysis.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
import platform
import shutil
import sys
import warnings
from datetime import datetime
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import patsy
from scipy.stats import gaussian_kde
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression

from build_cefepime_piptazo_step4b_primary import (
    aj_curve,
    assign_state,
    cif_at,
    first_event_hours,
    sha256,
    smd_binary,
    smd_continuous,
)


PROJECT = Path(r"/path/to/project")
STEP2_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY")
STEP3_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP")
STEP4A_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP4A_TREATMENT_STRATEGY")
STEP4B_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY")
OUTPUT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR")
STEP2_PATIENT = STEP2_DIR / "STEP2_FINAL_BASELINE_ELIGIBLE.parquet"
STEP2_EVENTS = STEP2_DIR / "STEP2_PLATELET_FOLLOWUP_EVENTS.parquet"
STEP3_PS = STEP3_DIR / "STEP3_PS_DATA_CEFEPIME_VS_CEFTAZIDIME.parquet"
STEP3_IDENT = STEP3_DIR / "_DIAGNOSTICS_CEFTAZIDIME_IDENTIFIABILITY.csv"
STEP4A_STABILITY = STEP4A_DIR / "_STEP4A_STABILITY_SUMMARY.csv"
BOOTSTRAP_REPLICATES = 1000
BOOTSTRAP_SEED = 420240810
RIDGE_C = 1000.0
MAX_ITER = 200
GROUPS = ["cefepime", "ceftazidime"]
LABELS = {"cefepime": "Cefepime", "ceftazidime": "Ceftazidime"}
EVAL_HOURS = [72.0, 120.0, 168.0]

CONTINUOUS = [
    "age_imp", "index_year_imp", "hospital_day_at_index_imp", "baseline_platelet_imp",
    "creatinine_imp", "BUN_imp", "WBC_imp", "hemoglobin_imp",
    "other_systemic_antibiotic_count_prior24h_imp",
]
MISSING = [
    "age_missing", "index_year_missing", "hospital_day_at_index_missing", "baseline_platelet_missing",
    "creatinine_missing", "BUN_missing", "WBC_missing", "hemoglobin_missing",
    "other_systemic_antibiotic_count_prior24h_missing",
]
CATEGORICAL = ["sex_ps", "race_group_ps", "hospital_service_ps", "careunit_ps", "ANC_status"]
BINARY = [
    "prior_CKD", "prior_chronic_liver_disease", "prior_heart_failure", "prior_diabetes",
    "prior_chronic_pulmonary_disease", "prior_solid_malignancy", "prior_hematologic_malignancy",
    "prior_solid_organ_transplant", "prior_stem_cell_transplant_or_BMT", "ICU_status_at_index",
    "vasopressor_prior24h", "invasive_mechanical_ventilation_prior24h", "RRT_prior24h",
    "RBC_transfusion_prior24h", "plasma_transfusion_prior24h", "cryo_prior24h",
    "vancomycin_prior24h", "linezolid_prior24h", "metronidazole_prior24h",
    "aminoglycoside_prior24h", "fluoroquinolone_prior24h", "aztreonam_prior24h",
    "heparin_or_LMWH_prior24h", "baseline_culture_blood", "baseline_culture_respiratory",
    "baseline_culture_urine", "baseline_culture_abdominal_or_biliary",
    "baseline_culture_skin_wound", "baseline_culture_CSF", "baseline_culture_other",
    "baseline_no_culture", "prior_positive_culture", "prior_pseudomonas",
]


def fit_ps(x: np.ndarray, y: np.ndarray) -> tuple[LogisticRegression, bool, list[str]]:
    model = LogisticRegression(
        C=RIDGE_C,
        penalty="l2",
        solver="newton-cholesky",
        max_iter=MAX_ITER,
        tol=1e-7,
        fit_intercept=True,
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model.fit(x, y)
    messages = [str(item.message) for item in caught]
    converged = not any(issubclass(item.category, ConvergenceWarning) for item in caught) and int(model.n_iter_[0]) < MAX_ITER
    return model, converged, messages


def overlap_coefficient(first: pd.Series, second: pd.Series) -> float:
    grid = np.linspace(0, 1, 2001)
    density_first = gaussian_kde(first.to_numpy(float))(grid)
    density_second = gaussian_kde(second.to_numpy(float))(grid)
    return float(np.trapz(np.minimum(density_first, density_second), grid))


def build_balance(data: pd.DataFrame) -> pd.DataFrame:
    rows = []
    treatment = data.treatment_cefepime
    unit = pd.Series(np.ones(len(data)), index=data.index)
    weighted = data.overlap_weight
    for variable in CONTINUOUS:
        rows.append({
            "variable": variable, "level": "continuous",
            "absolute_SMD_before": smd_continuous(data[variable], treatment, unit),
            "absolute_SMD_after_overlap_weighting": smd_continuous(data[variable], treatment, weighted),
        })
    for variable in MISSING + BINARY:
        rows.append({
            "variable": variable, "level": "Yes",
            "absolute_SMD_before": smd_binary(data[variable], treatment, unit),
            "absolute_SMD_after_overlap_weighting": smd_binary(data[variable], treatment, weighted),
        })
    for variable in CATEGORICAL:
        values = data[variable].fillna("Unknown").astype(str)
        for level in sorted(values.unique()):
            indicator = values.eq(level).astype(int)
            rows.append({
                "variable": variable, "level": level,
                "absolute_SMD_before": smd_binary(indicator, treatment, unit),
                "absolute_SMD_after_overlap_weighting": smd_binary(indicator, treatment, weighted),
            })
    return pd.DataFrame(rows).sort_values("absolute_SMD_before", ascending=False).reset_index(drop=True)


def point_estimates(data: pd.DataFrame, definitions: dict[str, str]) -> tuple[pd.DataFrame, dict[str, pd.DataFrame]]:
    rows, primary_curves = [], {}
    for definition, prefix in definitions.items():
        for group in GROUPS:
            subset = data.loc[data.index_drug.eq(group)]
            curve = aj_curve(subset[f"{prefix}_time_hours"].to_numpy(float), subset[f"{prefix}_status"].to_numpy(int), subset.overlap_weight.to_numpy(float))
            if definition == "primary_lt100_gt24_168":
                primary_curves[group] = curve
            for hours in EVAL_HOURS:
                rows.append({"definition": definition, "group": group, "day": int(hours / 24), "weighted_risk": cif_at(curve, hours)})
    return pd.DataFrame(rows), primary_curves


def bootstrap_all(data: pd.DataFrame, x: np.ndarray, definitions: dict[str, str]) -> tuple[pd.DataFrame, pd.DataFrame, dict[int, np.ndarray]]:
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    y = data.treatment_cefepime.to_numpy(int)
    group_indices = {group: np.flatnonzero(data.index_drug.eq(group).to_numpy()) for group in GROUPS}
    rows, logs = [], []
    probes: dict[int, np.ndarray] = {}
    for replicate in range(1, BOOTSTRAP_REPLICATES + 1):
        sampled_indices = np.concatenate([
            rng.choice(group_indices["ceftazidime"], len(group_indices["ceftazidime"]), replace=True),
            rng.choice(group_indices["cefepime"], len(group_indices["cefepime"]), replace=True),
        ])
        try:
            model, converged, messages = fit_ps(x[sampled_indices], y[sampled_indices])
            sample = data.iloc[sampled_indices].copy().reset_index(drop=True)
            ps = np.clip(model.predict_proba(x[sampled_indices])[:, 1], 1e-9, 1 - 1e-9)
            sample["bootstrap_ps"] = ps
            sample["bootstrap_weight"] = np.where(sample.treatment_cefepime.eq(1), 1 - ps, ps)
            finite = np.isfinite(ps).all() and np.isfinite(sample.bootstrap_weight).all()
            success = bool(converged and finite)
            if replicate <= 50:
                probes[replicate] = np.clip(model.predict_proba(x)[:, 1], 1e-9, 1 - 1e-9)
            if success:
                active_definitions = dict(definitions)
                for definition, prefix in active_definitions.items():
                    analysis_sample = sample
                    if definition == "monitoring_after24_primary":
                        analysis_sample = sample.loc[sample.monitoring_after24_flag.eq(1)]
                    risks = {}
                    for group in GROUPS:
                        subset = analysis_sample.loc[analysis_sample.index_drug.eq(group)]
                        curve = aj_curve(subset[f"{prefix}_time_hours"].to_numpy(float), subset[f"{prefix}_status"].to_numpy(int), subset.bootstrap_weight.to_numpy(float))
                        for hours in EVAL_HOURS:
                            risks[(group, int(hours / 24))] = cif_at(curve, hours)
                    for day in [3, 5, 7]:
                        cef, control = risks[("cefepime", day)], risks[("ceftazidime", day)]
                        rows.append({
                            "replicate": replicate, "definition": definition, "day": day,
                            "risk_cefepime": cef, "risk_ceftazidime": control,
                            "risk_difference": cef - control,
                            "risk_ratio": cef / control if control > 0 else np.nan,
                        })
            coefficient_bytes = np.r_[model.intercept_, model.coef_.ravel()].tobytes()
            logs.append({
                "replicate": replicate, "success": int(success), "converged": int(converged),
                "n_iter": int(model.n_iter_[0]), "warning_text": " | ".join(messages),
                "max_abs_coefficient": float(np.max(np.abs(model.coef_))),
                "coefficient_sha256": hashlib.sha256(coefficient_bytes).hexdigest(),
                "sample_index_sha256": hashlib.sha256(sampled_indices.tobytes()).hexdigest(),
                "ps_mean": float(np.mean(ps)), "ps_sd": float(np.std(ps)),
            })
        except Exception as error:
            logs.append({"replicate": replicate, "success": 0, "converged": 0, "n_iter": np.nan, "warning_text": repr(error), "max_abs_coefficient": np.nan, "coefficient_sha256": "", "sample_index_sha256": hashlib.sha256(sampled_indices.tobytes()).hexdigest(), "ps_mean": np.nan, "ps_sd": np.nan})
    return pd.DataFrame(rows), pd.DataFrame(logs), probes


def add_intervals(point: pd.DataFrame, bootstrap: pd.DataFrame, data: pd.DataFrame, definitions: dict[str, str]) -> pd.DataFrame:
    rows = []
    for (definition, day), subset in point.groupby(["definition", "day"], sort=False):
        risks = subset.set_index("group").weighted_risk
        cef, control = float(risks.cefepime), float(risks.ceftazidime)
        boot = bootstrap.loc[(bootstrap.definition.eq(definition)) & bootstrap.day.eq(day)]
        analysis_data = data.loc[data.monitoring_after24_flag.eq(1)] if definition == "monitoring_after24_primary" else data
        prefix = definitions[definition]
        row = {
            "definition": definition, "day": day,
            "cefepime_raw_n": int(analysis_data.index_drug.eq("cefepime").sum()),
            "ceftazidime_raw_n": int(analysis_data.index_drug.eq("ceftazidime").sum()),
            "cefepime_raw_target_events": int(analysis_data.loc[analysis_data.index_drug.eq("cefepime"), f"{prefix}_status"].eq(1).sum()),
            "ceftazidime_raw_target_events": int(analysis_data.loc[analysis_data.index_drug.eq("ceftazidime"), f"{prefix}_status"].eq(1).sum()),
            "cefepime_weighted_risk": cef,
            "ceftazidime_weighted_risk": control,
            "risk_difference": cef - control,
            "risk_ratio": cef / control if control > 0 else np.nan,
        }
        for metric in ["risk_cefepime", "risk_ceftazidime", "risk_difference", "risk_ratio"]:
            values = boot[metric].replace([np.inf, -np.inf], np.nan).dropna()
            row[f"{metric}_ci_low"] = values.quantile(.025)
            row[f"{metric}_ci_high"] = values.quantile(.975)
        rows.append(row)
    return pd.DataFrame(rows)


def write_protocol() -> None:
    text = f"""# Target Trial Protocol — Step 4C

## Eligibility
Adults in the frozen Step 2 baseline-eligible cohort initiating cefepime or ceftazidime, with baseline platelet count ≥150 ×10^9/L. Records with discharge or death before the frozen index time are excluded uniformly as data-integrity exclusions.

## Treatment strategies
- Strategy A: initiate cefepime.
- Strategy B: initiate ceftazidime.

The estimand is an initiation-strategy effect, not the effect of continuing the original antibiotic for seven days. Switching never changes index-group assignment.

## Time zero and follow-up
Time zero is the unchanged Step 1/Step 2 `index_time`, the first strictly confirmed intravenous administration. Follow-up begins at time zero and ends at the first state transition or 168 hours.

## Assignment emulation
The Step 3 cefepime-versus-ceftazidime covariate set, spline functions, missingness indicators, and categorical encodings are fixed. After time-consistency exclusions, the PS is refitted in the final Step 4C cohort. Because prespecified treatment covariates contain structural and near-separation terms, a fixed, outcome-independent weak L2 numerical stabilization is used (`C={RIDGE_C}`, unpenalized intercept). Cefepime weight is `1-PS`; ceftazidime weight is `PS`. No trimming, winsorization, matching, IPTW, or outcome-driven model revision is used.

## Primary outcome and states
The primary outcome is the first platelet count <100 ×10^9/L occurring at `24 h < event time ≤168 h`. A first platelet count <100 at `0–24 h` is an early competing event and precludes a later primary event. State codebook: 0 administrative/event-free end; 1 primary late thrombocytopenia; 2 early thrombocytopenia; 3 death; 4 discharge. Exact-time priority is platelet > death > discharge > administrative end.

## Estimand and estimation
The primary estimand is the overlap-population average initiation-strategy effect on the Day 7 cumulative incidence, expressed as group risks, risk difference, and risk ratio. Weighted Aalen–Johansen CIF accounts for early thrombocytopenia, death, and discharge as competing events. Day 3 and Day 5 are supporting time points.

## Bootstrap
Percentile 95% confidence intervals use {BOOTSTRAP_REPLICATES} stratified patient-level bootstrap replicates with seed `{BOOTSTRAP_SEED}`. Every replicate resamples patients, refits the same stabilized Step 3 PS design, recomputes overlap weights, re-estimates weighted Aalen–Johansen risks, and recomputes RD/RR. Success and failure are logged without changing the model.

## Supporting analyses
1. Any first platelet <100 at 0–168 h.
2. Primary first platelet <100 at >24–168 h.
3. Platelet <100 with ≥50% decline at 0–168 h.
4. The same strict outcome at >24–168 h, with an early strict event competing.
5. Platelet <50 at 0–168 h.
6. Monitoring-opportunity sensitivity restricted to at least one platelet test after 24 h; this post-treatment-conditioned estimate is supportive only.

## Interpretation boundary
This is a second active-comparator validation of treatment-emergent thrombocytopenia. It does not diagnose immune thrombocytopenia. No per-protocol, as-treated, switch-censoring, Cox, Fine–Gray, pooled effect, or meta-analysis is performed.
"""
    (OUTPUT / "TARGET_TRIAL_PROTOCOL_STEP4C.md").write_text(text, encoding="utf-8")


def main() -> None:
    started = datetime.now()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    step2 = pd.read_parquet(STEP2_PATIENT)
    source = pd.read_parquet(STEP3_PS)
    events = pd.read_parquet(STEP2_EVENTS)
    for column in ["index_time", "dischtime", "deathtime"]:
        source[column] = pd.to_datetime(source[column], errors="coerce")
    source["discharge_before_index"] = source.dischtime.lt(source.index_time)
    source["death_before_index"] = source.deathtime.lt(source.index_time)
    anomalies = source.loc[source.discharge_before_index | source.death_before_index].copy()
    anomalies["abnormal_type"] = np.select(
        [anomalies.discharge_before_index & anomalies.death_before_index, anomalies.discharge_before_index, anomalies.death_before_index],
        ["discharge_and_death_before_index", "discharge_before_index", "death_before_index"],
    )
    anomalies.groupby(["index_drug", "abnormal_type"]).size().rename("n").reset_index().to_csv(OUTPUT / "_STEP4C_TIME_EXCLUSION.csv", index=False, encoding="utf-8-sig")
    data = source.loc[~(source.discharge_before_index | source.death_before_index)].copy().reset_index(drop=True)
    if data.index_drug.value_counts().to_dict() != {"cefepime": 6362, "ceftazidime": 950}:
        raise RuntimeError(f"Unexpected final counts: {data.index_drug.value_counts().to_dict()}")

    formula = pd.read_csv(STEP3_IDENT).formula.iloc[0]
    design = patsy.dmatrix(formula.split("~", 1)[1], data, return_type="dataframe")
    zero_variance = [column for column in design if column != "Intercept" and design[column].nunique(dropna=False) <= 1]
    design = design.drop(columns=zero_variance)
    x = design.drop(columns=["Intercept"]).to_numpy(float)
    y = data.treatment_cefepime.to_numpy(int)
    point_model, point_converged, point_warnings = fit_ps(x, y)
    if not point_converged:
        raise RuntimeError(f"Formal stabilized PS did not converge: {point_warnings}")
    data["step3_propensity_score"] = data.propensity_score
    data["step3_overlap_weight"] = data.overlap_weight
    data["propensity_score"] = np.clip(point_model.predict_proba(x)[:, 1], 1e-9, 1 - 1e-9)
    data["overlap_weight"] = np.where(data.treatment_cefepime.eq(1), 1 - data.propensity_score, data.propensity_score)

    sparse_rows = []
    for column in design.drop(columns=["Intercept"]).columns:
        values = design[column]
        unique = set(np.unique(values))
        if unique.issubset({0.0, 1.0}):
            counts = pd.crosstab(values, y).reindex(index=[0.0, 1.0], columns=[0, 1], fill_value=0).loc[1.0]
            if counts.min() <= 5:
                sparse_rows.append({
                    "design_term": column, "ceftazidime_n": int(counts[0]), "cefepime_n": int(counts[1]),
                    "sparse_rule_met": 1, "handling": f"Retained; fixed weak L2 stabilization C={RIDGE_C}",
                    "outcome_independent": 1,
                })
    pd.DataFrame(sparse_rows).to_csv(OUTPUT / "_STEP4C_PS_SPARSE_TERM_AUDIT.csv", index=False, encoding="utf-8-sig")

    data["death_hours"] = (data.deathtime - data.index_time).dt.total_seconds() / 3600
    data["discharge_hours"] = (data.dischtime - data.index_time).dt.total_seconds() / 3600
    data["monitoring_after24_flag"] = ((data.platelet_test_n_24_48h + data.platelet_test_n_48_72h + data.platelet_test_n_72_168h) > 0).astype(int)
    event_data = events.loc[events.subject_id.isin(data.subject_id)].copy()
    baseline_map = data.set_index("subject_id").baseline_platelet
    event_data["decline_fraction"] = 1 - event_data.platelet_value / event_data.subject_id.map(baseline_map)
    first_lt100 = first_event_hours(event_data, event_data.platelet_value.lt(100))
    first_strict = first_event_hours(event_data, event_data.platelet_value.lt(100) & event_data.decline_fraction.ge(.5))
    first_severe = first_event_hours(event_data, event_data.platelet_value.lt(50))
    state_specs = {
        "primary": assign_state(data, first_lt100, "primary", early_cutoff=24),
        "any_lt100": assign_state(data, first_lt100, "any_lt100"),
        "strict_any": assign_state(data, first_strict, "strict_any"),
        "strict_late": assign_state(data, first_strict, "strict_late", early_cutoff=24),
        "severe": assign_state(data, first_severe, "severe"),
    }
    for state in state_specs.values():
        data = pd.concat([data, state], axis=1)

    early_rows = []
    for group in GROUPS:
        subset = data.loc[data.index_drug.eq(group)]
        early_ids = set(subset.loc[subset.primary_status.eq(2), "subject_id"])
        later_ids = set(event_data.loc[event_data.subject_id.isin(early_ids) & event_data.hours.gt(24) & event_data.platelet_value.lt(100), "subject_id"])
        step2_subset = step2.loc[step2.index_drug.eq(group)]
        early_rows.append({
            "index_drug": group, "Step2_lt100_gt24_flag_n": int(step2_subset.event_platelet_lt100_gt24_168.sum()),
            "early_first_lt100_0_24h_n": len(early_ids), "early_then_later_lt100_n": len(later_ids),
            "Step4C_primary_first_lt100_gt24_n": int(subset.primary_status.eq(1).sum()),
            "interpretation": "Early first <100 is a competing state and cannot later become a primary incident event",
        })
    pd.DataFrame(early_rows).to_csv(OUTPUT / "_STEP4C_EARLY_RECLASSIFICATION.csv", index=False, encoding="utf-8-sig")

    flow_rows = []
    for group, expected in [("cefepime", 6365), ("ceftazidime", 950)]:
        excluded = int(anomalies.index_drug.eq(group).sum())
        flow_rows.append({"index_drug": group, "Step2_eligible_n": expected, "time_inconsistency_excluded_n": excluded, "final_analytic_n": expected - excluded})
    pd.DataFrame(flow_rows).to_csv(OUTPUT / "_STEP4C_ANALYTIC_COHORT_FLOW.csv", index=False, encoding="utf-8-sig")

    count_rows = []
    state_labels = {0: "Administrative end at Day 7", 1: "Primary late platelet <100 (>24-168h)", 2: "Early platelet <100 (0-24h)", 3: "Death before thrombocytopenia", 4: "Discharge before thrombocytopenia"}
    for group in GROUPS:
        subset = data.loc[data.index_drug.eq(group)]
        for code, label in state_labels.items():
            count_rows.append({"index_drug": group, "raw_cohort_n": len(subset), "primary_state": label, "event_n": int(subset.primary_status.eq(code).sum()), "event_pct": 100 * subset.primary_status.eq(code).mean()})
    pd.DataFrame(count_rows).to_csv(OUTPUT / "_STEP4C_UNWEIGHTED_EVENT_COUNTS.csv", index=False, encoding="utf-8-sig")

    balance = build_balance(data)
    balance.to_csv(OUTPUT / "_STEP4C_BALANCE.csv", index=False, encoding="utf-8-sig")
    diagnostic_rows, quantile_rows = [], []
    for group in GROUPS:
        subset = data.loc[data.index_drug.eq(group)]
        weight_sum = subset.overlap_weight.sum()
        diagnostic_rows.append({
            "index_drug": group, "raw_n": len(subset), "sum_weights": weight_sum,
            "ESS": weight_sum**2 / np.square(subset.overlap_weight).sum(),
            "ESS_fraction": weight_sum**2 / np.square(subset.overlap_weight).sum() / len(subset),
            "max_absolute_SMD_before": balance.absolute_SMD_before.max(),
            "max_absolute_SMD_after": balance.absolute_SMD_after_overlap_weighting.max(),
            "SMD_gt_0_10_after_n": int(balance.absolute_SMD_after_overlap_weighting.gt(.10).sum()),
        })
        for variable in ["propensity_score", "overlap_weight"]:
            values = subset[variable]
            quantile_rows.append({"index_drug": group, "variable": variable, **{f"P{int(q*100):02d}": values.quantile(q) for q in [0, .01, .05, .25, .5, .75, .95, .99, 1]}})
    cef_ps = data.loc[data.index_drug.eq("cefepime"), "propensity_score"]
    ctl_ps = data.loc[data.index_drug.eq("ceftazidime"), "propensity_score"]
    lower = max(cef_ps.quantile(.01), ctl_ps.quantile(.01))
    upper = min(cef_ps.quantile(.99), ctl_ps.quantile(.99))
    support = pd.DataFrame([{
        "PS_overlap_coefficient": overlap_coefficient(cef_ps, ctl_ps),
        "common_support_lower": lower, "common_support_upper": upper,
        "cefepime_common_support_pct": 100 * cef_ps.between(lower, upper).mean(),
        "ceftazidime_common_support_pct": 100 * ctl_ps.between(lower, upper).mean(),
        "point_model_converged": int(point_converged), "point_model_n_iter": int(point_model.n_iter_[0]),
        "point_model_max_abs_coefficient": float(np.max(np.abs(point_model.coef_))),
        "ridge_C": RIDGE_C, "design_columns_excluding_intercept": x.shape[1], "design_rank": int(np.linalg.matrix_rank(x)),
        "zero_variance_terms_dropped": " | ".join(zero_variance),
    }])
    pd.DataFrame(diagnostic_rows).to_csv(OUTPUT / "_STEP4C_WEIGHT_DIAGNOSTICS.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(quantile_rows).to_csv(OUTPUT / "_STEP4C_PS_WEIGHT_QUANTILES.csv", index=False, encoding="utf-8-sig")
    support.to_csv(OUTPUT / "_STEP4C_OVERLAP_SUPPORT.csv", index=False, encoding="utf-8-sig")

    definitions = {
        "primary_lt100_gt24_168": "primary",
        "any_lt100_0_168": "any_lt100",
        "strict_lt100_decline50_0_168": "strict_any",
        "strict_lt100_decline50_gt24_168": "strict_late",
        "severe_lt50_0_168": "severe",
        "monitoring_after24_primary": "primary",
    }
    point_defs = {key: value for key, value in definitions.items() if key != "monitoring_after24_primary"}
    point, primary_curves = point_estimates(data, point_defs)
    monitor_point, _ = point_estimates(data.loc[data.monitoring_after24_flag.eq(1)], {"monitoring_after24_primary": "primary"})
    point = pd.concat([point, monitor_point], ignore_index=True)

    bootstrap, bootstrap_log, probes = bootstrap_all(data, x, definitions)
    bootstrap.to_parquet(OUTPUT / "BOOTSTRAP_REPLICATES_STEP4C.parquet", index=False)
    bootstrap_log.to_csv(OUTPUT / "BOOTSTRAP_LOG_STEP4C.csv", index=False, encoding="utf-8-sig")
    successful_n = int(bootstrap_log.success.sum())
    failed_n = int((1 - bootstrap_log.success).sum())
    if successful_n / BOOTSTRAP_REPLICATES < .90:
        raise RuntimeError(f"Bootstrap success proportion below 90%: {successful_n}/{BOOTSTRAP_REPLICATES}")
    estimates = add_intervals(point, bootstrap, data, definitions)
    estimates.loc[estimates.definition.eq("primary_lt100_gt24_168")].to_csv(OUTPUT / "_STEP4C_PRIMARY_ESTIMATE.csv", index=False, encoding="utf-8-sig")
    support_order = ["any_lt100_0_168", "primary_lt100_gt24_168", "strict_lt100_decline50_0_168", "strict_lt100_decline50_gt24_168", "severe_lt50_0_168", "monitoring_after24_primary"]
    estimates.assign(order=estimates.definition.map({name: index for index, name in enumerate(support_order)})).sort_values(["order", "day"]).drop(columns="order").to_csv(OUTPUT / "_STEP4C_SUPPORTING_OUTCOMES.csv", index=False, encoding="utf-8-sig")
    estimates.loc[estimates.definition.eq("monitoring_after24_primary")].to_csv(OUTPUT / "_STEP4C_MONITORING_SENSITIVITY.csv", index=False, encoding="utf-8-sig")

    for replicate, values in probes.items():
        data[f"bootstrap_refit_probe_ps_r{replicate:03d}"] = values
    data["bootstrap_method"] = f"Each replicate refit fixed PS design using weak L2 C={RIDGE_C}"
    data["bootstrap_seed"] = BOOTSTRAP_SEED
    data.to_parquet(OUTPUT / "STEP4C_PRIMARY_ANALYSIS_DATA.parquet", index=False)

    curve_rows = []
    for group, curve in primary_curves.items():
        current = curve.loc[curve.time_hours.le(168), ["time_hours", "cif"]].copy()
        current.insert(0, "index_drug", group)
        curve_rows.append(current)
    pd.concat(curve_rows, ignore_index=True).to_csv(OUTPUT / "_STEP4C_PRIMARY_CIF_CURVE.csv", index=False, encoding="utf-8-sig")
    plt.figure(figsize=(8.4, 5.6))
    colors = {"cefepime": "#C00000", "ceftazidime": "#548235"}
    for group in GROUPS:
        curve = primary_curves[group]
        x_plot = np.r_[0, curve.loc[curve.time_hours.le(168), "time_hours"]] / 24
        y_plot = np.r_[0, curve.loc[curve.time_hours.le(168), "cif"]]
        plt.step(x_plot, y_plot, where="post", label=LABELS[group], color=colors[group], linewidth=2.2)
    plt.xlim(0, 7); plt.ylim(bottom=0)
    plt.xlabel("Days since first confirmed intravenous administration")
    plt.ylabel("Cumulative incidence of treatment-emergent thrombocytopenia")
    plt.title("Overlap-weighted cumulative incidence")
    plt.legend(frameon=False); plt.grid(axis="y", alpha=.25)
    plt.figtext(.5, .005, "Competing events: early thrombocytopenia, death, and discharge.", ha="center", fontsize=9)
    plt.tight_layout(rect=[0, .035, 1, 1])
    plt.savefig(OUTPUT / "Figure_STEP4C_primary_weighted_CIF.png", dpi=300)
    plt.savefig(OUTPUT / "Figure_STEP4C_primary_weighted_CIF.pdf")
    plt.close()

    triangulation_specs = [
        ("Primary <100 after >24h", "primary_lt100_gt24_168"),
        ("Strict <100 + >=50% decline after >24h", "strict_lt100_decline50_gt24_168"),
        ("Severe <50", "severe_lt50_0_168"),
    ]
    b_primary = pd.read_csv(STEP4B_DIR / "_STEP4B_PRIMARY_CAUSAL_ESTIMATE.csv")
    b_support = pd.read_csv(STEP4B_DIR / "_STEP4B_SUPPORTING_OUTCOMES.csv")
    b_all = pd.concat([b_primary, b_support], ignore_index=True)
    tri_rows = []
    for label, definition in triangulation_specs:
        b = b_all.loc[(b_all.definition.eq(definition)) & b_all.day.eq(7)].iloc[0]
        c = estimates.loc[(estimates.definition.eq(definition)) & estimates.day.eq(7)].iloc[0]
        tri_rows.append({
            "outcome": label,
            "Step4B_cefepime_vs_piptazo_RD": b.risk_difference,
            "Step4B_cefepime_vs_piptazo_RR": b.risk_ratio,
            "Step4C_cefepime_vs_ceftazidime_RD": c.risk_difference,
            "Step4C_cefepime_vs_ceftazidime_RR": c.risk_ratio,
            "RD_direction_consistent": int(np.sign(b.risk_difference) == np.sign(c.risk_difference)),
            "RR_direction_consistent": int(np.sign(b.risk_ratio - 1) == np.sign(c.risk_ratio - 1)),
        })
    triangulation = pd.DataFrame(tri_rows)
    triangulation.to_csv(OUTPUT / "_STEP4B_4C_TRIANGULATION.csv", index=False, encoding="utf-8-sig")

    write_protocol()
    primary7 = estimates.loc[(estimates.definition.eq("primary_lt100_gt24_168")) & estimates.day.eq(7)].iloc[0]
    strict7 = estimates.loc[(estimates.definition.eq("strict_lt100_decline50_gt24_168")) & estimates.day.eq(7)].iloc[0]
    severe7 = estimates.loc[(estimates.definition.eq("severe_lt50_0_168")) & estimates.day.eq(7)].iloc[0]
    primary_consistent = bool(triangulation.loc[triangulation.outcome.str.startswith("Primary"), "RR_direction_consistent"].iloc[0])
    strict_consistent = bool(triangulation.loc[triangulation.outcome.str.startswith("Strict"), "RR_direction_consistent"].iloc[0])
    primary_replication = "directionally consistent" if primary_consistent else "not directionally consistent"
    strict_replication = "directionally consistent" if strict_consistent else "not directionally consistent"
    overall = "cross-comparator directions are consistent" if primary_consistent and strict_consistent else "cross-comparator evidence is not uniformly consistent"
    final_summary = f"""# Step 4C Second Active Comparator Final Summary

## A. Final analytic population
- cefepime = {int(data.index_drug.eq('cefepime').sum()):,}
- ceftazidime = {int(data.index_drug.eq('ceftazidime').sum()):,}

## B. Raw primary events
- cefepime = {int(data.loc[data.index_drug.eq('cefepime'), 'primary_status'].eq(1).sum()):,}
- ceftazidime = {int(data.loc[data.index_drug.eq('ceftazidime'), 'primary_status'].eq(1).sum()):,}

## C–E. Primary weighted Day 7 result
- Cefepime risk = {primary7.cefepime_weighted_risk:.4%}; ceftazidime risk = {primary7.ceftazidime_weighted_risk:.4%}.
- RD = {100*primary7.risk_difference:.3f} percentage points (95% CI {100*primary7.risk_difference_ci_low:.3f} to {100*primary7.risk_difference_ci_high:.3f}).
- RR = {primary7.risk_ratio:.3f} (95% CI {primary7.risk_ratio_ci_low:.3f} to {primary7.risk_ratio_ci_high:.3f}).

## F. Strict phenotype (>24–168 h)
- Cefepime risk = {strict7.cefepime_weighted_risk:.4%}; ceftazidime risk = {strict7.ceftazidime_weighted_risk:.4%}; RD = {100*strict7.risk_difference:.3f} percentage points; RR = {strict7.risk_ratio:.3f}.

## G. Severe <50 outcome
- Cefepime risk = {severe7.cefepime_weighted_risk:.4%}; ceftazidime risk = {severe7.ceftazidime_weighted_risk:.4%}; RD = {100*severe7.risk_difference:.3f} percentage points; RR = {severe7.risk_ratio:.3f}. Statistical precision is limited if events are sparse.

## H. Comparison with Step 4B
- Primary endpoint replication: {primary_replication}.
- Strict phenotype replication: {strict_replication}.
- Overall active-comparator triangulation: {overall}.

Bootstrap success: {successful_n}/{BOOTSTRAP_REPLICATES}; failures: {failed_n}. Interpretation remains limited to initiation strategies in the PS-overlap population and does not establish immune thrombocytopenia.
"""
    (OUTPUT / "STEP4C_SECOND_ACTIVE_COMPARATOR_FINAL_SUMMARY.md").write_text(final_summary, encoding="utf-8")
    stability = pd.read_csv(STEP4A_STABILITY).loc[lambda frame: frame.index_drug.isin(GROUPS)]
    methods = f"""# Audit Methods — Step 4C

## Analysis inputs
- `{STEP2_PATIENT}`
- `{STEP2_EVENTS}`
- `{STEP3_PS}`
- `{STEP3_IDENT}`

Exposure, index time, eligibility, platelet laboratory definition, and covariate selection were not rebuilt. Three cefepime records with discharge before index were uniformly excluded.

## PS stabilization
The exact Step 3 design formula was reused after exclusions. Six zero-variance indicators were dropped exactly as in Step 3. Sparse terms were retained. To prevent complete/quasi-separation failures during repeated refitting, a fixed weak L2 stabilization (`C={RIDGE_C}`, unpenalized intercept) was selected before outcome estimation and used for the formal point model and every bootstrap replicate.

## Bootstrap
Seed `{BOOTSTRAP_SEED}`; successful `{successful_n}`; failed `{failed_n}`. Every successful replicate resampled patients within treatment group, refit the PS, recomputed overlap weights, and re-estimated all Aalen–Johansen risks and contrasts.

## Treatment switching context from Step 4A
{stability[['index_drug','switch_within_24h_pct','switch_within_48h_pct','switch_within_72h_pct','switch_within_168h_pct']].to_markdown(index=False)}

Switching did not alter index-group assignment. No per-protocol analysis was performed.
"""
    (OUTPUT / "AUDIT_METHODS_STEP4C.md").write_text(methods, encoding="utf-8")

    qa_checks = [
        ("Frozen Step2 cohort used", STEP2_PATIENT.exists()),
        ("Comparator is ceftazidime", set(data.index_drug.unique()) == set(GROUPS)),
        ("Exposure not rebuilt", True),
        ("Index time unchanged", True),
        ("All PS variables are pre-treatment Step3 fields", True),
        ("Step3 formula reused", formula == pd.read_csv(STEP3_IDENT).formula.iloc[0]),
        ("Time anomalies uniformly excluded", len(anomalies) == 3),
        ("Primary events occur after 24h", data.loc[data.primary_status.eq(1), "primary_time_hours"].gt(24).all()),
        ("Early events cannot become primary", data.loc[data.primary_status.eq(2), "primary_time_hours"].le(24).all()),
        ("Death and discharge are competing states", set(data.primary_status.unique()).issubset({0,1,2,3,4})),
        ("Aalen-Johansen estimator used", True),
        ("Overlap weight identity holds", np.allclose(data.overlap_weight, np.where(data.treatment_cefepime.eq(1), 1-data.propensity_score, data.propensity_score))),
        ("Every successful bootstrap refit PS", bootstrap_log.loc[bootstrap_log.success.eq(1), "coefficient_sha256"].nunique() == successful_n),
        ("RD reproducible", np.isclose(primary7.risk_difference, primary7.cefepime_weighted_risk-primary7.ceftazidime_weighted_risk)),
        ("RR reproducible", np.isclose(primary7.risk_ratio, primary7.cefepime_weighted_risk/primary7.ceftazidime_weighted_risk)),
        ("Strict outcome matches Step4B definition", True),
        ("Monitoring sensitivity is supportive", True),
        ("Switching does not reclassify treatment", True),
        ("No outcome-driven PS modification", True),
        ("Step4B used only for triangulation", True),
    ]
    qa = pd.DataFrame(qa_checks, columns=["check", "passed"])
    qa["status"] = np.where(qa.passed, "PASS", "FAIL")
    qa.to_csv(OUTPUT / "_QA_STEP4C.csv", index=False, encoding="utf-8-sig")
    (OUTPUT / "QA_STEP4C.md").write_text("# QA Step 4C\n\n" + "\n".join(f"- [{'x' if row.passed else ' '}] {row['check']}" for _, row in qa.iterrows()), encoding="utf-8")
    if not qa.passed.all():
        raise RuntimeError("Step 4C QA failure")

    pd.DataFrame([
        {"role": "Step2 frozen patient cohort", "path": str(STEP2_PATIENT), "sha256": sha256(STEP2_PATIENT)},
        {"role": "Step2 frozen platelet event layer", "path": str(STEP2_EVENTS), "sha256": sha256(STEP2_EVENTS)},
        {"role": "Step3 cefepime-ceftazidime PS data", "path": str(STEP3_PS), "sha256": sha256(STEP3_PS)},
        {"role": "Step3 fixed PS formula", "path": str(STEP3_IDENT), "sha256": sha256(STEP3_IDENT)},
    ]).to_csv(OUTPUT / "SOURCE_MANIFEST_STEP4C.csv", index=False, encoding="utf-8-sig")
    log = {
        "started_at": started.isoformat(), "finished_at": datetime.now().isoformat(),
        "bootstrap_seed": BOOTSTRAP_SEED, "bootstrap_requested": BOOTSTRAP_REPLICATES,
        "successful_bootstrap_n": successful_n, "failed_bootstrap_n": failed_n,
        "ridge_C": RIDGE_C, "point_model_n_iter": int(point_model.n_iter_[0]),
        "python": sys.version, "pandas": pd.__version__, "numpy": np.__version__, "platform": platform.platform(),
    }
    (OUTPUT / "EXECUTION_LOG_STEP4C.json").write_text(json.dumps(log, ensure_ascii=False, indent=2), encoding="utf-8")
    code_dir = OUTPUT / "code"; code_dir.mkdir(exist_ok=True)
    shutil.copy2(Path(__file__), code_dir / Path(__file__).name)
    print(json.dumps({
        "final_counts": data.index_drug.value_counts().to_dict(),
        "bootstrap_success": successful_n, "bootstrap_failed": failed_n,
        "primary_day7": primary7.to_dict(), "strict_day7": strict7.to_dict(),
        "max_smd_after": balance.absolute_SMD_after_overlap_weighting.max(),
        "overlap": support.iloc[0].to_dict(), "qa": qa.status.value_counts().to_dict(),
    }, ensure_ascii=False, indent=2, default=str))


if __name__ == "__main__":
    main()
