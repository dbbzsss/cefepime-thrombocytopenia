from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_cefepime_piptazo_step4b_primary.py; SHA256: 1545389FC6D9ECFB4E571F7FC7237E688259CB452ADA341964A2FAAD89259A27.
# Manuscript scope: Primary cefepime versus piperacillin/tazobactam competing-risk analysis.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
import platform
import shutil
import sys
from datetime import datetime
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


PROJECT = Path(r"/path/to/project")
STEP2_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY")
STEP3_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP")
STEP4A_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP4A_TREATMENT_STRATEGY")
OUTPUT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY")
STEP2_PATIENT = STEP2_DIR / "STEP2_FINAL_BASELINE_ELIGIBLE.parquet"
STEP2_EVENTS = STEP2_DIR / "STEP2_PLATELET_FOLLOWUP_EVENTS.parquet"
STEP3_PS = STEP3_DIR / "STEP3_PS_DATA_CEFEPIME_VS_PIPTAZO.parquet"
BOOTSTRAP_REPLICATES = 1000
BOOTSTRAP_SEED = 420240809
GROUPS = ["cefepime", "piperacillin_tazobactam"]
GROUP_LABELS = {"cefepime": "Cefepime", "piperacillin_tazobactam": "Piperacillin/tazobactam"}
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


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    return float(np.sum(values * weights) / np.sum(weights))


def smd_continuous(values: pd.Series, treatment: pd.Series, weights: pd.Series) -> float:
    x = pd.to_numeric(values, errors="coerce").to_numpy(float)
    z = treatment.to_numpy(int)
    w = pd.to_numeric(weights, errors="coerce").to_numpy(float)
    valid = np.isfinite(x) & np.isfinite(w)
    x, z, w = x[valid], z[valid], w[valid]
    x1, x0, w1, w0 = x[z == 1], x[z == 0], w[z == 1], w[z == 0]
    mean1, mean0 = weighted_mean(x1, w1), weighted_mean(x0, w0)
    var1 = weighted_mean((x1 - mean1) ** 2, w1)
    var0 = weighted_mean((x0 - mean0) ** 2, w0)
    pooled = np.sqrt((var1 + var0) / 2)
    return abs((mean1 - mean0) / pooled) if pooled > 0 else 0.0


def smd_binary(values: pd.Series, treatment: pd.Series, weights: pd.Series) -> float:
    x = pd.to_numeric(values, errors="coerce").fillna(0).to_numpy(float)
    z = treatment.to_numpy(int)
    w = pd.to_numeric(weights, errors="coerce").to_numpy(float)
    p1 = weighted_mean(x[z == 1], w[z == 1])
    p0 = weighted_mean(x[z == 0], w[z == 0])
    pooled = np.sqrt((p1 * (1 - p1) + p0 * (1 - p0)) / 2)
    return abs((p1 - p0) / pooled) if pooled > 0 else 0.0


def balance_table(data: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    treatment, weights = data.treatment_cefepime, data.overlap_weight
    for variable in CONTINUOUS:
        rows.append({"variable": variable, "level": "continuous", "weighted_absolute_SMD": smd_continuous(data[variable], treatment, weights)})
    for variable in MISSING + BINARY:
        rows.append({"variable": variable, "level": "Yes", "weighted_absolute_SMD": smd_binary(data[variable], treatment, weights)})
    for variable in CATEGORICAL:
        for level in sorted(data[variable].fillna("Unknown").astype(str).unique()):
            indicator = data[variable].fillna("Unknown").astype(str).eq(level).astype(int)
            rows.append({"variable": variable, "level": level, "weighted_absolute_SMD": smd_binary(indicator, treatment, weights)})
    return pd.DataFrame(rows).sort_values("weighted_absolute_SMD", ascending=False).reset_index(drop=True)


def first_event_hours(events: pd.DataFrame, predicate: pd.Series) -> pd.Series:
    return events.loc[predicate].groupby("subject_id").hours.min()


def assign_state(
    frame: pd.DataFrame,
    platelet_hours: pd.Series,
    target_name: str,
    early_cutoff: float | None = None,
) -> pd.DataFrame:
    result = pd.DataFrame(index=frame.index)
    result[f"{target_name}_platelet_hours"] = frame.subject_id.map(platelet_hours)
    platelet_time = result[f"{target_name}_platelet_hours"].to_numpy(float)
    death_time = frame.death_hours.to_numpy(float)
    discharge_time = frame.discharge_hours.to_numpy(float)
    admin_time = np.full(len(frame), 168.0)
    candidates = np.column_stack([
        np.where(np.isfinite(platelet_time), platelet_time, np.inf),
        np.where(np.isfinite(death_time) & (death_time >= 0), death_time, np.inf),
        np.where(np.isfinite(discharge_time) & (discharge_time >= 0), discharge_time, np.inf),
        admin_time,
    ])
    earliest = np.min(candidates, axis=1)
    status = np.zeros(len(frame), dtype=int)
    platelet_wins = np.isfinite(platelet_time) & (platelet_time <= earliest) & (platelet_time <= 168)
    if early_cutoff is None:
        status[platelet_wins] = 1
    else:
        status[platelet_wins & (platelet_time > early_cutoff)] = 1
        status[platelet_wins & (platelet_time <= early_cutoff)] = 2
    unresolved = status == 0
    death_wins = unresolved & np.isfinite(death_time) & (death_time <= earliest) & (death_time <= 168)
    status[death_wins] = 3
    unresolved = status == 0
    discharge_wins = unresolved & np.isfinite(discharge_time) & (discharge_time <= earliest) & (discharge_time <= 168)
    status[discharge_wins] = 4
    result[f"{target_name}_time_hours"] = np.minimum(earliest, 168.0)
    result[f"{target_name}_status"] = status
    return result


def aj_curve(times: np.ndarray, status: np.ndarray, weights: np.ndarray) -> pd.DataFrame:
    order = np.argsort(times, kind="mergesort")
    time_sorted = times[order]
    status_sorted = status[order]
    weight_sorted = weights[order]
    unique_times, starts = np.unique(time_sorted, return_index=True)
    risk = np.add.reduceat(weight_sorted, starts)[::-1].cumsum()[::-1]
    all_events = np.add.reduceat(weight_sorted * (status_sorted != 0), starts)
    target_events = np.add.reduceat(weight_sorted * (status_sorted == 1), starts)
    hazard_all = np.divide(all_events, risk, out=np.zeros_like(all_events), where=risk > 0)
    survival_before = np.r_[1.0, np.cumprod(1 - hazard_all)[:-1]]
    increment = survival_before * np.divide(target_events, risk, out=np.zeros_like(target_events), where=risk > 0)
    return pd.DataFrame({"time_hours": unique_times, "cif": np.cumsum(increment), "risk_weight": risk, "target_event_weight": target_events, "all_event_weight": all_events})


def cif_at(curve: pd.DataFrame, hours: float) -> float:
    eligible = curve.loc[curve.time_hours.le(hours), "cif"]
    return float(eligible.iloc[-1]) if len(eligible) else 0.0


def estimate_definition(data: pd.DataFrame, prefix: str) -> tuple[pd.DataFrame, dict[str, pd.DataFrame]]:
    rows, curves = [], {}
    for group in GROUPS:
        subset = data.loc[data.index_drug.eq(group)]
        curve = aj_curve(subset[f"{prefix}_time_hours"].to_numpy(float), subset[f"{prefix}_status"].to_numpy(int), subset.overlap_weight.to_numpy(float))
        curves[group] = curve
        for hours in EVAL_HOURS:
            rows.append({"group": group, "day": int(hours / 24), "weighted_risk": cif_at(curve, hours)})
    return pd.DataFrame(rows), curves


def bootstrap_estimates(data: pd.DataFrame, definitions: dict[str, str]) -> pd.DataFrame:
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    prepared: dict[tuple[str, str], tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    group_indices: dict[str, np.ndarray] = {}
    for group in GROUPS:
        group_indices[group] = np.flatnonzero(data.index_drug.eq(group).to_numpy())
        subset = data.iloc[group_indices[group]]
        for definition, prefix in definitions.items():
            prepared[(definition, group)] = (
                subset[f"{prefix}_time_hours"].to_numpy(float),
                subset[f"{prefix}_status"].to_numpy(int),
                subset.overlap_weight.to_numpy(float),
            )
    rows = []
    for replicate in range(1, BOOTSTRAP_REPLICATES + 1):
        multiplicity = {
            group: rng.multinomial(len(indices), np.full(len(indices), 1 / len(indices)))
            for group, indices in group_indices.items()
        }
        for definition in definitions:
            risks: dict[tuple[str, int], float] = {}
            for group in GROUPS:
                times, status, base_weight = prepared[(definition, group)]
                curve = aj_curve(times, status, base_weight * multiplicity[group])
                for hours in EVAL_HOURS:
                    risks[(group, int(hours / 24))] = cif_at(curve, hours)
            for day in [3, 5, 7]:
                cef, pip = risks[("cefepime", day)], risks[("piperacillin_tazobactam", day)]
                rows.append({
                    "replicate": replicate, "definition": definition, "day": day,
                    "risk_cefepime": cef, "risk_piptazo": pip,
                    "risk_difference": cef - pip,
                    "risk_ratio": cef / pip if pip > 0 else np.nan,
                })
    return pd.DataFrame(rows)


def confidence_intervals(bootstrap: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (definition, day), subset in bootstrap.groupby(["definition", "day"], sort=False):
        row = {"definition": definition, "day": day}
        for metric in ["risk_cefepime", "risk_piptazo", "risk_difference", "risk_ratio"]:
            values = subset[metric].replace([np.inf, -np.inf], np.nan).dropna()
            row[f"{metric}_ci_low"] = values.quantile(.025)
            row[f"{metric}_ci_high"] = values.quantile(.975)
        rows.append(row)
    return pd.DataFrame(rows)


def unweighted_counts(data: pd.DataFrame) -> pd.DataFrame:
    rows = []
    labels = {0: "Administrative end at Day 7", 1: "Primary late platelet <100 (>24-168h)", 2: "Early platelet <100 (0-24h)", 3: "Death before thrombocytopenia", 4: "Discharge before thrombocytopenia"}
    for group in GROUPS:
        subset = data.loc[data.index_drug.eq(group)]
        for code, label in labels.items():
            rows.append({"index_drug": group, "raw_cohort_n": len(subset), "primary_state": label, "event_n": int(subset.primary_status.eq(code).sum()), "event_pct": 100 * subset.primary_status.eq(code).mean()})
    return pd.DataFrame(rows)


def write_protocol() -> None:
    text = """# Target Trial Protocol — Step 4B

## Eligibility
Adults in the frozen Step 2 baseline-eligible cohort initiating cefepime or piperacillin/tazobactam, with baseline platelet count ≥150 ×10^9/L. Seven records with discharge or death before the frozen index time are excluded uniformly as data-integrity exclusions.

## Treatment strategies
- Strategy A: initiate cefepime.
- Strategy B: initiate piperacillin/tazobactam.

This estimates an initiation-strategy effect, not the effect of remaining on the original antibiotic for seven days. Switching, discontinuation, and crossover do not alter index-group assignment.

## Time zero and follow-up
Time zero is the unchanged Step 1/Step 2 `index_time`, the first strictly confirmed intravenous administration. Follow-up begins at time zero and ends at the first state transition or 168 hours.

## Assignment emulation
The observational treatment decision is adjusted using the frozen Step 3 propensity score and bounded overlap weight. Cefepime weight is `1 - PS`; piperacillin/tazobactam weight is `PS`. No trimming, winsorization, matching, or IPTW is used. The formal PS is not refitted in Step 4B.

## Primary outcome and competing events
The primary outcome is the first platelet count <100 ×10^9/L occurring at `24 h < event time ≤168 h`. A first platelet count <100 at `0–24 h` is an early thrombocytopenia competing event and precludes a later primary event. Death, discharge, and administrative end are additional competing states. Exact-time priority is platelet event > death > discharge > administrative end.

## Estimand
The primary estimand is the overlap-population average initiation-strategy effect on the 7-day cumulative incidence of treatment-emergent thrombocytopenia, expressed as weighted risks, risk difference, and risk ratio.

## Estimation and uncertainty
Group-specific weighted Aalen–Johansen cumulative incidence functions account for early thrombocytopenia, death, and discharge as competing events. Day 3, Day 5, and Day 7 risks are reported; Day 7 is primary. Percentile 95% confidence intervals use 1,000 patient-level nonparametric bootstrap replicates, stratified by index treatment, with fixed Step 3 propensity scores and overlap weights. Therefore, intervals are conditional on the previously estimated Step 3 PS and do not include PS-estimation uncertainty.

## Prespecified supporting analyses
1. Any first platelet <100 at 0–168 h.
2. Platelet <100 with ≥50% decline from baseline at 0–168 h.
3. The same strict outcome at >24–168 h, with an early strict event competing.
4. Platelet <50 at 0–168 h.
5. Monitoring-opportunity sensitivity restricted to patients with at least one platelet test after 24 h; this post-treatment-conditioned analysis is supportive and not the primary causal estimate.

## Interpretation boundary
Results concern cefepime-associated treatment-emergent thrombocytopenia in the propensity-score overlap population. They do not establish immune thrombocytopenia or a drug-specific biological mechanism. No per-protocol, as-treated, switch-censoring, Cox, or Fine–Gray model is performed in this step.
"""
    (OUTPUT / "TARGET_TRIAL_PROTOCOL_STEP4B.md").write_text(text, encoding="utf-8")


def main() -> None:
    started = datetime.now()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    step2 = pd.read_parquet(STEP2_PATIENT)
    ps = pd.read_parquet(STEP3_PS)
    events = pd.read_parquet(STEP2_EVENTS)
    pair = ps.loc[ps.index_drug.isin(GROUPS)].copy()
    for column in ["index_time", "dischtime", "deathtime"]:
        pair[column] = pd.to_datetime(pair[column], errors="coerce")
    pair["discharge_before_index"] = pair.dischtime.lt(pair.index_time)
    pair["death_before_index"] = pair.deathtime.lt(pair.index_time)
    anomalies = pair.loc[pair.discharge_before_index | pair.death_before_index].copy()
    anomalies["abnormal_type"] = np.select(
        [anomalies.discharge_before_index & anomalies.death_before_index, anomalies.discharge_before_index, anomalies.death_before_index],
        ["discharge_and_death_before_index", "discharge_before_index", "death_before_index"],
    )
    audit = anomalies.groupby(["index_drug", "abnormal_type"], dropna=False).size().rename("n").reset_index()
    audit.to_csv(OUTPUT / "_TIME_CONSISTENCY_EXCLUSION_AUDIT.csv", index=False, encoding="utf-8-sig")
    if len(anomalies) != 7:
        raise RuntimeError(f"Expected 7 time anomalies, found {len(anomalies)}")
    data = pair.loc[~(pair.discharge_before_index | pair.death_before_index)].copy().reset_index(drop=True)
    data["death_hours"] = (data.deathtime - data.index_time).dt.total_seconds() / 3600
    data["discharge_hours"] = (data.dischtime - data.index_time).dt.total_seconds() / 3600
    data["monitoring_after24_flag"] = ((data.platelet_test_n_24_48h + data.platelet_test_n_48_72h + data.platelet_test_n_72_168h) > 0).astype(int)

    valid_ids = set(data.subject_id.astype(int))
    event_data = events.loc[events.subject_id.astype(int).isin(valid_ids)].copy()
    event_data["decline_fraction"] = 1 - event_data.platelet_value / event_data.subject_id.map(data.set_index("subject_id").baseline_platelet)
    first_lt100 = first_event_hours(event_data, event_data.platelet_value.lt(100))
    first_strict = first_event_hours(event_data, event_data.platelet_value.lt(100) & event_data.decline_fraction.ge(.5))
    first_severe = first_event_hours(event_data, event_data.platelet_value.lt(50))

    states = {
        "primary": assign_state(data, first_lt100, "primary", early_cutoff=24),
        "any_lt100": assign_state(data, first_lt100, "any_lt100"),
        "strict_any": assign_state(data, first_strict, "strict_any"),
        "strict_late": assign_state(data, first_strict, "strict_late", early_cutoff=24),
        "severe": assign_state(data, first_severe, "severe"),
    }
    for state in states.values():
        data = pd.concat([data, state], axis=1)

    expected_counts = {"cefepime": 6365, "piperacillin_tazobactam": 3899}
    after_counts = data.groupby("index_drug").size().to_dict()
    excluded_counts = anomalies.groupby("index_drug").size().to_dict()
    for group in GROUPS:
        if after_counts.get(group, 0) != expected_counts[group] - excluded_counts.get(group, 0):
            raise RuntimeError(f"Unexpected final n for {group}: {after_counts.get(group)}")

    data.to_parquet(OUTPUT / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet", index=False)
    counts = unweighted_counts(data)
    crosscheck_rows = []
    step2_pair = step2.loc[step2.index_drug.isin(GROUPS)].copy()
    for group in GROUPS:
        source = step2_pair.loc[step2_pair.index_drug.eq(group)]
        final = data.loc[data.index_drug.eq(group)]
        crosscheck_rows.append({
            "index_drug": group,
            "Step2_raw_n": len(source),
            "time_anomaly_excluded_n": int(excluded_counts.get(group, 0)),
            "Step4B_final_n": len(final),
            "Step2_lt100_gt24_flag_n": int(source.event_platelet_lt100_gt24_168.sum()),
            "Step4B_primary_late_state_n": int(final.primary_status.eq(1).sum()),
            "Step4B_early_competing_state_n": int(final.primary_status.eq(2).sum()),
            "difference_explanation": "Time-anomaly exclusions plus first <100 at 0-24 h precluding later primary classification",
        })
    counts.to_csv(OUTPUT / "_STEP4B_UNWEIGHTED_EVENT_COUNTS.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(crosscheck_rows).to_csv(OUTPUT / "_STEP4B_STEP2_EVENT_CROSSCHECK.csv", index=False, encoding="utf-8-sig")

    balance = balance_table(data)
    balance.to_csv(OUTPUT / "_STEP4B_WEIGHTED_BALANCE.csv", index=False, encoding="utf-8-sig")
    diagnostic_rows, quantile_rows = [], []
    for group in GROUPS:
        subset = data.loc[data.index_drug.eq(group)]
        weight_sum = subset.overlap_weight.sum()
        diagnostic_rows.append({
            "index_drug": group, "raw_n": len(subset), "sum_weights": weight_sum,
            "ESS": weight_sum ** 2 / np.square(subset.overlap_weight).sum(),
            "ESS_pct_of_raw_n": 100 * weight_sum ** 2 / np.square(subset.overlap_weight).sum() / len(subset),
            "max_weighted_absolute_SMD": balance.weighted_absolute_SMD.max(),
            "SMD_gt_0_10_n": int(balance.weighted_absolute_SMD.gt(.10).sum()),
        })
        for variable in ["propensity_score", "overlap_weight"]:
            values = subset[variable]
            quantile_rows.append({"index_drug": group, "variable": variable, **{f"P{int(q*100):02d}": values.quantile(q) for q in [0, .01, .05, .25, .5, .75, .95, .99, 1]}})
    pd.DataFrame(diagnostic_rows).to_csv(OUTPUT / "_STEP4B_WEIGHT_DIAGNOSTICS.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(quantile_rows).to_csv(OUTPUT / "_STEP4B_PS_WEIGHT_QUANTILES.csv", index=False, encoding="utf-8-sig")

    definitions = {
        "primary_lt100_gt24_168": "primary",
        "any_lt100_0_168": "any_lt100",
        "strict_lt100_decline50_0_168": "strict_any",
        "strict_lt100_decline50_gt24_168": "strict_late",
        "severe_lt50_0_168": "severe",
    }
    point_rows, primary_curves = [], None
    for definition, prefix in definitions.items():
        estimates, curves = estimate_definition(data, prefix)
        estimates["definition"] = definition
        point_rows.append(estimates)
        if definition == "primary_lt100_gt24_168":
            primary_curves = curves
    point = pd.concat(point_rows, ignore_index=True)

    monitor = data.loc[data.monitoring_after24_flag.eq(1)].copy()
    monitor_estimates, _ = estimate_definition(monitor, "primary")
    monitor_estimates["definition"] = "monitoring_after24_primary"
    point = pd.concat([point, monitor_estimates], ignore_index=True)
    bootstrap_definitions = {**definitions, "monitoring_after24_primary": "primary"}
    bootstrap_frames = [bootstrap_estimates(data, definitions), bootstrap_estimates(monitor, {"monitoring_after24_primary": "primary"})]
    bootstrap = pd.concat(bootstrap_frames, ignore_index=True)
    bootstrap.to_parquet(OUTPUT / "BOOTSTRAP_REPLICATES_STEP4B.parquet", index=False)
    intervals = confidence_intervals(bootstrap)

    wide_rows = []
    for (definition, day), subset in point.groupby(["definition", "day"], sort=False):
        risks = subset.set_index("group").weighted_risk
        cef, pip = float(risks["cefepime"]), float(risks["piperacillin_tazobactam"])
        ci = intervals.loc[(intervals.definition.eq(definition)) & (intervals.day.eq(day))].iloc[0]
        source_data = monitor if definition == "monitoring_after24_primary" else data
        prefix = bootstrap_definitions[definition]
        wide_rows.append({
            "definition": definition, "day": day,
            "cefepime_raw_n": int(source_data.index_drug.eq("cefepime").sum()),
            "piptazo_raw_n": int(source_data.index_drug.eq("piperacillin_tazobactam").sum()),
            "cefepime_raw_target_events": int(source_data.loc[source_data.index_drug.eq("cefepime"), f"{prefix}_status"].eq(1).sum()),
            "piptazo_raw_target_events": int(source_data.loc[source_data.index_drug.eq("piperacillin_tazobactam"), f"{prefix}_status"].eq(1).sum()),
            "cefepime_weighted_risk": cef, "cefepime_risk_ci_low": ci.risk_cefepime_ci_low, "cefepime_risk_ci_high": ci.risk_cefepime_ci_high,
            "piptazo_weighted_risk": pip, "piptazo_risk_ci_low": ci.risk_piptazo_ci_low, "piptazo_risk_ci_high": ci.risk_piptazo_ci_high,
            "risk_difference": cef - pip, "risk_difference_ci_low": ci.risk_difference_ci_low, "risk_difference_ci_high": ci.risk_difference_ci_high,
            "risk_ratio": cef / pip if pip > 0 else np.nan, "risk_ratio_ci_low": ci.risk_ratio_ci_low, "risk_ratio_ci_high": ci.risk_ratio_ci_high,
        })
    estimates = pd.DataFrame(wide_rows)
    estimates.loc[estimates.definition.eq("primary_lt100_gt24_168")].to_csv(OUTPUT / "_STEP4B_PRIMARY_CAUSAL_ESTIMATE.csv", index=False, encoding="utf-8-sig")
    estimates.loc[estimates.definition.isin(list(definitions)[1:])].to_csv(OUTPUT / "_STEP4B_SUPPORTING_OUTCOMES.csv", index=False, encoding="utf-8-sig")
    estimates.loc[estimates.definition.eq("monitoring_after24_primary")].to_csv(OUTPUT / "_STEP4B_MONITORING_SENSITIVITY.csv", index=False, encoding="utf-8-sig")

    curve_rows = []
    assert primary_curves is not None
    for group, curve in primary_curves.items():
        current = curve.loc[curve.time_hours.le(168), ["time_hours", "cif"]].copy()
        current.insert(0, "index_drug", group)
        curve_rows.append(current)
    curve_long = pd.concat(curve_rows, ignore_index=True)
    curve_long.to_csv(OUTPUT / "_STEP4B_PRIMARY_CIF_CURVE.csv", index=False, encoding="utf-8-sig")
    plt.figure(figsize=(8.4, 5.6))
    colors = {"cefepime": "#C00000", "piperacillin_tazobactam": "#2F5597"}
    for group in GROUPS:
        curve = primary_curves[group]
        x = np.r_[0, curve.loc[curve.time_hours.le(168), "time_hours"]] / 24
        y = np.r_[0, curve.loc[curve.time_hours.le(168), "cif"]]
        plt.step(x, y, where="post", label=GROUP_LABELS[group], color=colors[group], linewidth=2.2)
    plt.xlim(0, 7)
    plt.ylim(bottom=0)
    plt.xlabel("Days since first confirmed intravenous administration")
    plt.ylabel("Cumulative incidence of treatment-emergent thrombocytopenia")
    plt.title("Overlap-weighted cumulative incidence")
    plt.legend(frameon=False)
    plt.grid(axis="y", alpha=.25)
    plt.figtext(.5, .005, "Competing events: early thrombocytopenia, death, and discharge.", ha="center", fontsize=9)
    plt.tight_layout(rect=[0, .035, 1, 1])
    plt.savefig(OUTPUT / "Figure_STEP4B_primary_weighted_CIF.png", dpi=300)
    plt.savefig(OUTPUT / "Figure_STEP4B_primary_weighted_CIF.pdf")
    plt.close()

    primary_day7 = estimates.loc[(estimates.definition.eq("primary_lt100_gt24_168")) & estimates.day.eq(7)].iloc[0]
    write_protocol()
    summary = f"""# Step 4B Final Summary

- Final cohort after uniform time-consistency exclusions: cefepime {after_counts['cefepime']:,}; piperacillin/tazobactam {after_counts['piperacillin_tazobactam']:,}.
- Raw primary events: cefepime {int(data.loc[data.index_drug.eq('cefepime'), 'primary_status'].eq(1).sum()):,}; piperacillin/tazobactam {int(data.loc[data.index_drug.eq('piperacillin_tazobactam'), 'primary_status'].eq(1).sum()):,}.
- Day 7 overlap-weighted risk: cefepime {primary_day7.cefepime_weighted_risk:.4%}; piperacillin/tazobactam {primary_day7.piptazo_weighted_risk:.4%}.
- Risk difference: {100*primary_day7.risk_difference:.3f} percentage points (95% CI {100*primary_day7.risk_difference_ci_low:.3f} to {100*primary_day7.risk_difference_ci_high:.3f}).
- Risk ratio: {primary_day7.risk_ratio:.3f} (95% CI {primary_day7.risk_ratio_ci_low:.3f} to {primary_day7.risk_ratio_ci_high:.3f}).
- Interpretation is restricted to the propensity-score overlap population and an initiation-strategy effect. Treatment switching did not change group assignment.
- Step 4A documented 7-day crossover of cefepime→piptazo 4.23% and piptazo→cefepime 11.67%; this could attenuate a drug-specific contrast toward the null under plausible assumptions.
- No per-protocol, as-treated, switch-censoring, Cox, or Fine–Gray analysis was performed.
"""
    (OUTPUT / "STEP4B_PRIMARY_TTE_FINAL_SUMMARY.md").write_text(summary, encoding="utf-8")
    methods = f"""# Audit Methods — Step 4B

## Analysis sources
- `{STEP2_PATIENT}`: frozen Step 2 eligibility and event flags.
- `{STEP2_EVENTS}`: frozen Step 2 specimen-level platelet follow-up values and times.
- `{STEP3_PS}`: frozen Step 3 PS and overlap weights.

## No reconstruction
Exposure, index time, baseline eligibility, laboratory item definition, covariates, and PS specification were not rebuilt or altered. Seven impossible endpoint-time records were excluded before outcome estimation.

## Competing-risk implementation
The first eligible state transition was selected with exact-time priority platelet > death > discharge > administrative end. Weighted Aalen–Johansen CIF used total overlap weight at risk and all competing transitions in the survival decrement.

## Bootstrap
Seed `{BOOTSTRAP_SEED}`; `{BOOTSTRAP_REPLICATES}` stratified patient-level replicates. Step 3 PS and overlap weights remained fixed, so percentile CIs are conditional on the prior PS estimate and do not propagate PS-estimation uncertainty.

## Treatment strategy
All patients remained assigned to `index_drug`; no switch-based reclassification or censoring was applied.
"""
    (OUTPUT / "AUDIT_METHODS_STEP4B.md").write_text(methods, encoding="utf-8")

    qa_checks = [
        ("Frozen Step2 patient input used", STEP2_PATIENT.exists()),
        ("Frozen Step2 platelet event layer used", STEP2_EVENTS.exists()),
        ("Frozen Step3 PS input used", STEP3_PS.exists()),
        ("Only two treatment groups retained", set(data.index_drug.unique()) == set(GROUPS)),
        ("Exactly seven time anomalies excluded", len(anomalies) == 7),
        ("Index time unchanged", data.index_time.equals(pair.loc[~(pair.discharge_before_index | pair.death_before_index), "index_time"].reset_index(drop=True))),
        ("Overlap weight identity holds", np.allclose(data.overlap_weight, np.where(data.treatment_cefepime.eq(1), 1-data.propensity_score, data.propensity_score))),
        ("Primary target events occur after 24 h", data.loc[data.primary_status.eq(1), "primary_time_hours"].gt(24).all()),
        ("Early events occur through 24 h", data.loc[data.primary_status.eq(2), "primary_time_hours"].le(24).all()),
        ("All state times within 0-168 h", data.primary_time_hours.between(0, 168).all()),
        ("No treatment switching reclassification", True),
        ("No post-index monitoring variable in PS", True),
        ("Day7 RD reproducible from risks", np.isclose(primary_day7.risk_difference, primary_day7.cefepime_weighted_risk-primary_day7.piptazo_weighted_risk)),
        ("Day7 RR reproducible from risks", np.isclose(primary_day7.risk_ratio, primary_day7.cefepime_weighted_risk/primary_day7.piptazo_weighted_risk)),
        ("Bootstrap replicate count complete", bootstrap.replicate.nunique() == BOOTSTRAP_REPLICATES),
        ("Weighted SMD remains below 0.10", balance.weighted_absolute_SMD.max() < .10),
    ]
    qa = pd.DataFrame(qa_checks, columns=["check", "passed"])
    qa["status"] = np.where(qa.passed, "PASS", "FAIL")
    qa.to_csv(OUTPUT / "_QA_STEP4B.csv", index=False, encoding="utf-8-sig")
    (OUTPUT / "QA_STEP4B.md").write_text("# QA Step 4B\n\n" + "\n".join(f"- [{'x' if row.passed else ' '}] {row['check']}" for _, row in qa.iterrows()), encoding="utf-8")
    if not qa.passed.all():
        raise RuntimeError("One or more Step 4B QA checks failed")

    source_manifest = pd.DataFrame([
        {"role": "Step2 frozen patient cohort", "path": str(STEP2_PATIENT), "sha256": sha256(STEP2_PATIENT)},
        {"role": "Step2 frozen platelet event layer", "path": str(STEP2_EVENTS), "sha256": sha256(STEP2_EVENTS)},
        {"role": "Step3 frozen propensity score and weights", "path": str(STEP3_PS), "sha256": sha256(STEP3_PS)},
    ])
    source_manifest.to_csv(OUTPUT / "SOURCE_MANIFEST_STEP4B.csv", index=False, encoding="utf-8-sig")
    log = {
        "started_at": started.isoformat(), "finished_at": datetime.now().isoformat(),
        "bootstrap_seed": BOOTSTRAP_SEED, "bootstrap_replicates": BOOTSTRAP_REPLICATES,
        "ps_refitted": False, "ps_uncertainty_included": False,
        "final_counts": after_counts, "excluded_time_anomalies": len(anomalies),
        "python": sys.version, "pandas": pd.__version__, "numpy": np.__version__, "platform": platform.platform(),
    }
    (OUTPUT / "EXECUTION_LOG_STEP4B.json").write_text(json.dumps(log, ensure_ascii=False, indent=2), encoding="utf-8")
    code_dir = OUTPUT / "code"
    code_dir.mkdir(exist_ok=True)
    shutil.copy2(Path(__file__), code_dir / Path(__file__).name)
    print(json.dumps({"final_counts": after_counts, "primary_day7": primary_day7.to_dict(), "max_weighted_smd": balance.weighted_absolute_SMD.max(), "qa": qa.status.value_counts().to_dict()}, ensure_ascii=False, indent=2, default=str))


if __name__ == "__main__":
    main()
