"""Prepare disclosure-reviewed aggregate inputs for publication figures.

This script reads only frozen aggregate CSV outputs. It does not load a patient
record, refit a model, or estimate a new effect. The only curve transformation
is evaluation of the already-generated Aalen-Johansen step curves at integer
hours; exact event times are not written to the package.

Required environment variables:
  CEF_R1_LEGACY_AGGREGATES
  CEF_R1_PHASE1_RESULTS
  CEF_R1_PHASE2_RESULTS
  CEF_R1_FIGURE_DATA_OUT
"""
from __future__ import annotations

import hashlib
import os
from pathlib import Path

import numpy as np
import pandas as pd


def env_path(name: str) -> Path:
    value = os.environ.get(name)
    if not value:
        raise RuntimeError(f"Required environment variable is not set: {name}")
    path = Path(value)
    if not path.exists():
        raise FileNotFoundError(f"Source path for {name} does not exist")
    return path


LEGACY = env_path("CEF_R1_LEGACY_AGGREGATES")
PHASE1 = env_path("CEF_R1_PHASE1_RESULTS")
PHASE2 = env_path("CEF_R1_PHASE2_RESULTS")
OUT = env_path("CEF_R1_FIGURE_DATA_OUT")
OUT.mkdir(parents=True, exist_ok=True)

SOURCES: list[dict[str, str | int]] = []


def read_csv(path: Path, source_id: str, description: str) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"Missing required aggregate source: {path.name}")
    frame = pd.read_csv(path)
    SOURCES.append(
        {
            "source_id": source_id,
            "source_file": path.name,
            "source_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "source_rows": len(frame),
            "source_columns": len(frame.columns),
            "source_type": "aggregate CSV",
            "use": description,
        }
    )
    return frame


def write(frame: pd.DataFrame, name: str) -> None:
    frame.to_csv(OUT / name, index=False, encoding="utf-8-sig", float_format="%.12g")


# Verified historical aggregate figure sources (no image coordinates are used).
fig1 = read_csv(LEGACY / "Main_Figures" / "Figure_1" / "Figure_1_source_data.csv", "figure1_legacy_flow", "Study flow counts; final Step4B analytic counts are updated from frozen R1-01 cohort sizes.")
fig1_map = dict(zip(fig1["metric"], pd.to_numeric(fig1["value"], errors="coerce")))
step2_cefepime_n = int(fig1_map["active_cefepime"])
step2_piptazo_n = int(fig1_map["active_piptazo"])
r1_effects = read_csv(PHASE1 / "R1_01_EFFECTS_WITH_EVENT_COUNTS.csv", "r1_01_effects", "Frozen overlap-weighted estimates and bootstrap intervals; count fields are excluded from plot data.")
r1_fixed = r1_effects.loc[
    r1_effects["bootstrap_plan"].eq("fixed_original_weights")
    & r1_effects["imputation_mode"].eq("original_fixed_weights")
].copy()
cohort_n = r1_fixed.loc[r1_fixed["phenotype"].eq("primary") & r1_fixed["day"].astype(int).eq(7)]
cohort_n = cohort_n.drop_duplicates("group").set_index("group")["arm_n"].astype(int).to_dict()
fig1_map["mimic_pair_cef_ptz_cef"] = cohort_n["cefepime"]
fig1_map["mimic_pair_cef_ptz_ptz"] = cohort_n["piperacillin_tazobactam"]
fig1_map["mimic_pair_cef_caz_cef"] = cohort_n["cefepime"]
fig1_map["active_cefepime"] = step2_cefepime_n
fig1_map["active_piptazo"] = step2_piptazo_n
fig1_data = pd.DataFrame(
    [
        {"panel": "A", "database": "MIMIC-IV", "stage": "Standalone cefepime cohort", "arm": "Cefepime", "n": int(fig1_map["mimic_cefepime_eligible"]), "stage_order": 1},
        {"panel": "A", "database": "MIMIC-IV", "stage": "Step 2 eligible initiators", "arm": "Cefepime", "n": int(fig1_map["active_cefepime"]), "stage_order": 2},
        {"panel": "A", "database": "MIMIC-IV", "stage": "Step 2 eligible initiators", "arm": "Piperacillin/tazobactam", "n": int(fig1_map["active_piptazo"]), "stage_order": 2},
        {"panel": "A", "database": "MIMIC-IV", "stage": "Step 2 eligible initiators", "arm": "Meropenem", "n": int(fig1_map["active_meropenem"]), "stage_order": 2},
        {"panel": "A", "database": "MIMIC-IV", "stage": "Step 2 eligible initiators", "arm": "Ceftazidime", "n": int(fig1_map["active_ceftazidime"]), "stage_order": 2},
        {"panel": "A", "database": "MIMIC-IV", "stage": "Step 4B primary analytic cohort", "arm": "Cefepime", "n": int(fig1_map["mimic_pair_cef_ptz_cef"]), "stage_order": 3},
        {"panel": "A", "database": "MIMIC-IV", "stage": "Step 4B primary analytic cohort", "arm": "Piperacillin/tazobactam", "n": int(fig1_map["mimic_pair_cef_ptz_ptz"]), "stage_order": 3},
        {"panel": "A", "database": "MIMIC-IV", "stage": "Step 4C secondary analytic cohort", "arm": "Cefepime", "n": int(fig1_map["mimic_pair_cef_caz_cef"]), "stage_order": 4},
        {"panel": "A", "database": "MIMIC-IV", "stage": "Step 4C secondary analytic cohort", "arm": "Ceftazidime", "n": int(fig1_map["mimic_pair_cef_caz_caz"]), "stage_order": 4},
    ]
)
eicu_stages = [
    ("Documented in-unit starts", "eicu_start"),
    ("ICU-observed eligible starts", "eicu_observed"),
    ("Common-treatment hospitals", "eicu_common"),
    ("Baseline platelet available", "eicu_baseline_available"),
    ("Baseline platelet ≥150", "eicu_baseline"),
    ("Final analytic cohort", "eicu_final"),
]
for index, (label, prefix) in enumerate(eicu_stages, start=1):
    for arm, suffix in (("Cefepime", "cef"), ("Piperacillin/tazobactam", "ptz")):
        fig1_data.loc[len(fig1_data)] = {
            "panel": "B", "database": "eICU-CRD", "stage": label, "arm": arm,
            "n": int(fig1_map[f"{prefix}_{suffix}"]), "stage_order": index,
        }
write(fig1_data, "figure1_flow_aggregate.csv")

fig2_outcome = read_csv(LEGACY / "Main_Figures" / "Figure_2" / "Figure_2A_outcome_spectrum.csv", "figure2_outcomes", "Aggregated phenotype event proportions with Wilson 95% confidence intervals.")
fig2_hist = read_csv(LEGACY / "Main_Figures" / "Figure_2" / "Figure_2B_event_time_histogram.csv", "figure2_event_histogram", "Aggregated event-time histogram bins; exact event times and the patient-level rug file are excluded.")
fig2_summary = read_csv(LEGACY / "Main_Figures" / "Figure_2" / "Figure_2B_event_time_summary.csv", "figure2_event_time_summary", "Aggregate median and interquartile range; count fields are excluded from plot data.")
fig2_traj = read_csv(LEGACY / "Main_Figures" / "Figure_2" / "Figure_2C_platelet_trajectory.csv", "figure2_trajectory", "Group-by-window platelet medians and IQR; the frozen source did not contain 95% CIs.")
write(fig2_outcome, "figure2_outcome_spectrum.csv")
write(fig2_hist, "figure2_event_time_bins.csv")
write(fig2_summary[["median_hours", "iqr_q1_hours", "iqr_q3_hours"]], "figure2_event_time_summary.csv")
write(fig2_traj, "figure2_platelet_trajectory.csv")

fig3_effects = read_csv(LEGACY / "Main_Figures" / "Figure_3" / "Figure_3A_day7_effect_estimates.csv", "figure3_day7_effects", "Frozen Day-7 point estimates and confidence intervals for the three database/comparator analyses.")
write(fig3_effects, "figure3_day7_effects.csv")
raw_curve = read_csv(LEGACY / "Main_Figures" / "Figure_3" / "Figure_3BC_strict_cumulative_incidence.csv", "figure3_aj_source_curve", "Aggregate AJ curve source; resampled hourly in memory and not copied with its exact timestamps.")
raw_curve["time_hours"] = pd.to_numeric(raw_curve["time_hours"], errors="raise")
raw_curve["cif"] = pd.to_numeric(raw_curve["cif"], errors="raise")
hourly_rows = []
for (database, treatment), part in raw_curve.groupby(["database", "treatment"], sort=True):
    part = part.sort_values("time_hours")
    grid = np.arange(0, 169, dtype=float)
    ix = np.searchsorted(part["time_hours"].to_numpy(), grid, side="right") - 1
    vals = np.zeros(len(grid), dtype=float)
    valid = ix >= 0
    vals[valid] = part["cif"].to_numpy()[ix[valid]]
    for hour, value in zip(grid, vals):
        hourly_rows.append({"time_hours": int(hour), "cif": float(value), "database": database, "treatment": treatment})
hourly_curve = pd.DataFrame(hourly_rows)
write(hourly_curve, "figure3_aj_curve_hourly_aggregate.csv")

# Pointwise risk intervals at Days 3/5/7, paired to the displayed AJ curves.
mimic_ci = r1_fixed.loc[
    r1_fixed["phenotype"].eq("strict_late")
    & r1_fixed["day"].astype(int).isin([3, 5, 7])
].copy()
mimic_ci = mimic_ci[["day", "group", "weighted_risk_pct", "weighted_risk_ci_low_pct", "weighted_risk_ci_high_pct"]].rename(
    columns={"group": "treatment", "weighted_risk_pct": "risk_pct", "weighted_risk_ci_low_pct": "ci_low_pct", "weighted_risk_ci_high_pct": "ci_high_pct"}
)
mimic_ci["database"] = "MIMIC-IV"
mimic_ci["treatment"] = mimic_ci["treatment"].replace({"piperacillin_tazobactam": "piperacillin_tazobactam"})
eicu_eff = read_csv(PHASE1 / "R1_09_EICU_RISK_RR_RD_CI.csv", "r1_09_eicu_effects", "Hospital-cluster bootstrap intervals at Days 3/5/7; event counts excluded from plotted data.")
eicu_ci = eicu_eff.loc[eicu_eff["outcome"].eq("strict_primary_late") & eicu_eff["day"].astype(int).isin([3, 5, 7])].copy()
eicu_rows = []
for row in eicu_ci.itertuples(index=False):
    eicu_rows.extend(
        [
            {"day": int(row.day), "database": "eICU-CRD", "treatment": "cefepime", "risk_pct": 100 * float(row.weighted_risk_cefepime), "ci_low_pct": 100 * float(row.risk_cefepime_ci_low), "ci_high_pct": 100 * float(row.risk_cefepime_ci_high)},
            {"day": int(row.day), "database": "eICU-CRD", "treatment": "piptazo", "risk_pct": 100 * float(row.weighted_risk_piptazo), "ci_low_pct": 100 * float(row.risk_piptazo_ci_low), "ci_high_pct": 100 * float(row.risk_piptazo_ci_high)},
        ]
    )
curve_ci = pd.concat([mimic_ci, pd.DataFrame(eicu_rows)], ignore_index=True)
curve_ci["treatment"] = curve_ci["treatment"].replace({"piptazo": "piperacillin_tazobactam"})
write(curve_ci, "figure3_landmark_pointwise_ci.csv")

s1a = read_csv(LEGACY / "Supplementary_Figures" / "Figure_S1" / "Figure_S1A_forest_source_data.csv", "figure_s1_forest", "Frozen adjusted odds ratios and confidence intervals.")
s1rcs = read_csv(LEGACY / "Supplementary_Figures" / "Figure_S1" / "Figure_S1BCD_rcs_source_data.csv", "figure_s1_rcs", "Frozen restricted cubic spline predictions and confidence intervals.")
write(s1a, "figure_s1_forest.csv")
write(s1rcs, "figure_s1_rcs.csv")

s2 = read_csv(LEGACY / "Supplementary_Figures" / "Figure_S2" / "Figure_S2_variable_level_max_balance_source_data.csv", "figure_s2_balance", "All covariates, maximum absolute categorical-level SMDs before and after frozen overlap weighting.")
write(s2[["comparison", "variable", "absolute_smd_before", "absolute_smd_after", "display_name"]], "figure_s2_balance.csv")
s3 = read_csv(LEGACY / "Supplementary_Figures" / "Figure_S3" / "Figure_S3_sensitivity_source_data.csv", "figure_s3_sensitivity", "Frozen sensitivity estimates and intervals; event-count columns excluded from plotting input.")
s3_plot = s3[["group", "analysis", "day", "risk_ratio", "rr_ci_low", "rr_ci_high", "risk_difference_pp", "rd_ci_low_pp", "rd_ci_high_pp", "source_analysis"]].copy()
write(s3_plot, "figure_s3_sensitivity.csv")

# R1-01 bootstrap methods: retain all five endpoint labels and all time horizons;
# no patient counts or event counts are included in these plotting inputs.
boot = r1_effects.loc[
    r1_effects["phenotype"].isin(["primary", "broad", "strict_late", "strict_any", "severe"])
].copy()
boot = boot.loc[boot["group"].eq("cefepime")].copy()
boot_plot = boot[[
    "bootstrap_plan", "imputation_mode", "phenotype", "day",
    "weighted_risk_pct", "weighted_risk_ci_low_pct", "weighted_risk_ci_high_pct",
    "RR", "RR_ci_low", "RR_ci_high",
    "RD_percentage_points", "RD_ci_low_percentage_points", "RD_ci_high_percentage_points",
]].copy()
write(boot_plot, "figure_s4_ps_bootstrap_effects.csv")

# Monitoring figure inputs retain only rates/probabilities and proportions.
daily = read_csv(PHASE2 / "R1_15_DAILY_MONITORING_PROBABILITIES.csv", "r1_15_daily_monitoring", "Daily observed-time testing rate and model-predicted 24-hour test probability; raw counts removed.")
daily_plot = daily[[
    "dataset", "group", "day", "tests_per_24_observed_hours", "mean_model_predicted_probability_test_24h"
]].copy()
daily_plot["day"] = pd.to_numeric(daily_plot["day"], errors="raise").astype(int)
write(daily_plot, "figure_s5_daily_monitoring.csv")
obs = read_csv(PHASE2 / "R1_15_OBSERVATION_PROCESS.csv", "r1_15_observation_process", "Continuous inpatient coverage and observed testing proportions; only aggregate percentages are written.")
obs = obs.loc[pd.to_numeric(obs["horizon_hours"], errors="coerce").isin([72, 120, 168])].copy()
obs_out = []
for row in obs.itertuples(index=False):
    denom = float(row.analytic_n)
    if denom <= 0:
        continue
    metrics = [
        ("continuous_inpatient_coverage_pct", "alive_hospitalized_continuous_inpatient_coverage_n"),
        ("any_platelet_test_before_horizon_pct", "any_platelet_test_before_horizon_n"),
    ]
    if row.dataset == "eICU":
        metrics.append(("continuous_ICU_coverage_pct", "alive_hospitalized_continuous_ICU_coverage_n"))
    for metric, field in metrics:
        raw = getattr(row, field)
        if pd.isna(raw) or str(raw).strip() in {"", "<5"}:
            continue
        obs_out.append({
            "dataset": row.dataset,
            "group": row.group,
            "horizon_hours": int(float(row.horizon_hours)),
            "metric": metric,
            "percent": 100 * float(raw) / denom,
        })
obs_plot = pd.DataFrame(obs_out)
write(obs_plot, "figure_s5_observation_coverage_pct.csv")

# Add output hashes and sizes for all aggregate data files.
manifest_rows = []
for rec in SOURCES:
    manifest_rows.append(rec)
for path in sorted(OUT.glob("*.csv")):
    if path.name == "FIGURE_DATA_MANIFEST.csv":
        continue
    frame = pd.read_csv(path)
    manifest_rows.append({
        "source_id": f"output:{path.stem}",
        "source_file": path.name,
        "source_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "source_rows": len(frame),
        "source_columns": len(frame.columns),
        "source_type": "disclosure-reviewed aggregate figure data",
        "use": "Packaged plotting input; no patient-level records, IDs, exact event-time rows, or credentials.",
    })
pd.DataFrame(manifest_rows).to_csv(OUT / "FIGURE_DATA_MANIFEST.csv", index=False, encoding="utf-8-sig")

print(f"Prepared {len(list(OUT.glob('*.csv')))} aggregate CSV files in the requested data directory.")
print("No patient-level files were read. Exact AJ time coordinates were held in memory and reduced to hourly curve points.")
