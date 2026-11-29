from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: run_eicu_e2_sensitivities.py; SHA256: F6A0E2C971B470D61F114BD7AF54E7968763DEA7D6AD82564D77821C4AAAE46D.
# Manuscript scope: Prespecified eICU sensitivity analyses.
# Only local absolute path literals were replaced with generic placeholders.

import json
import os
from datetime import datetime
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from build_eicu_e2_cohort import build_event_state
from run_eicu_e2_models import build_spec, fit_logistic, estimate


OUTPUT = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2")
SEED = 20260809
SENSITIVITY_BOOTSTRAP_REPLICATES = 500


def recalculate_observation(data: pd.DataFrame, long: pd.DataFrame, end_column: str, prefix: str) -> pd.DataFrame:
    frame = data.copy()
    frame[f"observation_end_hours_{prefix}"] = (frame[end_column] - frame.index_time_hospital_minute) / 60
    joined = long.merge(frame[["patienthealthsystemstayid", end_column]], on="patienthealthsystemstayid", how="inner")
    valid = joined.loc[joined.hours_after_index.between(0, 168) & joined.lab_time.le(joined[end_column])].copy()
    valid["strict"] = valid.platelet.lt(100) & valid.percent_decline.ge(50)
    early = valid.loc[valid.strict & valid.hours_after_index.le(24)].groupby("patienthealthsystemstayid").hours_after_index.min()
    late = valid.loc[valid.strict & valid.hours_after_index.gt(24)].groupby("patienthealthsystemstayid").hours_after_index.min()
    frame[f"early_{prefix}_time"] = frame.patienthealthsystemstayid.map(early)
    frame[f"late_{prefix}_time"] = frame.patienthealthsystemstayid.map(late).where(frame[f"early_{prefix}_time"].isna())
    temp = frame.copy()
    temp["observation_end_hours"] = temp[f"observation_end_hours_{prefix}"]
    states = build_event_state(temp, f"late_{prefix}_time", f"early_{prefix}_time", prefix)
    return pd.concat([frame, states], axis=1)


def fit_weights(data: pd.DataFrame, spec) -> pd.DataFrame:
    frame = data.copy()
    ps, _, _ = fit_logistic(frame, spec, penalized=True)
    frame["propensity_score"] = ps
    frame["overlap_weight"] = np.where(frame.treatment_cefepime.eq(1), 1 - ps, ps)
    return frame


def point_row(analysis: str, data: pd.DataFrame, prefix: str = "primary", day: int = 7) -> dict:
    rows = estimate(data, prefix, [day])
    if not rows:
        return {"analysis": analysis, "day": day}
    row = rows[0]
    counts = data.groupby("treatment").agg(n=("patienthealthsystemstayid", "size"), events=(f"{prefix}_status", lambda values: int((values == 1).sum())) if f"{prefix}_status" in data.columns else ("strict_event", "sum"))
    return {"analysis": analysis, **row, "cefepime_n": int(counts.loc["cefepime", "n"]), "piptazo_n": int(counts.loc["piptazo", "n"]), "cefepime_events": int(counts.loc["cefepime", "events"]), "piptazo_events": int(counts.loc["piptazo", "events"])}


def bootstrap_frame(data: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    hospitals = np.sort(data.hospitalid.unique())
    sampled = rng.choice(hospitals, size=len(hospitals), replace=True)
    parts = []
    for cluster, hospital in enumerate(sampled):
        part = data.loc[data.hospitalid.eq(hospital)].copy()
        part["bootstrap_cluster_id"] = cluster
        parts.append(part)
    return pd.concat(parts, ignore_index=True)


def bootstrap_one(replicate: int, main0: pd.DataFrame, main120: pd.DataFrame, hospital5: pd.DataFrame, highspec: pd.DataFrame, spec) -> tuple[list[dict], dict]:
    rng = np.random.default_rng(SEED + 100000 + replicate)
    rows = []
    try:
        base_boot = bootstrap_frame(main0, rng)
        base_boot = fit_weights(base_boot, spec)
        for analysis, prefix in [("transfer_tolerance_0min", "primary0"), ("transfer_tolerance_120min", "primary120")]:
            for row in estimate(base_boot, prefix, [7]):
                rows.append({"replicate": replicate, "analysis": analysis, **row})
        for analysis, source in [("hospitals_ge5_each_arm", hospital5), ("higher_specificity_iv_admixture", highspec)]:
            boot = bootstrap_frame(source, rng)
            boot = fit_weights(boot, spec)
            for row in estimate(boot, "primary", [7]):
                rows.append({"replicate": replicate, "analysis": analysis, **row})
        return rows, {"replicate": replicate, "status": "success"}
    except Exception as error:
        return rows, {"replicate": replicate, "status": "failed", "error": repr(error)}


def attach_ci(point: pd.DataFrame, bootstrap: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for row in point.to_dict("records"):
        subset = bootstrap.loc[(bootstrap.analysis.eq(row["analysis"])) & bootstrap.day.eq(row["day"])]
        for metric in ["risk_cefepime", "risk_piptazo", "risk_difference", "risk_ratio"]:
            values = subset[metric].replace([np.inf, -np.inf], np.nan).dropna()
            row[f"{metric}_ci_low"] = values.quantile(.025) if len(values) else np.nan
            row[f"{metric}_ci_high"] = values.quantile(.975) if len(values) else np.nan
        row["bootstrap_success_n"] = subset.replicate.nunique()
        rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    started = datetime.now().astimezone()
    data = pd.read_parquet(OUTPUT / "EICU_E2_FINAL_ANALYTIC_COHORT.parquet")
    long = pd.read_parquet(OUTPUT / "EICU_E2_PLATELET_LONG.parquet")
    spec, _ = build_spec(data)
    main0 = recalculate_observation(data, long, "continuous_observation_end_0", "primary0")
    main120 = recalculate_observation(data, long, "continuous_observation_end_120", "primary120")
    # Keep both alternative outcome columns in the same frame for one main-PS bootstrap fit.
    main_alt = main0.merge(main120[["patienthealthsystemstayid", "primary120_time_hours", "primary120_status"]], on="patienthealthsystemstayid", how="left")
    basic_counts = pd.read_csv(OUTPUT / "audit_data" / "basic_eligible_hospital_counts.csv")
    stable_hospitals = basic_counts.loc[basic_counts.cefepime.ge(5) & basic_counts.piptazo.ge(5), "hospitalid"].tolist()
    hospital5 = fit_weights(data.loc[data.hospitalid.isin(stable_hospitals)].copy(), spec)
    highspec = data.loc[data.drugivadmixture.eq(True)].copy()
    highspec_loss = 1 - len(highspec) / len(data)
    if highspec_loss <= .50:
        highspec = fit_weights(highspec, spec)
    else:
        highspec = pd.DataFrame()

    points = [
        point_row("transfer_tolerance_0min", main_alt, "primary0", 7),
        point_row("transfer_tolerance_120min", main_alt, "primary120", 7),
        point_row("hospitals_ge5_each_arm", hospital5, "primary", 7),
    ]
    if not highspec.empty:
        points.append(point_row("higher_specificity_iv_admixture", highspec, "primary", 7))
    point = pd.DataFrame(points)

    print(f"[E2 sensitivity] {SENSITIVITY_BOOTSTRAP_REPLICATES} hospital bootstrap replicates", flush=True)
    results = Parallel(n_jobs=6, prefer="threads", verbose=10)(delayed(bootstrap_one)(rep, main_alt, main120, hospital5, highspec, spec) for rep in range(1, SENSITIVITY_BOOTSTRAP_REPLICATES + 1))
    boot = pd.DataFrame([row for rows, _ in results for row in rows])
    log = pd.DataFrame([item for _, item in results])
    boot.to_parquet(OUTPUT / "BOOTSTRAP_REPLICATES_EICU_E2_SENSITIVITIES.parquet", index=False)
    log.to_csv(OUTPUT / "BOOTSTRAP_LOG_EICU_E2_SENSITIVITIES.csv", index=False, encoding="utf-8-sig")
    estimates = attach_ci(point, boot)
    estimates.to_csv(OUTPUT / "audit_data" / "sensitivity_estimates.csv", index=False, encoding="utf-8-sig")

    print("[E2 sensitivity] leave-one-hospital-out", flush=True)
    loo_rows = []
    for hospital in sorted(data.hospitalid.unique()):
        subset = fit_weights(data.loc[data.hospitalid.ne(hospital)].copy(), spec)
        row = point_row("leave_one_hospital_out", subset, "primary", 7)
        row["excluded_hospitalid"] = hospital
        loo_rows.append(row)
    loo = pd.DataFrame(loo_rows)
    loo.to_csv(OUTPUT / "audit_data" / "leave_one_hospital_out.csv", index=False, encoding="utf-8-sig")
    summary = pd.DataFrame([{"hospital_n": data.hospitalid.nunique(), "rr_min": loo.risk_ratio.min(), "rr_max": loo.risk_ratio.max(), "rd_min": loo.risk_difference.min(), "rd_max": loo.risk_difference.max(), "direction_concordance_pct": 100 * loo.risk_difference.gt(0).mean()}])
    summary.to_csv(OUTPUT / "audit_data" / "leave_one_hospital_out_summary.csv", index=False, encoding="utf-8-sig")
    run = {"started": started.isoformat(), "completed": datetime.now().astimezone().isoformat(), "sensitivity_bootstrap_requested": SENSITIVITY_BOOTSTRAP_REPLICATES, "success": int(log.status.eq('success').sum()), "failed": int(log.status.eq('failed').sum()), "stable_hospital_n": len(stable_hospitals), "higher_specificity_loss_pct": 100 * highspec_loss, "leave_one_hospital_n": len(loo)}
    (OUTPUT / "EXECUTION_LOG_EICU_E2_SENSITIVITY.json").write_text(json.dumps(run, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(run, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
