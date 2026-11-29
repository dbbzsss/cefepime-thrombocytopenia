from __future__ import annotations

from public_config import *  # portable path configuration

"""Create an aggregate-only R1-01 effects table with arm sizes and events."""

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

OUT = PHASE1_OUTPUT
RESULTS = OUT / "results"
STEP4 = MIMIC_ANALYSIS_ROOT / Path("MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/STEP4B_PRIMARY_ANALYSIS_DATA.parquet")
GROUPS = {"cefepime": 1, "piperacillin_tazobactam": 0}
HOURS = {3: 72.0, 5: 120.0, 7: 168.0}
OUTCOMES = {
    "primary": ("primary_time_hours", "primary_status"),
    "broad": ("any_lt100_time_hours", "any_lt100_status"),
    "strict_late": ("strict_late_time_hours", "strict_late_status"),
    "strict_any": ("strict_any_time_hours", "strict_any_status"),
    "severe": ("severe_time_hours", "severe_status"),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def display_count(n: int) -> str | int:
    return "<5" if 0 < n < 5 else n


def main() -> None:
    step4 = pd.read_parquet(STEP4)
    if step4.subject_id.duplicated().any():
        raise RuntimeError("Step4B subject unit is not unique")
    sources = []
    for role, path in [
        ("Step4B outcome cohort", STEP4),
        ("Fixed-weight PS bootstrap summary", RESULTS / "R1_01_FIXED_WEIGHT_BOOTSTRAP_ESTIMATES.csv"),
        ("PS-refit bootstrap summary", RESULTS / "R1_01_PSFIT_BOOTSTRAP_ESTIMATES.csv"),
    ]:
        sources.append({"role": role, "path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)})
    summaries = [
        ("fixed_original_weights", pd.read_csv(RESULTS / "R1_01_FIXED_WEIGHT_BOOTSTRAP_ESTIMATES.csv")),
        ("PS_refit", pd.read_csv(RESULTS / "R1_01_PSFIT_BOOTSTRAP_ESTIMATES.csv")),
    ]
    rows = []
    for plan, frame in summaries:
        for record in frame.to_dict("records"):
            phenotype, day = record["phenotype"], int(record["day"])
            time_col, status_col = OUTCOMES[phenotype]
            for group, treatment in GROUPS.items():
                arm = step4.loc[step4.treatment_cefepime.eq(treatment)]
                horizon_events = int((arm[status_col].eq(1) & arm[time_col].le(HOURS[day])).sum())
                all_followup_events = int(arm[status_col].eq(1).sum())
                rows.append({
                    "bootstrap_plan": plan,
                    "imputation_mode": record.get("imputation_mode", "not_applicable"),
                    "phenotype": phenotype,
                    "day": day,
                    "cefepime_n": int(step4.treatment_cefepime.eq(1).sum()),
                    "piptazo_n": int(step4.treatment_cefepime.eq(0).sum()),
                    "group": group,
                    "arm_n": int(len(arm)),
                    "target_events_by_horizon_n": display_count(horizon_events),
                    "target_events_through_168h_n": display_count(all_followup_events),
                    "weighted_risk": record["risk_cefepime"] if group == "cefepime" else record["risk_piptazo"],
                    "weighted_risk_ci_low": record["cefepime_risk_lo"] if group == "cefepime" else record["piptazo_risk_lo"],
                    "weighted_risk_ci_high": record["cefepime_risk_hi"] if group == "cefepime" else record["piptazo_risk_hi"],
                    "RD": record["RD"], "RD_ci_low": record["RD_lo"], "RD_ci_high": record["RD_hi"],
                    "RR": record["RR"], "RR_ci_low": record["RR_lo"], "RR_ci_high": record["RR_hi"],
                    "weighted_risk_pct": 100*(record["risk_cefepime"] if group == "cefepime" else record["risk_piptazo"]),
                    "weighted_risk_ci_low_pct": 100*(record["cefepime_risk_lo"] if group == "cefepime" else record["piptazo_risk_lo"]),
                    "weighted_risk_ci_high_pct": 100*(record["cefepime_risk_hi"] if group == "cefepime" else record["piptazo_risk_hi"]),
                    "RD_percentage_points": 100*record["RD"],
                    "RD_ci_low_percentage_points": 100*record["RD_lo"],
                    "RD_ci_high_percentage_points": 100*record["RD_hi"],
                    "interval_method": record["interval_method"],
                })
    result = pd.DataFrame(rows)
    result.to_csv(RESULTS / "R1_01_EFFECTS_WITH_EVENT_COUNTS.csv", index=False, encoding="utf-8-sig")

    weight_rows = []
    for group, treatment in GROUPS.items():
        arm = step4.loc[step4.treatment_cefepime.eq(treatment)]
        w = arm.overlap_weight.to_numpy(float)
        sw, sw2 = float(w.sum()), float(np.square(w).sum())
        weight_rows.append({
            "weight_set": "archived_Step3_fixed_overlap_weights", "group": group,
            "n": len(arm), "sum_weights": sw, "ESS": sw*sw/sw2,
            "ESS_fraction": (sw*sw/sw2)/len(arm), "weight_min": float(w.min()),
            "weight_p01": float(np.quantile(w, .01)), "weight_p50": float(np.quantile(w, .5)),
            "weight_p99": float(np.quantile(w, .99)), "weight_max": float(w.max()),
        })
    pd.DataFrame(weight_rows).to_csv(RESULTS / "R1_01_ORIGINAL_WEIGHT_DIAGNOSTICS.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(sources).to_csv(RESULTS / "R1_01_AGGREGATION_INPUTS.csv", index=False, encoding="utf-8-sig")
    print(f"R1-01 aggregate effects rows={len(result)} original weight groups={len(weight_rows)}")


if __name__ == "__main__":
    main()
