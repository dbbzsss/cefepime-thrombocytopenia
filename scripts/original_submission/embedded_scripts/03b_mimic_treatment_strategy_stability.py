from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_four_drug_tte_step4a_treatment_strategy.py; SHA256: 9DB9F646CF860540C7A94C4F66592F7E1A7BC4932D65748DBC3BA02DEC1F6D35.
# Manuscript scope: MIMIC-IV treatment-strategy stability audit used by the comparator analyses.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
from datetime import datetime
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


COHORT_PATH = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY/STEP2_FINAL_BASELINE_ELIGIBLE.parquet")
ADMIN_PATH = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP1_NEW_USER_COHORT/02_FOUR_DRUG_STRICT_IV_ADMINISTRATIONS.parquet")
OUTPUT_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP4A_TREATMENT_STRATEGY")

INITIAL_DRUGS = ["cefepime", "piperacillin_tazobactam", "ceftazidime"]
ALL_STUDY_DRUGS = ["cefepime", "piperacillin_tazobactam", "meropenem", "ceftazidime"]
EXPECTED_COUNTS = {"cefepime": 6365, "piperacillin_tazobactam": 3899, "ceftazidime": 950}
DISPLAY = {
    "cefepime": "Cefepime",
    "piperacillin_tazobactam": "Piperacillin/tazobactam",
    "meropenem": "Meropenem",
    "ceftazidime": "Ceftazidime",
    "no_other_study_drug": "No other study drug",
}
COLORS = {
    "cefepime": "#2F5D9B",
    "piperacillin_tazobactam": "#70AD47",
    "meropenem": "#ED7D31",
    "ceftazidime": "#A5A5A5",
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def percentile_summary(values: pd.Series) -> tuple[float, float, float]:
    clean = values.dropna().astype(float)
    if clean.empty:
        return np.nan, np.nan, np.nan
    q25, median, q75 = np.quantile(clean, [0.25, 0.50, 0.75], method="linear")
    return float(median), float(q25), float(q75)


def build_patient_level() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    cohort_columns = ["subject_id", "hadm_id", "index_drug", "index_time", "admittime", "dischtime", "deathtime"]
    cohort = pd.read_parquet(COHORT_PATH, columns=cohort_columns)
    cohort = cohort[cohort["index_drug"].isin(INITIAL_DRUGS)].copy()
    observed_counts = cohort["index_drug"].value_counts().to_dict()
    if observed_counts != EXPECTED_COUNTS:
        raise ValueError(f"Frozen cohort counts mismatch: observed={observed_counts}; expected={EXPECTED_COUNTS}")
    if cohort.duplicated(["subject_id", "hadm_id"]).any():
        raise ValueError("Frozen cohort is not unique by subject_id/hadm_id")

    cohort["administrative_7d_end_time"] = cohort["index_time"] + pd.Timedelta(hours=168)
    cohort["dischtime_before_index_flag"] = (cohort["dischtime"].notna() & (cohort["dischtime"] < cohort["index_time"])).astype("int8")
    cohort["deathtime_before_index_flag"] = (cohort["deathtime"].notna() & (cohort["deathtime"] < cohort["index_time"])).astype("int8")
    valid_dischtime = cohort["dischtime"].where(cohort["dischtime"] >= cohort["index_time"])
    valid_deathtime = cohort["deathtime"].where(cohort["deathtime"] >= cohort["index_time"])
    endpoint_candidates = pd.DataFrame(
        {
            "administrative_7d_end_time": cohort["administrative_7d_end_time"],
            "valid_dischtime": valid_dischtime,
            "valid_deathtime": valid_deathtime,
        },
        index=cohort.index,
    )
    cohort["followup_end_time"] = endpoint_candidates.min(axis=1)
    no_valid_endpoint = valid_dischtime.isna() & valid_deathtime.isna()
    preindex_endpoint_present = cohort["dischtime_before_index_flag"].eq(1) | cohort["deathtime_before_index_flag"].eq(1)
    cohort["time_zero_endpoint_inconsistency_flag"] = (no_valid_endpoint & preindex_endpoint_present).astype("int8")
    cohort.loc[cohort["time_zero_endpoint_inconsistency_flag"] == 1, "followup_end_time"] = cohort.loc[cohort["time_zero_endpoint_inconsistency_flag"] == 1, "index_time"]
    cohort["observed_followup_hours"] = (cohort["followup_end_time"] - cohort["index_time"]).dt.total_seconds() / 3600
    if cohort["observed_followup_hours"].lt(0).any() or cohort["observed_followup_hours"].gt(168).any():
        raise ValueError("Follow-up duration outside [0, 168] hours")

    death_first = valid_deathtime.notna() & (valid_deathtime <= cohort["followup_end_time"])
    discharge_first = (~death_first) & valid_dischtime.notna() & (valid_dischtime <= cohort["followup_end_time"]) & (valid_dischtime < cohort["administrative_7d_end_time"])
    cohort["followup_end_reason"] = np.select(
        [cohort["time_zero_endpoint_inconsistency_flag"].eq(1), death_first, discharge_first],
        ["time_zero_endpoint_inconsistency", "death", "discharge"],
        default="administrative_7d",
    )

    administrations = pd.read_parquet(
        ADMIN_PATH,
        columns=["subject_id", "hadm_id", "study_drug", "charttime", "emar_id", "emar_seq", "pharmacy_id"],
    )
    if not administrations["study_drug"].isin(ALL_STUDY_DRUGS).all():
        raise ValueError("Unexpected study_drug value in frozen strict administration table")
    if administrations.duplicated(["emar_id", "emar_seq"]).any():
        raise ValueError("Frozen strict administration table contains duplicated emar_id/emar_seq")

    joined = administrations.merge(
        cohort[["subject_id", "hadm_id", "index_drug", "index_time", "followup_end_time"]],
        on=["subject_id", "hadm_id"],
        how="inner",
        validate="many_to_one",
    )
    joined["hours_from_index"] = (joined["charttime"] - joined["index_time"]).dt.total_seconds() / 3600
    within_followup = joined[(joined["charttime"] >= joined["index_time"]) & (joined["charttime"] <= joined["followup_end_time"])].copy()

    index_events = within_followup[within_followup["study_drug"] == within_followup["index_drug"]].copy()
    exact_index_match = index_events[index_events["hours_from_index"] == 0].groupby(["subject_id", "hadm_id"]).size()
    if len(exact_index_match) != len(cohort):
        raise ValueError(f"Only {len(exact_index_match)} of {len(cohort)} patients have an exact fixed index administration")

    patient = cohort.copy()
    keys = ["subject_id", "hadm_id"]
    first_after = index_events[index_events["hours_from_index"] > 0].groupby(keys)["charttime"].min().rename("next_index_drug_time")
    last_index = index_events.groupby(keys)["charttime"].max().rename("last_index_drug_time")
    patient = patient.merge(first_after, on=keys, how="left").merge(last_index, on=keys, how="left")

    windows = [(0, 24, False), (24, 48, False), (48, 72, False), (72, 168, True)]
    for start, end, inclusive_end in windows:
        mask = index_events["hours_from_index"].ge(start) & (index_events["hours_from_index"].le(end) if inclusive_end else index_events["hours_from_index"].lt(end))
        counts = index_events[mask].groupby(keys).size().rename(f"n_index_drug_administrations_{start}_{end}h")
        patient = patient.merge(counts, on=keys, how="left")
        count_column = f"n_index_drug_administrations_{start}_{end}h"
        patient[count_column] = patient[count_column].fillna(0).astype("int32")
        patient[f"any_index_drug_{start}_{end}h"] = patient[count_column].gt(0).astype("int8")
        patient[f"still_in_hospital_at_{start}h"] = (patient["followup_end_time"] > patient["index_time"] + pd.Timedelta(hours=start)).astype("int8")

    for day in range(7):
        start = day * 24
        end = (day + 1) * 24
        mask = index_events["hours_from_index"].ge(start) & (index_events["hours_from_index"].le(end) if day == 6 else index_events["hours_from_index"].lt(end))
        received = index_events[mask].groupby(keys).size().rename(f"received_index_drug_on_day{day}")
        patient = patient.merge(received, on=keys, how="left")
        patient[f"received_index_drug_on_day{day}"] = patient[f"received_index_drug_on_day{day}"].fillna(0).gt(0).astype("int8")
        patient[f"still_in_hospital_at_day{day}_start"] = (patient["followup_end_time"] > patient["index_time"] + pd.Timedelta(hours=start)).astype("int8")

    day_columns = [f"received_index_drug_on_day{day}" for day in range(7)]
    patient["number_of_treatment_days_with_index_drug_0_7d"] = patient[day_columns].sum(axis=1).astype("int8")
    patient["time_from_last_index_drug_to_followup_end_hours"] = (patient["followup_end_time"] - patient["last_index_drug_time"]).dt.total_seconds() / 3600

    other_events = within_followup[(within_followup["study_drug"] != within_followup["index_drug"]) & (within_followup["charttime"] > within_followup["index_time"])].copy()
    other_events = other_events.sort_values(keys + ["charttime", "study_drug", "emar_id", "emar_seq"])
    first_other_time = other_events.groupby(keys)["charttime"].min().rename("first_other_study_drug_time")
    first_other = other_events.merge(first_other_time, on=keys, how="inner")
    first_other = first_other[first_other["charttime"] == first_other["first_other_study_drug_time"]]
    first_other_distinct = first_other.groupby(keys)["study_drug"].nunique()
    if first_other_distinct.gt(1).any():
        raise ValueError("Multiple distinct study drugs share the first-other-drug time")
    first_other_drug = first_other.groupby(keys)["study_drug"].first().rename("first_other_study_drug")
    patient = patient.merge(first_other_time, on=keys, how="left").merge(first_other_drug, on=keys, how="left")
    patient["hours_to_first_other_study_drug"] = (patient["first_other_study_drug_time"] - patient["index_time"]).dt.total_seconds() / 3600

    for threshold in [24, 48, 72, 168]:
        patient[f"switch_within_{threshold}h"] = patient["hours_to_first_other_study_drug"].gt(0).fillna(False).mul(patient["hours_to_first_other_study_drug"].le(threshold).fillna(False)).astype("int8")

    later_index = index_events.merge(first_other_time, on=keys, how="inner")
    overlap_keys = later_index[later_index["charttime"] > later_index["first_other_study_drug_time"]][keys].drop_duplicates()
    overlap_keys["overlapping_dual_study_drug_flag"] = 1
    patient = patient.merge(overlap_keys, on=keys, how="left")
    patient["overlapping_dual_study_drug_flag"] = patient["overlapping_dual_study_drug_flag"].fillna(0).astype("int8")
    patient["clean_switch"] = ((patient["switch_within_168h"] == 1) & (patient["overlapping_dual_study_drug_flag"] == 0)).astype("int8")
    patient["overlapping_combination"] = ((patient["switch_within_168h"] == 1) & (patient["overlapping_dual_study_drug_flag"] == 1)).astype("int8")

    patient = patient.sort_values(keys).reset_index(drop=True)
    return patient, index_events, other_events


def build_summaries(patient: pd.DataFrame) -> dict[str, pd.DataFrame]:
    stability_rows = []
    day_rows = []
    switch_rows = []
    direction_rows = []
    followup_rows = []

    for drug in INITIAL_DRUGS:
        subset = patient[patient["index_drug"] == drug]
        row = {"index_drug": drug, "index_n": len(subset)}
        for start, end in [(24, 48), (48, 72), (72, 168)]:
            observed = subset[subset[f"still_in_hospital_at_{start}h"] == 1]
            administered_n = int(observed[f"any_index_drug_{start}_{end}h"].sum())
            row[f"still_observed_{start}_{end}h_n"] = len(observed)
            row[f"index_drug_administered_{start}_{end}h_n"] = administered_n
            row[f"index_drug_continuation_{start}_{end}h_pct"] = 100 * administered_n / len(observed) if len(observed) else np.nan
        for threshold in [24, 48, 72, 168]:
            switch_n = int(subset[f"switch_within_{threshold}h"].sum())
            row[f"switch_within_{threshold}h_n"] = switch_n
            row[f"switch_within_{threshold}h_pct"] = 100 * switch_n / len(subset)
            switch_rows.append({"index_drug": drug, "threshold_hours": threshold, "index_n": len(subset), "switch_n": switch_n, "switch_pct": 100 * switch_n / len(subset)})
        for metric in ["clean_switch", "overlapping_combination"]:
            count = int(subset[metric].sum())
            row[f"{metric}_n"] = count
            row[f"{metric}_pct"] = 100 * count / len(subset)
        median, q25, q75 = percentile_summary(subset["number_of_treatment_days_with_index_drug_0_7d"])
        row["treatment_days_median"] = median
        row["treatment_days_p25"] = q25
        row["treatment_days_p75"] = q75
        stability_rows.append(row)

        for day in range(7):
            observed = subset[subset[f"still_in_hospital_at_day{day}_start"] == 1]
            administered_n = int(observed[f"received_index_drug_on_day{day}"].sum())
            day_rows.append(
                {
                    "index_drug": drug,
                    "day": day,
                    "still_observed_n": len(observed),
                    "index_drug_administered_n": administered_n,
                    "index_drug_administered_pct": 100 * administered_n / len(observed) if len(observed) else np.nan,
                }
            )

        for destination in ALL_STUDY_DRUGS:
            count = int(((subset["switch_within_168h"] == 1) & (subset["first_other_study_drug"] == destination)).sum())
            direction_rows.append(
                {
                    "initial_drug": drug,
                    "destination_drug": destination,
                    "index_n": len(subset),
                    "switch_n": count,
                    "pct_of_initial_group": 100 * count / len(subset),
                    "pct_among_7d_switches": 100 * count / subset["switch_within_168h"].sum() if subset["switch_within_168h"].sum() else np.nan,
                }
            )

        end_counts = subset["followup_end_reason"].value_counts()
        for reason in ["administrative_7d", "discharge", "death", "time_zero_endpoint_inconsistency"]:
            count = int(end_counts.get(reason, 0))
            followup_rows.append({"index_drug": drug, "followup_end_reason": reason, "n": count, "pct": 100 * count / len(subset)})

    matrix_rows = []
    for threshold in [48, 168]:
        switch_column = f"switch_within_{threshold}h"
        for drug in INITIAL_DRUGS:
            subset = patient[patient["index_drug"] == drug].copy()
            subset["destination"] = np.where(subset[switch_column] == 1, subset["first_other_study_drug"], "no_other_study_drug")
            counts = subset["destination"].value_counts()
            for destination in ALL_STUDY_DRUGS + ["no_other_study_drug"]:
                count = int(counts.get(destination, 0))
                matrix_rows.append(
                    {
                        "threshold_hours": threshold,
                        "initial_drug": drug,
                        "destination_drug": destination,
                        "n": count,
                        "pct": 100 * count / len(subset),
                    }
                )

    return {
        "stability": pd.DataFrame(stability_rows),
        "day_continuation": pd.DataFrame(day_rows),
        "switch_cumulative": pd.DataFrame(switch_rows),
        "switch_direction": pd.DataFrame(direction_rows),
        "switch_matrix": pd.DataFrame(matrix_rows),
        "followup_end": pd.DataFrame(followup_rows),
    }


def make_figure(summaries: dict[str, pd.DataFrame]) -> None:
    day = summaries["day_continuation"]
    switch = summaries["switch_cumulative"]
    directions = summaries["switch_direction"]
    fig, axes = plt.subplots(1, 3, figsize=(19, 6.3), constrained_layout=True)

    for drug in INITIAL_DRUGS:
        subset = day[day["index_drug"] == drug]
        axes[0].plot(subset["day"], subset["index_drug_administered_pct"], marker="o", linewidth=2.2, color=COLORS[drug], label=DISPLAY[drug])
    axes[0].set_title("A. Original-drug administration among patients still observed")
    axes[0].set_xlabel("Index-relative treatment day")
    axes[0].set_ylabel("Received original drug (%)")
    axes[0].set_xticks(range(7), [f"Day {day}" for day in range(7)])
    axes[0].tick_params(axis="x", rotation=35)
    axes[0].set_ylim(0, 105)
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(frameon=False, fontsize=9)

    for drug in INITIAL_DRUGS:
        subset = switch[switch["index_drug"] == drug]
        axes[1].plot(subset["threshold_hours"], subset["switch_pct"], marker="o", linewidth=2.2, color=COLORS[drug], label=DISPLAY[drug])
    axes[1].set_title("B. Cumulative switch to another study drug")
    axes[1].set_xlabel("Hours after index")
    axes[1].set_ylabel("Patients switched (%)")
    axes[1].set_xticks([24, 48, 72, 168], ["24 h", "48 h", "72 h", "7 d"])
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=9)

    direction_plot = directions[(directions["destination_drug"] != directions["initial_drug"]) & (directions["switch_n"] > 0)].copy()
    direction_plot["label"] = direction_plot.apply(lambda row: f"{DISPLAY[row['initial_drug']]} → {DISPLAY[row['destination_drug']]}", axis=1)
    direction_plot = direction_plot.sort_values("pct_of_initial_group", ascending=True)
    axes[2].barh(direction_plot["label"], direction_plot["pct_of_initial_group"], color=[COLORS[row] for row in direction_plot["initial_drug"]])
    axes[2].set_title("C. Seven-day switch directions")
    axes[2].set_xlabel("Patients in initial-drug group (%)")
    axes[2].grid(axis="x", alpha=0.25)
    axes[2].tick_params(axis="y", labelsize=8)

    fig.suptitle("Step 4A treatment-strategy stability audit", fontsize=17, fontweight="bold")
    fig.savefig(OUTPUT_DIR / "Figure_STEP4A_treatment_strategy_stability.png", dpi=220, bbox_inches="tight")
    fig.savefig(OUTPUT_DIR / "Figure_STEP4A_treatment_strategy_stability.pdf", bbox_inches="tight")
    plt.close(fig)


def make_qa(patient: pd.DataFrame, index_events: pd.DataFrame, other_events: pd.DataFrame, summaries: dict[str, pd.DataFrame]) -> pd.DataFrame:
    checks = []

    def record(check: str, passed: bool, detail: str) -> None:
        checks.append({"check": check, "status": "PASS" if passed else "FAIL", "detail": detail})

    observed_counts = patient["index_drug"].value_counts().to_dict()
    record("frozen_counts", observed_counts == EXPECTED_COUNTS, f"observed={observed_counts}")
    record("patient_unique", not patient.duplicated(["subject_id", "hadm_id"]).any(), f"rows={len(patient)}")
    record("no_meropenem_initial_group", "meropenem" not in observed_counts, str(observed_counts))
    record("exact_index_event_all_patients", patient["any_index_drug_0_24h"].eq(1).all(), f"day0_any={int(patient['any_index_drug_0_24h'].sum())}")
    record("received_day0_all_patients", patient["received_index_drug_on_day0"].eq(1).all(), f"day0={int(patient['received_index_drug_on_day0'].sum())}")
    record("followup_within_0_168h", patient["observed_followup_hours"].between(0, 168, inclusive="both").all(), f"range={patient['observed_followup_hours'].min():.3f}-{patient['observed_followup_hours'].max():.3f}")
    endpoint_inconsistency_n = int((patient["dischtime_before_index_flag"].eq(1) | patient["deathtime_before_index_flag"].eq(1)).sum())
    zero_followup_inconsistency_n = int(patient["time_zero_endpoint_inconsistency_flag"].sum())
    record("preindex_endpoint_inconsistency_audited", True, f"any_preindex_endpoint={endpoint_inconsistency_n}; clipped_to_time_zero={zero_followup_inconsistency_n}")
    nested_switch = (patient["switch_within_24h"] <= patient["switch_within_48h"]).all() and (patient["switch_within_48h"] <= patient["switch_within_72h"]).all() and (patient["switch_within_72h"] <= patient["switch_within_168h"]).all()
    record("switch_indicators_nested", bool(nested_switch), "24h <= 48h <= 72h <= 168h")
    record("switch_partition", (patient["clean_switch"] + patient["overlapping_combination"]).eq(patient["switch_within_168h"]).all(), "clean + overlap = any 7d switch")
    destination_valid = patient.loc[patient["switch_within_168h"] == 1, "first_other_study_drug"].isin(ALL_STUDY_DRUGS).all()
    destination_other = (patient.loc[patient["switch_within_168h"] == 1, "first_other_study_drug"].values != patient.loc[patient["switch_within_168h"] == 1, "index_drug"].values).all()
    record("switch_destination_valid", bool(destination_valid and destination_other), f"switches={int(patient['switch_within_168h'].sum())}")
    record("index_events_within_followup", (index_events["charttime"] <= index_events["followup_end_time"]).all(), f"events={len(index_events)}")
    record("other_events_strictly_after_index", (other_events["charttime"] > other_events["index_time"]).all(), f"events={len(other_events)}")
    matrix = summaries["switch_matrix"]
    matrix_totals = matrix.groupby(["threshold_hours", "initial_drug"])["n"].sum().to_dict()
    expected_matrix_totals = {(threshold, drug): EXPECTED_COUNTS[drug] for threshold in [48, 168] for drug in INITIAL_DRUGS}
    record("switch_matrix_row_totals", matrix_totals == expected_matrix_totals, str(matrix_totals))
    forbidden = [column for column in patient.columns if "platelet" in column.lower() or column.lower().startswith("event_")]
    record("no_platelet_outcome_fields", not forbidden, "none" if not forbidden else "; ".join(forbidden))
    qa = pd.DataFrame(checks)
    if not qa["status"].eq("PASS").all():
        raise ValueError("Step 4A QA failed:\n" + qa.to_string(index=False))
    return qa


def write_docs(patient: pd.DataFrame, summaries: dict[str, pd.DataFrame], qa: pd.DataFrame) -> None:
    stability = summaries["stability"].set_index("index_drug")
    cef = stability.loc["cefepime"]
    pip = stability.loc["piperacillin_tazobactam"]
    caz = stability.loc["ceftazidime"]
    primary_stable = cef["switch_within_48h_pct"] < 10 and pip["switch_within_48h_pct"] < 10
    continuation_adequate = cef["index_drug_continuation_48_72h_pct"] >= 70 and pip["index_drug_continuation_48_72h_pct"] >= 70
    per_protocol_recommended = bool(primary_stable and continuation_adequate)
    asymmetry = abs(cef["switch_within_168h_pct"] - pip["switch_within_168h_pct"])
    directions = summaries["switch_direction"]
    cef_to_pip = float(directions[(directions["initial_drug"] == "cefepime") & (directions["destination_drug"] == "piperacillin_tazobactam")]["pct_of_initial_group"].iloc[0])
    pip_to_cef = float(directions[(directions["initial_drug"] == "piperacillin_tazobactam") & (directions["destination_drug"] == "cefepime")]["pct_of_initial_group"].iloc[0])
    directional_difference = pip_to_cef - cef_to_pip
    directional_ratio = pip_to_cef / cef_to_pip if cef_to_pip else np.nan

    summary = f"""# Step 4A Treatment Strategy Final Summary

## Analysis scope

- Time zero remained the fixed Step 2 `index_time`.
- Follow-up ended at the earliest of 168 hours, hospital discharge, or death.
- No thrombocytopenia outcome or drug-effect model was constructed.

## Required answers

1. **48-hour strategy stability for cefepime and piperacillin/tazobactam.** By 48 hours, cumulative switch proportions were {cef['switch_within_48h_pct']:.2f}% and {pip['switch_within_48h_pct']:.2f}%, respectively. Among patients alive and still hospitalised at 48 hours, original-drug administration during 48–72 hours occurred in {cef['index_drug_continuation_48_72h_pct']:.2f}% and {pip['index_drug_continuation_48_72h_pct']:.2f}%.

2. **Seven-day switch rate.** Cefepime: {cef['switch_within_168h_pct']:.2f}%; piperacillin/tazobactam: {pip['switch_within_168h_pct']:.2f}%.

3. **Switch asymmetry.** Overall seven-day switching was {asymmetry:.2f} percentage points higher in the piperacillin/tazobactam group. The primary cross-switch direction was clearly asymmetric: piperacillin/tazobactam → cefepime occurred in {pip_to_cef:.2f}% versus cefepime → piperacillin/tazobactam in {cef_to_pip:.2f}% (difference {directional_difference:.2f} percentage points; ratio {directional_ratio:.2f}).

4. **Cefepime versus ceftazidime.** Ceftazidime had {caz['switch_within_48h_pct']:.2f}% switching by 48 hours and {caz['switch_within_168h_pct']:.2f}% by seven days. Among those still observed at 48 hours, {caz['index_drug_continuation_48_72h_pct']:.2f}% received ceftazidime during 48–72 hours.

5. **Recommended primary estimand.** Use the **initiation effect**: the seven-day outcome risk after initiating cefepime rather than the active comparator. This preserves the fixed time zero and avoids conditioning the primary estimand on post-index persistence.

6. **Per-protocol analysis.** **{'Recommended as a prespecified secondary analysis' if per_protocol_recommended else 'Not recommended as a formal secondary analysis'}**. {'Both primary groups had <10% switching by 48 hours and adequate 48–72-hour continuation among observed patients; a carefully specified sustained-treatment analysis may be informative, but it must not replace the initiation-effect primary analysis.' if per_protocol_recommended else 'Early switching and/or incomplete original-drug continuation did not meet the prespecified internal stability criteria; conditioning on sustained therapy would risk substantial post-index selection.'}

## Internal interpretation

The <10%, 10–20%, and >20% 48-hour switching thresholds are project-specific interpretive rules and are not clinical guideline standards.
"""
    (OUTPUT_DIR / "STEP4A_TREATMENT_STRATEGY_FINAL_SUMMARY.md").write_text(summary, encoding="utf-8")

    methods = """# Audit Methods Step 4A

## Inputs

- `STEP2_FINAL_BASELINE_ELIGIBLE.parquet`: frozen patient eligibility, index drug, index time, discharge, and death.
- `02_FOUR_DRUG_STRICT_IV_ADMINISTRATIONS.parquet`: frozen strict confirmed IV administration events.

## Rules applied

- Initial groups were limited to cefepime, piperacillin/tazobactam, and ceftazidime; meropenem remained available only as a subsequent study drug.
- No drug identification, index definition, eligibility, or propensity-score model was rebuilt.
- Follow-up was `[index_time, min(index_time + 168h, dischtime, deathtime)]`.
- Endpoint timestamps earlier than the fixed index were flagged as source inconsistencies and were not allowed to create negative follow-up. If another valid post-index endpoint existed it was used; otherwise follow-up was conservatively clipped to time zero.
- Administration windows were index-relative: `[0,24)`, `[24,48)`, `[48,72)`, and `[72,168]` hours.
- A switch required the first strict IV administration of another study drug strictly after index and within observed follow-up.
- Overlapping combination required a later index-drug administration strictly after the first other-study-drug administration; otherwise the event was classified as a clean switch.
- Day 0 through Day 6 were seven consecutive 24-hour windows after index. Daily continuation denominators included only patients alive and hospitalised at the start of that day.
- Source rows were retained as administration events. No fixed 12-hour or 24-hour gap was used to infer discontinuation.

## Exclusions from this step

- No platelet outcomes were read into the patient-level strategy output.
- No RR, RD, OR, HR, cumulative incidence contrast, or causal drug-effect estimate was produced.
"""
    (OUTPUT_DIR / "AUDIT_METHODS_STEP4A.md").write_text(methods, encoding="utf-8")

    qa_lines = ["# QA Step 4A", "", f"All {len(qa)} main-thread checks passed.", ""]
    qa_lines += [f"- **{row.check}**: {row.status} — {row.detail}" for row in qa.itertuples(index=False)]
    (OUTPUT_DIR / "QA_STEP4A.md").write_text("\n".join(qa_lines) + "\n", encoding="utf-8")


def main() -> None:
    started = datetime.now().astimezone()
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUTPUT_DIR / "code").mkdir(exist_ok=True)
    patient, index_events, other_events = build_patient_level()
    summaries = build_summaries(patient)
    qa = make_qa(patient, index_events, other_events, summaries)

    patient.to_parquet(OUTPUT_DIR / "STEP4A_TREATMENT_STRATEGY_PATIENT_LEVEL.parquet", index=False)
    summaries["stability"].to_csv(OUTPUT_DIR / "_STEP4A_STABILITY_SUMMARY.csv", index=False, encoding="utf-8-sig")
    summaries["day_continuation"].to_csv(OUTPUT_DIR / "_STEP4A_DAY_CONTINUATION.csv", index=False, encoding="utf-8-sig")
    summaries["switch_cumulative"].to_csv(OUTPUT_DIR / "_STEP4A_SWITCH_CUMULATIVE.csv", index=False, encoding="utf-8-sig")
    summaries["switch_direction"].to_csv(OUTPUT_DIR / "_STEP4A_SWITCH_DIRECTION.csv", index=False, encoding="utf-8-sig")
    summaries["switch_matrix"].to_csv(OUTPUT_DIR / "_STEP4A_SWITCH_MATRIX.csv", index=False, encoding="utf-8-sig")
    summaries["followup_end"].to_csv(OUTPUT_DIR / "_STEP4A_FOLLOWUP_END.csv", index=False, encoding="utf-8-sig")
    qa.to_csv(OUTPUT_DIR / "QA_STEP4A.csv", index=False, encoding="utf-8-sig")
    make_figure(summaries)
    write_docs(patient, summaries, qa)

    source_inventory = pd.DataFrame(
        [
            {"source": "frozen_step2_patient_cohort", "path": str(COHORT_PATH), "size_bytes": COHORT_PATH.stat().st_size, "sha256": sha256_file(COHORT_PATH)},
            {"source": "frozen_step1_strict_iv_administrations", "path": str(ADMIN_PATH), "size_bytes": ADMIN_PATH.stat().st_size, "sha256": sha256_file(ADMIN_PATH)},
        ]
    )
    source_inventory.to_csv(OUTPUT_DIR / "SOURCE_INVENTORY_STEP4A.csv", index=False, encoding="utf-8-sig")
    execution_log = {
        "task": "MIMIC_FOUR_DRUG_TTE_STEP4A_TREATMENT_STRATEGY",
        "started_at": started.isoformat(timespec="seconds"),
        "completed_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "patient_rows": len(patient),
        "index_event_rows_within_followup": len(index_events),
        "other_study_drug_event_rows_within_followup": len(other_events),
        "main_qa_status": "PASS",
        "forbidden_effect_models_run": False,
    }
    (OUTPUT_DIR / "EXECUTION_LOG_STEP4A.json").write_text(json.dumps(execution_log, ensure_ascii=False, indent=2), encoding="utf-8")
    print(summaries["stability"].to_string(index=False))
    print(json.dumps(execution_log, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
