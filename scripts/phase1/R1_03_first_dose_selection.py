from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-03: first-dose inclusion versus a future-dose/persistence rule.

Reads only frozen Step1/Step2/Step3/Step4B Parquet inputs. Patient rows and IDs
remain in the local process; only aggregate counts, estimates, QA and hashes are
written to the independent R1 result directory.
"""

import hashlib
import json
import logging
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

OUT = PHASE1_OUTPUT
RESULTS, LOGS = OUT / "results", OUT / "logs"
ROOT = MIMIC_ANALYSIS_ROOT
STEP1 = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP1_NEW_USER_COHORT"
STEP2 = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY"
STEP3 = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP"
STEP4 = ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
STEP1_MASTER = STEP1 / "05_FOUR_DRUG_FIRST_INITIATOR_MASTER.parquet"
STEP1_ADMIN = STEP1 / "02_FOUR_DRUG_STRICT_IV_ADMINISTRATIONS.parquet"
STEP2_FINAL = STEP2 / "STEP2_FINAL_BASELINE_ELIGIBLE.parquet"
STEP2_EVENTS = STEP2 / "STEP2_PLATELET_FOLLOWUP_EVENTS.parquet"
STEP3_PS = STEP3 / "STEP3_PS_DATA_CEFEPIME_VS_PIPTAZO.parquet"
STEP4_DATA = STEP4 / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"
OLD_PRIMARY = STEP4 / "_STEP4B_PRIMARY_CAUSAL_ESTIMATE.csv"
STEP1_CODE = STEP1 / "build_four_drug_tte_step1.py"
STEP2_CODE = STEP2 / "code" / "build_four_drug_tte_step2.py"
STEP4_CODE = STEP4 / "code" / "build_cefepime_piptazo_step4b_primary.py"
LEGACY_DIR = ROOT / "mimic_cefepime_strict_whitelist_final_candidate_cohort_20260808_1744"
LEGACY_COHORT = LEGACY_DIR / "cefepime_primary_cohort_baseline150_ge2d.parquet"
LEGACY_FLOW = LEGACY_DIR / "cohort_selection_flow.csv"
SUBMISSION_ZIP = SUBMISSION_ZIP
SUBMISSION_CODE = SUBMISSION_CODE

GROUPS = ["cefepime", "piperacillin_tazobactam"]
HOURS = {3: 72.0, 5: 120.0, 7: 168.0}
OUTCOMES = {
    "primary_late": ("primary_time_hours", "primary_status", "primary_platelet_hours"),
    "broad": ("any_lt100_time_hours", "any_lt100_status", "any_lt100_platelet_hours"),
    "strict_late": ("strict_late_time_hours", "strict_late_status", "strict_late_platelet_hours"),
    "strict_any": ("strict_any_time_hours", "strict_any_status", "strict_any_platelet_hours"),
    "severe": ("severe_time_hours", "severe_status", "severe_platelet_hours"),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def aj_curve(times: np.ndarray, status: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(times, kind="mergesort")
    t, s, w = times[order], status[order], weights[order]
    unique, starts = np.unique(t, return_index=True)
    risk = np.add.reduceat(w, starts)[::-1].cumsum()[::-1]
    all_events = np.add.reduceat(w * (s != 0), starts)
    target_events = np.add.reduceat(w * (s == 1), starts)
    hazard = np.divide(all_events, risk, out=np.zeros_like(all_events), where=risk > 0)
    survival_before = np.r_[1.0, np.cumprod(1 - hazard)[:-1]]
    inc = survival_before * np.divide(target_events, risk, out=np.zeros_like(target_events), where=risk > 0)
    return unique, np.cumsum(inc)


def cif_at(times: np.ndarray, cif: np.ndarray, horizon: float) -> float:
    ix = np.flatnonzero(times <= horizon)
    return float(cif[ix[-1]]) if len(ix) else 0.0


def derive_first_course(cohort: pd.DataFrame, administrations: pd.DataFrame) -> pd.DataFrame:
    base = cohort[["subject_id", "hadm_id", "index_drug", "index_time"]].copy()
    base["index_time"] = pd.to_datetime(base.index_time, errors="coerce")
    adm = administrations.loc[administrations.study_drug.isin(GROUPS)].copy()
    adm["charttime"] = pd.to_datetime(adm.charttime, errors="coerce")
    joined = base.merge(
        adm,
        left_on=["subject_id", "hadm_id", "index_drug"],
        right_on=["subject_id", "hadm_id", "study_drug"],
        how="left",
        validate="one_to_many",
    )
    joined = joined.loc[joined.charttime.ge(joined.index_time)].copy()
    rows = []
    for (subject_id, hadm_id), sub in joined.groupby(["subject_id", "hadm_id"], sort=False):
        sub = sub.sort_values(["charttime", "emar_id", "emar_seq"], kind="mergesort")
        sub = sub.dropna(subset=["charttime"])
        if sub.empty:
            rows.append({"subject_id": subject_id, "hadm_id": hadm_id, "course_admin_n": 0, "course_span_hours": np.nan, "first_repeat_hours": np.nan, "course_end_hours": np.nan, "course_category": "no_matched_administration", "index_time_match": False})
            continue
        gaps = sub.charttime.diff().dt.total_seconds().div(3600)
        course_id = gaps.gt(48).fillna(False).cumsum()
        sub = sub.loc[course_id.eq(course_id.iloc[0])]
        first, last = sub.charttime.iloc[0], sub.charttime.iloc[-1]
        span = float((last - first).total_seconds() / 3600)
        repeat = float((sub.charttime.iloc[1] - first).total_seconds() / 3600) if len(sub) >= 2 else np.nan
        n = int(len(sub))
        qualifies = n >= 2 and span >= 24
        category = "qualifies_ge2_admin_and_span_ge24h" if qualifies else ("single_administration" if n == 1 else "multiple_admin_span_lt24h")
        rows.append({
            "subject_id": subject_id, "hadm_id": hadm_id, "course_admin_n": n,
            "course_span_hours": span, "first_repeat_hours": repeat,
            "course_end_hours": float((last - base.loc[base.subject_id.eq(subject_id), "index_time"].iloc[0]).total_seconds()/3600),
            "course_category": category,
            "index_time_match": bool(first == base.loc[base.subject_id.eq(subject_id), "index_time"].iloc[0]),
        })
    return pd.DataFrame(rows)


def summarize() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOGS / "R1_03_FIRST_DOSE_SELECTION.log", level=logging.INFO, encoding="utf-8", force=True, format="%(asctime)s %(levelname)s %(message)s")
    start = datetime.now(timezone.utc)
    inputs = [STEP1_MASTER, STEP1_ADMIN, STEP2_FINAL, STEP2_EVENTS, STEP3_PS, STEP4_DATA, OLD_PRIMARY, STEP1_CODE, STEP2_CODE, STEP4_CODE, LEGACY_COHORT, LEGACY_FLOW, SUBMISSION_ZIP, SUBMISSION_CODE]
    for path in inputs:
        if not path.is_file():
            raise FileNotFoundError(path)

    step1 = pd.read_parquet(STEP1_MASTER)
    step2 = pd.read_parquet(STEP2_FINAL)
    step2_events = pd.read_parquet(STEP2_EVENTS)
    step4 = pd.read_parquet(STEP4_DATA).reset_index(drop=True)
    admins = pd.read_parquet(STEP1_ADMIN)
    ps = pd.read_parquet(STEP3_PS)

    for name, frame in [("Step1", step1), ("Step2", step2), ("Step4B", step4)]:
        if frame.subject_id.duplicated().any():
            raise RuntimeError(f"{name} has repeated subject IDs; verify the analytic unit before continuing.")
    if step4.index_drug.value_counts().to_dict() != {"cefepime": 6362, "piperacillin_tazobactam": 3895}:
        raise RuntimeError("Step4B cohort counts differ from frozen locator counts.")
    if not set(step4.subject_id.astype(int)).issubset(set(step2.subject_id.astype(int))):
        raise RuntimeError("Step4B subjects are not a subset of Step2 baseline-eligible subjects.")
    if not set(step4.subject_id.astype(int)).issubset(set(ps.subject_id.astype(int))):
        raise RuntimeError("Step4B subjects lack Step3 PS weights.")
    if not np.allclose(
        np.where(step4.treatment_cefepime.eq(1), 1-step4.propensity_score, step4.propensity_score),
        step4.overlap_weight, rtol=1e-10, atol=1e-12,
    ):
        raise RuntimeError("Stored Step4B weights do not match Step3 overlap-weight identity.")

    course = derive_first_course(step4, admins)
    data = step4.merge(course, on=["subject_id", "hadm_id"], validate="one_to_one")
    if len(data) != len(step4):
        raise RuntimeError("Course derivation changed Step4B row count.")
    data["qualifies_ge2d24"] = data.course_category.eq("qualifies_ge2_admin_and_span_ge24h")
    data["course_end_before24h"] = data.course_end_hours.lt(24).fillna(False)
    data["death_within24h"] = pd.to_numeric(data.death_hours, errors="coerce").ge(0) & pd.to_numeric(data.death_hours, errors="coerce").le(24)
    data["discharge_within24h"] = pd.to_numeric(data.discharge_hours, errors="coerce").ge(0) & pd.to_numeric(data.discharge_hours, errors="coerce").le(24)

    # First-dose cohort flow: same first initiator rule, then frozen clinical and time-consistency gates.
    step1_first = step1.loc[step1.adult_flag.eq(1) & step1.coinitiation_flag.eq(0) & step1.baseline_platelet_ge150.eq(1)]
    flow = []
    for drug in GROUPS:
        flow.extend([
            {"stage": "Step1 first-dose adult, non-coinitiated, baseline platelet >=150", "group": drug, "n": int(step1_first.index_drug.eq(drug).sum()), "interpretation": "First observed study-drug initiation; no future-duration gate."},
            {"stage": "Step2 baseline clinical eligibility", "group": drug, "n": int(step2.index_drug.eq(drug).sum()), "interpretation": "Historical baseline exclusions and follow-up feasibility; not the >=2-dose course rule."},
            {"stage": "Step4B valid-time primary analytic cohort", "group": drug, "n": int(step4.index_drug.eq(drug).sum()), "interpretation": "Seven impossible pre-index death/discharge time records excluded before outcome analysis."},
            {"stage": "First-dose cohort meeting >=2 administrations and span >=24h", "group": drug, "n": int((data.index_drug.eq(drug) & data.qualifies_ge2d24).sum()), "interpretation": "Post-baseline persistence subset; no new time zero or causal interpretation."},
        ])
    pd.DataFrame(flow).to_csv(RESULTS / "R1_03_COHORT_FLOW.csv", index=False, encoding="utf-8-sig")

    course_rows = []
    for (drug, category), sub in data.groupby(["index_drug", "course_category"], sort=False):
        course_rows.append({
            "group": drug, "course_category": category, "n": int(len(sub)), "percent_of_group": 100*len(sub)/int(data.index_drug.eq(drug).sum()),
            "course_admin_n_median": float(sub.course_admin_n.median()), "course_span_hours_median": float(sub.course_span_hours.median()),
            "first_repeat_hours_median": float(sub.first_repeat_hours.median()), "index_time_match_n": int(sub.index_time_match.sum()),
        })
    pd.DataFrame(course_rows).to_csv(RESULTS / "R1_03_FIRST_COURSE_DISTRIBUTION.csv", index=False, encoding="utf-8-sig")

    # Overlapping reasons observed before or during the future-dose eligibility window.
    data["early_broad_lt100"] = pd.to_numeric(data.any_lt100_platelet_hours, errors="coerce").gt(0) & pd.to_numeric(data.any_lt100_platelet_hours, errors="coerce").le(24)
    data["early_strict_decline"] = pd.to_numeric(data.strict_any_platelet_hours, errors="coerce").gt(0) & pd.to_numeric(data.strict_any_platelet_hours, errors="coerce").le(24)
    data["early_severe_lt50"] = pd.to_numeric(data.severe_platelet_hours, errors="coerce").gt(0) & pd.to_numeric(data.severe_platelet_hours, errors="coerce").le(24)
    event_hours = {
        "early_broad_lt100": "any_lt100_platelet_hours",
        "early_strict_decline": "strict_any_platelet_hours",
        "early_severe_lt50": "severe_platelet_hours",
    }
    for flag, col in event_hours.items():
        eh = pd.to_numeric(data[col], errors="coerce")
        data[f"{flag}_before_last_course_dose"] = eh.notna() & data.course_end_hours.ge(eh)
        repeat_h = pd.to_numeric(data.first_repeat_hours, errors="coerce")
        data[f"{flag}_before_first_repeat_dose"] = eh.notna() & (repeat_h.isna() | eh.lt(repeat_h))

    reason_rows = []
    reason_columns = [
        ("course ended before 24h", "course_end_before24h"),
        ("death within 24h", "death_within24h"),
        ("discharge within 24h", "discharge_within24h"),
        ("broad platelet <100 within 24h", "early_broad_lt100"),
        ("strict <100 and >=50% decline within 24h", "early_strict_decline"),
        ("severe platelet <50 within 24h", "early_severe_lt50"),
        ("broad <100 before last course dose", "early_broad_lt100_before_last_course_dose"),
        ("strict decline before last course dose", "early_strict_decline_before_last_course_dose"),
        ("broad <100 before first repeat dose or no repeat", "early_broad_lt100_before_first_repeat_dose"),
        ("strict decline before first repeat dose or no repeat", "early_strict_decline_before_first_repeat_dose"),
    ]
    for drug in GROUPS:
        for criterion, col in reason_columns:
            for subgroup_name, subset in [("all first-dose patients", data.loc[data.index_drug.eq(drug)]), ("did not meet >=2 administrations and >=24h span", data.loc[data.index_drug.eq(drug) & ~data.qualifies_ge2d24])]:
                n = int(subset[col].fillna(False).sum())
                reason_rows.append({"group": drug, "subgroup": subgroup_name, "criterion": criterion, "n": "<5" if 0 < n < 5 else n, "denominator_n": int(len(subset)), "percent": "SUPPRESSED" if 0 < n < 5 else (100*n/len(subset) if len(subset) else np.nan), "note": "Overlapping events/selection indicators; do not sum or interpret as causal reason for discontinuation."})
    pd.DataFrame(reason_rows).to_csv(RESULTS / "R1_03_EARLY_SELECTION_FLAGS.csv", index=False, encoding="utf-8-sig")

    # Fixed Step3 weights and Step4B time zero for like-for-like descriptive outcome contrasts.
    outcome_rows = []
    contrast_rows = []
    for subset_name, subset in [("all_first_dose_cohort", data), ("future_ge2d24_subset", data.loc[data.qualifies_ge2d24])]:
        group_risks = {}
        for phenotype, (time_col, status_col, _) in OUTCOMES.items():
            for drug in GROUPS:
                arm = subset.loc[subset.index_drug.eq(drug)].copy()
                if arm.empty:
                    for day in HOURS:
                        outcome_rows.append({"subset": subset_name, "phenotype": phenotype, "day": day, "group": drug, "n": 0, "target_events_by_horizon_n": 0, "unweighted_crude_target_event_pct": np.nan, "fixed_Step3_weighted_AJ_risk": np.nan})
                    continue
                target = arm[status_col].eq(1)
                t, c = aj_curve(arm[time_col].to_numpy(float), arm[status_col].to_numpy(int), arm.overlap_weight.to_numpy(float))
                for day, horizon in HOURS.items():
                    ev = int((target & arm[time_col].le(horizon)).sum())
                    risk = cif_at(t, c, horizon)
                    group_risks[(phenotype, day, drug)] = risk
                    outcome_rows.append({
                        "subset": subset_name, "phenotype": phenotype, "day": day, "group": drug,
                        "n": int(len(arm)), "target_events_by_horizon_n": "<5" if 0 < ev < 5 else ev,
                        "unweighted_crude_target_event_pct": 100*ev/len(arm), "fixed_Step3_weighted_AJ_risk": risk,
                        "fixed_Step3_weighted_AJ_risk_pct": 100*risk,
                    })
            for day in HOURS:
                r1 = group_risks.get((phenotype, day, GROUPS[0]), np.nan)
                r0 = group_risks.get((phenotype, day, GROUPS[1]), np.nan)
                contrast_rows.append({"subset": subset_name, "phenotype": phenotype, "day": day, "RR": r1/r0 if pd.notna(r1) and r0 > 0 else np.nan, "RD": r1-r0 if pd.notna(r1) and pd.notna(r0) else np.nan, "RD_percentage_points": 100*(r1-r0) if pd.notna(r1) and pd.notna(r0) else np.nan, "estimand_note": "Descriptive contrast with overlap weights fit in the all-first-dose Step3 population; subset is defined using post-index dosing."})
    pd.DataFrame(outcome_rows).to_csv(RESULTS / "R1_03_OUTCOMES_BY_COHORT.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(contrast_rows).to_csv(RESULTS / "R1_03_COHORT_RISK_CONTRASTS.csv", index=False, encoding="utf-8-sig")

    old = pd.read_csv(OLD_PRIMARY)
    primary = pd.DataFrame([r for r in contrast_rows if r["subset"] == "all_first_dose_cohort" and r["phenotype"] == "primary_late"])
    point_rows = []
    for day, horizon in HOURS.items():
        risk_a = group_risks  # use the cohort-specific table below to retrieve unweightedly re-derived primary risks
        data_all = data
        arm_values = {}
        for drug in GROUPS:
            arm = data_all.loc[data_all.index_drug.eq(drug)]
            t, c = aj_curve(arm.primary_time_hours.to_numpy(float), arm.primary_status.to_numpy(int), arm.overlap_weight.to_numpy(float))
            arm_values[drug] = cif_at(t, c, horizon)
        old_row = old.loc[old.day.eq(day)].iloc[0]
        max_diff = float(np.max(np.abs(np.array([arm_values[GROUPS[0]], arm_values[GROUPS[1]], arm_values[GROUPS[0]]-arm_values[GROUPS[1]], arm_values[GROUPS[0]]/arm_values[GROUPS[1]]]) - np.array([old_row.cefepime_weighted_risk, old_row.piptazo_weighted_risk, old_row.risk_difference, old_row.risk_ratio]))))
        point_rows.append({"comparison": "all-first-dose Step4B vs archived primary", "day": day, "new_cefepime_weighted_risk": arm_values[GROUPS[0]], "old_cefepime_weighted_risk": old_row.cefepime_weighted_risk, "new_piptazo_weighted_risk": arm_values[GROUPS[1]], "old_piptazo_weighted_risk": old_row.piptazo_weighted_risk, "new_RD": arm_values[GROUPS[0]]-arm_values[GROUPS[1]], "old_RD": old_row.risk_difference, "new_RR": arm_values[GROUPS[0]]/arm_values[GROUPS[1]], "old_RR": old_row.risk_ratio, "max_abs_difference": max_diff, "match_1e_8": max_diff < 1e-8})
    pd.DataFrame(point_rows).to_csv(RESULTS / "R1_03_OLD_VS_NEW_PRIMARY.csv", index=False, encoding="utf-8-sig")

    legacy_summary = pd.read_parquet(LEGACY_COHORT)
    legacy_flow = pd.read_csv(LEGACY_FLOW)
    pd.DataFrame([{
        "historical_cohort": "strict-whitelist baseline150 >=2 administrations span >=24h",
        "historical_n": int(len(legacy_summary)),
        "historical_flow_file": str(LEGACY_FLOW),
        "scope_note": "Cefepime-only historical course cohort with separate whitelist and follow-up definitions; not a like-for-like comparator to the Step4B two-drug cohort.",
    }]).to_csv(RESULTS / "R1_03_HISTORICAL_COURSE_COHORT_REFERENCE.csv", index=False, encoding="utf-8-sig")

    input_rows = [{"role": str(path.name), "path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)} for path in inputs]
    pd.DataFrame(input_rows).to_csv(RESULTS / "R1_03_INPUTS.csv", index=False, encoding="utf-8-sig")

    methods = f"""# R1-03 — First-dose versus future-dose eligibility

## Population and time zero
The primary comparison uses the frozen Step4B cohort (N={len(step4):,}: cefepime {int(step4.index_drug.eq('cefepime').sum()):,}; piperacillin/tazobactam {int(step4.index_drug.eq('piperacillin_tazobactam').sum()):,}). This set is indexed at the first observed dose among the study-drug initiators retained by Step2 baseline clinical eligibility, after exclusion of seven impossible pre-index death/discharge records. The separate Step1 flow records first initiators with adult, non-coinitiated, baseline platelet >=150 status before Step2 exclusions.

## Course rule and post-baseline selection
Strict IV administrations were read from the frozen Step1 administration table. Within each Step4B patient/admission and index drug, the first course starts at the Step4B index administration; an inter-administration gap >48 hours starts a new course, matching the historical course-building rule. The future-dose sensitivity subset requires >=2 administrations in that first course and first-to-last span >=24 hours. Course end, first repeat-dose time, and first-dose/index-time match are summarized. A historical cefepime-only strict-whitelist baseline150/ge2d cohort is listed as a separate reference because its hard exclusions and follow-up are different.

All outcomes retain time zero at the first dose. Early platelet events, death, and discharge within 24 hours are reported among both the full first-dose set and the future-dose subset, with overlapping flags and before-course-end ordering. A 24-hour landmark outcome analysis was not performed. No post-index dose eligibility variable was added to the baseline propensity-score model. The subset contrast is descriptive because it conditions on future treatment persistence and survival/observation.

## Outcomes and weighting
The original Step4B competing-risk outcome definitions are retained: broad any-time platelet <100; primary-late platelet <100 with early events competing; strict late and strict any platelet <100 with >=50% decline; severe platelet <50. Weighted Aalen–Johansen risks are reported at Days 3, 5, and 7 using the archived Step3 overlap weights held fixed from the full first-dose cohort. These subset-specific summaries do not re-fit the PS or re-center the overlap estimand. The full first-dose primary-late results are checked against the archived Step4B primary output.
"""
    (RESULTS / "R1_03_METHODS.md").write_text(methods, encoding="utf-8")

    time_match_n = int(data.index_time_match.sum())
    current_rows = []
    for drug in GROUPS:
        arm = data.loc[data.index_drug.eq(drug)]
        current_rows.append({"group": drug, "n": len(arm), "course_category_sum": int(arm.course_category.notna().sum()), "qualifying_n": int(arm.qualifies_ge2d24.sum()), "nonqualifying_n": int((~arm.qualifies_ge2d24).sum()), "index_time_match_n": int(arm.index_time_match.sum()), "dose_rows_no_match_n": int(arm.course_category.eq("no_matched_administration").sum())})
    compare_pass = bool(pd.DataFrame(point_rows).match_1e_8.all())
    qa = {
        "item": "R1-03", "status": "COMPLETED" if compare_pass and time_match_n == len(data) and all(r["course_category_sum"] == r["n"] for r in current_rows) else "COMPLETED_WITH_QA_DIFFERENCES",
        "step1_master_rows": int(len(step1)), "step2_baseline_eligible_rows": int(len(step2)), "step4b_rows": int(len(step4)),
        "step4b_duplicate_subjects": int(step4.subject_id.duplicated().sum()), "step4b_arm_course_checks": current_rows,
        "all_step4b_index_times_match_first_strict_iv_administration": bool(time_match_n == len(data)),
        "archived_primary_reproduction_pass": compare_pass,
        "landmark_analysis_performed": False,
        "time_zero": "first observed index-dose time",
        "post_index_course_gate_in_PS": False,
        "historical_course_cohort_rows": int(len(legacy_summary)),
        "software": {"python": __import__("sys").version.split()[0], "pandas": pd.__version__},
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": (datetime.now(timezone.utc)-start).total_seconds(),
        "input_hashes": {r["role"]: r["sha256"] for r in input_rows},
    }
    (RESULTS / "R1_03_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    (RESULTS / "R1_03_QA.md").write_text(
        "# R1-03 QA\n\n"
        f"- Status: {qa['status']}\n- Step4B first-dose-indexed cohort: {len(step4):,}; unique patient unit confirmed.\n"
        f"- Course category assigned to {sum(r['course_category_sum'] for r in current_rows):,}/{len(step4):,}; index-time match to first strict IV record: {time_match_n:,}/{len(data):,}.\n"
        f"- Full first-dose primary-late point estimates reproduce archived Step4B: {'PASS' if compare_pass else 'CHECK DIFFERENCES'}.\n"
        "- No 24-hour landmark outcome analysis; early events are retained from first dose.\n"
        "- Future-dose subset is descriptive and conditions on post-index persistence.\n",
        encoding="utf-8",
    )
    logging.info("R1-03 completed status=%s n=%d qualifying=%d index_match=%d old_primary_pass=%s", qa["status"], len(data), int(data.qualifies_ge2d24.sum()), time_match_n, compare_pass)
    print(json.dumps({"item": "R1-03", "status": qa["status"], "n": len(data), "qualifying_ge2d24": int(data.qualifies_ge2d24.sum()), "index_match_n": time_match_n, "old_primary_pass": compare_pass}, ensure_ascii=False))


if __name__ == "__main__":
    summarize()
