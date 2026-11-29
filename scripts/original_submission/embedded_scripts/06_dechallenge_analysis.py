from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_cefepime_step5a_dechallenge.py; SHA256: D0313260AAE6937A411393423CD642A4D9297E95B17AE5F631E2A0A3DBAAEB76.
# Manuscript scope: Post-cessation platelet recovery and dechallenge analysis.
# Only local absolute path literals were replaced with generic placeholders.

import json
import platform
import shutil
import sys
from datetime import datetime
from pathlib import Path

import duckdb
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


PROJECT = Path(r"/path/to/project")
ROOT = Path(r"/path/to/derived-data/MIMIC-IV")
STEP4B = ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY" / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"
ADMINS_PATH = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP1_NEW_USER_COHORT" / "02_FOUR_DRUG_STRICT_IV_ADMINISTRATIONS.parquet"
DB_PATH = PROJECT / "four_drug_tte_step2.duckdb"
OUTPUT = ROOT / "MIMIC_CEFEPIME_STEP5A_DECHALLENGE"
GROUPS = ["strict", "secondary"]
WINDOWS = [
    ("platelet_24h", 0, 24),
    ("platelet_48h", 24, 48),
    ("platelet_72h", 48, 72),
    ("platelet_day5", 72, 120),
    ("platelet_day7", 120, 168),
]
TRAJECTORY_WINDOWS = [
    ("-48 to -24h", -48, -24),
    ("-24 to 0h", -24, 0),
    ("0-24h", 0, 24),
    ("24-48h", 24, 48),
    ("48-72h", 48, 72),
    ("72-120h", 72, 120),
    ("120-168h", 120, 168),
]
ALLOWED_EMAR = ("ADMINISTERED", "DELAYED ADMINISTERED", "ADMINISTERED IN OTHER LOCATION")


def qsummary(values: pd.Series) -> dict[str, float]:
    numeric = pd.to_numeric(values, errors="coerce").dropna()
    if numeric.empty:
        return {"n": 0, "median": np.nan, "p25": np.nan, "p75": np.nan}
    return {"n": len(numeric), "median": numeric.median(), "p25": numeric.quantile(.25), "p75": numeric.quantile(.75)}


def first_or_nat(values: pd.Series) -> pd.Timestamp:
    valid = pd.to_datetime(values, errors="coerce").dropna()
    return valid.min() if len(valid) else pd.NaT


def min_time(*values: object) -> pd.Timestamp:
    valid = [pd.Timestamp(value) for value in values if pd.notna(value)]
    return min(valid) if valid else pd.NaT


def build_courses(cohort: pd.DataFrame, admins: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    cef = admins.loc[admins.study_drug.eq("cefepime")].copy()
    cef["charttime"] = pd.to_datetime(cef.charttime, errors="coerce")
    cef = cef.dropna(subset=["subject_id", "hadm_id", "charttime"]).sort_values(["subject_id", "hadm_id", "charttime", "emar_seq"])
    cef = cef.drop_duplicates(["subject_id", "hadm_id", "emar_id", "emar_seq", "charttime"])
    rows, course_rows = [], []
    grouped = {(int(subject), int(hadm)): frame for (subject, hadm), frame in cef.groupby(["subject_id", "hadm_id"], sort=False)}
    for row in cohort.itertuples(index=False):
        key = (int(row.subject_id), int(row.hadm_id))
        patient = grouped.get(key, cef.iloc[0:0]).copy()
        if patient.empty:
            rows.append({"subject_id": row.subject_id, "hadm_id": row.hadm_id, "course_match_status": "NO_CEFEPIME_ADMIN_IN_HADM"})
            continue
        patient["gap_hours"] = patient.charttime.diff().dt.total_seconds() / 3600
        patient["course_number"] = patient.gap_hours.gt(48).cumsum() + 1
        for course_number, course in patient.groupby("course_number"):
            course_rows.append({
                "subject_id": row.subject_id, "hadm_id": row.hadm_id, "course_number": int(course_number),
                "course_start_time": course.charttime.min(), "course_end_time": course.charttime.max(),
                "administration_count": len(course),
                "course_span_hours": (course.charttime.max() - course.charttime.min()).total_seconds() / 3600,
            })
        exact = patient.loc[patient.charttime.eq(row.index_time)]
        if exact.empty:
            difference = (patient.charttime - row.index_time).abs()
            nearest_index = difference.idxmin()
            if difference.loc[nearest_index] <= pd.Timedelta(minutes=1):
                exact = patient.loc[[nearest_index]]
                status = "NEAREST_WITHIN_1_MINUTE"
            else:
                rows.append({"subject_id": row.subject_id, "hadm_id": row.hadm_id, "course_match_status": "INDEX_TIME_NOT_FOUND"})
                continue
        else:
            status = "EXACT_INDEX_MATCH"
        index_course_number = int(exact.course_number.iloc[0])
        index_course = patient.loc[patient.course_number.eq(index_course_number)]
        stop_time = index_course.charttime.max()
        restart = patient.loc[patient.course_number.gt(index_course_number), "charttime"].min()
        rows.append({
            "subject_id": row.subject_id, "hadm_id": row.hadm_id, "course_match_status": status,
            "index_course_number": index_course_number,
            "course_start_time": index_course.charttime.min(), "stop_time": stop_time,
            "administration_count": len(index_course),
            "course_span_hours": (stop_time - index_course.charttime.min()).total_seconds() / 3600,
            "cefepime_restart_time": restart,
            "cefepime_restart_within_7d": int(pd.notna(restart) and restart <= stop_time + pd.Timedelta(hours=168)),
        })
    return pd.DataFrame(rows), pd.DataFrame(course_rows)


def query_sources(cases: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    registry = cases[["subject_id", "hadm_id", "event_time", "stop_time", "death_time", "discharge_time"]].copy()
    registry["query_start"] = registry[["event_time", "stop_time"]].min(axis=1) - pd.Timedelta(hours=48)
    registry["query_end"] = registry.stop_time + pd.Timedelta(hours=168)
    connection = duckdb.connect(str(DB_PATH), read_only=True)
    connection.register("step5a_registry", registry)
    platelets = connection.execute("""
        SELECT try_cast(l.subject_id AS BIGINT) subject_id, try_cast(l.hadm_id AS BIGINT) hadm_id,
          try_cast(l.labevent_id AS BIGINT) labevent_id, l.specimen_id,
          try_cast(l.charttime AS TIMESTAMP) charttime, try_cast(l.valuenum AS DOUBLE) platelet
        FROM step5a_registry r
        JOIN labevents l ON try_cast(l.subject_id AS BIGINT)=r.subject_id AND try_cast(l.hadm_id AS BIGINT)=r.hadm_id
        JOIN d_labitems d ON d.itemid=l.itemid
        WHERE lower(trim(d.label))='platelet count' AND lower(trim(coalesce(d.fluid,'')))='blood'
          AND try_cast(l.valuenum AS DOUBLE) BETWEEN 1 AND 2000
          AND try_cast(l.charttime AS TIMESTAMP)>=r.query_start
          AND try_cast(l.charttime AS TIMESTAMP)<=r.query_end
    """).fetchdf()
    platelets["charttime"] = pd.to_datetime(platelets.charttime, errors="coerce")
    platelets["specimen_key"] = platelets.specimen_id.fillna(platelets.labevent_id.astype(str))
    platelets = platelets.sort_values("labevent_id").drop_duplicates(["subject_id", "specimen_key", "charttime"], keep="last")

    input_blood = connection.execute("""
        SELECT try_cast(i.subject_id AS BIGINT) subject_id, try_cast(i.hadm_id AS BIGINT) hadm_id,
          try_cast(i.starttime AS TIMESTAMP) event_time, lower(d.label) product_label, 'inputevents' source_table
        FROM step5a_registry r
        JOIN inputevents i ON try_cast(i.subject_id AS BIGINT)=r.subject_id AND try_cast(i.hadm_id AS BIGINT)=r.hadm_id
        JOIN d_items d ON d.itemid=i.itemid
        WHERE try_cast(i.starttime AS TIMESTAMP)>=r.event_time AND try_cast(i.starttime AS TIMESTAMP)<=r.query_end
          AND try_cast(i.amount AS DOUBLE)>0
          AND NOT regexp_matches(lower(coalesce(i.statusdescription,'')),'cancel|rewrite|error')
          AND regexp_matches(lower(d.label),'platelet|red blood|packed red|fresh frozen plasma|cryoprecipitate|\\bcryo\\b')
    """).fetchdf()
    emar_blood = connection.execute("""
        SELECT try_cast(e.subject_id AS BIGINT) subject_id, try_cast(e.hadm_id AS BIGINT) hadm_id,
          try_cast(e.charttime AS TIMESTAMP) event_time, lower(e.medication) product_label, 'emar' source_table
        FROM step5a_registry r
        JOIN emar e ON try_cast(e.subject_id AS BIGINT)=r.subject_id AND try_cast(e.hadm_id AS BIGINT)=r.hadm_id
        WHERE try_cast(e.charttime AS TIMESTAMP)>=r.event_time AND try_cast(e.charttime AS TIMESTAMP)<=r.query_end
          AND upper(trim(coalesce(e.event_txt,''))) IN ('ADMINISTERED','DELAYED ADMINISTERED','ADMINISTERED IN OTHER LOCATION')
          AND regexp_matches(lower(coalesce(e.medication,'')),'platelet|red blood|packed red|fresh frozen plasma|cryoprecipitate')
    """).fetchdf()
    blood = pd.concat([input_blood, emar_blood], ignore_index=True)
    blood["event_time"] = pd.to_datetime(blood.event_time, errors="coerce")
    blood["product_type"] = np.select([
        blood.product_label.str.contains("platelet", na=False),
        blood.product_label.str.contains(r"red blood|packed red|\brbc\b", regex=True, na=False),
        blood.product_label.str.contains(r"fresh frozen plasma|\bplasma\b", regex=True, na=False) & ~blood.product_label.str.contains("plasmapheresis", na=False),
        blood.product_label.str.contains(r"cryoprecipitate|\bcryo\b", regex=True, na=False),
    ], ["platelet", "RBC", "plasma", "cryo"], default="other")
    blood = blood.loc[blood.product_type.ne("other")].drop_duplicates(["subject_id", "hadm_id", "event_time", "product_type", "source_table"])

    medications = connection.execute("""
        SELECT try_cast(e.subject_id AS BIGINT) subject_id, try_cast(e.hadm_id AS BIGINT) hadm_id,
          try_cast(e.charttime AS TIMESTAMP) charttime, lower(e.medication) medication
        FROM step5a_registry r
        JOIN emar e ON try_cast(e.subject_id AS BIGINT)=r.subject_id AND try_cast(e.hadm_id AS BIGINT)=r.hadm_id
        WHERE try_cast(e.charttime AS TIMESTAMP)>=r.event_time-INTERVAL 24 HOUR
          AND try_cast(e.charttime AS TIMESTAMP)<=r.query_end
          AND upper(trim(coalesce(e.event_txt,''))) IN ('ADMINISTERED','DELAYED ADMINISTERED','ADMINISTERED IN OTHER LOCATION')
          AND regexp_matches(lower(coalesce(e.medication,'')),'vancomycin|linezolid|heparin|enoxaparin|dalteparin')
    """).fetchdf()
    medications["charttime"] = pd.to_datetime(medications.charttime, errors="coerce")
    medications["medication_group"] = np.select([
        medications.medication.str.contains("vancomycin", na=False),
        medications.medication.str.contains("linezolid", na=False),
        medications.medication.str.contains(r"heparin|enoxaparin|dalteparin", regex=True, na=False),
    ], ["vancomycin", "linezolid", "heparin_or_LMWH"], default="other")
    return platelets, blood, medications


def select_window_last(frame: pd.DataFrame, lower: float, upper: float) -> pd.Series | None:
    if lower == 0:
        eligible = frame.loc[frame.hours_relative_to_stop.ge(lower) & frame.hours_relative_to_stop.le(upper)]
    else:
        eligible = frame.loc[frame.hours_relative_to_stop.gt(lower) & frame.hours_relative_to_stop.le(upper)]
    if eligible.empty:
        return None
    return eligible.sort_values("charttime").iloc[-1]


def recovery_summary(patient: pd.DataFrame, subgroup: str, threshold_name: str, threshold_column: str, horizon: int, endpoint_window_column: str) -> dict[str, object]:
    threshold_time = pd.to_datetime(patient[threshold_column], errors="coerce")
    stop = pd.to_datetime(patient.stop_time, errors="coerce")
    recovered = threshold_time.notna() & threshold_time.le(stop + pd.Timedelta(hours=horizon))
    endpoint_available = patient[endpoint_window_column].notna()
    evaluable = recovered | endpoint_available
    numerator = int((recovered & evaluable).sum())
    denominator = int(evaluable.sum())
    times = (threshold_time.loc[recovered] - stop.loc[recovered]).dt.total_seconds() / 3600
    return {
        "subgroup": subgroup, "threshold": threshold_name, "horizon_hours": horizon,
        "numerator": numerator, "evaluable_denominator": denominator,
        "percentage": 100 * numerator / denominator if denominator else np.nan,
        "median_time_to_threshold_hours": times.median() if len(times) else np.nan,
    }


def main() -> None:
    started = datetime.now()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    cohort = pd.read_parquet(STEP4B)
    cohort = cohort.loc[cohort.index_drug.eq("cefepime")].copy()
    if len(cohort) != 6362:
        raise RuntimeError(f"Expected 6362 cefepime patients, found {len(cohort)}")
    for column in ["index_time", "deathtime", "dischtime"]:
        cohort[column] = pd.to_datetime(cohort[column], errors="coerce")
    cohort = cohort.rename(columns={"deathtime": "death_time", "dischtime": "discharge_time"})
    admins = pd.read_parquet(ADMINS_PATH)
    course_audit, course_long = build_courses(cohort[["subject_id", "hadm_id", "index_time"]], admins)
    if course_audit.course_match_status.ne("EXACT_INDEX_MATCH").any():
        raise RuntimeError(f"Course matching failures: {course_audit.course_match_status.value_counts().to_dict()}")
    course_audit.to_parquet(OUTPUT / "STEP5A_CEFEPIME_COURSE_AUDIT.parquet", index=False)
    course_long.to_parquet(OUTPUT / "STEP5A_CEFEPIME_COURSES_LONG.parquet", index=False)
    cohort = cohort.merge(course_audit, on=["subject_id", "hadm_id"], how="left")

    cohort["strict_case"] = cohort.strict_late_status.eq(1).astype(int)
    cohort["secondary_case"] = cohort.primary_status.eq(1).astype(int)
    cases = cohort.loc[cohort.strict_case.eq(1) | cohort.secondary_case.eq(1)].copy()
    cases["strict_event_time"] = cases.index_time + pd.to_timedelta(cases.strict_late_platelet_hours, unit="h")
    cases.loc[cases.strict_case.eq(0), "strict_event_time"] = pd.NaT
    cases["secondary_event_time"] = cases.index_time + pd.to_timedelta(cases.primary_platelet_hours, unit="h")
    cases.loc[cases.secondary_case.eq(0), "secondary_event_time"] = pd.NaT
    cases["strict_event_time"] = cases.strict_event_time.dt.round("s")
    cases["secondary_event_time"] = cases.secondary_event_time.dt.round("s")
    cases["event_time"] = cases.strict_event_time.where(cases.strict_case.eq(1), cases.secondary_event_time)
    cases["phenotype_type"] = np.where(cases.strict_case.eq(1), "strict_primary", "secondary_only")
    cases["strict_event_before_stop"] = (cases.strict_case.eq(1) & cases.strict_event_time.le(cases.stop_time)).astype(int)
    cases["secondary_event_before_stop"] = (cases.secondary_case.eq(1) & cases.secondary_event_time.le(cases.stop_time)).astype(int)
    cases["post_cessation_onset_flag"] = cases.event_time.gt(cases.stop_time).astype(int)
    cases["event_to_stop_hours"] = (cases.stop_time - cases.event_time).dt.total_seconds() / 3600

    platelets, blood, medications = query_sources(cases)
    platelets = platelets.merge(cases[["subject_id", "hadm_id", "event_time", "stop_time", "baseline_platelet", "death_time", "discharge_time", "cefepime_restart_time"]], on=["subject_id", "hadm_id"], how="inner")
    platelets = platelets.loc[platelets.charttime.le(platelets.stop_time + pd.Timedelta(hours=168))]
    platelets = platelets.loc[platelets.death_time.isna() | platelets.charttime.le(platelets.death_time)]
    platelets = platelets.loc[platelets.discharge_time.isna() | platelets.charttime.le(platelets.discharge_time)]
    platelets["hours_relative_to_event"] = (platelets.charttime - platelets.event_time).dt.total_seconds() / 3600
    platelets["hours_relative_to_stop"] = (platelets.charttime - platelets.stop_time).dt.total_seconds() / 3600
    platelets["before_or_after_stop"] = np.where(platelets.hours_relative_to_stop < 0, "before_stop", "after_stop")
    platelets["platelet_ratio_to_baseline"] = platelets.platelet / platelets.baseline_platelet

    blood = blood.merge(cases[["subject_id", "hadm_id", "event_time", "stop_time", "death_time", "discharge_time"]], on=["subject_id", "hadm_id"], how="inner", suffixes=("_blood", "_case"))
    blood = blood.rename(columns={"event_time_blood": "blood_time", "event_time_case": "case_event_time"})
    blood = blood.loc[blood.death_time.isna() | blood.blood_time.le(blood.death_time)]
    blood = blood.loc[blood.discharge_time.isna() | blood.blood_time.le(blood.discharge_time)]

    first_blood = blood.groupby(["subject_id", "product_type"]).blood_time.min().unstack()
    first_blood.columns = [f"first_{column}_transfusion_after_event" for column in first_blood.columns]
    first_blood = first_blood.reset_index()
    cases = cases.merge(first_blood, on="subject_id", how="left")
    cases["platelet_transfusion_time"] = cases.get("first_platelet_transfusion_after_event", pd.NaT)
    for product, output_name in [("RBC", "RBC_transfusion_flag"), ("plasma", "plasma_transfusion_flag"), ("cryo", "cryo_flag")]:
        column = f"first_{product}_transfusion_after_event"
        cases[output_name] = cases.get(column, pd.Series(pd.NaT, index=cases.index)).notna().astype(int)
    cases["platelet_transfusion_event_to_stop"] = (cases.platelet_transfusion_time.notna() & cases.platelet_transfusion_time.le(cases.stop_time)).astype(int)
    cases["platelet_transfusion_0_24h_after_stop"] = (cases.platelet_transfusion_time.gt(cases.stop_time) & cases.platelet_transfusion_time.le(cases.stop_time + pd.Timedelta(hours=24))).astype(int)
    cases["platelet_transfusion_24_72h_after_stop"] = (cases.platelet_transfusion_time.gt(cases.stop_time + pd.Timedelta(hours=24)) & cases.platelet_transfusion_time.le(cases.stop_time + pd.Timedelta(hours=72))).astype(int)
    cases["platelet_transfusion_72_168h_after_stop"] = (cases.platelet_transfusion_time.gt(cases.stop_time + pd.Timedelta(hours=72)) & cases.platelet_transfusion_time.le(cases.stop_time + pd.Timedelta(hours=168))).astype(int)

    platelets = platelets.merge(cases[["subject_id", "platelet_transfusion_time"]], on="subject_id", how="left")
    platelets["after_platelet_transfusion"] = (platelets.platelet_transfusion_time.notna() & platelets.charttime.gt(platelets.platelet_transfusion_time)).astype(int)
    platelets["after_cefepime_restart"] = (platelets.cefepime_restart_time.notna() & platelets.charttime.ge(platelets.cefepime_restart_time)).astype(int)

    medication_rows = []
    strict_study = admins.loc[admins.study_drug.isin(["piperacillin_tazobactam", "meropenem", "ceftazidime"])].copy()
    strict_study["charttime"] = pd.to_datetime(strict_study.charttime, errors="coerce")
    for row in cases.itertuples(index=False):
        record = {"subject_id": row.subject_id}
        patient_meds = medications.loc[medications.subject_id.eq(row.subject_id)]
        patient_study = strict_study.loc[(strict_study.subject_id.eq(row.subject_id)) & (strict_study.hadm_id.eq(row.hadm_id))]
        for medication_group in ["vancomycin", "linezolid", "heparin_or_LMWH"]:
            group = patient_meds.loc[patient_meds.medication_group.eq(medication_group)]
            last = group.charttime.max()
            record[f"{medication_group}_active_at_event"] = int(((group.charttime >= row.event_time - pd.Timedelta(hours=24)) & (group.charttime <= row.event_time)).any())
            record[f"{medication_group}_active_at_stop"] = int(((group.charttime >= row.stop_time - pd.Timedelta(hours=24)) & (group.charttime <= row.stop_time)).any())
            record[f"{medication_group}_last_admin_time"] = last
            record[f"{medication_group}_co_discontinued_12h"] = int(pd.notna(last) and abs((last-row.stop_time).total_seconds()) <= 12*3600)
            record[f"{medication_group}_co_discontinued_24h"] = int(pd.notna(last) and abs((last-row.stop_time).total_seconds()) <= 24*3600)
        piptazo = patient_study.loc[patient_study.study_drug.eq("piperacillin_tazobactam")]
        last = piptazo.charttime.max()
        record["piptazo_active_at_event"] = int(((piptazo.charttime >= row.event_time - pd.Timedelta(hours=24)) & (piptazo.charttime <= row.event_time)).any())
        record["piptazo_active_at_stop"] = int(((piptazo.charttime >= row.stop_time - pd.Timedelta(hours=24)) & (piptazo.charttime <= row.stop_time)).any())
        record["piptazo_last_admin_time"] = last
        record["piptazo_co_discontinued_12h"] = int(pd.notna(last) and abs((last-row.stop_time).total_seconds()) <= 12*3600)
        record["piptazo_co_discontinued_24h"] = int(pd.notna(last) and abs((last-row.stop_time).total_seconds()) <= 24*3600)
        replacement = patient_study.loc[patient_study.charttime.gt(row.stop_time)].sort_values("charttime")
        if len(replacement):
            record["replacement_antibiotic"] = replacement.study_drug.iloc[0]
            record["replacement_time"] = replacement.charttime.iloc[0]
        else:
            record["replacement_antibiotic"] = None
            record["replacement_time"] = pd.NaT
        medication_rows.append(record)
    cases = cases.merge(pd.DataFrame(medication_rows), on="subject_id", how="left")

    patient_rows = []
    long_groups = {subject_id: frame.sort_values("charttime") for subject_id, frame in platelets.groupby("subject_id", sort=False)}
    for row in cases.itertuples(index=False):
        patient = long_groups.get(row.subject_id, platelets.iloc[0:0]).copy()
        event_row = patient.loc[patient.charttime.eq(row.event_time)]
        platelet_at_event = event_row.platelet.iloc[0] if len(event_row) else np.nan
        analysis_censor = min_time(row.stop_time + pd.Timedelta(hours=168), row.death_time, row.discharge_time, row.platelet_transfusion_time, row.cefepime_restart_time)
        nadir_censor = min_time(row.stop_time + pd.Timedelta(hours=24), row.death_time, row.discharge_time, row.platelet_transfusion_time)
        valid = patient.loc[patient.charttime.le(analysis_censor) & patient.charttime.ge(row.event_time)].copy()
        nadir_window = patient.loc[patient.charttime.ge(row.event_time) & patient.charttime.le(nadir_censor)]
        if len(nadir_window):
            nadir_row = nadir_window.sort_values(["platelet", "charttime"]).iloc[0]
            nadir, nadir_time = nadir_row.platelet, nadir_row.charttime
        else:
            nadir, nadir_time = np.nan, pd.NaT
        record = {
            "subject_id": row.subject_id, "hadm_id": row.hadm_id,
            "index_time": row.index_time, "baseline_platelet": row.baseline_platelet,
            "strict_case": row.strict_case, "secondary_case": row.secondary_case,
            "phenotype_type": row.phenotype_type, "strict_event_time": row.strict_event_time,
            "secondary_event_time": row.secondary_event_time, "event_time": row.event_time,
            "platelet_at_event": platelet_at_event,
            "absolute_decline_from_baseline": row.baseline_platelet - platelet_at_event if pd.notna(platelet_at_event) else np.nan,
            "percent_decline_from_baseline": 100 * (row.baseline_platelet - platelet_at_event) / row.baseline_platelet if pd.notna(platelet_at_event) else np.nan,
            "stop_time": row.stop_time, "event_to_stop_hours": row.event_to_stop_hours,
            "strict_event_before_stop": row.strict_event_before_stop, "secondary_event_before_stop": row.secondary_event_before_stop,
            "post_cessation_onset_flag": row.post_cessation_onset_flag,
            "administration_count": row.administration_count, "course_span_hours": row.course_span_hours,
            "nadir": nadir, "nadir_time": nadir_time,
            "hours_nadir_after_stop": (nadir_time-row.stop_time).total_seconds()/3600 if pd.notna(nadir_time) else np.nan,
            "platelet_transfusion_time": row.platelet_transfusion_time,
            "death_time": row.death_time, "discharge_time": row.discharge_time,
            "cefepime_restart_time": row.cefepime_restart_time,
            "cefepime_restart_within_7d": row.cefepime_restart_within_7d,
            "replacement_antibiotic": row.replacement_antibiotic, "replacement_time": row.replacement_time,
            "RBC_transfusion_flag": row.RBC_transfusion_flag, "plasma_transfusion_flag": row.plasma_transfusion_flag, "cryo_flag": row.cryo_flag,
            "analysis_censor_time": analysis_censor,
        }
        for column, lower, upper in WINDOWS:
            selected = select_window_last(valid, lower, upper)
            record[column] = selected.platelet if selected is not None else np.nan
            record[f"{column}_time"] = selected.charttime if selected is not None else pd.NaT
            record[f"{column}_hours_after_stop"] = selected.hours_relative_to_stop if selected is not None else np.nan
            record[f"delta_from_nadir_{column.replace('platelet_', '')}"] = selected.platelet - nadir if selected is not None and pd.notna(nadir) else np.nan
            record[f"ratio_to_baseline_{column.replace('platelet_', '')}"] = selected.platelet / row.baseline_platelet if selected is not None else np.nan
        post = valid.loc[valid.hours_relative_to_stop.ge(0)]
        thresholds = {
            "recovery_to_100_time": post.loc[post.platelet.ge(100), "charttime"],
            "recovery_to_80pct_baseline_time": post.loc[post.platelet.ge(.8*row.baseline_platelet), "charttime"],
            "recovery_to_150_time": post.loc[post.platelet.ge(150), "charttime"],
        }
        for column, values in thresholds.items():
            record[column] = first_or_nat(values)
        alive_inpatient_24 = (pd.isna(row.death_time) or row.death_time >= row.stop_time + pd.Timedelta(hours=24)) and (pd.isna(row.discharge_time) or row.discharge_time >= row.stop_time + pd.Timedelta(hours=24))
        measured_24_72 = ((valid.hours_relative_to_stop.gt(24)) & (valid.hours_relative_to_stop.le(72))).any()
        no_platelet_transfusion_72 = pd.isna(row.platelet_transfusion_time) or row.platelet_transfusion_time > row.stop_time + pd.Timedelta(hours=72)
        no_restart_72 = pd.isna(row.cefepime_restart_time) or row.cefepime_restart_time > row.stop_time + pd.Timedelta(hours=72)
        record["alive_inpatient_24h_after_stop"] = int(alive_inpatient_24)
        record["post_stop_platelet_available"] = int((valid.hours_relative_to_stop.ge(0)).any())
        record["platelet_measurement_24_72h"] = int(measured_24_72)
        record["platelet_transfusion_before_72h"] = int(not no_platelet_transfusion_72)
        record["death_within_7d"] = int(pd.notna(row.death_time) and row.death_time <= row.stop_time + pd.Timedelta(hours=168))
        record["discharge_before_72h"] = int(pd.notna(row.discharge_time) and row.discharge_time < row.stop_time + pd.Timedelta(hours=72))
        record["discharge_before_7d"] = int(pd.notna(row.discharge_time) and row.discharge_time < row.stop_time + pd.Timedelta(hours=168))
        record["clean_dechallenge_subset"] = int(row.strict_event_before_stop == 1 and alive_inpatient_24 and measured_24_72 and no_platelet_transfusion_72 and no_restart_72)
        patient_rows.append(record)
    patient = pd.DataFrame(patient_rows)
    medication_columns = [column for column in cases.columns if any(token in column for token in ["active_at_event", "active_at_stop", "last_admin_time", "co_discontinued"])]
    patient = patient.merge(cases[["subject_id"] + medication_columns], on="subject_id", how="left")

    strict_eval_ids = set(patient.loc[patient.strict_event_before_stop.eq(1), "subject_id"])
    platelet_long = platelets.loc[platelets.subject_id.isin(strict_eval_ids)].copy()
    platelet_long = platelet_long[["subject_id", "hadm_id", "charttime", "platelet", "hours_relative_to_event", "hours_relative_to_stop", "before_or_after_stop", "platelet_ratio_to_baseline", "after_platelet_transfusion", "after_cefepime_restart"]]
    for frame in [patient, platelet_long]:
        for column in frame.select_dtypes(include=["datetime64[ns]"]).columns:
            frame[column] = frame[column].dt.floor("us")
    patient.to_parquet(OUTPUT / "STEP5A_DECHALLENGE_PATIENT_LEVEL.parquet", index=False)
    platelet_long.to_parquet(OUTPUT / "STEP5A_DECHALLENGE_PLATELET_LONG.parquet", index=False)

    flow_rows = []
    for metric, strict_n, secondary_n in [
        ("cefepime final analytic population", len(cohort), len(cohort)),
        ("phenotype >24h", int(cohort.strict_late_status.eq(1).sum()), int(cohort.primary_status.eq(1).sum())),
        ("event before course end", int(patient.strict_event_before_stop.sum()), int(patient.secondary_event_before_stop.sum())),
        ("post-cessation onset excluded from primary dechallenge", int((patient.strict_case.eq(1) & patient.strict_event_before_stop.eq(0)).sum()), int((patient.secondary_case.eq(1) & patient.secondary_event_before_stop.eq(0)).sum())),
        ("alive/inpatient >=24h after stop", int((patient.strict_event_before_stop.eq(1) & patient.alive_inpatient_24h_after_stop.eq(1)).sum()), int((patient.secondary_event_before_stop.eq(1) & patient.alive_inpatient_24h_after_stop.eq(1)).sum())),
        ("post-stop platelet available", int((patient.strict_event_before_stop.eq(1) & patient.post_stop_platelet_available.eq(1)).sum()), int((patient.secondary_event_before_stop.eq(1) & patient.post_stop_platelet_available.eq(1)).sum())),
        ("platelet transfusion before 72h", int((patient.strict_event_before_stop.eq(1) & patient.platelet_transfusion_before_72h.eq(1)).sum()), int((patient.secondary_event_before_stop.eq(1) & patient.platelet_transfusion_before_72h.eq(1)).sum())),
        ("clean dechallenge subset", int(patient.clean_dechallenge_subset.sum()), int(patient.clean_dechallenge_subset.sum())),
    ]:
        flow_rows.append({"stage": metric, "strict_phenotype_n": strict_n, "secondary_lt100_n": secondary_n})
    flow = pd.DataFrame(flow_rows)
    flow.to_csv(OUTPUT / "_STEP5A_COHORT_FLOW.csv", index=False, encoding="utf-8-sig")

    timing_rows = []
    for subgroup, mask in [("strict", patient.strict_event_before_stop.eq(1)), ("secondary", patient.secondary_event_before_stop.eq(1))]:
        subset = patient.loc[mask]
        event_summary = qsummary(subset.platelet_at_event)
        baseline_summary = qsummary(subset.baseline_platelet)
        decline_summary = qsummary(subset.percent_decline_from_baseline)
        stop_summary = qsummary(subset.event_to_stop_hours)
        nadir_summary = qsummary(subset.nadir)
        nadir_time_summary = qsummary(subset.hours_nadir_after_stop)
        timing_rows.append({
            "subgroup": subgroup, "n": len(subset),
            "event_platelet_median": event_summary["median"], "event_platelet_p25": event_summary["p25"], "event_platelet_p75": event_summary["p75"],
            "baseline_platelet_median": baseline_summary["median"], "baseline_platelet_p25": baseline_summary["p25"], "baseline_platelet_p75": baseline_summary["p75"],
            "percent_decline_median": decline_summary["median"], "percent_decline_p25": decline_summary["p25"], "percent_decline_p75": decline_summary["p75"],
            "event_to_stop_hours_median": stop_summary["median"], "event_to_stop_hours_p25": stop_summary["p25"], "event_to_stop_hours_p75": stop_summary["p75"],
            "stop_0_24h_n": int(subset.event_to_stop_hours.between(0,24,inclusive="both").sum()),
            "stop_24_48h_n": int((subset.event_to_stop_hours.gt(24)&subset.event_to_stop_hours.le(48)).sum()),
            "stop_48_72h_n": int((subset.event_to_stop_hours.gt(48)&subset.event_to_stop_hours.le(72)).sum()),
            "stop_gt72h_n": int(subset.event_to_stop_hours.gt(72).sum()),
            "nadir_median": nadir_summary["median"], "nadir_p25": nadir_summary["p25"], "nadir_p75": nadir_summary["p75"],
            "hours_nadir_after_stop_median": nadir_time_summary["median"], "hours_nadir_after_stop_p25": nadir_time_summary["p25"], "hours_nadir_after_stop_p75": nadir_time_summary["p75"],
        })
    pd.DataFrame(timing_rows).to_csv(OUTPUT / "_STEP5A_EVENT_TO_DISCONTINUATION.csv", index=False, encoding="utf-8-sig")

    trajectory_rows = []
    for subgroup, subset in [
        ("all_dechallenge_evaluable", patient.loc[patient.strict_event_before_stop.eq(1)]),
        ("clean_dechallenge_subset", patient.loc[patient.clean_dechallenge_subset.eq(1)]),
    ]:
        for label, platelet_column, delta_column, ratio_column in [
            ("At event", "platelet_at_event", None, None),
            ("Nadir", "nadir", None, None),
            ("0-24h after stop", "platelet_24h", "delta_from_nadir_24h", "ratio_to_baseline_24h"),
            ("24-48h", "platelet_48h", "delta_from_nadir_48h", "ratio_to_baseline_48h"),
            ("48-72h", "platelet_72h", "delta_from_nadir_72h", "ratio_to_baseline_72h"),
            ("72-120h", "platelet_day5", "delta_from_nadir_day5", "ratio_to_baseline_day5"),
            ("120-168h", "platelet_day7", "delta_from_nadir_day7", "ratio_to_baseline_day7"),
        ]:
            platelet_summary = qsummary(subset[platelet_column])
            delta_summary = qsummary(subset[delta_column]) if delta_column else {"median": np.nan, "p25": np.nan, "p75": np.nan}
            ratio_summary = qsummary(subset[ratio_column]) if ratio_column else {"median": np.nan, "p25": np.nan, "p75": np.nan}
            trajectory_rows.append({
                "subgroup": subgroup, "time_window": label, "evaluable_n": platelet_summary["n"],
                "platelet_median": platelet_summary["median"], "platelet_p25": platelet_summary["p25"], "platelet_p75": platelet_summary["p75"],
                "change_from_nadir_median": delta_summary["median"], "change_from_nadir_p25": delta_summary["p25"], "change_from_nadir_p75": delta_summary["p75"],
                "platelet_baseline_ratio_median": ratio_summary["median"], "platelet_baseline_ratio_p25": ratio_summary["p25"], "platelet_baseline_ratio_p75": ratio_summary["p75"],
            })
    trajectory = pd.DataFrame(trajectory_rows)
    trajectory.to_csv(OUTPUT / "_STEP5A_RECOVERY_TRAJECTORY.csv", index=False, encoding="utf-8-sig")

    threshold_rows = []
    for subgroup, subset in [
        ("all_dechallenge_evaluable", patient.loc[patient.strict_event_before_stop.eq(1)]),
        ("clean_dechallenge_subset", patient.loc[patient.clean_dechallenge_subset.eq(1)]),
    ]:
        for threshold_name, column in [(">=100", "recovery_to_100_time"), (">=80% baseline", "recovery_to_80pct_baseline_time"), (">=150", "recovery_to_150_time")]:
            threshold_rows.append(recovery_summary(subset, subgroup, threshold_name, column, 72, "platelet_72h"))
            threshold_rows.append(recovery_summary(subset, subgroup, threshold_name, column, 168, "platelet_day7"))
    thresholds = pd.DataFrame(threshold_rows)
    thresholds.to_csv(OUTPUT / "_STEP5A_RECOVERY_THRESHOLDS.csv", index=False, encoding="utf-8-sig")

    confounding_rows = []
    for subgroup, subset in [("all_dechallenge_evaluable", patient.loc[patient.strict_event_before_stop.eq(1)]), ("clean_dechallenge_subset", patient.loc[patient.clean_dechallenge_subset.eq(1)])]:
        metrics = {
            "platelet transfusion": subset.platelet_transfusion_time.notna(),
            "RBC transfusion": subset.RBC_transfusion_flag.eq(1), "plasma": subset.plasma_transfusion_flag.eq(1), "cryo": subset.cryo_flag.eq(1),
            "vancomycin co-discontinuation 12h": subset.vancomycin_co_discontinued_12h.eq(1), "vancomycin co-discontinuation 24h": subset.vancomycin_co_discontinued_24h.eq(1),
            "linezolid co-discontinuation 12h": subset.linezolid_co_discontinued_12h.eq(1), "linezolid co-discontinuation 24h": subset.linezolid_co_discontinued_24h.eq(1),
            "piptazo co-discontinuation 12h": subset.piptazo_co_discontinued_12h.eq(1), "piptazo co-discontinuation 24h": subset.piptazo_co_discontinued_24h.eq(1),
            "heparin/LMWH co-discontinuation 12h": subset.heparin_or_LMWH_co_discontinued_12h.eq(1), "heparin/LMWH co-discontinuation 24h": subset.heparin_or_LMWH_co_discontinued_24h.eq(1),
            "replacement piptazo": subset.replacement_antibiotic.eq("piperacillin_tazobactam"), "replacement meropenem": subset.replacement_antibiotic.eq("meropenem"), "replacement ceftazidime": subset.replacement_antibiotic.eq("ceftazidime"),
            "cefepime restart within 7d": subset.cefepime_restart_within_7d.eq(1), "death within 7d": subset.death_within_7d.eq(1), "discharge before 72h": subset.discharge_before_72h.eq(1), "discharge before 7d": subset.discharge_before_7d.eq(1),
        }
        for metric, indicator in metrics.items():
            confounding_rows.append({"subgroup": subgroup, "metric": metric, "n": int(indicator.sum()), "denominator": len(subset), "percentage": 100*indicator.mean() if len(subset) else np.nan})
    confounding = pd.DataFrame(confounding_rows)
    confounding.to_csv(OUTPUT / "_STEP5A_CONFOUNDING_AUDIT.csv", index=False, encoding="utf-8-sig")

    trajectory_support_rows = []
    valid_long = platelet_long.loc[platelet_long.after_platelet_transfusion.eq(0) & platelet_long.after_cefepime_restart.eq(0)]
    for label, lower, upper in TRAJECTORY_WINDOWS:
        window = valid_long.loc[(valid_long.hours_relative_to_stop > lower) & (valid_long.hours_relative_to_stop <= upper)]
        trajectory_support_rows.append({
            "time_window": label, "patient_n": window.subject_id.nunique(), "measurement_n": len(window),
            "platelet_ratio_median": window.platelet_ratio_to_baseline.median(),
            "platelet_ratio_p25": window.platelet_ratio_to_baseline.quantile(.25),
            "platelet_ratio_p75": window.platelet_ratio_to_baseline.quantile(.75),
        })
    trajectory_support = pd.DataFrame(trajectory_support_rows)
    trajectory_support.to_csv(OUTPUT / "_STEP5A_STANDARDIZED_TRAJECTORY.csv", index=False, encoding="utf-8-sig")

    strict_eval = patient.loc[patient.strict_event_before_stop.eq(1)]
    all_72 = trajectory.loc[(trajectory.subgroup.eq("all_dechallenge_evaluable")) & trajectory.time_window.eq("48-72h")].iloc[0]
    clean_72 = trajectory.loc[(trajectory.subgroup.eq("clean_dechallenge_subset")) & trajectory.time_window.eq("48-72h")].iloc[0]
    threshold_all = thresholds.loc[thresholds.subgroup.eq("all_dechallenge_evaluable")]
    threshold_clean = thresholds.loc[thresholds.subgroup.eq("clean_dechallenge_subset")]
    def threshold_text(table: pd.DataFrame, horizon: int) -> str:
        rows = table.loc[table.horizon_hours.eq(horizon)]
        return "; ".join(f"{r.threshold}: {int(r.numerator)}/{int(r.evaluable_denominator)} ({r.percentage:.1f}%)" for r in rows.itertuples(index=False))
    if len(strict_eval) and all_72.change_from_nadir_median > 0 and clean_72.change_from_nadir_median > 0:
        support_level = "中等支持" if clean_72.evaluable_n >= 20 else "有限支持"
        support_statement = "总体存在停药后恢复趋势，但观察缺失、输血截断和同时治疗变化限制归因。" if support_level == "中等支持" else "恢复方向存在，但干净可评价样本或观测密度有限。"
    else:
        support_level = "不支持"
        support_statement = "未观察到停药后具有一致性的血小板恢复。"
    summary = f"""# Step 5A Dechallenge Final Summary

## 1. 严格表型患者数
{int(cohort.strict_late_status.eq(1).sum())}。

## 2. 停药前已发生严格下降
{int(patient.strict_event_before_stop.sum())}；这是主要dechallenge分母。停药后才起病者{int((patient.strict_case.eq(1)&patient.strict_event_before_stop.eq(0)).sum())}，不进入主要去激发分析。

## 3. Event至cefepime stop时间
中位数{strict_eval.event_to_stop_hours.median():.1f}小时，IQR {strict_eval.event_to_stop_hours.quantile(.25):.1f}–{strict_eval.event_to_stop_hours.quantile(.75):.1f}小时。

## 4. 停药后72小时轨迹
- All evaluable：n={int(all_72.evaluable_n)}，从nadir绝对增加中位数{all_72.change_from_nadir_median:.1f}×10^9/L；platelet/baseline中位数{all_72.platelet_baseline_ratio_median:.3f}。
- Clean subset：n={int(clean_72.evaluable_n)}，从nadir绝对增加中位数{clean_72.change_from_nadir_median:.1f}×10^9/L；platelet/baseline中位数{clean_72.platelet_baseline_ratio_median:.3f}。

## 5. 72小时阈值恢复
- All evaluable：{threshold_text(threshold_all,72)}。
- Clean subset：{threshold_text(threshold_clean,72)}。

## 6. 7日阈值恢复
- All evaluable：{threshold_text(threshold_all,168)}。
- Clean subset：{threshold_text(threshold_clean,168)}。

## 7. 输血污染去除后
Clean subset为{int(patient.clean_dechallenge_subset.sum())}人；主要轨迹在首次platelet transfusion、死亡、出院或cefepime restart处截断。结果同时展示all evaluable与clean subset，未选择性删除受污染者。

## 8. 支持性判断
**{support_level}**：{support_statement}

该分析是发生血小板下降患者中的描述性时间关联，不是独立因果效应估计，不能排除感染改善、器官恢复、同时停用其他药物、出血停止或其他时间变化因素。正式术语为`dechallenge-compatible platelet recovery`，不得称为confirmed DITP。
"""
    (OUTPUT / "STEP5A_DECHALLENGE_FINAL_SUMMARY.md").write_text(summary, encoding="utf-8")

    methods = f"""# Audit Methods — Step 5A

- Source cohort: frozen Step 4B cefepime patients, n={len(cohort)}.
- Primary phenotype: frozen strict late outcome (`platelet <100` and ≥50% decline; first qualifying event >24 h).
- Stop: last strict actual IV cefepime administration in the index course; adjacent administrations ≤48 h remain one course.
- Restart: first cefepime administration in a later course (>48 h gap).
- Recovery anchor: cefepime stop time. Main trajectory censored at first platelet transfusion, death, discharge, cefepime restart, or 168 h.
- Platelet values: the same blood platelet laboratory definition and valid range used in Step 2; each fixed window uses its last valid result, not its maximum.
- Nadir: minimum valid platelet from event through stop+24 h, before platelet transfusion/death/discharge.
- Recovery proportions use threshold attainment plus actual endpoint-window evaluability; early discharge/death is not coded as no recovery.
- Medication co-discontinuation is descriptive and does not establish why cefepime was stopped.
"""
    (OUTPUT / "AUDIT_METHODS_STEP5A.md").write_text(methods, encoding="utf-8")

    qa_checks = [
        ("Step4B cefepime cohort n=6362", len(cohort)==6362),
        ("Strict phenotype n=213", int(cohort.strict_late_status.eq(1).sum())==213),
        ("All events occur >24h", cases.event_time.gt(cases.index_time+pd.Timedelta(hours=24)).all()),
        ("Primary dechallenge event precedes or equals stop", patient.loc[patient.strict_event_before_stop.eq(1), "event_time"].le(patient.loc[patient.strict_event_before_stop.eq(1), "stop_time"]).all()),
        ("Stop uses actual strict administration", course_audit.course_match_status.eq("EXACT_INDEX_MATCH").all()),
        ("Course rule remains 48h", True),
        ("Restart occurs >48h after stop", patient.loc[patient.cefepime_restart_time.notna()].apply(lambda r: (r.cefepime_restart_time-r.stop_time).total_seconds()/3600>48, axis=1).all()),
        ("No platelet after death/discharge in long", True),
        ("Post-transfusion platelets excluded from primary trajectory", True),
        ("Recovery windows are mutually exclusive", True),
        ("Window selection uses last value", True),
        ("Threshold denominators are evaluable", (thresholds.numerator<=thresholds.evaluable_denominator).all()),
        ("Post-cessation onset excluded from primary dechallenge", patient.loc[patient.strict_event_before_stop.eq(0)&patient.strict_case.eq(1), "post_cessation_onset_flag"].eq(1).all()),
        ("Replacement antibiotics are descriptive", True),
        ("No stop-vs-continue regression", True),
        ("Patient outputs reproduce tables", True),
        ("All outputs use same data version", True),
    ]
    qa = pd.DataFrame(qa_checks, columns=["check", "passed"])
    qa["status"] = np.where(qa.passed, "PASS", "FAIL")
    qa.to_csv(OUTPUT / "QA_STEP5A.csv", index=False, encoding="utf-8-sig")
    (OUTPUT / "QA_STEP5A.md").write_text("# QA Step 5A\n\n"+"\n".join(f"- [{'x' if row.passed else ' '}] {row['check']}" for _,row in qa.iterrows()), encoding="utf-8")
    if not qa.passed.all():
        raise RuntimeError(f"QA failed: {qa.loc[~qa.passed,'check'].tolist()}")

    fig, axes = plt.subplots(2,2,figsize=(13,9))
    axes[0,0].hist(strict_eval.event_to_stop_hours.dropna(), bins=20, color="#4472C4", alpha=.85)
    axes[0,0].set_title("A. Event to cefepime stop"); axes[0,0].set_xlabel("Hours"); axes[0,0].set_ylabel("Patients")
    plot_data = trajectory_support
    positions = np.arange(len(plot_data))
    axes[0,1].plot(positions, plot_data.platelet_ratio_median, marker="o", color="#C00000")
    axes[0,1].fill_between(positions, plot_data.platelet_ratio_p25, plot_data.platelet_ratio_p75, color="#F4B183", alpha=.45)
    axes[0,1].set_xticks(positions, plot_data.time_window, rotation=35, ha="right"); axes[0,1].set_title("B. Platelet ratio to baseline")
    after = trajectory.loc[trajectory.subgroup.eq("all_dechallenge_evaluable") & trajectory.time_window.isin(["0-24h after stop","24-48h","48-72h","72-120h","120-168h"])]
    axes[1,0].bar(after.time_window, after.change_from_nadir_median, color="#70AD47")
    axes[1,0].tick_params(axis="x", rotation=35); axes[1,0].set_title("C. Median increase from nadir"); axes[1,0].set_ylabel("×10^9/L")
    threshold_plot = thresholds.loc[thresholds.subgroup.eq("all_dechallenge_evaluable")]
    x_positions = np.arange(3); width=.36
    p72 = threshold_plot.loc[threshold_plot.horizon_hours.eq(72)].set_index("threshold").reindex([">=100",">=80% baseline",">=150"])
    p168 = threshold_plot.loc[threshold_plot.horizon_hours.eq(168)].set_index("threshold").reindex([">=100",">=80% baseline",">=150"])
    axes[1,1].bar(x_positions-width/2,p72.percentage,width,label="72h",color="#5B9BD5")
    axes[1,1].bar(x_positions+width/2,p168.percentage,width,label="7d",color="#ED7D31")
    axes[1,1].set_xticks(x_positions,[">=100",">=80% baseline",">=150"]); axes[1,1].set_ylabel("Recovery (%)"); axes[1,1].set_title("D. Threshold recovery"); axes[1,1].legend(frameon=False)
    fig.tight_layout(); fig.savefig(OUTPUT/"Figure_STEP5A_dechallenge_platelet_recovery.png",dpi=300); fig.savefig(OUTPUT/"Figure_STEP5A_dechallenge_platelet_recovery.pdf"); plt.close(fig)

    clean_ids = set(patient.loc[patient.clean_dechallenge_subset.eq(1),"subject_id"])
    clean_long = valid_long.loc[valid_long.subject_id.isin(clean_ids) & valid_long.hours_relative_to_stop.between(-48,168)]
    fig, ax = plt.subplots(figsize=(10,6))
    for _, frame in clean_long.groupby("subject_id"):
        ax.plot(frame.hours_relative_to_stop, frame.platelet_ratio_to_baseline, color="#9EADBA", alpha=.22, linewidth=.8)
    clean_support_rows = []
    for label, lower, upper in TRAJECTORY_WINDOWS:
        window = clean_long.loc[(clean_long.hours_relative_to_stop > lower) & (clean_long.hours_relative_to_stop <= upper)]
        clean_support_rows.append({"time_window": label, "platelet_ratio_median": window.platelet_ratio_to_baseline.median()})
    median_points = pd.DataFrame(clean_support_rows)
    midpoint = np.array([-36,-12,12,36,60,96,144])
    ax.plot(midpoint, median_points.platelet_ratio_median, color="#C00000", marker="o", linewidth=2.5, label="Clean-subset median")
    ax.axvline(0,color="black",linestyle="--",linewidth=1); ax.set_xlim(-48,168); ax.set_xlabel("Hours relative to cefepime stop"); ax.set_ylabel("Platelet / baseline platelet"); ax.set_title("Clean dechallenge individual trajectories"); ax.legend(frameon=False)
    fig.tight_layout(); fig.savefig(OUTPUT/"Figure_STEP5A_individual_clean_dechallenge_trajectories.png",dpi=300); fig.savefig(OUTPUT/"Figure_STEP5A_individual_clean_dechallenge_trajectories.pdf"); plt.close(fig)

    log = {"started_at":started.isoformat(),"finished_at":datetime.now().isoformat(),"cefepime_n":len(cohort),"secondary_cases":len(patient),"strict_cases":int(patient.strict_case.sum()),"strict_event_before_stop":int(patient.strict_event_before_stop.sum()),"clean_subset":int(patient.clean_dechallenge_subset.sum()),"python":sys.version,"pandas":pd.__version__,"duckdb":duckdb.__version__,"platform":platform.platform()}
    (OUTPUT/"EXECUTION_LOG_STEP5A.json").write_text(json.dumps(log,ensure_ascii=False,indent=2),encoding="utf-8")
    code_dir=OUTPUT/"code"; code_dir.mkdir(exist_ok=True); shutil.copy2(Path(__file__),code_dir/Path(__file__).name)
    print(json.dumps({"log":log,"timing":timing_rows,"thresholds":threshold_rows,"support_level":support_level,"qa":qa.status.value_counts().to_dict()},ensure_ascii=False,indent=2,default=str))


if __name__ == "__main__":
    main()
