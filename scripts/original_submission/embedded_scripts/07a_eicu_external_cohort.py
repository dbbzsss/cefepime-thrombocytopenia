from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_eicu_e2_cohort.py; SHA256: E9F3E0752A0B5347162DE7FB85E0D145A6D88C61C45C3ECF9AD20F7AC385B109.
# Manuscript scope: eICU external-evaluation cohort construction.
# Only local absolute path literals were replaced with generic placeholders.

import json
import re
from datetime import datetime
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd


ROOT = Path(r"/path/to/eICU")
E1 = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_EXTERNAL_FEASIBILITY_STEP_E1")
OUTPUT = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2")
SEED = 20260809
IV_ROUTES = {
    "IV", "IVPB", "INTRAVENOU", "INTRAVENOUS", "INTRAVENOUS ",
    "IV (INTRAVENOUS)", "IV - BRIEF INFUSION (INTRAVENOUS)",
    "IV - CONTINUOUS INFUSION (INTRAVENOUS)", "PERIPH IV",
}


def csv_path(name: str) -> str:
    return (ROOT / f"{name}.csv.gz").as_posix()


def normalize(value: object) -> str:
    return re.sub(r"\s+", " ", str(value or "").strip()).upper()


def classify_drug_name(name: object) -> tuple[str | None, int, str]:
    text = str(name or "").strip()
    lower = text.lower()
    if not lower:
        return None, 0, "missing drug name"
    if re.search(r"challenge|desensiti[sz]ation|lock solution|catheter lock", lower):
        return None, 0, "challenge/desensitization/lock excluded"
    if re.search(r"cefepime|maxipime", lower):
        return "cefepime", 1, "explicit cefepime/maxipime name"
    if "zosyn" in lower or ("piperacillin" in lower and re.search(r"tazobactam|tazo", lower)):
        return "piptazo", 1, "explicit piperacillin+tazobactam/zosyn name"
    if "piperacillin" in lower:
        return "piptazo", 0, "piperacillin without explicit tazobactam excluded"
    return None, 0, "not an explicit E2 study-drug name"


def route_class(value: object) -> str:
    if pd.isna(value) or str(value).strip() == "":
        return "MISSING"
    route = normalize(value)
    if route in IV_ROUTES:
        return "IV_SYSTEMIC"
    if route in {"IM", "IP", "PO", "CATHETER LOCK", "DEVICE"}:
        return "NON_IV"
    return "AMBIGUOUS"


def parse_age(value: object) -> float:
    text = str(value or "").strip()
    if text == "> 89":
        return 90.0
    return pd.to_numeric(text, errors="coerce")


def merge_intervals(patient: pd.DataFrame, tolerance: float) -> pd.DataFrame:
    valid = patient.dropna(subset=["patienthealthsystemstayid", "unit_start_hospital_minute", "unit_end_hospital_minute"]).copy()
    valid = valid.sort_values(["patienthealthsystemstayid", "unit_start_hospital_minute", "unit_end_hospital_minute", "patientunitstayid"])
    cumulative_end = valid.groupby("patienthealthsystemstayid", sort=False).unit_end_hospital_minute.cummax()
    previous_end = cumulative_end.groupby(valid.patienthealthsystemstayid, sort=False).shift()
    starts_new = previous_end.isna() | valid.unit_start_hospital_minute.gt(previous_end + tolerance)
    valid["interval_id"] = starts_new.groupby(valid.patienthealthsystemstayid, sort=False).cumsum().astype(int)
    valid["unit_id_text"] = valid.patientunitstayid.astype("Int64").astype(str)
    result = valid.groupby(["patienthealthsystemstayid", "interval_id"], sort=False).agg(
        continuous_observation_start=("unit_start_hospital_minute", "min"),
        continuous_observation_end=("unit_end_hospital_minute", "max"),
        unit_ids=("unit_id_text", lambda values: "|".join(values)),
        unit_n=("patientunitstayid", "nunique"),
    ).reset_index()
    result["transfer_tolerance_min"] = tolerance
    return result


def attach_interval(index: pd.DataFrame, intervals: pd.DataFrame) -> pd.DataFrame:
    joined = index.merge(intervals, on="patienthealthsystemstayid", how="left")
    inside = joined.loc[
        joined.index_time_hospital_minute.ge(joined.continuous_observation_start)
        & joined.index_time_hospital_minute.le(joined.continuous_observation_end)
    ].copy()
    inside = inside.sort_values(["patienthealthsystemstayid", "continuous_observation_start"]).drop_duplicates("patienthealthsystemstayid")
    return inside


def broad_admission_category(value: object) -> str:
    text = str(value or "").lower()
    if re.search(r"sepsis|septic|infection|pneumonia", text): return "infection/sepsis"
    if re.search(r"respir|pulmon|copd|asthma", text): return "respiratory"
    if re.search(r"cardiac|cardio|heart|myocard|arrhythm", text): return "cardiovascular"
    if re.search(r"neuro|stroke|seiz|intracran|head", text): return "neurologic"
    if re.search(r"gastro|hepatic|liver|abdom|pancrea", text): return "gastrointestinal/hepatic"
    if re.search(r"renal|kidney", text): return "renal"
    if re.search(r"trauma|burn|post.?op|surg", text): return "trauma/surgical"
    if not text.strip(): return "missing"
    return "other"


def build_event_state(frame: pd.DataFrame, target_col: str, early_col: str | None, prefix: str) -> pd.DataFrame:
    target = pd.to_numeric(frame[target_col], errors="coerce").to_numpy(float)
    early = pd.to_numeric(frame[early_col], errors="coerce").to_numpy(float) if early_col else np.full(len(frame), np.nan)
    death = pd.to_numeric(frame.death_hours, errors="coerce").to_numpy(float)
    discharge = pd.to_numeric(frame.discharge_hours, errors="coerce").to_numpy(float)
    observation = pd.to_numeric(frame.observation_end_hours, errors="coerce").to_numpy(float)
    admin = np.full(len(frame), 168.0)
    candidates = np.column_stack([
        np.where(np.isfinite(target), target, np.inf),
        np.where(np.isfinite(early), early, np.inf),
        np.where(np.isfinite(death) & (death >= 0), death, np.inf),
        np.where(np.isfinite(discharge) & (discharge >= 0), discharge, np.inf),
        np.where(np.isfinite(observation) & (observation >= 0), observation, np.inf),
        admin,
    ])
    earliest = candidates.min(axis=1)
    status = np.zeros(len(frame), dtype=int)
    target_wins = np.isfinite(target) & (target <= earliest) & (target <= 168)
    status[target_wins] = 1
    unresolved = status == 0
    early_wins = unresolved & np.isfinite(early) & (early <= earliest) & (early <= 168)
    status[early_wins] = 2
    unresolved = status == 0
    death_wins = unresolved & np.isfinite(death) & (death <= earliest) & (death <= 168)
    status[death_wins] = 3
    unresolved = status == 0
    discharge_wins = unresolved & np.isfinite(discharge) & (discharge <= earliest) & (discharge <= 168)
    status[discharge_wins] = 4
    unresolved = status == 0
    observation_wins = unresolved & np.isfinite(observation) & (observation <= earliest) & (observation < 168)
    status[observation_wins] = 0
    result = pd.DataFrame(index=frame.index)
    result[f"{prefix}_time_hours"] = np.minimum(earliest, 168.0)
    result[f"{prefix}_status"] = status
    result[f"{prefix}_tie_n"] = np.sum(np.isclose(candidates, earliest[:, None], equal_nan=False), axis=1)
    return result


def main() -> None:
    started = datetime.now().astimezone()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    (OUTPUT / "audit_data").mkdir(exist_ok=True)
    (OUTPUT / "code").mkdir(exist_ok=True)
    con = duckdb.connect()
    for table in ["patient", "medication", "lab", "diagnosis", "pastHistory", "admissionDx", "treatment", "respiratoryCare", "infusionDrug", "intakeOutput", "microLab"]:
        con.execute(f"CREATE VIEW {table.lower()} AS SELECT * FROM read_csv_auto('{csv_path(table)}', header=true, sample_size=200000, ignore_errors=true)")

    print("[E2 cohort] patient and unit intervals", flush=True)
    patient = con.execute("SELECT * FROM patient").fetchdf()
    patient.columns = patient.columns.str.lower()
    for column in ["hospitaladmitoffset", "hospitaldischargeoffset", "unitdischargeoffset", "patientunitstayid", "patienthealthsystemstayid", "hospitalid", "wardid", "unitvisitnumber"]:
        patient[column] = pd.to_numeric(patient[column], errors="coerce")
    patient["age_numeric"] = patient.age.map(parse_age)
    patient["unit_start_hospital_minute"] = -patient.hospitaladmitoffset
    patient["unit_end_hospital_minute"] = patient.unitdischargeoffset - patient.hospitaladmitoffset
    patient["hospital_discharge_hospital_minute"] = patient.hospitaldischargeoffset - patient.hospitaladmitoffset
    intervals = {tol: merge_intervals(patient, tol) for tol in [0, 60, 120]}

    print("[E2 cohort] eligible ICU-observed study-drug starts", flush=True)
    medication = con.execute("""
      SELECT m.*,p.patienthealthsystemstayid,p.uniquepid,p.hospitalid,p.wardid,p.unittype,p.age,p.gender,p.ethnicity,
        p.hospitaladmitsource,p.hospitaldischargeyear,p.hospitaldischargeoffset,p.hospitaldischargestatus,
        p.unitadmitsource,p.unitstaytype,p.apacheadmissiondx,p.hospitaladmitoffset,p.unitdischargeoffset
      FROM medication m JOIN patient p USING(patientunitstayid)
      WHERE regexp_matches(lower(coalesce(m.drugname,'')),'cefepime|maxipime|piperacillin|tazobactam|zosyn')
    """).fetchdf()
    medication.columns = medication.columns.str.lower()
    classified = medication.drugname.map(classify_drug_name)
    medication[["candidate_drug", "include_name", "name_reason"]] = pd.DataFrame(classified.tolist(), index=medication.index)
    medication["route_class"] = medication.routeadmin.map(route_class)
    for column in ["drugstartoffset", "drugstopoffset", "drugorderoffset", "unitdischargeoffset", "hospitaladmitoffset"]:
        medication[column] = pd.to_numeric(medication[column], errors="coerce")
    medication["cancelled"] = medication.drugordercancelled.fillna(False).astype(bool)
    medication["age_numeric"] = medication.age.map(parse_age)
    medication["drug_start_hospital_minute"] = medication.drugstartoffset - medication.hospitaladmitoffset
    medication["eligible_basic_start"] = (
        medication.include_name.eq(1) & medication.cancelled.eq(False)
        & medication.route_class.eq("IV_SYSTEMIC") & medication.drugstartoffset.ge(0)
        & medication.drugstartoffset.le(medication.unitdischargeoffset)
        & medication.age_numeric.ge(18)
    )
    eligible = medication.loc[medication.eligible_basic_start].copy()
    earliest_drug = eligible.sort_values(["patienthealthsystemstayid", "candidate_drug", "drug_start_hospital_minute", "medicationid"]).drop_duplicates(["patienthealthsystemstayid", "candidate_drug"])
    first = earliest_drug.sort_values(["patienthealthsystemstayid", "drug_start_hospital_minute", "candidate_drug"]).drop_duplicates("patienthealthsystemstayid").copy()
    first = first.rename(columns={"candidate_drug": "treatment", "drug_start_hospital_minute": "index_time_hospital_minute", "patientunitstayid": "patientunitstayid_at_index", "drugname": "raw_drug_name", "routeadmin": "raw_route"})
    other_times = earliest_drug.groupby("patienthealthsystemstayid").drug_start_hospital_minute.apply(list)
    first["coinitiation_2h"] = [int(any(abs(float(value) - row.index_time_hospital_minute) <= 120 and float(value) != row.index_time_hospital_minute for value in other_times.loc[row.patienthealthsystemstayid])) for row in first.itertuples()]
    first = first.loc[first.coinitiation_2h.eq(0)].copy()
    first60 = attach_interval(first, intervals[60])
    common = first60.groupby(["hospitalid", "treatment"]).patienthealthsystemstayid.nunique().unstack(fill_value=0)
    for drug in ["cefepime", "piptazo"]:
        if drug not in common.columns: common[drug] = 0
    common_hospitals = common.index[(common.cefepime.gt(0)) & (common.piptazo.gt(0))].tolist()
    first60["common_treatment_hospital"] = first60.hospitalid.isin(common_hospitals).astype(int)
    base = first60.loc[first60.common_treatment_hospital.eq(1)].copy()
    pd.DataFrame({"hospitalid": common_hospitals}).to_csv(OUTPUT / "audit_data" / "common_treatment_hospitals.csv", index=False)
    base.groupby(["hospitalid", "treatment"]).patienthealthsystemstayid.nunique().unstack(fill_value=0).reset_index().to_csv(
        OUTPUT / "audit_data" / "basic_eligible_hospital_counts.csv", index=False, encoding="utf-8-sig"
    )

    print("[E2 cohort] platelets, baseline, and outcomes", flush=True)
    health_ids = base[["patienthealthsystemstayid"]].drop_duplicates()
    con.register("e2_health_ids", health_ids)
    platelet = con.execute("""
      SELECT l.patientunitstayid,p.patienthealthsystemstayid,p.hospitaladmitoffset,l.labresultoffset,l.labresult,
        l.labname,l.labmeasurenamesystem,l.labmeasurenameinterface
      FROM lab l JOIN patient p USING(patientunitstayid) JOIN e2_health_ids h USING(patienthealthsystemstayid)
      WHERE lower(trim(coalesce(l.labname,'')))='platelets x 1000'
    """).fetchdf()
    platelet.columns = platelet.columns.str.lower()
    platelet["platelet"] = pd.to_numeric(platelet.labresult, errors="coerce")
    platelet["lab_hospital_minute"] = pd.to_numeric(platelet.labresultoffset, errors="coerce") - pd.to_numeric(platelet.hospitaladmitoffset, errors="coerce")
    platelet = platelet.loc[platelet.platelet.gt(0) & platelet.platelet.le(2000) & platelet.lab_hospital_minute.ge(0)].copy()
    baseline_join = platelet.merge(base[["patienthealthsystemstayid", "index_time_hospital_minute"]], on="patienthealthsystemstayid")
    baseline_join["rel"] = baseline_join.lab_hospital_minute - baseline_join.index_time_hospital_minute
    baseline = baseline_join.loc[baseline_join.rel.ge(-1440) & baseline_join.rel.lt(0)].sort_values(["patienthealthsystemstayid", "lab_hospital_minute"]).drop_duplicates("patienthealthsystemstayid", keep="last")
    baseline = baseline[["patienthealthsystemstayid", "platelet", "lab_hospital_minute", "rel"]].rename(columns={"platelet": "baseline_platelet", "lab_hospital_minute": "baseline_time", "rel": "baseline_rel_min"})
    base = base.merge(baseline, on="patienthealthsystemstayid", how="left")
    base["baseline_age_hours"] = -base.baseline_rel_min / 60

    print("[E2 cohort] pre-index diagnoses, history, exclusions", flush=True)
    con.register("e2_index", base[["patienthealthsystemstayid", "index_time_hospital_minute"]])
    diagnosis = con.execute("""
      SELECT d.*,p.patienthealthsystemstayid,p.hospitaladmitoffset,
        try_cast(d.diagnosisoffset AS DOUBLE)-try_cast(p.hospitaladmitoffset AS DOUBLE) event_hospital_minute
      FROM diagnosis d JOIN patient p USING(patientunitstayid) JOIN e2_index i USING(patienthealthsystemstayid)
      WHERE try_cast(d.diagnosisoffset AS DOUBLE)-try_cast(p.hospitaladmitoffset AS DOUBLE)<=i.index_time_hospital_minute
    """).fetchdf()
    diagnosis.columns = diagnosis.columns.str.lower()
    history = con.execute("""
      SELECT h.*,p.patienthealthsystemstayid,p.hospitalid,p.hospitaladmitoffset,
        coalesce(try_cast(h.pasthistoryenteredoffset AS DOUBLE),try_cast(h.pasthistoryoffset AS DOUBLE))-try_cast(p.hospitaladmitoffset AS DOUBLE) event_hospital_minute
      FROM pastHistory h JOIN patient p USING(patientunitstayid) JOIN e2_index i USING(patienthealthsystemstayid)
      WHERE coalesce(try_cast(h.pasthistoryenteredoffset AS DOUBLE),try_cast(h.pasthistoryoffset AS DOUBLE))-try_cast(p.hospitaladmitoffset AS DOUBLE)<=i.index_time_hospital_minute
    """).fetchdf()
    history.columns = history.columns.str.lower()
    diagnosis["clinical_text"] = diagnosis.diagnosisstring.fillna("").astype(str)
    history["clinical_text"] = history[["pasthistorypath", "pasthistoryvalue", "pasthistoryvaluetext"]].fillna("").astype(str).agg(" | ".join, axis=1)
    clinical = pd.concat([diagnosis[["patienthealthsystemstayid", "clinical_text"]], history[["patienthealthsystemstayid", "clinical_text"]]], ignore_index=True)
    clinical["lower"] = clinical.clinical_text.str.lower()
    exclusion_patterns = {
        "prior_platelet_bone_marrow_disorder": r"immune thrombocyt|idiopathic thrombocyt|thrombocytopenic purpura|aplastic anemia|myelodysplas|bone marrow failure|congenital platelet|platelet disorder",
        "preindex_dic": r"disseminated intravascular|(^|[^a-z])dic([^a-z]|$)",
    }
    for flag, pattern in exclusion_patterns.items():
        ids = clinical.loc[clinical.lower.str.contains(pattern, regex=True, na=False), "patienthealthsystemstayid"].unique()
        base[flag] = base.patienthealthsystemstayid.isin(ids).astype(int)

    platelet_treatment = con.execute("""
      SELECT t.patientunitstayid,p.patienthealthsystemstayid,
        try_cast(t.treatmentoffset AS DOUBLE)-try_cast(p.hospitaladmitoffset AS DOUBLE) event_hospital_minute,t.treatmentstring,'treatment' source_table
      FROM treatment t JOIN patient p USING(patientunitstayid) JOIN e2_index i USING(patienthealthsystemstayid)
      WHERE lower(t.treatmentstring) LIKE '%blood product administration%platelet concentrate%'
    """).fetchdf()
    platelet_io = con.execute("""
      SELECT x.patientunitstayid,p.patienthealthsystemstayid,
        try_cast(x.intakeoutputoffset AS DOUBLE)-try_cast(p.hospitaladmitoffset AS DOUBLE) event_hospital_minute,
        coalesce(x.celllabel,'')||' | '||coalesce(x.cellvaluetext,'') treatmentstring,'intakeOutput' source_table
      FROM intakeOutput x JOIN patient p USING(patientunitstayid) JOIN e2_index i USING(patienthealthsystemstayid)
      WHERE lower(coalesce(x.celllabel,'')) LIKE '%transfuse platelet%'
    """).fetchdf()
    transfusion = pd.concat([platelet_treatment, platelet_io], ignore_index=True)
    transfusion = transfusion.merge(base[["patienthealthsystemstayid", "index_time_hospital_minute"]], on="patienthealthsystemstayid")
    transfusion["relative_minute"] = transfusion.event_hospital_minute - transfusion.index_time_hospital_minute
    transfusion_window = transfusion.loc[transfusion.relative_minute.ge(-1440) & transfusion.relative_minute.le(360)]
    base["platelet_transfusion_minus24_plus6h"] = base.patienthealthsystemstayid.isin(transfusion_window.patienthealthsystemstayid).astype(int)
    transfusion.to_csv(OUTPUT / "audit_data" / "platelet_transfusion_mapping_qa.csv", index=False, encoding="utf-8-sig")

    all_pre_meds = con.execute("""
      SELECT m.patientunitstayid,p.patienthealthsystemstayid,p.hospitaladmitoffset,m.drugname,m.drugstartoffset,m.drugordercancelled,
        try_cast(m.drugstartoffset AS DOUBLE)-try_cast(p.hospitaladmitoffset AS DOUBLE) event_hospital_minute
      FROM medication m JOIN patient p USING(patientunitstayid) JOIN e2_index i USING(patienthealthsystemstayid)
      WHERE coalesce(try_cast(m.drugstartoffset AS DOUBLE),-1e12)-try_cast(p.hospitaladmitoffset AS DOUBLE)<=i.index_time_hospital_minute
    """).fetchdf()
    all_pre_meds.columns = all_pre_meds.columns.str.lower()
    all_pre_meds["cancelled"] = all_pre_meds.drugordercancelled.fillna(False).astype(bool)
    all_pre_meds = all_pre_meds.loc[all_pre_meds.cancelled.eq(False)].copy()
    chemo_pattern = r"cyclophosph|doxorub|daunorub|idarub|cytarab|etoposide|cisplatin|carboplatin|oxaliplatin|gemcitab|paclitax|docetax|vincristin|vinblast|methotrex|fluorouracil|capecitab|azacitidin|decitabin|hydroxyurea|busulfan|melphalan|bendamustin|chemotherapy"
    chemo_ids = all_pre_meds.loc[all_pre_meds.drugname.fillna("").str.lower().str.contains(chemo_pattern, regex=True), "patienthealthsystemstayid"].unique()
    base["preindex_myelosuppressive_therapy"] = base.patienthealthsystemstayid.isin(chemo_ids).astype(int)

    print("[E2 cohort] covariates", flush=True)
    patterns = {
        "chronic_kidney_disease": r"chronic renal|chronic kidney|end stage renal|esrd",
        "chronic_liver_disease": r"cirrhos|chronic liver|portal hypertension",
        "hematologic_malignancy": r"leukemia|lymphoma|myeloma|myelodys",
        "solid_malignancy": r"carcinoma|solid tumor|metastatic cancer|malignant neoplasm|cancer",
        "transplant": r"transplant",
        "diabetes": r"diabetes",
        "heart_failure": r"heart failure|congestive heart|(^|[^a-z])chf([^a-z]|$)",
        "copd": r"copd|chronic obstructive",
    }
    for flag, pattern in patterns.items():
        ids = clinical.loc[clinical.lower.str.contains(pattern, regex=True, na=False), "patienthealthsystemstayid"].unique()
        base[flag] = base.patienthealthsystemstayid.isin(ids).astype(int)
    both_malignancy = base.hematologic_malignancy.eq(1)
    base.loc[both_malignancy, "solid_malignancy"] = 0
    base["history_not_available"] = (~base.patienthealthsystemstayid.isin(history.patienthealthsystemstayid.unique())).astype(int)
    base["admission_diagnosis_category"] = base.apacheadmissiondx.map(broad_admission_category)
    base["hospital_day_at_index"] = base.index_time_hospital_minute / 1440

    micro = con.execute("""
      SELECT m.*,p.patienthealthsystemstayid,p.hospitaladmitoffset,
        try_cast(m.culturetakenoffset AS DOUBLE)-try_cast(p.hospitaladmitoffset AS DOUBLE) event_hospital_minute
      FROM microLab m JOIN patient p USING(patientunitstayid) JOIN e2_index i USING(patienthealthsystemstayid)
      WHERE try_cast(m.culturetakenoffset AS DOUBLE)-try_cast(p.hospitaladmitoffset AS DOUBLE)<=i.index_time_hospital_minute
    """).fetchdf()
    micro.columns = micro.columns.str.lower()
    micro["specimen_category"] = "other"
    site = micro.culturesite.fillna("").str.lower()
    micro.loc[site.str.contains("blood"), "specimen_category"] = "blood"
    micro.loc[site.str.contains("urine"), "specimen_category"] = "urine"
    micro.loc[site.str.contains("sputum|respir|bronch|trache"), "specimen_category"] = "respiratory"
    micro.loc[site.str.contains("abd|peritone|bile|ascit"), "specimen_category"] = "abdominal/other"
    micro_last = micro.sort_values("event_hospital_minute").drop_duplicates("patienthealthsystemstayid", keep="last")[["patienthealthsystemstayid", "specimen_category"]]
    base = base.merge(micro_last, on="patienthealthsystemstayid", how="left")
    base["specimen_category"] = base.specimen_category.fillna("none observed")

    prelab = con.execute("""
      SELECT l.patientunitstayid,p.patienthealthsystemstayid,p.hospitaladmitoffset,l.labresultoffset,l.labname,l.labresult,
        try_cast(l.labresultoffset AS DOUBLE)-try_cast(p.hospitaladmitoffset AS DOUBLE) event_hospital_minute
      FROM lab l JOIN patient p USING(patientunitstayid) JOIN e2_index i USING(patienthealthsystemstayid)
      WHERE regexp_matches(lower(coalesce(l.labname,'')),'creatinine|blood urea|(^|[^a-z])bun([^a-z]|$)|wbc|hemoglobin|hgb|bicarbonate|bilirubin|lactate|neutrophil|anc')
    """).fetchdf()
    prelab.columns = prelab.columns.str.lower()
    prelab["value"] = pd.to_numeric(prelab.labresult, errors="coerce")
    prelab = prelab.merge(base[["patienthealthsystemstayid", "index_time_hospital_minute"]], on="patienthealthsystemstayid")
    prelab["rel"] = prelab.event_hospital_minute - prelab.index_time_hospital_minute
    prelab = prelab.loc[prelab.rel.ge(-1440) & prelab.rel.lt(0) & prelab.value.notna()].copy()
    lab_name = prelab.labname.fillna("").str.lower().str.strip()
    conditions = [
        lab_name.eq("creatinine"), lab_name.str.contains("blood urea|^bun$", regex=True),
        lab_name.str.contains("wbc") & ~lab_name.str.contains("urine"), lab_name.str.contains("hemoglobin|^hgb$", regex=True),
        lab_name.str.contains("bicarbonate|hco3"), lab_name.str.contains("bilirubin"),
        lab_name.str.contains("lactate"), lab_name.str.contains("absolute neutrophil|^anc$", regex=True),
    ]
    names = ["creatinine", "bun", "wbc", "hemoglobin", "bicarbonate", "bilirubin", "lactate", "anc"]
    prelab["standard_lab"] = np.select(conditions, names, default="other")
    prelab = prelab.loc[prelab.standard_lab.ne("other")]
    latest_labs = prelab.sort_values("event_hospital_minute").drop_duplicates(["patienthealthsystemstayid", "standard_lab"], keep="last").pivot(index="patienthealthsystemstayid", columns="standard_lab", values="value").reset_index()
    base = base.merge(latest_labs, on="patienthealthsystemstayid", how="left")
    for column in names:
        if column not in base.columns:
            base[column] = np.nan
    base["anc_category"] = np.select([base.anc.isna(), base.anc.lt(500), base.anc.lt(1500)], ["not measured", "severe neutropenia", "neutropenia"], default="normal")

    vent = con.execute("""
      SELECT r.patientunitstayid,p.patienthealthsystemstayid,p.hospitaladmitoffset,r.ventstartoffset,r.ventendoffset
      FROM respiratoryCare r JOIN patient p USING(patientunitstayid) JOIN e2_index i USING(patienthealthsystemstayid)
    """).fetchdf()
    vent.columns = vent.columns.str.lower()
    vent["start_hosp"] = pd.to_numeric(vent.ventstartoffset, errors="coerce") - pd.to_numeric(vent.hospitaladmitoffset, errors="coerce")
    vent["end_hosp"] = pd.to_numeric(vent.ventendoffset, errors="coerce") - pd.to_numeric(vent.hospitaladmitoffset, errors="coerce")
    vent = vent.merge(base[["patienthealthsystemstayid", "index_time_hospital_minute"]], on="patienthealthsystemstayid")
    vent_ids = vent.loc[vent.start_hosp.le(vent.index_time_hospital_minute) & vent.end_hosp.fillna(np.inf).ge(vent.index_time_hospital_minute - 360), "patienthealthsystemstayid"].unique()
    base["mechanical_ventilation_pre6h"] = base.patienthealthsystemstayid.isin(vent_ids).astype(int)

    vaso = con.execute("""
      SELECT f.patientunitstayid,p.patienthealthsystemstayid,p.hospitaladmitoffset,f.infusionoffset,f.drugname
      FROM infusionDrug f JOIN patient p USING(patientunitstayid) JOIN e2_index i USING(patienthealthsystemstayid)
      WHERE regexp_matches(lower(coalesce(f.drugname,'')),'norepi|levophed|epinephrine|phenylephrine|vasopressin|dopamine')
    """).fetchdf()
    vaso.columns = vaso.columns.str.lower()
    vaso["event_hosp"] = pd.to_numeric(vaso.infusionoffset, errors="coerce") - pd.to_numeric(vaso.hospitaladmitoffset, errors="coerce")
    vaso = vaso.merge(base[["patienthealthsystemstayid", "index_time_hospital_minute"]], on="patienthealthsystemstayid")
    vaso_ids = vaso.loc[(vaso.event_hosp - vaso.index_time_hospital_minute).between(-360, 0), "patienthealthsystemstayid"].unique()
    base["vasopressor_pre6h"] = base.patienthealthsystemstayid.isin(vaso_ids).astype(int)

    rrt = con.execute("""
      SELECT t.patientunitstayid,p.patienthealthsystemstayid,p.hospitaladmitoffset,t.treatmentoffset,t.treatmentstring
      FROM treatment t JOIN patient p USING(patientunitstayid) JOIN e2_index i USING(patienthealthsystemstayid)
      WHERE regexp_matches(lower(coalesce(t.treatmentstring,'')),'dialysis|renal replacement|hemodial|cvvh|cvvhd|cvvhdf|crrt')
    """).fetchdf()
    rrt.columns = rrt.columns.str.lower()
    rrt["event_hosp"] = pd.to_numeric(rrt.treatmentoffset, errors="coerce") - pd.to_numeric(rrt.hospitaladmitoffset, errors="coerce")
    rrt = rrt.merge(base[["patienthealthsystemstayid", "index_time_hospital_minute"]], on="patienthealthsystemstayid")
    rrt_ids = rrt.loc[(rrt.event_hosp - rrt.index_time_hospital_minute).between(-360, 0), "patienthealthsystemstayid"].unique()
    base["rrt_pre6h"] = base.patienthealthsystemstayid.isin(rrt_ids).astype(int)

    meds = all_pre_meds.merge(base[["patienthealthsystemstayid", "index_time_hospital_minute"]], on="patienthealthsystemstayid")
    meds["rel"] = meds.event_hospital_minute - meds.index_time_hospital_minute
    meds = meds.loc[meds.rel.between(-1440, 0, inclusive="left")].copy()
    medtext = meds.drugname.fillna("").str.lower()
    med_patterns = {
        "vancomycin_pre24h": r"vancomycin",
        "linezolid_pre24h": r"linezolid",
        "heparin_lmwh_pre24h": r"heparin|enoxaparin|dalteparin",
    }
    for flag, pattern in med_patterns.items():
        ids = meds.loc[medtext.str.contains(pattern, regex=True), "patienthealthsystemstayid"].unique()
        base[flag] = base.patienthealthsystemstayid.isin(ids).astype(int)
    antibiotic_pattern = r"cef|penicillin|cillin|meropenem|imipenem|ertapenem|aztreonam|vancomycin|linezolid|daptomycin|ciprofloxacin|levofloxacin|moxifloxacin|azithromycin|clarithromycin|doxycycline|clindamycin|metronidazole|flagyl|gentamicin|tobramycin|amikacin|trimethoprim|sulfamethoxazole"
    antibiotics = meds.loc[medtext.str.contains(antibiotic_pattern, regex=True)].copy()
    study_name_mask = antibiotics.drugname.map(lambda x: classify_drug_name(x)[1] == 1)
    antibiotics = antibiotics.loc[~study_name_mask]
    other_abx = antibiotics.groupby("patienthealthsystemstayid").drugname.nunique()
    base["number_other_antibiotics_pre24h"] = base.patienthealthsystemstayid.map(other_abx).fillna(0).astype(int)
    base["other_systemic_antibiotic_pre24h"] = base.number_other_antibiotics_pre24h.gt(0).astype(int)

    # Hospital discharge/death time on a shared hospital timeline.
    hospital_end = patient.groupby("patienthealthsystemstayid").agg(
        hospital_discharge_time=("hospital_discharge_hospital_minute", "median"),
        death_flag=("hospitaldischargestatus", lambda x: int(x.fillna("").astype(str).str.lower().eq("expired").any())),
    ).reset_index()
    base = base.merge(hospital_end, on="patienthealthsystemstayid", how="left")
    base["death_time"] = base.hospital_discharge_time.where(base.death_flag.eq(1))

    # Crossover uses the same eligible documented-start semantics and does not change treatment assignment.
    other = eligible[["patienthealthsystemstayid", "candidate_drug", "drug_start_hospital_minute"]].merge(base[["patienthealthsystemstayid", "treatment", "index_time_hospital_minute"]], on="patienthealthsystemstayid")
    other = other.loc[other.candidate_drug.ne(other.treatment)]
    other["relative_minute"] = other.drug_start_hospital_minute - other.index_time_hospital_minute
    for hours in [24, 48, 168]:
        ids = other.loc[other.relative_minute.between(0, hours * 60), "patienthealthsystemstayid"].unique()
        base[f"cross_to_other_study_drug_{hours}h"] = base.patienthealthsystemstayid.isin(ids).astype(int)

    # Flow and hard exclusions.
    flow_rows = []
    def flow(stage: str, frame: pd.DataFrame) -> None:
        for treatment, group in frame.groupby("treatment"):
            flow_rows.append({"stage": stage, "treatment": treatment, "n": len(group)})
    flow("E1 hospital-stay initiators after coinitiation exclusion", pd.read_parquet(E1 / "EICU_E1_THREE_DRUG_INDEX_COHORT.parquet").query("coinitiation_2h == 0 and index_drug in ['cefepime','piptazo']").rename(columns={"index_drug": "treatment"}))
    flow("E2 ICU-observed eligible starts", first60)
    flow("Common-treatment hospitals", base)
    flow("Baseline platelet available", base.loc[base.baseline_platelet.notna()])
    flow("Baseline platelet >=150", base.loc[base.baseline_platelet.ge(150)])
    candidate = base.loc[base.baseline_platelet.ge(150)].copy()
    exclusion_flags = ["prior_platelet_bone_marrow_disorder", "preindex_dic", "platelet_transfusion_minus24_plus6h", "preindex_myelosuppressive_therapy"]
    candidate["hard_exclusion"] = candidate[exclusion_flags].max(axis=1)
    final = candidate.loc[candidate.hard_exclusion.eq(0)].copy()
    flow("Hard exclusions applied / final analytic cohort", final)
    pd.DataFrame(flow_rows).to_csv(OUTPUT / "audit_data" / "analytic_cohort_flow.csv", index=False, encoding="utf-8-sig")
    candidate[["patienthealthsystemstayid", "treatment", *exclusion_flags, "hard_exclusion"]].to_csv(OUTPUT / "audit_data" / "hard_exclusion_audit.csv", index=False, encoding="utf-8-sig")

    print("[E2 cohort] outcome long data and continuous-observation states", flush=True)
    final_ids = final[["patienthealthsystemstayid"]]
    post = platelet.merge(final[["patienthealthsystemstayid", "uniquepid", "hospitalid", "treatment", "index_time_hospital_minute", "continuous_observation_start", "continuous_observation_end", "baseline_platelet"]], on="patienthealthsystemstayid")
    post["hours_after_index"] = (post.lab_hospital_minute - post.index_time_hospital_minute) / 60
    post["percent_decline"] = 100 * (post.baseline_platelet - post.platelet) / post.baseline_platelet
    post["inside_continuous_observation"] = post.lab_hospital_minute.between(post.continuous_observation_start, post.continuous_observation_end).astype(int)
    post["after_observation_end"] = post.lab_hospital_minute.gt(post.continuous_observation_end).astype(int)
    post = post.loc[post.hours_after_index.between(-24, 168)].copy()
    valid_outcome = post.loc[post.inside_continuous_observation.eq(1) & post.hours_after_index.between(0, 168)].copy()

    def first_time(mask: pd.Series) -> pd.Series:
        return valid_outcome.loc[mask].groupby("patienthealthsystemstayid").hours_after_index.min()

    strict_mask = valid_outcome.platelet.lt(100) & valid_outcome.percent_decline.ge(50)
    broad_mask = valid_outcome.platelet.lt(100)
    severe_mask = valid_outcome.platelet.lt(50)
    early_strict = first_time(strict_mask & valid_outcome.hours_after_index.le(24))
    late_strict = first_time(strict_mask & valid_outcome.hours_after_index.gt(24))
    early_broad = first_time(broad_mask & valid_outcome.hours_after_index.le(24))
    late_broad = first_time(broad_mask & valid_outcome.hours_after_index.gt(24))
    strict_any = first_time(strict_mask)
    severe_any = first_time(severe_mask)
    for column, series in [
        ("early_strict_time_hours", early_strict), ("late_strict_time_hours_raw", late_strict),
        ("early_broad_time_hours", early_broad), ("late_broad_time_hours_raw", late_broad),
        ("strict_any_time_hours", strict_any), ("severe_event_time_hours", severe_any),
    ]:
        final[column] = final.patienthealthsystemstayid.map(series)
    final["late_strict_time_hours"] = final.late_strict_time_hours_raw.where(final.early_strict_time_hours.isna())
    final["late_broad_time_hours"] = final.late_broad_time_hours_raw.where(final.early_broad_time_hours.isna())
    final["early_strict_event"] = final.early_strict_time_hours.notna().astype(int)
    final["strict_event"] = final.late_strict_time_hours.notna().astype(int)
    final["broad_lt100_event"] = final.late_broad_time_hours.notna().astype(int)
    final["severe_lt50_event"] = final.severe_event_time_hours.notna().astype(int)
    final["death_hours"] = (final.death_time - final.index_time_hospital_minute) / 60
    final["discharge_hours"] = (final.hospital_discharge_time - final.index_time_hospital_minute) / 60
    final["observation_end_hours"] = (final.continuous_observation_end - final.index_time_hospital_minute) / 60
    for prefix, target, early in [
        ("primary", "late_strict_time_hours", "early_strict_time_hours"),
        ("broad", "late_broad_time_hours", "early_broad_time_hours"),
        ("strict0", "strict_any_time_hours", None),
        ("severe", "severe_event_time_hours", None),
    ]:
        final = pd.concat([final, build_event_state(final, target, early, prefix)], axis=1)
    reason_map = {0: "censoring", 1: "strict event", 2: "early strict event", 3: "death", 4: "hospital discharge"}
    final["followup_end"] = final.index_time_hospital_minute + final.primary_time_hours * 60
    final["followup_end_reason"] = final.primary_status.map(reason_map)
    final.loc[final.primary_status.eq(0) & final.primary_time_hours.lt(168), "followup_end_reason"] = "eICU coverage end"
    final.loc[final.primary_status.eq(0) & final.primary_time_hours.ge(168), "followup_end_reason"] = "administrative day7"

    for low, high, label in [(0,24,"0_24h"),(24,48,"24_48h"),(48,72,"48_72h"),(72,120,"72_120h"),(120,168,"120_168h")]:
        mask = valid_outcome.hours_after_index.gt(low) & valid_outcome.hours_after_index.le(high) if low > 0 else valid_outcome.hours_after_index.ge(0) & valid_outcome.hours_after_index.le(high)
        counts = valid_outcome.loc[mask].groupby("patienthealthsystemstayid").size()
        final[f"platelet_test_n_{label}"] = final.patienthealthsystemstayid.map(counts).fillna(0).astype(int)
        final[f"platelet_any_{label}"] = final[f"platelet_test_n_{label}"].gt(0).astype(int)
    final["platelet_any_gt24_168h"] = final[["platelet_test_n_24_48h", "platelet_test_n_48_72h", "platelet_test_n_72_120h", "platelet_test_n_120_168h"]].sum(axis=1).gt(0).astype(int)

    # Attach 0/120-minute continuous observation variants for sensitivity analyses.
    for tolerance in [0, 120]:
        attached = attach_interval(first.loc[first.hospitalid.isin(common_hospitals)], intervals[tolerance])[["patienthealthsystemstayid", "continuous_observation_start", "continuous_observation_end"]]
        attached = attached.rename(columns={"continuous_observation_start": f"continuous_observation_start_{tolerance}", "continuous_observation_end": f"continuous_observation_end_{tolerance}"})
        final = final.merge(attached, on="patienthealthsystemstayid", how="left")

    final["treatment_cefepime"] = final.treatment.eq("cefepime").astype(int)
    selected_columns = [
        "uniquepid", "patienthealthsystemstayid", "patientunitstayid_at_index", "hospitalid", "wardid", "treatment", "treatment_cefepime",
        "index_time_hospital_minute", "raw_drug_name", "raw_route", "drugordercancelled", "drugivadmixture", "drugstartoffset", "drugstopoffset",
        "continuous_observation_start", "continuous_observation_end", "continuous_observation_start_0", "continuous_observation_end_0", "continuous_observation_start_120", "continuous_observation_end_120",
        "baseline_platelet", "baseline_time", "baseline_age_hours", "age_numeric", "gender", "ethnicity", "hospitaldischargeyear", "hospital_day_at_index", "unittype", "unitadmitsource", "unitstaytype",
        "admission_diagnosis_category", "specimen_category", "chronic_kidney_disease", "chronic_liver_disease", "solid_malignancy", "hematologic_malignancy", "transplant", "diabetes", "heart_failure", "copd", "history_not_available",
        "mechanical_ventilation_pre6h", "vasopressor_pre6h", "rrt_pre6h", "creatinine", "bun", "wbc", "hemoglobin", "bicarbonate", "bilirubin", "lactate", "anc", "anc_category",
        "vancomycin_pre24h", "linezolid_pre24h", "heparin_lmwh_pre24h", "other_systemic_antibiotic_pre24h", "number_other_antibiotics_pre24h",
        "cross_to_other_study_drug_24h", "cross_to_other_study_drug_48h", "cross_to_other_study_drug_168h",
        "early_strict_event", "strict_event", "broad_lt100_event", "severe_lt50_event", "early_strict_time_hours", "late_strict_time_hours", "early_broad_time_hours", "late_broad_time_hours", "strict_any_time_hours", "severe_event_time_hours",
        "death_time", "hospital_discharge_time", "death_hours", "discharge_hours", "observation_end_hours", "followup_end", "followup_end_reason",
        "primary_time_hours", "primary_status", "primary_tie_n", "broad_time_hours", "broad_status", "strict0_time_hours", "strict0_status", "severe_time_hours", "severe_status",
        "platelet_test_n_0_24h", "platelet_test_n_24_48h", "platelet_test_n_48_72h", "platelet_test_n_72_120h", "platelet_test_n_120_168h", "platelet_any_0_24h", "platelet_any_24_48h", "platelet_any_48_72h", "platelet_any_72_120h", "platelet_any_120_168h", "platelet_any_gt24_168h",
    ]
    selected_columns = list(dict.fromkeys(column for column in selected_columns if column in final.columns))
    final = final[selected_columns].copy()
    final.to_parquet(OUTPUT / "EICU_E2_COHORT_PRE_PS.parquet", index=False)
    post_columns = ["uniquepid", "patienthealthsystemstayid", "hospitalid", "treatment", "index_time_hospital_minute", "lab_hospital_minute", "hours_after_index", "platelet", "baseline_platelet", "percent_decline", "inside_continuous_observation", "after_observation_end", "patientunitstayid"]
    post[post_columns].rename(columns={"index_time_hospital_minute": "index_time", "lab_hospital_minute": "lab_time"}).to_parquet(OUTPUT / "EICU_E2_PLATELET_LONG.parquet", index=False)

    counts = final.groupby("treatment").agg(n=("patienthealthsystemstayid", "size"), strict_events=("strict_event", "sum"), early_strict=("early_strict_event", "sum"), broad_events=("broad_lt100_event", "sum"), severe_events=("severe_lt50_event", "sum"), hospitals=("hospitalid", "nunique"), monitored_gt24=("platelet_any_gt24_168h", "sum")).reset_index()
    counts.to_csv(OUTPUT / "audit_data" / "pre_ps_core_counts.csv", index=False, encoding="utf-8-sig")
    interval_audit = final.groupby("treatment").agg(n=("patienthealthsystemstayid", "size"), obs_median_h=("observation_end_hours", "median"), obs72_n=("observation_end_hours", lambda x: int(x.ge(72).sum())), obs168_n=("observation_end_hours", lambda x: int(x.ge(168).sum())), tie_n=("primary_tie_n", lambda x: int(x.gt(1).sum()))).reset_index()
    interval_audit.to_csv(OUTPUT / "audit_data" / "continuous_observation_audit.csv", index=False, encoding="utf-8-sig")
    log = {"started": started.isoformat(), "completed": datetime.now().astimezone().isoformat(), "common_hospital_n": len(common_hospitals), "final_rows": len(final), "counts": counts.to_dict("records")}
    (OUTPUT / "EXECUTION_LOG_EICU_E2_COHORT.json").write_text(json.dumps(log, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(log, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
