from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_four_drug_tte_step2.py; SHA256: FFAAFAF74F504A47ED89191251057F17E5F75E8489AAED39B65B7EC34555245D.
# Manuscript scope: MIMIC-IV active-comparator baseline eligibility and clinical comparability.
# Only local absolute path literals were replaced with generic placeholders.

import json
import platform
import re
import sys
from datetime import datetime
from pathlib import Path

import duckdb
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


PROJECT = Path(r"/path/to/project")
RAW = Path(r"/path/to/MIMIC-IV")
STEP1 = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP1_NEW_USER_COHORT")
OUTPUT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY")
WORK_DB = PROJECT / "four_drug_tte_step2.duckdb"
DRUGS = ["cefepime", "piperacillin_tazobactam", "meropenem", "ceftazidime"]
EXPECTED = {"cefepime": 6777, "piperacillin_tazobactam": 4084, "meropenem": 764, "ceftazidime": 1020}
ALLOWED_ADMIN = {"ADMINISTERED", "DELAYED ADMINISTERED", "ADMINISTERED IN OTHER LOCATION"}

CYTOTOXIC = [
    "cyclophosphamide", "ifosfamide", "melphalan", "busulfan", "cisplatin", "carboplatin", "oxaliplatin",
    "doxorubicin", "daunorubicin", "epirubicin", "idarubicin", "mitoxantrone", "methotrexate", "cytarabine",
    "gemcitabine", "fluorouracil", "capecitabine", "mercaptopurine", "thioguanine", "etoposide", "irinotecan",
    "topotecan", "vincristine", "vinblastine", "vinorelbine", "paclitaxel", "docetaxel", "pemetrexed",
    "temozolomide", "azacitidine", "decitabine", "fludarabine", "cladribine", "bendamustine", "carmustine",
    "lomustine", "thiotepa",
]


def qp(path: Path) -> str:
    return str(path).replace("\\", "/").replace("'", "''")


def normalize_code(value: object) -> str:
    return re.sub(r"[^A-Z0-9]", "", str(value).upper())


def norm(value: object) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    return re.sub(r"\s+", " ", str(value).strip().upper())


def prefix(code: str, prefixes: tuple[str, ...]) -> bool:
    return any(code.startswith(item) for item in prefixes)


def create_views(connection: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    sources = {
        "patients": "hosp/patients.csv.gz", "admissions": "hosp/admissions.csv.gz", "services": "hosp/services.csv.gz",
        "transfers": "hosp/transfers.csv.gz", "diagnoses": "hosp/diagnoses_icd.csv.gz", "labevents": "hosp/labevents.csv.gz",
        "d_labitems": "hosp/d_labitems.csv.gz", "micro": "hosp/microbiologyevents.csv.gz", "emar": "hosp/emar.csv.gz",
        "icustays": "icu/icustays.csv.gz", "inputevents": "icu/inputevents.csv.gz", "procedureevents": "icu/procedureevents.csv.gz",
        "d_items": "icu/d_items.csv.gz",
    }
    rows = []
    for name, relative in sources.items():
        path = RAW / relative
        if not path.exists():
            raise FileNotFoundError(path)
        connection.execute(f"CREATE OR REPLACE VIEW {name} AS SELECT * FROM read_csv_auto('{qp(path)}', header=true, union_by_name=true, all_varchar=true)")
        rows.append({"source_table": name, "path": str(path), "bytes": path.stat().st_size})
    return pd.DataFrame(rows)


def diagnosis_flags(code_values: list[object], version_values: list[object]) -> dict[str, int]:
    codes = [normalize_code(value) for value in code_values]
    versions = [int(float(value)) if str(value).strip() else 10 for value in version_values]
    pairs = list(zip(codes, versions))
    def any_code(v10: tuple[str, ...], v9: tuple[str, ...]) -> int:
        return int(any(prefix(code, v10 if version == 10 else v9) for code, version in pairs))
    heme = any_code(("C81", "C82", "C83", "C84", "C85", "C86", "C88", "C90", "C91", "C92", "C93", "C94", "C95", "C96"), ("200", "201", "202", "203", "204", "205", "206", "207", "208"))
    any_malignancy = any_code(tuple(f"C{x:02d}" for x in range(0, 81)) + ("C88", "C90", "C91", "C92", "C93", "C94", "C95", "C96"), tuple(str(x) for x in range(140, 209)))
    return {
        "chronic_kidney_disease": any_code(("I120", "I131", "N18", "N19", "Z940", "Z992"), ("403", "404", "585", "586", "V420", "V451", "V56")),
        "chronic_liver_disease": any_code(("B18", "K70", "K71", "K72", "K73", "K74", "K76", "I85", "Z944"), ("070", "456", "570", "571", "572", "573", "V427")),
        "heart_failure": any_code(("I099", "I11", "I13", "I255", "I42", "I43", "I50"), ("39891", "402", "404", "425", "428")),
        "diabetes": any_code(("E10", "E11", "E12", "E13", "E14"), ("250",)),
        "chronic_pulmonary_disease": any_code(("I278", "I279", "J40", "J41", "J42", "J43", "J44", "J45", "J46", "J47", "J60", "J61", "J62", "J63", "J64", "J65", "J66", "J67"), ("4168", "4169", "490", "491", "492", "493", "494", "495", "496", "500", "501", "502", "503", "504", "505")),
        "hematologic_malignancy": heme,
        "solid_malignancy": int(any_malignancy and not heme),
        "solid_organ_transplant": any_code(("Z940", "Z941", "Z942", "Z943", "Z944", "Z948"), ("V420", "V421", "V426", "V427", "V428")),
        "stem_cell_transplant_or_BMT": any_code(("Z9481", "Z9484"), ("V4281", "V4282")),
    }


def blood_bone_flags(code_values: list[object], version_values: list[object]) -> dict[str, int]:
    codes = [normalize_code(value) for value in code_values]
    versions = [int(float(value)) if str(value).strip() else 10 for value in version_values]
    pairs = list(zip(codes, versions))
    def any_code(v10: tuple[str, ...], v9: tuple[str, ...]) -> int:
        return int(any(prefix(code, v10 if version == 10 else v9) for code, version in pairs))
    return {
        "prior_ITP": any_code(("D693", "D6941"), ("28731", "28732")),
        "prior_TTP_TMA": any_code(("M311",), ("4466",)),
        "prior_aplastic_anemia": any_code(("D61",), ("284",)),
        "prior_MDS": any_code(("D46",), ("23872", "23873", "23874", "23875", "23876")),
        "prior_chronic_thrombocytopenia_or_marrow_failure": any_code(("D696", "D7581"), ("2875", "28983")),
    }


def infection_flags(code_values: list[object], version_values: list[object]) -> dict[str, int]:
    codes = [normalize_code(value) for value in code_values]
    versions = [int(float(value)) if str(value).strip() else 10 for value in version_values]
    pairs = list(zip(codes, versions))
    def any_code(v10: tuple[str, ...], v9: tuple[str, ...]) -> int:
        return int(any(prefix(code, v10 if version == 10 else v9) for code, version in pairs))
    febrile_neutropenia = int(any_code(("D70",), ("2880",)) and any_code(("R50",), ("7806",)))
    specific = {
        "dx_sepsis_or_bacteremia": any_code(("A40", "A41", "R652", "R7881"), ("038", "99591", "99592", "7907")),
        "dx_pneumonia_or_lower_respiratory_infection": any_code(("J12", "J13", "J14", "J15", "J16", "J17", "J18", "J69", "J85"), ("480", "481", "482", "483", "484", "485", "486", "507")),
        "dx_urinary_tract_infection": any_code(("N10", "N12", "N30", "N390"), ("590", "595", "5990")),
        "dx_intraabdominal_or_biliary_infection": any_code(("K65", "K75", "K81", "K830"), ("567", "5720", "5750", "5761")),
        "dx_skin_soft_tissue_or_wound_infection": any_code(("L02", "L03", "M86"), ("680", "681", "682", "686", "730")),
        "dx_CNS_infection": any_code(("G00", "G01", "G02", "G03", "G04", "G05", "G06"), ("320", "321", "322", "323", "324")),
        "dx_febrile_neutropenia": febrile_neutropenia,
    }
    any_infection = any_code(("A", "B", "J12", "J13", "J14", "J15", "J16", "J17", "J18", "N10", "N12", "N30", "N39", "K65", "K75", "K81", "K83", "L02", "L03", "M86", "G00", "G01", "G02", "G03", "G04", "G05", "G06"), ("001", "002", "003", "004", "005", "006", "007", "008", "009", "038", "320", "321", "322", "323", "324", "480", "481", "482", "483", "484", "485", "486", "590", "595", "5990", "680", "681", "682", "686"))
    specific["dx_other_infection"] = int(any_infection and not any(specific.values()))
    specific["dx_no_specific_infection_diagnosis"] = int(not any(specific.values()))
    return specific


def service_group(service: object, careunit: object) -> str:
    service_text = norm(service)
    careunit_text = norm(careunit)
    text = f"{service_text} {careunit_text}"
    if re.search(r"BMT|BONE MARROW|HEM|ONC", text):
        return "hematology_oncology"
    if re.search(r"TRANSPLANT", text):
        return "transplant"
    if re.search(r"EMERGENCY|\bED\b|OBSERVATION|ACUTE", careunit_text):
        return "emergency_or_acute"
    if re.search(r"SURG|ORTHO|TRAUMA|CSURG|VSURG|NSURG|TSURG|PACU", service_text):
        return "surgical"
    if re.search(r"MED|MICU|MEDICAL", service_text):
        return "medical"
    if re.search(r"SURG|ORTHO|TRAUMA|PACU", careunit_text):
        return "surgical"
    if re.search(r"MED|MICU|MEDICAL|ICU", careunit_text):
        return "medical"
    return "other"


def culture_site(value: object) -> str:
    text = norm(value)
    if re.search(r"BLOOD", text):
        return "blood"
    if re.search(r"SPUTUM|RESPIRATORY|TRACHE|BRONCH|PLEURAL|LUNG", text):
        return "respiratory"
    if re.search(r"URINE", text):
        return "urine"
    if re.search(r"BILE|ABDOM|PERITONE|ASCIT", text):
        return "abdominal_or_biliary"
    if re.search(r"WOUND|TISSUE|ABSCESS|SKIN", text):
        return "skin_soft_tissue_or_wound"
    if re.search(r"CSF|CEREBROSPINAL", text):
        return "CSF"
    return "other"


def medication_group(value: object) -> str | None:
    text = str(value or "").lower()
    patterns = [
        ("vancomycin", r"(?<![a-z])vancomycin(?![a-z])"), ("linezolid", r"(?<![a-z])linezolid(?![a-z])"),
        ("metronidazole", r"metronidazole|flagyl"), ("aminoglycoside", r"gentamicin|tobramycin|amikacin"),
        ("fluoroquinolone", r"ciprofloxacin|levofloxacin|moxifloxacin"), ("aztreonam", r"aztreonam"),
        ("cefepime", r"cefepime|maxipime"), ("piperacillin_tazobactam", r"zosyn|piperacillin.*tazobactam"),
        ("meropenem", r"meropenem|merrem"), ("ceftazidime", r"ceftazidime|fortaz|tazicef"),
        ("ceftriaxone", r"ceftriaxone"), ("cefazolin", r"cefazolin"), ("ampicillin", r"ampicillin"),
        ("amoxicillin", r"amoxicillin"), ("nafcillin", r"nafcillin"), ("oxacillin", r"oxacillin"),
        ("imipenem", r"imipenem"), ("ertapenem", r"ertapenem"), ("clindamycin", r"clindamycin"),
        ("doxycycline", r"doxycycline"), ("minocycline", r"minocycline"), ("trimethoprim_sulfamethoxazole", r"trimethoprim|sulfamethoxazole|bactrim"),
        ("daptomycin", r"daptomycin"), ("tigecycline", r"tigecycline"),
    ]
    for group, pattern_value in patterns:
        if re.search(pattern_value, text):
            return group
    return None


def format_n_pct(series: pd.Series, denominator: int) -> str:
    count = int(series.fillna(0).eq(1).sum())
    return f"{count:,}/{denominator:,} ({100 * count / denominator:.1f}%)"


def smd_continuous(a: pd.Series, b: pd.Series) -> float:
    x = pd.to_numeric(a, errors="coerce").dropna()
    y = pd.to_numeric(b, errors="coerce").dropna()
    pooled = np.sqrt((x.var(ddof=1) + y.var(ddof=1)) / 2)
    return abs((x.mean() - y.mean()) / pooled) if pooled and np.isfinite(pooled) else np.nan


def smd_binary(a: pd.Series, b: pd.Series) -> float:
    pa = a.fillna(0).astype(float).mean()
    pb = b.fillna(0).astype(float).mean()
    pooled = np.sqrt((pa * (1 - pa) + pb * (1 - pb)) / 2)
    return abs((pa - pb) / pooled) if pooled else 0.0


def main() -> None:
    started = datetime.now()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    master = pd.read_parquet(STEP1 / "05_FOUR_DRUG_FIRST_INITIATOR_MASTER.parquet")
    strict = pd.read_parquet(STEP1 / "02_FOUR_DRUG_STRICT_IV_ADMINISTRATIONS.parquet")
    for column in ["index_time", "baseline_platelet_time", "first_other_study_drug_time"]:
        master[column] = pd.to_datetime(master[column], errors="coerce")
    base = master.loc[master.coinitiation_flag.eq(0) & master.age.ge(18) & master.baseline_platelet.ge(150)].copy()
    observed = base.groupby("index_drug").size().to_dict()
    if observed != EXPECTED:
        raise AssertionError({"expected": EXPECTED, "observed": observed})
    frozen_match = strict.merge(base[["subject_id", "index_drug", "index_time"]], left_on=["subject_id", "study_drug", "charttime"], right_on=["subject_id", "index_drug", "index_time"], how="inner")
    if frozen_match.subject_id.nunique() != len(base):
        raise AssertionError("Frozen Step 1 index was not found in strict administration input")

    connection = duckdb.connect(str(WORK_DB))
    connection.execute("PRAGMA threads=8")
    inventory = create_views(connection)
    registry = base[["subject_id", "hadm_id", "index_drug", "index_time", "age", "baseline_platelet", "baseline_platelet_time"]].copy()
    connection.register("registry_df", registry)
    connection.execute("CREATE OR REPLACE TABLE registry AS SELECT * FROM registry_df")

    demographics = connection.execute("""
      SELECT r.subject_id,r.hadm_id,p.gender AS sex,a.race,a.admittime,a.dischtime,a.deathtime,
        date_diff('minute',try_cast(a.admittime AS TIMESTAMP),r.index_time)/1440.0 AS hospital_day_at_index
      FROM registry r JOIN patients p ON try_cast(p.subject_id AS BIGINT)=r.subject_id
      JOIN admissions a ON try_cast(a.subject_id AS BIGINT)=r.subject_id AND try_cast(a.hadm_id AS BIGINT)=r.hadm_id
    """).fetchdf()
    for column in ["admittime", "dischtime", "deathtime"]:
        demographics[column] = pd.to_datetime(demographics[column], errors="coerce")
    demographics["race_group"] = np.select(
        [demographics.race.str.contains("WHITE", case=False, na=False), demographics.race.str.contains("BLACK|AFRICAN", case=False, na=False), demographics.race.str.contains("ASIAN", case=False, na=False), demographics.race.str.contains("HISPANIC|LATINO", case=False, na=False)],
        ["White", "Black", "Asian", "Hispanic/Latino"], default="Other/Unknown",
    )
    data = base.merge(demographics.drop(columns="race"), on=["subject_id", "hadm_id"], how="left", validate="one_to_one")

    icu = connection.execute("""
      SELECT r.subject_id,max(CASE WHEN try_cast(i.intime AS TIMESTAMP)<=r.index_time AND try_cast(i.outtime AS TIMESTAMP)>=r.index_time THEN 1 ELSE 0 END) AS ICU_status_at_index
      FROM registry r LEFT JOIN icustays i ON try_cast(i.subject_id AS BIGINT)=r.subject_id AND try_cast(i.hadm_id AS BIGINT)=r.hadm_id GROUP BY 1
    """).fetchdf()
    service = connection.execute("""
      WITH x AS (
        SELECT r.subject_id,s.curr_service,try_cast(s.transfertime AS TIMESTAMP) AS transfertime,
          row_number() OVER(PARTITION BY r.subject_id ORDER BY try_cast(s.transfertime AS TIMESTAMP) DESC) rn
        FROM registry r JOIN services s ON try_cast(s.subject_id AS BIGINT)=r.subject_id AND try_cast(s.hadm_id AS BIGINT)=r.hadm_id
        WHERE try_cast(s.transfertime AS TIMESTAMP)<=r.index_time)
      SELECT subject_id,curr_service AS hospital_service_at_index FROM x WHERE rn=1
    """).fetchdf()
    ward = connection.execute("""
      WITH x AS (
        SELECT r.subject_id,t.careunit,try_cast(t.intime AS TIMESTAMP) AS intime,
          row_number() OVER(PARTITION BY r.subject_id ORDER BY try_cast(t.intime AS TIMESTAMP) DESC) rn
        FROM registry r JOIN transfers t ON try_cast(t.subject_id AS BIGINT)=r.subject_id AND try_cast(t.hadm_id AS BIGINT)=r.hadm_id
        WHERE try_cast(t.intime AS TIMESTAMP)<=r.index_time AND coalesce(try_cast(t.outtime AS TIMESTAMP),r.index_time)>=r.index_time)
      SELECT subject_id,careunit AS careunit_at_index FROM x WHERE rn=1
    """).fetchdf()
    data = data.merge(icu, on="subject_id", how="left").merge(service, on="subject_id", how="left").merge(ward, on="subject_id", how="left")
    data["ICU_status_at_index"] = data.ICU_status_at_index.fillna(0).astype(int)
    data["service_group"] = [service_group(a, b) for a, b in zip(data.hospital_service_at_index, data.careunit_at_index)]

    diagnoses = connection.execute("""
      SELECT r.subject_id,r.hadm_id AS index_hadm_id,r.index_time,try_cast(d.hadm_id AS BIGINT) AS diagnosis_hadm_id,
        d.icd_code,d.icd_version,try_cast(a.admittime AS TIMESTAMP) AS diagnosis_admittime,try_cast(a.dischtime AS TIMESTAMP) AS diagnosis_dischtime
      FROM registry r JOIN diagnoses d ON try_cast(d.subject_id AS BIGINT)=r.subject_id
      JOIN admissions a ON try_cast(a.subject_id AS BIGINT)=r.subject_id AND try_cast(a.hadm_id AS BIGINT)=try_cast(d.hadm_id AS BIGINT)
      WHERE try_cast(a.admittime AS TIMESTAMP)<=r.index_time
    """).fetchdf()
    prior_diag = diagnoses.loc[diagnoses.diagnosis_dischtime.lt(diagnoses.index_time)].copy()
    current_diag = diagnoses.loc[diagnoses.diagnosis_hadm_id.eq(diagnoses.index_hadm_id)].copy()
    chronic_rows = []
    blood_rows = []
    infection_rows = []
    for subject_id in data.subject_id:
        history = diagnoses.loc[diagnoses.subject_id.eq(subject_id)]
        previous = prior_diag.loc[prior_diag.subject_id.eq(subject_id)]
        current = current_diag.loc[current_diag.subject_id.eq(subject_id)]
        chronic_rows.append({"subject_id": subject_id, **diagnosis_flags(history.icd_code.tolist(), history.icd_version.tolist())})
        blood_rows.append({"subject_id": subject_id, **blood_bone_flags(previous.icd_code.tolist(), previous.icd_version.tolist())})
        infection_rows.append({"subject_id": subject_id, **infection_flags(current.icd_code.tolist(), current.icd_version.tolist())})
    data = data.merge(pd.DataFrame(chronic_rows), on="subject_id").merge(pd.DataFrame(blood_rows), on="subject_id").merge(pd.DataFrame(infection_rows), on="subject_id")
    blood_reason_columns = ["prior_ITP", "prior_TTP_TMA", "prior_aplastic_anemia", "prior_MDS", "prior_chronic_thrombocytopenia_or_marrow_failure"]
    data["blood_bone_marrow_disease_exclusion"] = data[blood_reason_columns].max(axis=1).astype(int)

    medications = connection.execute("""
      SELECT r.subject_id,e.charttime,e.medication,e.event_txt
      FROM registry r JOIN emar e ON try_cast(e.subject_id AS BIGINT)=r.subject_id
      WHERE try_cast(e.charttime AS TIMESTAMP)>=r.index_time-INTERVAL 14 DAY AND try_cast(e.charttime AS TIMESTAMP)<r.index_time
    """).fetchdf()
    medications["charttime"] = pd.to_datetime(medications.charttime, errors="coerce")
    medications["admin_ok"] = medications.event_txt.map(norm).isin(ALLOWED_ADMIN)
    medications = medications.loc[medications.admin_ok].copy()
    cytotoxic_regex = "|".join(re.escape(value) for value in CYTOTOXIC)
    medications["cytotoxic"] = medications.medication.fillna("").str.contains(cytotoxic_regex, case=False, regex=True)
    medications["unclassified_antineoplastic"] = medications.medication.fillna("").str.contains(r"chemotherapy|antineoplastic|mab\b|nib\b|platin|rubicin|taxel|trexate|cytarab|etopos|irinotec|topotec|vincri|vinbla|melph|busulf|azacit|decitab|fludar|cladrib|bendam|carmust|lomust|thiotepa", case=False, regex=True) & ~medications.cytotoxic
    chemo = medications.groupby("subject_id", as_index=False).agg(recent_cytotoxic_chemotherapy=("cytotoxic", "max"), unclassified_antineoplastic_flag=("unclassified_antineoplastic", "max"))
    data = data.merge(chemo, on="subject_id", how="left")
    data[["recent_cytotoxic_chemotherapy", "unclassified_antineoplastic_flag"]] = data[["recent_cytotoxic_chemotherapy", "unclassified_antineoplastic_flag"]].fillna(0).astype(int)

    blood_input = connection.execute("""
      SELECT r.subject_id,try_cast(i.starttime AS TIMESTAMP) AS event_time,lower(d.label) AS product_label
      FROM registry r JOIN inputevents i ON try_cast(i.subject_id AS BIGINT)=r.subject_id AND try_cast(i.hadm_id AS BIGINT)=r.hadm_id
      JOIN d_items d ON d.itemid=i.itemid
      WHERE try_cast(i.starttime AS TIMESTAMP)>=r.index_time-INTERVAL 24 HOUR AND try_cast(i.starttime AS TIMESTAMP)<r.index_time
        AND try_cast(i.amount AS DOUBLE)>0 AND NOT regexp_matches(lower(coalesce(i.statusdescription,'')),'cancel|rewrite|error')
    """).fetchdf()
    blood_emar = connection.execute("""
      SELECT r.subject_id,try_cast(e.charttime AS TIMESTAMP) AS event_time,lower(e.medication) AS product_label
      FROM registry r JOIN emar e ON try_cast(e.subject_id AS BIGINT)=r.subject_id AND try_cast(e.hadm_id AS BIGINT)=r.hadm_id
      WHERE try_cast(e.charttime AS TIMESTAMP)>=r.index_time-INTERVAL 24 HOUR AND try_cast(e.charttime AS TIMESTAMP)<r.index_time
        AND upper(trim(coalesce(e.event_txt,''))) IN ('ADMINISTERED','DELAYED ADMINISTERED','ADMINISTERED IN OTHER LOCATION')
        AND regexp_matches(lower(coalesce(e.medication,'')),'platelet|red blood|packed red|fresh frozen plasma|cryoprecipitate')
    """).fetchdf()
    blood_events = pd.concat([blood_input, blood_emar], ignore_index=True)
    blood_events["platelet"] = blood_events.product_label.str.contains(r"platelet", case=False, na=False)
    blood_events["rbc"] = blood_events.product_label.str.contains(r"red blood|packed red|rbc", case=False, na=False)
    blood_events["plasma"] = blood_events.product_label.str.contains(r"fresh frozen plasma|\bplasma\b", case=False, na=False) & ~blood_events.product_label.str.contains(r"plasmapheresis", case=False, na=False)
    blood_events["cryo"] = blood_events.product_label.str.contains(r"cryoprecipitate|\bcryo\b", case=False, na=False)
    blood_summary = blood_events.groupby("subject_id", as_index=False).agg(baseline_platelet_transfusion=("platelet", "max"), RBC_transfusion_prior24h=("rbc", "max"), plasma_transfusion_prior24h=("plasma", "max"), cryo_prior24h=("cryo", "max"))
    data = data.merge(blood_summary, on="subject_id", how="left")
    blood_columns = ["baseline_platelet_transfusion", "RBC_transfusion_prior24h", "plasma_transfusion_prior24h", "cryo_prior24h"]
    data[blood_columns] = data[blood_columns].fillna(0).astype(int)

    flow_rows = []
    current = data.copy()
    for stage, exclusion in [
        ("Step1 platelet>=150", None),
        ("blood/bone-marrow disease excluded", "blood_bone_marrow_disease_exclusion"),
        ("recent cytotoxic chemotherapy excluded", "recent_cytotoxic_chemotherapy"),
        ("baseline platelet transfusion excluded", "baseline_platelet_transfusion"),
    ]:
        if exclusion is not None:
            current = current.loc[current[exclusion].eq(0)].copy()
        flow_rows.append({"stage": stage, **{drug: int(current.index_drug.eq(drug).sum()) for drug in DRUGS}})
    final = current.copy()
    flow_rows.append({"stage": "final baseline eligible", **{drug: int(final.index_drug.eq(drug).sum()) for drug in DRUGS}})
    flow = pd.DataFrame(flow_rows)

    registry_final = final[["subject_id", "hadm_id", "index_time"]]
    connection.register("registry_final_df", registry_final)
    connection.execute("CREATE OR REPLACE TABLE registry_final AS SELECT * FROM registry_final_df")

    cultures = connection.execute("""
      SELECT r.subject_id,m.spec_type_desc,m.org_name,coalesce(try_cast(m.charttime AS TIMESTAMP),try_cast(m.chartdate AS TIMESTAMP)) AS culture_time
      FROM registry_final r JOIN micro m ON try_cast(m.subject_id AS BIGINT)=r.subject_id
      WHERE coalesce(try_cast(m.charttime AS TIMESTAMP),try_cast(m.chartdate AS TIMESTAMP))<r.index_time
    """).fetchdf()
    cultures["culture_time"] = pd.to_datetime(cultures.culture_time, errors="coerce")
    culture_rows = []
    site_columns = ["culture_blood", "culture_respiratory", "culture_urine", "culture_abdominal_or_biliary", "culture_skin_soft_tissue_or_wound", "culture_CSF", "culture_other"]
    for row in final[["subject_id", "index_time"]].itertuples(index=False):
        patient = cultures.loc[cultures.subject_id.eq(row.subject_id)]
        baseline = patient.loc[patient.culture_time.ge(row.index_time - pd.Timedelta(hours=24))]
        sites = {culture_site(value) for value in baseline.spec_type_desc}
        record = {"subject_id": row.subject_id}
        for column in site_columns:
            record[column] = int(column.replace("culture_", "") in sites)
        record["culture_no_culture"] = int(len(baseline) == 0)
        record["prior_positive_culture"] = int(patient.org_name.notna().any())
        record["prior_pseudomonas"] = int(patient.org_name.fillna("").str.contains("pseudomonas", case=False).any())
        culture_rows.append(record)
    final = final.merge(pd.DataFrame(culture_rows), on="subject_id")

    lab_rows = connection.execute("""
      SELECT r.subject_id,try_cast(l.charttime AS TIMESTAMP) AS charttime,try_cast(l.valuenum AS DOUBLE) AS valuenum,d.label,
        CASE
          WHEN lower(trim(d.label))='creatinine' THEN 'creatinine'
          WHEN lower(trim(d.label))='urea nitrogen' THEN 'BUN'
          WHEN lower(trim(d.label))='white blood cells' THEN 'WBC'
          WHEN lower(trim(d.label))='hemoglobin' THEN 'hemoglobin'
          WHEN regexp_matches(lower(d.label),'^absolute neutrophil|neutrophils.*absolute') THEN 'ANC'
          WHEN lower(trim(d.label))='albumin' THEN 'albumin'
          WHEN lower(trim(d.label))='bilirubin, total' THEN 'total_bilirubin'
          WHEN lower(trim(d.label))='inr(pt)' THEN 'INR'
          WHEN lower(trim(d.label))='lactate' THEN 'lactate'
          ELSE NULL END AS lab_variable
      FROM registry_final r JOIN labevents l ON try_cast(l.subject_id AS BIGINT)=r.subject_id AND try_cast(l.hadm_id AS BIGINT)=r.hadm_id
      JOIN d_labitems d ON d.itemid=l.itemid
      WHERE try_cast(l.charttime AS TIMESTAMP)>=r.index_time-INTERVAL 24 HOUR AND try_cast(l.charttime AS TIMESTAMP)<r.index_time
        AND try_cast(l.valuenum AS DOUBLE) IS NOT NULL AND lower(trim(coalesce(d.fluid,'')))='blood'
    """).fetchdf()
    lab_rows = lab_rows.loc[lab_rows.lab_variable.notna()].copy()
    lab_rows["charttime"] = pd.to_datetime(lab_rows.charttime, errors="coerce")
    latest = lab_rows.loc[lab_rows.lab_variable.ne("lactate")].sort_values("charttime").drop_duplicates(["subject_id", "lab_variable"], keep="last")
    lactate = lab_rows.loc[lab_rows.lab_variable.eq("lactate")].groupby("subject_id", as_index=False).valuenum.max().assign(lab_variable="lactate")
    lab_long = pd.concat([latest[["subject_id", "lab_variable", "valuenum"]], lactate[["subject_id", "lab_variable", "valuenum"]]], ignore_index=True)
    lab_wide = lab_long.pivot(index="subject_id", columns="lab_variable", values="valuenum").reset_index()
    final = final.merge(lab_wide, on="subject_id", how="left")
    final["neutropenia"] = np.where(final.ANC.notna(), final.ANC.lt(1.5).astype(int), np.nan)
    final["severe_neutropenia"] = np.where(final.ANC.notna(), final.ANC.lt(0.5).astype(int), np.nan)

    support = connection.execute("""
      WITH events AS (
        SELECT r.subject_id,try_cast(i.starttime AS TIMESTAMP) starttime,coalesce(try_cast(i.endtime AS TIMESTAMP),try_cast(i.starttime AS TIMESTAMP)) endtime,lower(d.label) item_label
        FROM registry_final r JOIN inputevents i ON try_cast(i.subject_id AS BIGINT)=r.subject_id AND try_cast(i.hadm_id AS BIGINT)=r.hadm_id JOIN d_items d ON d.itemid=i.itemid
        WHERE try_cast(i.starttime AS TIMESTAMP)<r.index_time AND coalesce(try_cast(i.endtime AS TIMESTAMP),try_cast(i.starttime AS TIMESTAMP))>=r.index_time-INTERVAL 24 HOUR
          AND NOT regexp_matches(lower(coalesce(i.statusdescription,'')),'cancel|rewrite|error')
        UNION ALL
        SELECT r.subject_id,try_cast(p.starttime AS TIMESTAMP),coalesce(try_cast(p.endtime AS TIMESTAMP),try_cast(p.starttime AS TIMESTAMP)),lower(d.label)
        FROM registry_final r JOIN procedureevents p ON try_cast(p.subject_id AS BIGINT)=r.subject_id AND try_cast(p.hadm_id AS BIGINT)=r.hadm_id JOIN d_items d ON d.itemid=p.itemid
        WHERE try_cast(p.starttime AS TIMESTAMP)<r.index_time AND coalesce(try_cast(p.endtime AS TIMESTAMP),try_cast(p.starttime AS TIMESTAMP))>=r.index_time-INTERVAL 24 HOUR
          AND NOT regexp_matches(lower(coalesce(p.statusdescription,'')),'cancel|rewrite|error'))
      SELECT subject_id,
        max(CASE WHEN regexp_matches(item_label,'norepinephrine|epinephrine|phenylephrine|vasopressin|dopamine|dobutamine') THEN 1 ELSE 0 END) vasopressor_prior24h,
        max(CASE WHEN regexp_matches(item_label,'invasive ventilation|mechanical ventilation|ventilator|intubat') THEN 1 ELSE 0 END) invasive_mechanical_ventilation_prior24h,
        max(CASE WHEN regexp_matches(item_label,'dialysis|crrt|cvvh|renal replacement|hemodialysis') THEN 1 ELSE 0 END) RRT_prior24h
      FROM events GROUP BY 1
    """).fetchdf()
    final = final.merge(support, on="subject_id", how="left")
    support_columns = ["vasopressor_prior24h", "invasive_mechanical_ventilation_prior24h", "RRT_prior24h"]
    final[support_columns] = final[support_columns].fillna(0).astype(int)

    prior24_meds = medications.merge(final[["subject_id", "index_time", "index_drug"]], on="subject_id", how="inner")
    prior24_meds = prior24_meds.loc[prior24_meds.charttime.ge(prior24_meds.index_time - pd.Timedelta(hours=24))]
    prior24_meds["medication_group"] = prior24_meds.medication.map(medication_group)
    med_rows = []
    for row in final[["subject_id", "index_drug"]].itertuples(index=False):
        patient = prior24_meds.loc[prior24_meds.subject_id.eq(row.subject_id)]
        groups = set(patient.medication_group.dropna())
        raw_text = " | ".join(patient.medication.fillna("").astype(str)).lower()
        med_rows.append({
            "subject_id": row.subject_id,
            "vancomycin_prior24h": int("vancomycin" in groups), "linezolid_prior24h": int("linezolid" in groups),
            "metronidazole_prior24h": int("metronidazole" in groups), "aminoglycoside_prior24h": int("aminoglycoside" in groups),
            "fluoroquinolone_prior24h": int("fluoroquinolone" in groups), "aztreonam_prior24h": int("aztreonam" in groups),
            "heparin_or_LMWH_prior24h": int(bool(re.search(r"(?<![a-z])heparin(?![a-z])|enoxaparin|dalteparin", raw_text))),
            "other_systemic_antibiotic_count_prior24h": len({group for group in groups if group != row.index_drug}),
        })
    final = final.merge(pd.DataFrame(med_rows), on="subject_id")

    platelet_rows = connection.execute("""
      SELECT r.subject_id,try_cast(l.labevent_id AS BIGINT) labevent_id,l.specimen_id,try_cast(l.charttime AS TIMESTAMP) charttime,try_cast(l.valuenum AS DOUBLE) platelet_value
      FROM registry_final r JOIN labevents l ON try_cast(l.subject_id AS BIGINT)=r.subject_id AND try_cast(l.hadm_id AS BIGINT)=r.hadm_id
      JOIN d_labitems d ON d.itemid=l.itemid
      WHERE lower(trim(d.label))='platelet count' AND lower(trim(coalesce(d.fluid,'')))='blood'
        AND try_cast(l.valuenum AS DOUBLE) BETWEEN 1 AND 2000
        AND try_cast(l.charttime AS TIMESTAMP)>r.index_time AND try_cast(l.charttime AS TIMESTAMP)<=r.index_time+INTERVAL 168 HOUR
    """).fetchdf()
    platelet_rows["charttime"] = pd.to_datetime(platelet_rows.charttime, errors="coerce")
    platelet_rows["specimen_key"] = platelet_rows.specimen_id.fillna(platelet_rows.labevent_id.astype(str))
    platelet_rows = platelet_rows.sort_values("labevent_id").drop_duplicates(["subject_id", "specimen_key", "charttime"], keep="last")
    monitoring_rows = []
    event_long = []
    platelet_groups = {subject_id: group.sort_values("charttime") for subject_id, group in platelet_rows.groupby("subject_id", sort=False)}
    for row in final.itertuples(index=False):
        candidate_ends = [row.index_time + pd.Timedelta(hours=168)]
        if pd.notna(row.dischtime): candidate_ends.append(row.dischtime)
        if pd.notna(row.deathtime): candidate_ends.append(row.deathtime)
        follow_end = min(candidate_ends)
        observed_hours = max(0.0, (follow_end - row.index_time).total_seconds() / 3600)
        patient = platelet_groups.get(row.subject_id, platelet_rows.iloc[0:0]).copy()
        patient = patient.loc[patient.charttime.le(follow_end)]
        patient["hours"] = (patient.charttime - row.index_time).dt.total_seconds() / 3600
        counts = {
            "platelet_test_n_0_24h": int(patient.hours.le(24).sum()),
            "platelet_test_n_24_48h": int((patient.hours.gt(24) & patient.hours.le(48)).sum()),
            "platelet_test_n_48_72h": int((patient.hours.gt(48) & patient.hours.le(72)).sum()),
            "platelet_test_n_72_168h": int((patient.hours.gt(72) & patient.hours.le(168)).sum()),
            "platelet_test_n_0_168h": len(patient),
        }
        main_window = patient.loc[patient.hours.gt(24)]
        any_window = patient
        event_main = int(main_window.platelet_value.lt(100).any())
        event_lt100 = int(any_window.platelet_value.lt(100).any())
        event_strict = int((any_window.platelet_value.lt(100) & ((row.baseline_platelet - any_window.platelet_value) / row.baseline_platelet).ge(0.5)).any())
        event_severe = int(any_window.platelet_value.lt(50).any())
        monitoring_rows.append({
            "subject_id": row.subject_id, **counts,
            "any_platelet_24_48h": int(counts["platelet_test_n_24_48h"] > 0), "any_platelet_48_72h": int(counts["platelet_test_n_48_72h"] > 0),
            "any_platelet_72_168h": int(counts["platelet_test_n_72_168h"] > 0),
            "time_to_first_postindex_platelet": float(patient.hours.min()) if len(patient) else np.nan,
            "observed_inpatient_hours": observed_hours,
            "platelet_tests_per_24_observed_hours": len(patient) / (observed_hours / 24) if observed_hours > 0 else np.nan,
            "evaluable_main_gt24_168": int(len(main_window) > 0), "event_platelet_lt100_gt24_168": event_main,
            "evaluable_0_168": int(len(any_window) > 0), "event_platelet_lt100_0_168": event_lt100,
            "event_lt100_and_decline50_0_168": event_strict, "event_platelet_lt50_0_168": event_severe,
        })
        if len(patient):
            patient = patient.assign(index_drug=row.index_drug)
            event_long.append(patient[["subject_id", "index_drug", "charttime", "hours", "platelet_value"]])
    final = final.merge(pd.DataFrame(monitoring_rows), on="subject_id")
    final.to_parquet(OUTPUT / "STEP2_FINAL_BASELINE_ELIGIBLE.parquet", index=False)
    if event_long:
        pd.concat(event_long, ignore_index=True).to_parquet(OUTPUT / "STEP2_PLATELET_FOLLOWUP_EVENTS.parquet", index=False)

    flow.to_csv(OUTPUT / "_STEP2_BASELINE_ELIGIBILITY_FLOW.csv", index=False, encoding="utf-8-sig")
    reason_rows = []
    for drug in DRUGS:
        subset = data.loc[data.index_drug.eq(drug)]
        for reason in blood_reason_columns + ["recent_cytotoxic_chemotherapy", "unclassified_antineoplastic_flag", "baseline_platelet_transfusion"]:
            reason_rows.append({"index_drug": drug, "reason": reason, "patient_n": int(subset[reason].eq(1).sum())})
    pd.DataFrame(reason_rows).to_csv(OUTPUT / "_STEP2_EXCLUSION_REASON_COUNTS.csv", index=False, encoding="utf-8-sig")

    continuous = ["age", "hospital_day_at_index", "baseline_platelet", "creatinine", "BUN", "WBC", "hemoglobin", "ANC", "albumin", "total_bilirubin", "INR", "lactate", "other_systemic_antibiotic_count_prior24h"]
    categorical = [
        "sex", "race_group", "ICU_status_at_index", "service_group", "hospital_service_at_index", "careunit_at_index", "culture_blood", "culture_respiratory", "culture_urine", "culture_abdominal_or_biliary", "culture_skin_soft_tissue_or_wound", "culture_CSF", "culture_other", "culture_no_culture", "prior_positive_culture", "prior_pseudomonas",
        "dx_sepsis_or_bacteremia", "dx_pneumonia_or_lower_respiratory_infection", "dx_urinary_tract_infection", "dx_intraabdominal_or_biliary_infection", "dx_skin_soft_tissue_or_wound_infection", "dx_CNS_infection", "dx_febrile_neutropenia", "dx_other_infection", "dx_no_specific_infection_diagnosis",
        "vasopressor_prior24h", "invasive_mechanical_ventilation_prior24h", "RRT_prior24h", "hematologic_malignancy", "solid_malignancy", "neutropenia", "severe_neutropenia", "stem_cell_transplant_or_BMT", "solid_organ_transplant", "chronic_liver_disease", "chronic_kidney_disease", "heart_failure", "diabetes", "chronic_pulmonary_disease",
        "RBC_transfusion_prior24h", "plasma_transfusion_prior24h", "cryo_prior24h", "vancomycin_prior24h", "linezolid_prior24h", "metronidazole_prior24h", "aminoglycoside_prior24h", "fluoroquinolone_prior24h", "aztreonam_prior24h", "heparin_or_LMWH_prior24h",
    ]
    compare_rows = []
    for variable in continuous:
        row = {"section": "Continuous", "variable": variable, "level": "median (IQR)"}
        for drug in DRUGS:
            values = pd.to_numeric(final.loc[final.index_drug.eq(drug), variable], errors="coerce").dropna()
            row[drug] = f"{values.median():.2f} ({values.quantile(.25):.2f}, {values.quantile(.75):.2f}); n={len(values):,}" if len(values) else "missing"
        compare_rows.append(row)
    for variable in categorical:
        if variable in ["sex", "race_group", "service_group", "hospital_service_at_index", "careunit_at_index"]:
            levels = sorted(final[variable].dropna().unique().tolist())
            for level in levels:
                row = {"section": "Categorical", "variable": variable, "level": str(level)}
                for drug in DRUGS:
                    subset = final.loc[final.index_drug.eq(drug)]
                    row[drug] = f"{int(subset[variable].eq(level).sum()):,}/{len(subset):,} ({100 * subset[variable].eq(level).mean():.1f}%)"
                compare_rows.append(row)
        else:
            row = {"section": "Categorical", "variable": variable, "level": "Yes"}
            for drug in DRUGS:
                subset = final.loc[final.index_drug.eq(drug)]
                denominator = int(subset[variable].notna().sum())
                row[drug] = format_n_pct(subset.loc[subset[variable].notna(), variable], denominator) if denominator else "missing"
            compare_rows.append(row)
    pd.DataFrame(compare_rows).to_csv(OUTPUT / "_TABLE_STEP2_CLINICAL_COMPARABILITY.csv", index=False, encoding="utf-8-sig")

    smd_rows = []
    reference = final.loc[final.index_drug.eq("cefepime")]
    for control in DRUGS[1:]:
        comparison = final.loc[final.index_drug.eq(control)]
        for variable in continuous:
            smd_rows.append({"control_drug": control, "variable": variable, "level": "continuous", "absolute_SMD": smd_continuous(reference[variable], comparison[variable])})
            smd_rows.append({"control_drug": control, "variable": f"{variable}_missing", "level": "missing", "absolute_SMD": smd_binary(reference[variable].isna(), comparison[variable].isna())})
        for variable in categorical:
            if variable in ["sex", "race_group", "service_group", "hospital_service_at_index", "careunit_at_index"]:
                for level in sorted(final[variable].dropna().unique()):
                    smd_rows.append({"control_drug": control, "variable": variable, "level": str(level), "absolute_SMD": smd_binary(reference[variable].eq(level), comparison[variable].eq(level))})
            else:
                smd_rows.append({"control_drug": control, "variable": variable, "level": "Yes", "absolute_SMD": smd_binary(reference[variable], comparison[variable])})
    smd = pd.DataFrame(smd_rows).sort_values(["control_drug", "absolute_SMD"], ascending=[True, False])
    smd.to_csv(OUTPUT / "_TABLE_STEP2_UNADJUSTED_SMD.csv", index=False, encoding="utf-8-sig")

    monitoring_summary = []
    for drug in DRUGS:
        subset = final.loc[final.index_drug.eq(drug)]
        for variable in ["platelet_test_n_0_24h", "platelet_test_n_24_48h", "platelet_test_n_48_72h", "platelet_test_n_72_168h", "platelet_test_n_0_168h", "time_to_first_postindex_platelet", "observed_inpatient_hours", "platelet_tests_per_24_observed_hours"]:
            values = pd.to_numeric(subset[variable], errors="coerce").dropna()
            monitoring_summary.append({"index_drug": drug, "variable": variable, "N": len(subset), "nonmissing_n": len(values), "median": values.median(), "Q1": values.quantile(.25), "Q3": values.quantile(.75), "mean": values.mean()})
        for variable in ["any_platelet_24_48h", "any_platelet_48_72h", "any_platelet_72_168h"]:
            monitoring_summary.append({"index_drug": drug, "variable": variable, "N": len(subset), "nonmissing_n": len(subset), "count_n": int(subset[variable].sum()), "pct": 100 * subset[variable].mean()})
    pd.DataFrame(monitoring_summary).to_csv(OUTPUT / "_TABLE_STEP2_PLATELET_MONITORING.csv", index=False, encoding="utf-8-sig")

    event_rows = []
    event_specs = [
        ("platelet <100 after >24h to 168h", "evaluable_main_gt24_168", "event_platelet_lt100_gt24_168"),
        ("platelet <100 within 0-168h", "evaluable_0_168", "event_platelet_lt100_0_168"),
        ("platelet <100 plus >=50% decline within 0-168h", "evaluable_0_168", "event_lt100_and_decline50_0_168"),
        ("platelet <50 within 0-168h", "evaluable_0_168", "event_platelet_lt50_0_168"),
    ]
    for drug in DRUGS:
        subset = final.loc[final.index_drug.eq(drug)]
        for outcome, eligible_column, event_column in event_specs:
            eligible = subset.loc[subset[eligible_column].eq(1)]
            events = int(eligible[event_column].sum())
            event_rows.append({"index_drug": drug, "outcome": outcome, "evaluable_n": len(eligible), "event_n": events, "crude_percentage": 100 * events / len(eligible) if len(eligible) else np.nan})
    event_summary = pd.DataFrame(event_rows)
    event_summary.to_csv(OUTPUT / "_TABLE_STEP2_EVENT_FEASIBILITY.csv", index=False, encoding="utf-8-sig")

    missing_rows = []
    for variable in continuous + categorical + ["hospital_service_at_index", "careunit_at_index"]:
        for drug in DRUGS:
            subset = final.loc[final.index_drug.eq(drug)]
            missing_rows.append({"index_drug": drug, "variable": variable, "N": len(subset), "missing_n": int(subset[variable].isna().sum()), "missing_pct": 100 * subset[variable].isna().mean()})
    pd.DataFrame(missing_rows).to_csv(OUTPUT / "_TABLE_STEP2_MISSINGNESS.csv", index=False, encoding="utf-8-sig")

    colors = {"cefepime": "#2F5597", "piperacillin_tazobactam": "#70AD47", "meropenem": "#ED7D31", "ceftazidime": "#A5A5A5"}
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    binary_figure = ["ICU_status_at_index", "hematologic_malignancy", "neutropenia", "vasopressor_prior24h", "invasive_mechanical_ventilation_prior24h", "RRT_prior24h"]
    x = np.arange(len(binary_figure)); width = 0.19
    for index, drug in enumerate(DRUGS):
        subset = final.loc[final.index_drug.eq(drug)]
        values = [100 * subset[var].mean(skipna=True) for var in binary_figure]
        axes[0, 0].bar(x + (index - 1.5) * width, values, width, label=drug, color=colors[drug])
    axes[0, 0].set_xticks(x, ["ICU", "Heme malig.", "Neutropenia", "Vasopressor", "Ventilation", "RRT"], rotation=35, ha="right")
    axes[0, 0].set_ylabel("Patients (%)"); axes[0, 0].set_title("Baseline clinical context")
    creatinine = [pd.to_numeric(final.loc[final.index_drug.eq(drug), "creatinine"], errors="coerce").dropna() for drug in DRUGS]
    creatinine_median = [values.median() for values in creatinine]
    creatinine_lower = [median - values.quantile(.25) for median, values in zip(creatinine_median, creatinine)]
    creatinine_upper = [values.quantile(.75) - median for median, values in zip(creatinine_median, creatinine)]
    axes[0, 1].bar(DRUGS, creatinine_median, color=[colors[drug] for drug in DRUGS])
    axes[0, 1].errorbar(DRUGS, creatinine_median, yerr=[creatinine_lower, creatinine_upper], fmt="none", ecolor="black", capsize=4)
    axes[0, 1].tick_params(axis="x", rotation=35); axes[0, 1].set_ylabel("Creatinine (mg/dL), median [IQR]"); axes[0, 1].set_title("Baseline renal function")
    service_levels = ["medical", "surgical", "hematology_oncology", "transplant", "emergency_or_acute", "other"]
    bottom = np.zeros(len(DRUGS))
    for level in service_levels:
        values = [100 * final.loc[final.index_drug.eq(drug), "service_group"].eq(level).mean() for drug in DRUGS]
        axes[1, 0].bar(DRUGS, values, bottom=bottom, label=level)
        bottom += np.array(values)
    axes[1, 0].tick_params(axis="x", rotation=35); axes[1, 0].set_ylabel("Patients (%)"); axes[1, 0].set_title("Service group")
    culture_vars = ["culture_blood", "culture_respiratory", "culture_urine", "culture_abdominal_or_biliary", "culture_no_culture"]
    culture_labels = ["Blood", "Respiratory", "Urine", "Abdominal/biliary", "No culture"]
    x2 = np.arange(len(culture_vars))
    for index, drug in enumerate(DRUGS):
        subset = final.loc[final.index_drug.eq(drug)]
        values = [100 * subset[var].mean() for var in culture_vars]
        axes[1, 1].bar(x2 + (index - 1.5) * width, values, width, color=colors[drug])
    axes[1, 1].set_xticks(x2, culture_labels, rotation=35, ha="right"); axes[1, 1].set_ylabel("Patients (%)"); axes[1, 1].set_title("Culture sites in prior 24 h")
    handles, labels = axes[0, 0].get_legend_handles_labels(); fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .92)); fig.savefig(OUTPUT / "Figure_STEP2_four_drug_clinical_context.png", dpi=300, bbox_inches="tight"); fig.savefig(OUTPUT / "Figure_STEP2_four_drug_clinical_context.pdf", bbox_inches="tight"); plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.8))
    window_vars = ["any_platelet_24_48h", "any_platelet_48_72h", "any_platelet_72_168h"]
    x = np.arange(len(window_vars))
    for index, drug in enumerate(DRUGS):
        subset = final.loc[final.index_drug.eq(drug)]
        axes[0].bar(x + (index - 1.5) * width, [100 * subset[var].mean() for var in window_vars], width, color=colors[drug], label=drug)
    axes[0].set_xticks(x, ["24-48 h", "48-72 h", "72-168 h"]); axes[0].set_ylabel("Any platelet test (%)"); axes[0].set_title("Monitoring availability")
    box_data = [final.loc[final.index_drug.eq(drug), "platelet_test_n_0_168h"] for drug in DRUGS]
    axes[1].boxplot(box_data, labels=DRUGS, showfliers=False); axes[1].tick_params(axis="x", rotation=35); axes[1].set_ylabel("Tests in 0-168 h"); axes[1].set_title("Seven-day test distribution")
    medians = [final.loc[final.index_drug.eq(drug), "platelet_tests_per_24_observed_hours"].median() for drug in DRUGS]
    axes[2].bar(DRUGS, medians, color=[colors[drug] for drug in DRUGS]); axes[2].tick_params(axis="x", rotation=35); axes[2].set_ylabel("Median tests per 24 observed h"); axes[2].set_title("Observation-adjusted testing")
    handles, labels = axes[0].get_legend_handles_labels(); fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .9)); fig.savefig(OUTPUT / "Figure_STEP2_platelet_monitoring.png", dpi=300, bbox_inches="tight"); fig.savefig(OUTPUT / "Figure_STEP2_platelet_monitoring.pdf", bbox_inches="tight"); plt.close(fig)

    inventory.to_csv(OUTPUT / "SOURCE_INVENTORY_STEP2.csv", index=False, encoding="utf-8-sig")
    variable_dictionary = pd.DataFrame([{"variable": column, "role": "monitoring/outcome" if column.startswith(("platelet_test", "any_platelet", "event_", "evaluable_", "time_to_first", "observed_inpatient")) else "baseline/descriptive", "source_or_rule": "See AUDIT_METHODS_STEP2.md"} for column in final.columns])
    variable_dictionary.to_csv(OUTPUT / "STEP2_VARIABLE_DICTIONARY.csv", index=False, encoding="utf-8-sig")
    log = {"started_at": started.isoformat(), "finished_at": datetime.now().isoformat(), "step1_start_n": len(base), "final_eligible_n": len(final), "strict_input_record_n": len(strict), "python": sys.version, "pandas": pd.__version__, "duckdb": duckdb.__version__, "platform": platform.platform()}
    (OUTPUT / "EXECUTION_LOG_STEP2.json").write_text(json.dumps(log, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(log, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
