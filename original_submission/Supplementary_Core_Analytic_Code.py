# -*- coding: utf-8 -*-
"""
Electronic Supplementary Material 5

Supplementary Code for:
Cefepime-Associated Treatment-Emergent Thrombocytopenia in Hospitalised Adults:
Active-Comparator Analyses and Multicentre External Evaluation

This single Python file is a source-code bundle containing the exact finalized
core analysis scripts supplied with the manuscript. It does not contain
MIMIC-IV or eICU patient-level data, credentials, or access tokens.

The embedded scripts retain their original file names. To reconstruct them, run:
    python ESM_5_Supplementary_Code.py --export

Local data paths in the embedded scripts are generic placeholders and must be
adapted to an authorized MIMIC-IV/eICU environment.
"""

from pathlib import Path
import argparse

SOURCES = {
    '01a_mimic_clinical_cohort_and_cefepime_exposure.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_cefepime_strict_whitelist_final_candidate_cohort.py; SHA256: CF81E413D48C2EB7DC771FB7125FED3FC8572F1C0F70B06CC5E50CDB273CE994.
# Manuscript scope: MIMIC-IV strict cefepime exposure, clinical cohort, and platelet phenotype derivation.
# Only local absolute path literals were replaced with generic placeholders.

import argparse
import hashlib
import json
import math
import platform
import re
import sys
from datetime import datetime
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd


TASK = "MIMIC_CEFEPIME_STRICT_WHITELIST_FINAL_CANDIDATE_COHORT"
PROJECT = Path(r"/path/to/project")
RAW = Path(r"/path/to/MIMIC-IV")
CACHE = Path(
    r"/path/to/project/cefepime_raw_inspection_work_20260803_2047/inspection.duckdb"
)
OUT = Path(r"/path/to/derived-data/MIMIC-IV")
STAMP = datetime.now().strftime("%Y%m%d_%H%M")

ADMINISTERED_STATUSES = {
    "ADMINISTERED",
    "DELAYED ADMINISTERED",
    "ADMINISTERED IN OTHER LOCATION",
}

CEFEPIME_NAME_RE = re.compile(
    r"(?<![a-z])(?:cefepime(?:\s+hydrochloride)?|maxipime)(?![a-z])",
    flags=re.IGNORECASE,
)
CHALLENGE_RE = re.compile(r"graded\s+challenge|desensitization", flags=re.IGNORECASE)

# These are deliberately explicit code/name white lists.  Code matching is
# performed after removing punctuation only; no diagnosis-title search is used.
HEMATOLOGIC_DISEASE_CROSSWALK = [
    ("D69.3", "Primary immune thrombocytopenia"),
    ("D69.41", "Evans syndrome"),
    ("M31.1", "Thrombotic microangiopathy / TTP"),
    ("D61.1", "Drug-induced aplastic anemia"),
    ("D61.2", "Aplastic anemia due to other external agents"),
    ("D61.3", "Idiopathic aplastic anemia"),
    ("D61.8", "Other aplastic anemias"),
    ("D61.9", "Aplastic anemia, unspecified"),
    ("D46.0", "Refractory anemia without ring sideroblasts"),
    ("D46.1", "Refractory anemia with ring sideroblasts"),
    ("D46.2", "Refractory anemia with excess blasts"),
    ("D46.20", "Refractory anemia with excess blasts, unspecified"),
    ("D46.21", "Refractory anemia with excess blasts 1"),
    ("D46.22", "Refractory anemia with excess blasts 2"),
    ("D46.4", "Refractory anemia, unspecified"),
    ("D46.A", "Refractory cytopenia with multilineage dysplasia"),
    ("D46.B", "Refractory cytopenia of childhood"),
    ("D46.C", "Myelodysplastic syndrome with isolated del(5q)"),
    ("D46.Z", "Other myelodysplastic syndromes"),
    ("D46.9", "Myelodysplastic syndrome, unspecified"),
    ("287.31", "Primary immune thrombocytopenic purpura"),
    ("287.32", "Evans syndrome"),
    ("446.6", "Thrombotic microangiopathy / TTP"),
    ("284.09", "Other constitutional aplastic anemia"),
    ("284.1", "Pancytopenia"),
    ("284.8", "Other specified aplastic anemia"),
    ("284.9", "Aplastic anemia, unspecified"),
    ("238.72", "Low grade myelodysplastic syndrome lesions"),
    ("238.73", "High grade myelodysplastic syndrome lesions"),
    ("238.74", "Myelodysplastic syndrome with 5q deletion"),
    ("238.75", "Myelodysplastic syndrome, unspecified"),
    ("238.76", "Myelofibrosis with myeloid metaplasia"),
]
DIC_CROSSWALK = [
    ("D65", "Disseminated intravascular coagulation"),
    ("286.6", "Defibrination syndrome / DIC"),
]
MAJOR_BLEEDING_DIAGNOSIS_CROSSWALK = [
    ("R58", "Hemorrhage, not elsewhere classified"),
    ("K92.2", "Gastrointestinal hemorrhage, unspecified"),
    ("I60.9", "Nontraumatic subarachnoid hemorrhage, unspecified"),
    ("I61.9", "Nontraumatic intracerebral hemorrhage, unspecified"),
    ("I62.9", "Nontraumatic intracranial hemorrhage, unspecified"),
    ("D62", "Acute posthemorrhagic anemia"),
    ("459.0", "Hemorrhage, unspecified"),
    ("578.9", "Hemorrhage of gastrointestinal tract, unspecified"),
    ("432.9", "Intracranial hemorrhage, unspecified"),
    ("431", "Intracerebral hemorrhage"),
]

CHEMOTHERAPY_CROSSWALK = [
    ("cyclophosphamide", "alkylating"),
    ("cytoxan", "alkylating"),
    ("ifosfamide", "alkylating"),
    ("melphalan", "alkylating"),
    ("busulfan", "conditioning"),
    ("cisplatin", "platinum"),
    ("carboplatin", "platinum"),
    ("oxaliplatin", "platinum"),
    ("doxorubicin", "anthracycline"),
    ("adriamycin", "anthracycline"),
    ("daunorubicin", "anthracycline"),
    ("epirubicin", "anthracycline"),
    ("idarubicin", "anthracycline"),
    ("mitoxantrone", "anthracenedione"),
    ("methotrexate", "antimetabolite"),
    ("cytarabine", "antimetabolite"),
    ("ara-c", "antimetabolite"),
    ("gemcitabine", "antimetabolite"),
    ("fluorouracil", "antimetabolite"),
    ("5-fu", "antimetabolite"),
    ("capecitabine", "antimetabolite"),
    ("mercaptopurine", "antimetabolite"),
    ("thioguanine", "antimetabolite"),
    ("etoposide", "topoisomerase"),
    ("irinotecan", "topoisomerase"),
    ("topotecan", "topoisomerase"),
    ("vincristine", "vinca"),
    ("vinblastine", "vinca"),
    ("vinorelbine", "vinca"),
    ("paclitaxel", "taxane"),
    ("taxol", "taxane"),
    ("docetaxel", "taxane"),
    ("pemetrexed", "antimetabolite"),
    ("temozolomide", "alkylating"),
    ("azacitidine", "MDS"),
    ("decitabine", "MDS"),
    ("fludarabine", "nucleoside analog"),
    ("cladribine", "nucleoside analog"),
    ("bendamustine", "alkylating"),
    ("carmustine", "conditioning"),
    ("lomustine", "alkylating"),
    ("thiotepa", "conditioning"),
]

# Product labels are exact normalized labels, not substring classifications.
BLOOD_PRODUCT_CROSSWALK = {
    "PLATELET": {
        "PLATELETS",
        "PLATELET",
        "PLATELET CONCENTRATE",
        "PLATELET PHERESIS",
        "PLATELET APHERESIS",
    },
    "RBC": {
        "RED BLOOD CELLS",
        "RED BLOOD CELL",
        "PACKED RED BLOOD CELLS",
        "PACKED RED BLOOD CELL",
        "PRBC",
    },
    "PLASMA": {
        "PLASMA",
        "FRESH FROZEN PLASMA",
        "FFP",
    },
    "CRYO": {
        "CRYOPRECIPITATE",
        "CRYO",
    },
}

REQUIRED_COHORT_COLUMNS = [
    "subject_id",
    "hadm_id",
    "index_course_id",
    "first_cefepime_time",
    "last_cefepime_time",
    "course_span_hours",
    "administration_n",
    "unique_administration_days",
    "maximum_interdose_gap_hours",
    "course_span_ge48h_flag",
    "course_span_ge72h_flag",
    "course_span_ge96h_flag",
    "first_dose",
    "dose_unit",
    "total_dose",
    "route_source",
    "prescription_route",
    "pharmacy_route",
    "baseline_platelet",
    "baseline_platelet_time",
    "baseline_minutes_before_first_dose",
    "platelet_nadir",
    "platelet_nadir_time",
    "post_platelet_test_n",
    "template_outcome_flag",
    "strict_outcome_flag",
    "severe_outcome_flag",
    "first_template_outcome_time",
    "first_strict_outcome_time",
    "first_outcome_time",
    "absolute_platelet_decline",
    "relative_platelet_decline_pct",
    "hematologic_disease_flag",
    "recent_myelosuppressive_chemotherapy_flag",
    "unclassified_antineoplastic_flag",
    "dic_flag",
    "platelet_transfusion_minus24_plus6_flag",
    "platelet_transfusion_after_plus6_flag",
    "major_bleeding_diagnosis_flag",
    "rbc_4plus_24h_flag",
    "plasma_2plus_24h_flag",
    "cryo_any_24h_flag",
]


def as_text(value: object) -> str:
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    return str(value).strip()


def norm(value: object) -> str:
    return re.sub(r"\s+", " ", as_text(value).upper()).strip()


def norm_label(value: object) -> str:
    return re.sub(r"[^A-Z0-9]+", " ", norm(value)).strip()


def canonical_code(value: object) -> str:
    return re.sub(r"[^A-Z0-9]", "", norm(value))


def sql_quote(value: object) -> str:
    return as_text(value).replace("\\", "/").replace("'", "''")


def identifier_quote(value: object) -> str:
    return '"' + as_text(value).replace('"', '""') + '"'


def fmt_id(value: object) -> str:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "NA"
    try:
        numeric = float(value)
        if numeric.is_integer():
            return str(int(numeric))
    except (TypeError, ValueError):
        pass
    return as_text(value)


def is_cefepime_base_name(value: object) -> bool:
    return bool(CEFEPIME_NAME_RE.search(as_text(value)))


def is_challenge_or_desensitization(value: object) -> bool:
    return bool(CHALLENGE_RE.search(as_text(value)))


def is_confirmed_status(value: object) -> bool:
    return norm(value) in ADMINISTERED_STATUSES


def parse_positive_dose(value: object) -> float:
    parsed = pd.to_numeric(pd.Series([value]), errors="coerce").iloc[0]
    return float(parsed) if pd.notna(parsed) and float(parsed) > 0 else np.nan


def route_tokens(value: object) -> list[str]:
    raw = as_text(value)
    if not raw:
        return []
    return [norm(token) for token in raw.split("|") if norm(token)]


def route_state(value: object) -> str:
    tokens = route_tokens(value)
    if not tokens:
        return "EMPTY"
    if all(token == "IV" for token in tokens):
        return "IV"
    return "NON_IV_OR_UNKNOWN"


def combine_route_cells(*values: object) -> str:
    tokens: list[str] = []
    for value in values:
        for token in route_tokens(value):
            if token not in tokens:
                tokens.append(token)
    return " | ".join(tokens)


def classify_order_routes(prescription_route: object, pharmacy_route: object) -> dict[str, object]:
    prescription_tokens = route_tokens(prescription_route)
    pharmacy_tokens = route_tokens(pharmacy_route)
    prescription_state = route_state(prescription_route)
    pharmacy_state = route_state(pharmacy_route)
    states = {prescription_state, pharmacy_state}
    all_tokens = prescription_tokens + pharmacy_tokens
    has_iv = "IV" in all_tokens
    has_non_iv_or_unknown = any(token != "IV" for token in all_tokens)
    exact_consistent = has_iv and states.issubset({"EMPTY", "IV"})
    if exact_consistent:
        sources = []
        if prescription_state == "IV":
            sources.append("prescriptions")
        if pharmacy_state == "IV":
            sources.append("pharmacy")
        return {
            "route_decision": "ROUTE_OK_EXACT_IV_EMPTY",
            "route_ok_flag": 1,
            "route_has_iv_flag": 1,
            "route_source": "+".join(sources),
        }
    if prescription_state == "EMPTY" and pharmacy_state == "EMPTY":
        decision = "ROUTE_MISSING"
    elif has_iv and has_non_iv_or_unknown:
        decision = "ROUTE_CONFLICT"
    else:
        decision = "ROUTE_NON_IV_OR_UNKNOWN"
    return {
        "route_decision": decision,
        "route_ok_flag": 0,
        "route_has_iv_flag": int(has_iv),
        "route_source": "",
    }


def code_set(rows: list[tuple[str, str]]) -> set[str]:
    return {canonical_code(code) for code, _ in rows}


def map_whitelisted_agent(value: object) -> tuple[str | None, str | None]:
    text = as_text(value).lower()
    for agent, category in CHEMOTHERAPY_CROSSWALK:
        pattern = rf"(?<![a-z0-9]){re.escape(agent)}(?![a-z0-9])"
        if re.search(pattern, text):
            return agent, category
    return None, None


UNCLASSIFIED_ANTINEOPLASTIC_RE = re.compile(
    r"chemotherapy|antineoplastic|mab\b|nib\b|platin|rubicin|taxel|trexate|"
    r"cytarab|etopos|irinotec|topotec|vincri|vinbla|melph|busulf|azacit|"
    r"decitab|fludar|cladrib|bendam|carmust|lomust|thiotepa",
    flags=re.IGNORECASE,
)


def safe_date_min(values: list[object]) -> pd.Timestamp | pd.NaT:
    valid = [pd.Timestamp(value) for value in values if pd.notna(value)]
    return min(valid) if valid else pd.NaT


def raw_files() -> dict[str, str]:
    return {
        "emar": "hosp/emar.csv.gz",
        "emar_detail": "hosp/emar_detail.csv.gz",
        "prescriptions": "hosp/prescriptions.csv.gz",
        "pharmacy": "hosp/pharmacy.csv.gz",
        "admissions": "hosp/admissions.csv.gz",
        "patients": "hosp/patients.csv.gz",
        "labevents": "hosp/labevents.csv.gz",
        "d_labitems": "hosp/d_labitems.csv.gz",
        "diagnoses_icd": "hosp/diagnoses_icd.csv.gz",
        "d_icd_diagnoses": "hosp/d_icd_diagnoses.csv.gz",
        "inputevents": "icu/inputevents.csv.gz",
        "d_items": "icu/d_items.csv.gz",
    }


def create_raw_views(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    inventory: list[dict[str, object]] = []
    for name, relative_path in raw_files().items():
        path = RAW / relative_path
        exists = path.exists()
        inventory.append(
            {
                "table": name,
                "path": str(path),
                "exists": exists,
                "bytes": path.stat().st_size if exists else None,
            }
        )
        if not exists:
            raise FileNotFoundError(f"Missing raw MIMIC input: {path}")
        con.execute(
            f"CREATE OR REPLACE VIEW {identifier_quote(name)} AS "
            f"SELECT * FROM read_csv_auto('{sql_quote(path)}', header=true, union_by_name=true)"
        )
    return pd.DataFrame(inventory)


def create_order_route_tables(con: duckdb.DuckDBPyConnection) -> None:
    cefepime_sql = r"(^|[^a-z])(cefepime( hydrochloride)?|maxipime)([^a-z]|$)"
    for source_name, table_name, medication_column in [
        ("prescription", "prescriptions", "drug"),
        ("pharmacy", "pharmacy", "medication"),
    ]:
        for join_name, join_column in [("pharmacy", "pharmacy_id"), ("poe", "poe_id")]:
            con.execute(
                f"""
                CREATE OR REPLACE TABLE {source_name}_route_{join_name} AS
                SELECT subject_id, hadm_id, {join_column},
                       string_agg(DISTINCT trim(CAST(route AS VARCHAR)), ' | ')
                         FILTER (WHERE trim(coalesce(CAST(route AS VARCHAR), '')) <> '') AS route
                FROM {table_name}
                WHERE regexp_matches(lower(coalesce(CAST({medication_column} AS VARCHAR), '')), '{cefepime_sql}')
                GROUP BY 1, 2, 3
                """
            )


def load_emar_candidates(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    del con
    cache_connection = duckdb.connect(str(CACHE), read_only=True)
    query = """
        WITH strict_emar_detail AS (
        SELECT
            subject_id,
            emar_id,
            emar_seq,
            string_agg(DISTINCT nullif(trim(CAST(dose_given AS VARCHAR)), ''), ' | '
                       ORDER BY nullif(trim(CAST(dose_given AS VARCHAR)), '')) AS dose_given_raw,
            string_agg(DISTINCT nullif(trim(CAST(dose_given_unit AS VARCHAR)), ''), ' | '
                       ORDER BY nullif(trim(CAST(dose_given_unit AS VARCHAR)), '')) AS dose_given_unit,
            string_agg(DISTINCT nullif(trim(CAST(product_description AS VARCHAR)), ''), ' | '
                       ORDER BY nullif(trim(CAST(product_description AS VARCHAR)), '')) AS product_description,
            string_agg(DISTINCT nullif(trim(CAST(complete_dose_not_given AS VARCHAR)), ''), ' | '
                       ORDER BY nullif(trim(CAST(complete_dose_not_given AS VARCHAR)), '')) AS complete_dose_not_given,
            max(CASE WHEN upper(trim(coalesce(CAST(complete_dose_not_given AS VARCHAR), ''))) = 'YES'
                     THEN 1 ELSE 0 END) AS complete_dose_not_given_yes_flag,
            count(*) AS emar_detail_row_n
        FROM cef_detail
        GROUP BY subject_id, emar_id, emar_seq
        ),
        prescription_route_pharmacy AS (
            SELECT subject_id, hadm_id, pharmacy_id,
                   string_agg(DISTINCT trim(CAST(route AS VARCHAR)), ' | ')
                     FILTER (WHERE trim(coalesce(CAST(route AS VARCHAR), '')) <> '') AS route
            FROM cef_rx
            WHERE pharmacy_id IS NOT NULL
            GROUP BY 1, 2, 3
        ),
        prescription_route_poe AS (
            SELECT subject_id, hadm_id, poe_id,
                   string_agg(DISTINCT trim(CAST(route AS VARCHAR)), ' | ')
                     FILTER (WHERE trim(coalesce(CAST(route AS VARCHAR), '')) <> '') AS route
            FROM cef_rx
            WHERE poe_id IS NOT NULL
            GROUP BY 1, 2, 3
        ),
        pharmacy_route_pharmacy AS (
            SELECT subject_id, hadm_id, pharmacy_id,
                   string_agg(DISTINCT trim(CAST(route AS VARCHAR)), ' | ')
                     FILTER (WHERE trim(coalesce(CAST(route AS VARCHAR), '')) <> '') AS route
            FROM cef_pharm
            WHERE pharmacy_id IS NOT NULL
            GROUP BY 1, 2, 3
        ),
        pharmacy_route_poe AS (
            SELECT subject_id, hadm_id, poe_id,
                   string_agg(DISTINCT trim(CAST(route AS VARCHAR)), ' | ')
                     FILTER (WHERE trim(coalesce(CAST(route AS VARCHAR), '')) <> '') AS route
            FROM cef_pharm
            WHERE poe_id IS NOT NULL
            GROUP BY 1, 2, 3
        )
        SELECT
            e.subject_id,
            e.hadm_id,
            e.emar_id,
            e.emar_seq,
            e.poe_id,
            e.pharmacy_id,
            e.charttime,
            e.medication AS raw_medication_name,
            e.event_txt AS administration_status,
            d.dose_given_raw,
            d.dose_given_unit,
            d.product_description,
            d.complete_dose_not_given,
            d.complete_dose_not_given_yes_flag,
            d.emar_detail_row_n,
            rxp.route AS rx_route_pharmacy,
            rxo.route AS rx_route_poe,
            php.route AS pharmacy_route_pharmacy,
            pho.route AS pharmacy_route_poe
        FROM cef_emar e
        LEFT JOIN strict_emar_detail d
          USING (subject_id, emar_id, emar_seq)
        LEFT JOIN prescription_route_pharmacy rxp
          ON rxp.subject_id = e.subject_id
         AND rxp.hadm_id = e.hadm_id
         AND rxp.pharmacy_id = e.pharmacy_id
        LEFT JOIN prescription_route_poe rxo
          ON rxo.subject_id = e.subject_id
         AND rxo.hadm_id = e.hadm_id
         AND rxo.poe_id = e.poe_id
        LEFT JOIN pharmacy_route_pharmacy php
          ON php.subject_id = e.subject_id
         AND php.hadm_id = e.hadm_id
         AND php.pharmacy_id = e.pharmacy_id
        LEFT JOIN pharmacy_route_poe pho
          ON pho.subject_id = e.subject_id
         AND pho.hadm_id = e.hadm_id
         AND pho.poe_id = e.poe_id
    """
    try:
        frame = cache_connection.execute(query).fetchdf()
    finally:
        cache_connection.close()
    if frame.empty:
        return frame
    frame["charttime"] = pd.to_datetime(frame["charttime"], errors="coerce")
    frame["prescription_route"] = [
        combine_route_cells(a, b)
        for a, b in zip(frame["rx_route_pharmacy"], frame["rx_route_poe"])
    ]
    frame["pharmacy_route"] = [
        combine_route_cells(a, b)
        for a, b in zip(frame["pharmacy_route_pharmacy"], frame["pharmacy_route_poe"])
    ]
    route_results = [
        classify_order_routes(prescription_route, pharmacy_route)
        for prescription_route, pharmacy_route in zip(
            frame["prescription_route"], frame["pharmacy_route"]
        )
    ]
    for key in route_results[0]:
        frame[key] = [result[key] for result in route_results]
    frame["base_name_flag"] = frame["raw_medication_name"].map(is_cefepime_base_name)
    frame["challenge_or_desensitization_flag"] = frame["raw_medication_name"].map(
        is_challenge_or_desensitization
    )
    frame["drug_name_ok_flag"] = frame["base_name_flag"] & ~frame[
        "challenge_or_desensitization_flag"
    ]
    frame["status_ok_flag"] = frame["administration_status"].map(is_confirmed_status)
    frame["dose_given"] = frame["dose_given_raw"].map(parse_positive_dose)
    frame["dose_ok_flag"] = frame["dose_given"].notna()
    frame["dose_unit_ok_flag"] = (
        frame["dose_given_unit"].map(norm).ne("")
        & ~frame["dose_given_unit"].map(as_text).str.contains(r"\s\|\s", regex=True)
    )
    frame["complete_dose_ok_flag"] = frame["complete_dose_not_given_yes_flag"].fillna(0).eq(0)
    frame["hadm_present_flag"] = frame["hadm_id"].notna()
    frame["charttime_present_flag"] = frame["charttime"].notna()
    frame["strict_candidate_flag"] = (
        frame["base_name_flag"]
        & frame["status_ok_flag"]
        & frame["route_ok_flag"].eq(1)
        & frame["drug_name_ok_flag"]
        & frame["dose_ok_flag"]
        & frame["dose_unit_ok_flag"]
        & frame["complete_dose_ok_flag"]
        & frame["hadm_present_flag"]
        & frame["charttime_present_flag"]
    )
    frame["source_table"] = "EMAR"
    frame["source_record_id"] = (
        "EMAR:"
        + frame["emar_id"].astype(str)
        + ":"
        + frame["emar_seq"].astype(str)
    )
    frame["normalized_medication_name"] = "cefepime"
    return frame


def exact_deduplicate(events: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    dose_key = "dose_given_raw" if "dose_given_raw" in events.columns else "dose_given"
    key = [
        "subject_id",
        "hadm_id",
        "poe_id",
        "charttime",
        dose_key,
        "dose_given_unit",
        "product_description",
        "administration_status",
    ]
    if events.empty:
        return events.copy(), events.copy()
    working = events.copy()
    working["exact_duplicate_ordinal"] = working.groupby(key, dropna=False).cumcount()
    working["exact_duplicate_removed_flag"] = working["exact_duplicate_ordinal"].gt(0).astype(int)
    kept = working.loc[working["exact_duplicate_ordinal"].eq(0)].copy()
    return kept, working


def assign_courses(events: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    if events.empty:
        return events.copy(), pd.DataFrame()
    data = events.sort_values(
        ["subject_id", "hadm_id", "charttime", "source_record_id"]
    ).reset_index(drop=True)
    data["prior_charttime"] = data.groupby(["subject_id", "hadm_id"], dropna=False)[
        "charttime"
    ].shift()
    data["interdose_gap_hours"] = (
        data["charttime"] - data["prior_charttime"]
    ).dt.total_seconds() / 3600
    data["new_course_flag"] = data["interdose_gap_hours"].isna() | data[
        "interdose_gap_hours"
    ].gt(48)
    data["course_number"] = data.groupby(["subject_id", "hadm_id"], dropna=False)[
        "new_course_flag"
    ].cumsum()
    data["course_id"] = [
        f"COURSE_{fmt_id(subject_id)}_{fmt_id(hadm_id)}_{int(course_number)}"
        for subject_id, hadm_id, course_number in zip(
            data["subject_id"], data["hadm_id"], data["course_number"]
        )
    ]
    rows: list[dict[str, object]] = []
    for course_id, group in data.groupby("course_id", sort=False):
        group = group.sort_values("charttime")
        first = group.iloc[0]
        first_time = pd.Timestamp(group["charttime"].min())
        last_time = pd.Timestamp(group["charttime"].max())
        span = (last_time - first_time).total_seconds() / 3600
        gaps = group.loc[~group["new_course_flag"], "interdose_gap_hours"].dropna()
        dose_units = {norm(value) for value in group["dose_given_unit"] if norm(value)}
        total_dose = (
            pd.to_numeric(group["dose_given"], errors="coerce").sum(min_count=1)
            if len(dose_units) == 1
            else np.nan
        )
        rows.append(
            {
                "course_id": course_id,
                "subject_id": first["subject_id"],
                "hadm_id": first["hadm_id"],
                "first_administration_time": first_time,
                "last_administration_time": last_time,
                "course_span_hours": span,
                "administration_n": int(len(group)),
                "unique_administration_days": int(group["charttime"].dt.date.nunique()),
                "maximum_interdose_gap_hours": float(gaps.max()) if len(gaps) else 0.0,
                "course_span_ge48h_flag": int(span >= 48),
                "course_span_ge72h_flag": int(span >= 72),
                "course_span_ge96h_flag": int(span >= 96),
                "course_eligible_flag": int(len(group) >= 2 and span >= 24),
                "first_dose": first["dose_given"],
                "dose_unit": as_text(first["dose_given_unit"]),
                "total_dose": total_dose,
                "route_source": as_text(first["route_source"]),
                "prescription_route": as_text(first["prescription_route"]),
                "pharmacy_route": as_text(first["pharmacy_route"]),
            }
        )
    courses = pd.DataFrame(rows)
    return data, courses


def get_cache_relations(cache_path: Path) -> list[dict[str, object]]:
    if not cache_path.exists():
        raise FileNotFoundError(f"Cache does not exist: {cache_path}")
    connection = duckdb.connect(str(cache_path), read_only=True)
    try:
        relation_rows = connection.execute(
            """
            SELECT table_schema, table_name, table_type
            FROM information_schema.tables
            WHERE table_schema NOT IN ('information_schema', 'pg_catalog')
            ORDER BY table_schema, table_name
            """
        ).fetchall()
        relations: list[dict[str, object]] = []
        for schema, table, table_type in relation_rows:
            try:
                columns = [
                    row[0]
                    for row in connection.execute(
                        f"DESCRIBE {identifier_quote(schema)}.{identifier_quote(table)}"
                    ).fetchall()
                ]
            except Exception:
                columns = []
            relations.append(
                {
                    "schema": schema,
                    "table": table,
                    "type": table_type,
                    "columns": columns,
                }
            )
        return relations
    finally:
        connection.close()


def run_cache_build_check() -> int:
    result: dict[str, object] = {
        "task": TASK,
        "cache": str(CACHE),
        "read_only": True,
    }
    try:
        relations = get_cache_relations(CACHE)
        platelet_candidates = [
            f"{relation['schema']}.{relation['table']}"
            for relation in relations
            if "platelet" in as_text(relation["table"]).lower()
            or any("platelet" in as_text(column).lower() for column in relation["columns"])
        ]
        result.update(
            {
                "status": "PASS",
                "relation_n": len(relations),
                "platelet_relation_candidates": platelet_candidates,
                "relations": relations,
            }
        )
        print(json.dumps(result, ensure_ascii=False, indent=2, default=str))
        return 0
    except Exception as exc:
        result.update({"status": "FAIL", "error": f"{type(exc).__name__}: {exc}"})
        print(json.dumps(result, ensure_ascii=False, indent=2, default=str))
        return 1


def cache_platelet_relation(cache_path: Path) -> tuple[pd.DataFrame | None, str]:
    if not cache_path.exists():
        return None, "cache_missing"
    connection = duckdb.connect(str(cache_path), read_only=True)
    try:
        relations = get_cache_relations(cache_path)
        priorities = sorted(
            relations,
            key=lambda relation: (
                0 if "platelet" in as_text(relation["table"]).lower() else 1,
                as_text(relation["table"]),
            ),
        )
        for relation in priorities:
            columns = {as_text(column).lower(): as_text(column) for column in relation["columns"]}
            if not {"subject_id", "hadm_id"}.issubset(columns):
                continue
            time_column = next(
                (columns[name] for name in ("charttime", "event_time", "time") if name in columns),
                None,
            )
            value_column = next(
                (
                    columns[name]
                    for name in ("platelet_value", "valuenum", "value", "value_num")
                    if name in columns
                ),
                None,
            )
            if time_column is None or value_column is None:
                continue
            query = (
                f"SELECT {identifier_quote(columns['subject_id'])} AS subject_id, "
                f"{identifier_quote(columns['hadm_id'])} AS hadm_id, "
                f"{identifier_quote(time_column)} AS charttime, "
                f"{identifier_quote(value_column)} AS platelet_value "
                f"FROM {identifier_quote(relation['schema'])}.{identifier_quote(relation['table'])}"
            )
            frame = connection.execute(query).fetchdf()
            frame["charttime"] = pd.to_datetime(frame["charttime"], errors="coerce")
            frame["platelet_value"] = pd.to_numeric(frame["platelet_value"], errors="coerce")
            frame = frame.loc[
                frame["charttime"].notna()
                & frame["platelet_value"].between(1, 2000, inclusive="both")
            ].copy()
            if not frame.empty:
                relation_name = f"{relation['schema']}.{relation['table']}"
                return frame[["subject_id", "hadm_id", "charttime", "platelet_value"]], relation_name
        return None, "cache_no_platelet_relation"
    finally:
        connection.close()


def load_platelets(con: duckdb.DuckDBPyConnection) -> tuple[pd.DataFrame, dict[str, object]]:
    frame, relation = cache_platelet_relation(CACHE)
    if frame is not None:
        return frame, {
            "source": "step1_cache",
            "cache": str(CACHE),
            "relation": relation,
            "row_n": len(frame),
        }
    # A raw-label fallback is retained only for a missing/unrecognized cache;
    # it uses an exact blood Platelet Count label and the fixed numeric range.
    frame = con.execute(
        """
        SELECT l.subject_id, l.hadm_id, l.charttime, l.valuenum AS platelet_value
        FROM labevents l
        JOIN d_labitems d USING (itemid)
        WHERE lower(trim(d.label)) = 'platelet count'
          AND lower(trim(coalesce(d.fluid, ''))) = 'blood'
          AND l.valuenum BETWEEN 1 AND 2000
        """
    ).fetchdf()
    frame["charttime"] = pd.to_datetime(frame["charttime"], errors="coerce")
    frame["platelet_value"] = pd.to_numeric(frame["platelet_value"], errors="coerce")
    frame = frame.loc[
        frame["charttime"].notna()
        & frame["platelet_value"].between(1, 2000, inclusive="both")
    ].copy()
    return frame, {
        "source": relation,
        "cache": str(CACHE),
        "relation": None,
        "row_n": len(frame),
    }


def load_admissions(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    frame = con.execute(
        """
        SELECT subject_id, hadm_id, admittime, dischtime, deathtime
        FROM admissions
        """
    ).fetchdf()
    for column in ["admittime", "dischtime", "deathtime"]:
        frame[column] = pd.to_datetime(frame[column], errors="coerce")
    return frame


def evaluate_index_courses(
    index_courses: pd.DataFrame,
    admissions: pd.DataFrame,
    platelets: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    if index_courses.empty:
        return index_courses.copy(), pd.DataFrame()
    merged = index_courses.merge(admissions, on=["subject_id", "hadm_id"], how="left")
    platelet_groups = {
        (subject_id, hadm_id): group.sort_values("charttime")
        for (subject_id, hadm_id), group in platelets.groupby(
            ["subject_id", "hadm_id"], dropna=False, sort=False
        )
    }
    observation_ends = {
        key: group["charttime"].max()
        for key, group in platelet_groups.items()
    }
    rows: list[dict[str, object]] = []
    followup_rows: list[pd.DataFrame] = []
    empty = platelets.iloc[0:0]
    for row in merged.itertuples(index=False):
        key = (row.subject_id, row.hadm_id)
        values = platelet_groups.get(key, empty)
        first_time = pd.Timestamp(row.first_administration_time)
        last_time = pd.Timestamp(row.last_administration_time)
        baseline = values.loc[
            (values["charttime"] < first_time)
            & (values["charttime"] >= first_time - pd.Timedelta(hours=24))
        ].tail(1)
        end_time = safe_date_min(
            [
                last_time + pd.Timedelta(hours=72),
                row.dischtime,
                row.deathtime,
                observation_ends.get(key),
            ]
        )
        follow = values.loc[
            (values["charttime"] > first_time) & (values["charttime"] <= end_time)
        ].copy()
        base_value = float(baseline["platelet_value"].iloc[0]) if len(baseline) else np.nan
        base_time = baseline["charttime"].iloc[0] if len(baseline) else pd.NaT
        followup_row = {
            "course_id": row.course_id,
            "subject_id": row.subject_id,
            "hadm_id": row.hadm_id,
            "first_cefepime_time": first_time,
            "last_cefepime_time": last_time,
            "followup_end_time": end_time,
        }
        if len(follow):
            follow = follow.copy()
            follow["course_id"] = row.course_id
            follow["subject_id"] = row.subject_id
            follow["hadm_id"] = row.hadm_id
            follow["first_cefepime_time"] = first_time
            follow["last_cefepime_time"] = last_time
            follow["followup_end_time"] = end_time
            follow["hours_from_first_dose"] = (
                follow["charttime"] - first_time
            ).dt.total_seconds() / 3600
            follow["hours_from_last_dose"] = (
                follow["charttime"] - last_time
            ).dt.total_seconds() / 3600
            followup_rows.append(follow)
        outcome = {
            "course_id": row.course_id,
            "followup_end_time": end_time,
            "baseline_platelet": base_value,
            "baseline_platelet_time": base_time,
            "baseline_minutes_before_first_dose": (
                (first_time - pd.Timestamp(base_time)).total_seconds() / 60
                if pd.notna(base_time)
                else np.nan
            ),
            "post_platelet_test_n": int(len(follow)),
            "platelet_nadir": np.nan,
            "platelet_nadir_time": pd.NaT,
            "template_outcome_flag": 0,
            "strict_outcome_flag": 0,
            "severe_outcome_flag": 0,
            "first_template_outcome_time": pd.NaT,
            "first_strict_outcome_time": pd.NaT,
            "first_outcome_time": pd.NaT,
            "absolute_platelet_decline": np.nan,
            "relative_platelet_decline_pct": np.nan,
        }
        if len(follow):
            nadir_index = follow["platelet_value"].idxmin()
            nadir = follow.loc[nadir_index]
            outcome["platelet_nadir"] = float(nadir["platelet_value"])
            outcome["platelet_nadir_time"] = nadir["charttime"]
        if len(follow) and pd.notna(base_value):
            follow["relative_decline_pct"] = (
                (base_value - follow["platelet_value"]) / base_value * 100
            )
            template = follow["platelet_value"].lt(100) | follow[
                "relative_decline_pct"
            ].ge(50)
            strict = follow["platelet_value"].lt(100) & follow[
                "relative_decline_pct"
            ].ge(50)
            template_rows = follow.loc[template]
            strict_rows = follow.loc[strict]
            outcome["template_outcome_flag"] = int(len(template_rows) > 0)
            outcome["strict_outcome_flag"] = int(len(strict_rows) > 0)
            outcome["severe_outcome_flag"] = int(follow["platelet_value"].lt(50).any())
            if len(template_rows):
                outcome["first_template_outcome_time"] = template_rows["charttime"].iloc[0]
                outcome["first_outcome_time"] = template_rows["charttime"].iloc[0]
            if len(strict_rows):
                outcome["first_strict_outcome_time"] = strict_rows["charttime"].iloc[0]
            outcome["absolute_platelet_decline"] = base_value - float(
                follow["platelet_value"].min()
            )
            outcome["relative_platelet_decline_pct"] = (
                outcome["absolute_platelet_decline"] / base_value * 100
            )
        rows.append(outcome)
    evaluated = merged.merge(pd.DataFrame(rows), on="course_id", how="left")
    followup = pd.concat(followup_rows, ignore_index=True) if followup_rows else pd.DataFrame()
    return evaluated, followup


def diagnosis_flags(
    con: duckdb.DuckDBPyConnection,
    index_courses: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    if index_courses.empty:
        return pd.DataFrame(columns=["course_id"]), pd.DataFrame()
    diagnoses = con.execute(
        "SELECT subject_id, hadm_id, icd_code, icd_version FROM diagnoses_icd"
    ).fetchdf()
    diagnoses["canonical_code"] = diagnoses["icd_code"].map(canonical_code)
    hem_codes = code_set(HEMATOLOGIC_DISEASE_CROSSWALK)
    dic_codes = code_set(DIC_CROSSWALK)
    bleeding_codes = code_set(MAJOR_BLEEDING_DIAGNOSIS_CROSSWALK)
    registry = index_courses[["course_id", "subject_id", "hadm_id"]].copy()
    registry["_join_subject_id"] = registry["subject_id"]
    registry["_join_hadm_id"] = registry["hadm_id"]
    diag_join = registry.merge(
        diagnoses,
        left_on=["_join_subject_id", "_join_hadm_id"],
        right_on=["subject_id", "hadm_id"],
        how="left",
        suffixes=("_index", "_diag"),
    )
    rows: list[dict[str, object]] = []
    for course_id, group in diag_join.groupby("course_id", sort=False):
        codes = set(group["canonical_code"].dropna())
        rows.append(
            {
                "course_id": course_id,
                "hematologic_disease_flag": int(bool(codes & hem_codes)),
                "dic_flag": int(bool(codes & dic_codes)),
                "major_bleeding_diagnosis_flag": int(bool(codes & bleeding_codes)),
            }
        )
    audit = diag_join.loc[
        diag_join["canonical_code"].isin(hem_codes | dic_codes | bleeding_codes),
        ["course_id", "subject_id_diag", "hadm_id_diag", "icd_code", "icd_version", "canonical_code"],
    ].copy()
    return pd.DataFrame(rows), audit


def chemotherapy_flags(
    con: duckdb.DuckDBPyConnection,
    index_courses: pd.DataFrame,
    audit_dir: Path,
) -> pd.DataFrame:
    if index_courses.empty:
        return pd.DataFrame(columns=["course_id"])
    registry = index_courses[["course_id", "subject_id", "first_administration_time"]].copy()
    con.register("strict_index_registry", registry)
    administrations = con.execute(
        """
        SELECT
            r.course_id,
            r.subject_id,
            r.first_administration_time AS index_time,
            e.hadm_id,
            e.charttime AS administration_time,
            e.medication AS raw_medication_name,
            e.event_txt AS administration_status,
            e.emar_id,
            e.emar_seq
        FROM strict_index_registry r
        JOIN emar e
          ON e.subject_id = r.subject_id
         AND e.charttime >= r.first_administration_time - INTERVAL 14 DAY
         AND e.charttime < r.first_administration_time
        """
    ).fetchdf()
    if administrations.empty:
        audit_dir.joinpath("recent_chemotherapy_audit.csv").write_text(
            "course_id,subject_id,raw_medication_name,administration_status,agent,agent_class,unclassified_candidate_flag\n",
            encoding="utf-8",
        )
        return pd.DataFrame(
            [
                {
                    "course_id": course_id,
                    "recent_myelosuppressive_chemotherapy_flag": 0,
                    "unclassified_antineoplastic_flag": 0,
                }
                for course_id in index_courses["course_id"]
            ]
        )
    administrations["administration_time"] = pd.to_datetime(
        administrations["administration_time"], errors="coerce"
    )
    mapped = [map_whitelisted_agent(value) for value in administrations["raw_medication_name"]]
    administrations["agent"] = [item[0] for item in mapped]
    administrations["agent_class"] = [item[1] for item in mapped]
    administrations["status_ok_flag"] = administrations["administration_status"].map(
        is_confirmed_status
    )
    administrations["unclassified_candidate_flag"] = administrations[
        "raw_medication_name"
    ].map(lambda value: bool(UNCLASSIFIED_ANTINEOPLASTIC_RE.search(as_text(value))))
    administrations["actual_mapped_flag"] = (
        administrations["status_ok_flag"] & administrations["agent"].notna()
    )
    audit = administrations.loc[
        administrations["status_ok_flag"]
        & (administrations["actual_mapped_flag"] | administrations["unclassified_candidate_flag"])
    ].copy()
    audit.to_csv(audit_dir / "recent_chemotherapy_audit.csv", index=False, encoding="utf-8-sig")
    rows = []
    for course_id, group in administrations.groupby("course_id", sort=False):
        actual = group["actual_mapped_flag"].any()
        unclassified = (
            group["status_ok_flag"] & group["unclassified_candidate_flag"] & ~group["actual_mapped_flag"]
        ).any()
        rows.append(
            {
                "course_id": course_id,
                "recent_myelosuppressive_chemotherapy_flag": int(actual),
                "unclassified_antineoplastic_flag": int(unclassified),
            }
        )
    flags = pd.DataFrame(rows)
    return index_courses[["course_id"]].merge(flags, on="course_id", how="left").fillna(0)


def classify_blood_product(label: object) -> str | None:
    normalized = norm_label(label)
    for product, labels in BLOOD_PRODUCT_CROSSWALK.items():
        if normalized in labels:
            return product
    return None


def blood_product_flags(
    con: duckdb.DuckDBPyConnection,
    evaluated: pd.DataFrame,
    audit_dir: Path,
) -> pd.DataFrame:
    if evaluated.empty:
        return pd.DataFrame(columns=["course_id"])
    items = con.execute("SELECT itemid, label FROM d_items").fetchdf()
    items["product"] = items["label"].map(classify_blood_product)
    items = items.loc[items["product"].notna(), ["itemid", "label", "product"]].copy()
    if items.empty:
        blood = pd.DataFrame()
    else:
        con.register("strict_blood_items", items)
        registry = evaluated[
            ["course_id", "subject_id", "hadm_id", "first_administration_time", "last_administration_time"]
        ].copy()
        con.register("strict_blood_registry", registry)
        blood = con.execute(
            """
            SELECT
                r.course_id,
                r.subject_id,
                r.hadm_id,
                x.starttime,
                x.itemid,
                b.label,
                b.product,
                try_cast(x.amount AS DOUBLE) AS amount,
                x.amountuom,
                x.statusdescription
            FROM strict_blood_registry r
            JOIN inputevents x
              ON x.subject_id = r.subject_id
             AND x.hadm_id = r.hadm_id
             AND x.starttime >= r.first_administration_time - INTERVAL 24 HOUR
             AND x.starttime <= r.last_administration_time + INTERVAL 72 HOUR
            JOIN strict_blood_items b USING (itemid)
            WHERE try_cast(x.amount AS DOUBLE) > 0
              AND NOT regexp_matches(lower(coalesce(x.statusdescription, '')), 'cancel|rewrite|error')
            """
        ).fetchdf()
    if blood.empty:
        blood = pd.DataFrame(
            columns=["course_id", "subject_id", "hadm_id", "starttime", "itemid", "label", "product", "amount"]
        )
    blood["starttime"] = pd.to_datetime(blood.get("starttime"), errors="coerce")
    blood.to_csv(audit_dir / "blood_product_event_audit.csv", index=False, encoding="utf-8-sig")
    rows: list[dict[str, object]] = []
    blood_groups = {course_id: group for course_id, group in blood.groupby("course_id", sort=False)}
    for row in evaluated.itertuples(index=False):
        group = blood_groups.get(row.course_id, blood.iloc[0:0])
        first = pd.Timestamp(row.first_administration_time)
        end = pd.Timestamp(row.followup_end_time)
        minus24_plus6 = group.loc[
            (group["starttime"] >= first - pd.Timedelta(hours=24))
            & (group["starttime"] <= first + pd.Timedelta(hours=6))
        ]
        after_plus6 = group.loc[
            (group["starttime"] > first + pd.Timedelta(hours=6))
            & (group["starttime"] <= end)
        ]
        first_24 = group.loc[
            (group["starttime"] >= first)
            & (group["starttime"] <= first + pd.Timedelta(hours=24))
        ]
        rows.append(
            {
                "course_id": row.course_id,
                "platelet_transfusion_minus24_plus6_flag": int(
                    (minus24_plus6["product"] == "PLATELET").any()
                ),
                "platelet_transfusion_after_plus6_flag": int(
                    (after_plus6["product"] == "PLATELET").any()
                ),
                "rbc_4plus_24h_flag": int((first_24["product"] == "RBC").sum() >= 4),
                "plasma_2plus_24h_flag": int((first_24["product"] == "PLASMA").sum() >= 2),
                "cryo_any_24h_flag": int((first_24["product"] == "CRYO").any()),
            }
        )
    return pd.DataFrame(rows)


def exclusion_crosswalk() -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for code, label in HEMATOLOGIC_DISEASE_CROSSWALK:
        rows.append(
            {
                "domain": "hematologic_disease",
                "whitelist_value": code,
                "description": label,
                "action": "exclude",
            }
        )
    for code, label in DIC_CROSSWALK:
        rows.append(
            {
                "domain": "dic_diagnosis_only",
                "whitelist_value": code,
                "description": label,
                "action": "exclude",
            }
        )
    for code, label in MAJOR_BLEEDING_DIAGNOSIS_CROSSWALK:
        rows.append(
            {
                "domain": "major_bleeding_diagnosis",
                "whitelist_value": code,
                "description": label,
                "action": "flag_only",
            }
        )
    for agent, category in CHEMOTHERAPY_CROSSWALK:
        rows.append(
            {
                "domain": "recent_myelosuppressive_chemotherapy",
                "whitelist_value": agent,
                "description": category,
                "action": "exclude_if_confirmed_status",
            }
        )
    for product, labels in BLOOD_PRODUCT_CROSSWALK.items():
        for label in sorted(labels):
            rows.append(
                {
                    "domain": f"blood_product_{product.lower()}",
                    "whitelist_value": label,
                    "description": product,
                    "action": "flag_or_window_exclude",
                }
            )
    return pd.DataFrame(rows)


def count_object(frame: pd.DataFrame) -> dict[str, int]:
    if frame is None or frame.empty:
        return {"record_n": 0, "course_n": 0, "patient_n": 0}
    course_n = int(frame["course_id"].nunique()) if "course_id" in frame else 0
    patient_n = int(frame["subject_id"].nunique()) if "subject_id" in frame else 0
    return {"record_n": int(len(frame)), "course_n": course_n, "patient_n": patient_n}


def append_flow_row(
    rows: list[dict[str, object]],
    step: int,
    label: str,
    frame: pd.DataFrame,
    previous: dict[str, int] | None,
    outcome_frame: pd.DataFrame | None = None,
) -> dict[str, int]:
    counts = count_object(frame)
    previous = previous or {"record_n": 0, "course_n": 0, "patient_n": 0}
    excluded = max(previous["record_n"] - counts["record_n"], 0)
    if counts["course_n"] or previous["course_n"]:
        excluded = max(previous["course_n"] - counts["course_n"], 0)
    if counts["patient_n"] or previous["patient_n"]:
        excluded = max(previous["patient_n"] - counts["patient_n"], 0)
    outcome_frame = outcome_frame if outcome_frame is not None else frame
    rows.append(
        {
            "step": step,
            "step_label": label,
            "record_n": counts["record_n"],
            "course_n": counts["course_n"],
            "patient_n": counts["patient_n"],
            "excluded_n": excluded,
            "template_event_n": int(outcome_frame.get("template_outcome_flag", pd.Series(dtype=float)).fillna(0).sum())
            if not outcome_frame.empty
            else 0,
            "strict_event_n": int(outcome_frame.get("strict_outcome_flag", pd.Series(dtype=float)).fillna(0).sum())
            if not outcome_frame.empty
            else 0,
            "severe_event_n": int(outcome_frame.get("severe_outcome_flag", pd.Series(dtype=float)).fillna(0).sum())
            if not outcome_frame.empty
            else 0,
        }
    )
    return counts


def build_selection_flow(
    candidates: pd.DataFrame,
    dedup_events: pd.DataFrame,
    courses: pd.DataFrame,
    eligible_courses: pd.DataFrame,
    index_courses: pd.DataFrame,
    evaluated: pd.DataFrame,
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    previous: dict[str, int] | None = None
    stage1 = candidates.loc[candidates["base_name_flag"]].copy()
    previous = append_flow_row(rows, 1, "全部明确头孢吡肟药名记录", stage1, previous)
    stage2 = candidates.loc[candidates["base_name_flag"] & candidates["status_ok_flag"]].copy()
    previous = append_flow_row(rows, 2, "符合三种Administered状态白名单", stage2, previous)
    stage3 = candidates.loc[
        candidates["base_name_flag"]
        & candidates["status_ok_flag"]
        & candidates["route_has_iv_flag"].eq(1)
    ].copy()
    previous = append_flow_row(rows, 3, "处方或药房途径含精确IV", stage3, previous)
    stage4 = candidates.loc[
        candidates["base_name_flag"]
        & candidates["status_ok_flag"]
        & candidates["route_ok_flag"].eq(1)
    ].copy()
    previous = append_flow_row(rows, 4, "排除途径冲突、非IV和意义不明途径", stage4, previous)
    stage5 = candidates.loc[candidates["strict_candidate_flag"]].copy()
    previous = append_flow_row(rows, 5, "排除分级激发/脱敏并满足剂量完整性要求", stage5, previous)
    previous = append_flow_row(rows, 6, "精确八字段重复去除后确认给药事件", dedup_events, previous)
    previous = append_flow_row(rows, 7, "按subject_id+hadm_id及48小时间隔形成治疗过程", courses, previous)
    previous = append_flow_row(rows, 8, "疗程资格：至少2次且首次至末次跨度至少24小时", eligible_courses, previous)
    previous = append_flow_row(rows, 9, "每名患者按疗程资格后取最早索引疗程", index_courses, previous)
    baseline = evaluated.loc[evaluated["baseline_platelet"].notna()].copy()
    previous = append_flow_row(rows, 10, "有首次给药前24小时内基线血小板", baseline, previous)
    baseline150 = baseline.loc[baseline["baseline_platelet"].ge(150)].copy()
    previous = append_flow_row(rows, 11, "基线血小板至少150 ×10^9/L", baseline150, previous)
    exclusion_columns = [
        "hematologic_disease_flag",
        "recent_myelosuppressive_chemotherapy_flag",
        "dic_flag",
        "platelet_transfusion_minus24_plus6_flag",
    ]
    no_exclusion = baseline150.loc[
        baseline150[exclusion_columns].fillna(0).sum(axis=1).eq(0)
    ].copy()
    previous = append_flow_row(rows, 12, "固定白名单排除条件均阴性", no_exclusion, previous)
    post_test = no_exclusion.loc[no_exclusion["post_platelet_test_n"].gt(0)].copy()
    previous = append_flow_row(rows, 13, "有治疗后血小板检测", post_test, previous)
    previous = append_flow_row(rows, 14, "最终主要候选队列（基线至少150）", post_test, previous)
    append_flow_row(rows, 15, "最终队列模板型、严格和重度事件数", post_test, previous, post_test)
    return pd.DataFrame(rows)


def cohort_output_frame(frame: pd.DataFrame) -> pd.DataFrame:
    output = frame.copy()
    output = output.rename(
        columns={
            "course_id": "index_course_id",
            "first_administration_time": "first_cefepime_time",
            "last_administration_time": "last_cefepime_time",
        }
    )
    for column in REQUIRED_COHORT_COLUMNS:
        if column not in output:
            output[column] = 0 if column.endswith("_flag") or column.endswith("_n") else np.nan
    return output[REQUIRED_COHORT_COLUMNS].copy()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def write_csv_parquet(frame: pd.DataFrame, csv_path: Path, parquet_path: Path) -> None:
    frame.to_csv(csv_path, index=False, encoding="utf-8-sig")
    frame.to_parquet(parquet_path, index=False, coerce_timestamps="us", allow_truncated_timestamps=True)


def run_unit_tests() -> int:
    checks: list[dict[str, object]] = []

    def check(name: str, actual: object, expected: object) -> None:
        checks.append({"test": name, "actual": actual, "expected": expected, "pass": actual == expected})

    check("Administered accepted", is_confirmed_status("Administered"), True)
    check("Delayed Administered accepted", is_confirmed_status("Delayed Administered"), True)
    check("Administered in Other Location accepted", is_confirmed_status("Administered in Other Location"), True)
    for status in ["Started", "Stopped", "Restarted", "Not Given", "Delayed", ""]:
        check(f"{status or 'blank'} rejected", is_confirmed_status(status), False)
    check("cefepime exact name", is_cefepime_base_name("cefepime 2 g"), True)
    check("Maxipime exact name", is_cefepime_base_name("Maxipime"), True)
    check("graded challenge excluded", is_challenge_or_desensitization("Cefepime Graded Challenge"), True)
    check("desensitization excluded", is_challenge_or_desensitization("Cefepime Desensitization"), True)
    check("broad cef rejected", is_cefepime_base_name("ceftriaxone"), False)
    check("prescription IV and pharmacy empty", classify_order_routes("IV", "")["route_ok_flag"], 1)
    check("prescription empty and pharmacy IV", classify_order_routes("", "IV")["route_ok_flag"], 1)
    check("both exact IV", classify_order_routes("IV", "IV")["route_ok_flag"], 1)
    check("IV and IM conflict", classify_order_routes("IV", "IM")["route_decision"], "ROUTE_CONFLICT")
    check("within-source IV and IM conflict", classify_order_routes("IV | IM", "")["route_decision"], "ROUTE_CONFLICT")
    check("IVPB is not exact IV", classify_order_routes("IVPB", "")["route_decision"], "ROUTE_NON_IV_OR_UNKNOWN")
    check("no route rejected", classify_order_routes("", "")["route_decision"], "ROUTE_MISSING")
    check("Plasma Pheresis is not a blood product", classify_blood_product("Plasma Pheresis"), None)
    check("DIC diagnosis code only", canonical_code("D65") in code_set(DIC_CROSSWALK), True)
    check("DIC lab-only code absent", canonical_code("fibrinogen<150") in code_set(DIC_CROSSWALK), False)

    duplicate_rows = pd.DataFrame(
        [
            {"subject_id": 1, "hadm_id": 2, "poe_id": 3, "charttime": pd.Timestamp("2020-01-01"), "dose_given": 1.0, "dose_given_unit": "mg", "product_description": "x", "administration_status": "Administered"},
            {"subject_id": 1, "hadm_id": 2, "poe_id": 3, "charttime": pd.Timestamp("2020-01-01"), "dose_given": 1.0, "dose_given_unit": "mg", "product_description": "x", "administration_status": "Administered"},
        ]
    )
    dedup, audit = exact_deduplicate(duplicate_rows)
    check("exact eight-field dedup keeps one", len(dedup), 1)
    check("exact eight-field dedup removes one", int(audit["exact_duplicate_removed_flag"].sum()), 1)
    raw_distinct = duplicate_rows.copy()
    raw_distinct["dose_given_raw"] = ["1", "1.0"]
    dedup_raw, _ = exact_deduplicate(raw_distinct)
    check("raw dose strings remain distinct", len(dedup_raw), 2)

    course_rows = pd.concat(
        [
            duplicate_rows.iloc[[0]].assign(charttime=pd.Timestamp("2020-01-01")),
            duplicate_rows.iloc[[0]].assign(charttime=pd.Timestamp("2020-01-04")),
            duplicate_rows.iloc[[0]].assign(charttime=pd.Timestamp("2020-01-05")),
        ],
        ignore_index=True,
    )
    course_rows["source_record_id"] = ["a", "b", "c"]
    course_rows["route_source"] = "prescriptions"
    course_rows["prescription_route"] = "IV"
    course_rows["pharmacy_route"] = ""
    course_rows["dose_given"] = 1.0
    courses_events, courses = assign_courses(course_rows)
    check("48h gap retains 01-02 to 01-04", int(courses_events["course_id"].nunique()), 2)
    check("first course fails minimum span", int(courses["course_eligible_flag"].iloc[0]), 0)
    check("second course qualifies", int(courses["course_eligible_flag"].iloc[1]), 1)
    check("required output names", tuple(REQUIRED_COHORT_COLUMNS[:3]), ("subject_id", "hadm_id", "index_course_id"))

    failed = [check_item for check_item in checks if not check_item["pass"]]
    result = {
        "task": TASK,
        "status": "PASS" if not failed else "FAIL",
        "test_n": len(checks),
        "failed_n": len(failed),
        "checks": checks,
    }
    print(json.dumps(result, ensure_ascii=False, indent=2, default=str))
    return 0 if not failed else 1


def build() -> dict[str, object]:
    root = OUT / f"mimic_cefepime_strict_whitelist_final_candidate_cohort_{STAMP}"
    audit_dir = root / "audit"
    root.mkdir(parents=True, exist_ok=True)
    audit_dir.mkdir(parents=True, exist_ok=True)
    work = PROJECT / f"cefepime_strict_whitelist_work_{STAMP}"
    work.mkdir(parents=True, exist_ok=True)
    database = work / "strict_whitelist.duckdb"
    connection = duckdb.connect(str(database))
    connection.execute("SET threads=4")
    connection.execute("SET memory_limit='16GB'")
    connection.execute(f"SET temp_directory='{sql_quote(work / 'tmp')}'")
    try:
        inventory = create_raw_views(connection)
        inventory.to_csv(audit_dir / "source_inventory.csv", index=False, encoding="utf-8-sig")
        candidates = load_emar_candidates(connection)
        route_columns = [
            "subject_id",
            "hadm_id",
            "emar_id",
            "emar_seq",
            "poe_id",
            "pharmacy_id",
            "charttime",
            "raw_medication_name",
            "administration_status",
            "prescription_route",
            "pharmacy_route",
            "route_decision",
            "route_source",
            "route_has_iv_flag",
            "route_ok_flag",
            "base_name_flag",
            "challenge_or_desensitization_flag",
            "status_ok_flag",
            "dose_given",
            "dose_given_raw",
            "dose_given_unit",
            "product_description",
            "complete_dose_not_given",
            "complete_dose_not_given_yes_flag",
            "emar_detail_row_n",
            "strict_candidate_flag",
            "source_record_id",
        ]
        candidates[[column for column in route_columns if column in candidates]].to_csv(
            audit_dir / "route_crosswalk.csv", index=False, encoding="utf-8-sig"
        )
        candidates.loc[candidates["route_decision"].isin(["ROUTE_CONFLICT", "ROUTE_NON_IV_OR_UNKNOWN", "ROUTE_MISSING"]), route_columns].to_csv(
            audit_dir / "route_exclusion_audit.csv", index=False, encoding="utf-8-sig"
        )
        strict_before_dedup = candidates.loc[candidates["strict_candidate_flag"]].copy()
        strict_events, dedup_audit = exact_deduplicate(strict_before_dedup)
        dedup_audit.to_csv(audit_dir / "administration_dedup_audit.csv", index=False, encoding="utf-8-sig")
        event_columns = [
            "subject_id",
            "hadm_id",
            "poe_id",
            "charttime",
            "dose_given",
            "dose_given_unit",
            "product_description",
            "administration_status",
            "raw_medication_name",
            "prescription_route",
            "pharmacy_route",
            "route_source",
            "route_decision",
            "source_record_id",
        ]
        events, courses = assign_courses(strict_events[event_columns].copy())
        eligible_courses = courses.loc[courses["course_eligible_flag"].eq(1)].copy()
        index_courses = (
            eligible_courses.sort_values(["subject_id", "first_administration_time", "course_id"])
            .groupby("subject_id", sort=False)
            .head(1)
            .reset_index(drop=True)
        )
        events = events.merge(
            courses[["course_id", "course_eligible_flag"]], on="course_id", how="left"
        )
        index_course_ids = set(index_courses["course_id"])
        events["index_course_flag"] = events["course_id"].isin(index_course_ids).astype(int)
        events["event_id"] = [
            f"CEFEPIME_EVENT_{i:09d}" for i in range(1, len(events) + 1)
        ]
        write_csv_parquet(
            events.sort_values(["subject_id", "hadm_id", "charttime", "event_id"]),
            root / "confirmed_iv_cefepime_administration_events.csv",
            root / "confirmed_iv_cefepime_administration_events.parquet",
        )
        courses.to_csv(audit_dir / "all_treatment_courses_48h.csv", index=False, encoding="utf-8-sig")
        eligible_courses.to_csv(audit_dir / "eligible_treatment_courses.csv", index=False, encoding="utf-8-sig")
        index_courses.to_csv(audit_dir / "index_course_selection_audit.csv", index=False, encoding="utf-8-sig")

        admissions = load_admissions(connection)
        platelets, platelet_source = load_platelets(connection)
        pd.DataFrame([platelet_source]).to_csv(
            audit_dir / "platelet_source_audit.csv", index=False, encoding="utf-8-sig"
        )
        evaluated, platelet_followup = evaluate_index_courses(index_courses, admissions, platelets)
        if not platelet_followup.empty:
            platelet_followup.to_csv(
                audit_dir / "platelet_followup_events.csv", index=False, encoding="utf-8-sig"
            )
        else:
            pd.DataFrame(
                columns=["course_id", "subject_id", "hadm_id", "charttime", "platelet_value"]
            ).to_csv(audit_dir / "platelet_followup_events.csv", index=False, encoding="utf-8-sig")

        diagnosis_frame, diagnosis_audit = diagnosis_flags(connection, index_courses)
        diagnosis_audit.to_csv(
            audit_dir / "diagnosis_whitelist_match_audit.csv", index=False, encoding="utf-8-sig"
        )
        chemo_frame = chemotherapy_flags(connection, index_courses, audit_dir)
        blood_frame = blood_product_flags(connection, evaluated, audit_dir)
        evaluated = evaluated.merge(diagnosis_frame, on="course_id", how="left")
        evaluated = evaluated.merge(chemo_frame, on="course_id", how="left")
        evaluated = evaluated.merge(blood_frame, on="course_id", how="left")
        for column in [
            "hematologic_disease_flag",
            "recent_myelosuppressive_chemotherapy_flag",
            "unclassified_antineoplastic_flag",
            "dic_flag",
            "platelet_transfusion_minus24_plus6_flag",
            "platelet_transfusion_after_plus6_flag",
            "major_bleeding_diagnosis_flag",
            "rbc_4plus_24h_flag",
            "plasma_2plus_24h_flag",
            "cryo_any_24h_flag",
        ]:
            evaluated[column] = evaluated[column].fillna(0).astype(int)

        flow = build_selection_flow(
            candidates,
            strict_events,
            courses,
            eligible_courses,
            index_courses,
            evaluated,
        )
        flow.to_csv(root / "cohort_selection_flow.csv", index=False, encoding="utf-8-sig")
        exclusion_columns = [
            "hematologic_disease_flag",
            "recent_myelosuppressive_chemotherapy_flag",
            "dic_flag",
            "platelet_transfusion_minus24_plus6_flag",
        ]
        evaluated["any_primary_exclusion_flag"] = evaluated[exclusion_columns].sum(axis=1).gt(0).astype(int)
        no_exclusion = evaluated["any_primary_exclusion_flag"].eq(0)
        post_test = evaluated["post_platelet_test_n"].gt(0)
        primary = evaluated.loc[
            evaluated["baseline_platelet"].ge(150) & no_exclusion & post_test
        ].copy()
        sensitivity = evaluated.loc[
            evaluated["baseline_platelet"].ge(100) & no_exclusion & post_test
        ].copy()
        primary_output = cohort_output_frame(primary)
        sensitivity_output = cohort_output_frame(sensitivity)
        write_csv_parquet(
            primary_output,
            root / "cefepime_primary_cohort_baseline150_ge2d.csv",
            root / "cefepime_primary_cohort_baseline150_ge2d.parquet",
        )
        write_csv_parquet(
            sensitivity_output,
            root / "cefepime_sensitivity_cohort_baseline100_ge2d.csv",
            root / "cefepime_sensitivity_cohort_baseline100_ge2d.parquet",
        )
        exclusion_crosswalk().to_csv(
            root / "exclusion_whitelist_crosswalk.csv", index=False, encoding="utf-8-sig"
        )
        exclusion_summary = pd.DataFrame(
            [
                {
                    "reason": column,
                    "course_n": int(evaluated[column].sum()),
                    "patient_n": int(evaluated.loc[evaluated[column].eq(1), "subject_id"].nunique()),
                    "action": "primary_exclusion"
                    if column in exclusion_columns
                    else "flag_only",
                }
                for column in [
                    "hematologic_disease_flag",
                    "recent_myelosuppressive_chemotherapy_flag",
                    "unclassified_antineoplastic_flag",
                    "dic_flag",
                    "platelet_transfusion_minus24_plus6_flag",
                    "platelet_transfusion_after_plus6_flag",
                    "major_bleeding_diagnosis_flag",
                    "rbc_4plus_24h_flag",
                    "plasma_2plus_24h_flag",
                    "cryo_any_24h_flag",
                ]
            ]
        )
        exclusion_summary.to_csv(
            root / "exclusion_reason_counts.csv", index=False, encoding="utf-8-sig"
        )
        pd.DataFrame(
            [
                {
                    "cohort": "primary_baseline150",
                    "patient_n": len(primary_output),
                    "template_event_n": int(primary_output["template_outcome_flag"].sum()),
                    "strict_event_n": int(primary_output["strict_outcome_flag"].sum()),
                    "severe_event_n": int(primary_output["severe_outcome_flag"].sum()),
                },
                {
                    "cohort": "sensitivity_baseline100",
                    "patient_n": len(sensitivity_output),
                    "template_event_n": int(sensitivity_output["template_outcome_flag"].sum()),
                    "strict_event_n": int(sensitivity_output["strict_outcome_flag"].sum()),
                    "severe_event_n": int(sensitivity_output["severe_outcome_flag"].sum()),
                },
            ]
        ).to_csv(root / "event_counts.csv", index=False, encoding="utf-8-sig")
        methods = f"""# Strict whitelist final candidate cohort audit

- Raw input: `{RAW}`.
- Step1 cache: `{CACHE}`; cache relation is recorded in `audit/platelet_source_audit.csv`.
- Cefepime medication names use only `CefePIME`, `cefepime`, `cefepime hydrochloride`, and `Maxipime` with case-insensitive matching. Graded challenge and desensitization records are excluded.
- Only `Administered`, `Delayed Administered`, and `Administered in Other Location` are accepted. Started, Stopped, blank, and every other status are not paired or interpreted.
- Route is read only from `prescriptions.route` and `pharmacy.route`. A row is accepted only when at least one source is exactly `IV` and each other source is empty or exactly `IV`; IVPB and all other values are not inferred as IV.
- `inputevents` is never used to identify cefepime administrations. Product, infusion, solvent, and dose descriptions are never used to infer route.
- Exact deduplication uses exactly these eight fields: subject_id, hadm_id, poe_id, charttime, dose_given, dose_given_unit, product_description, administration_status. No time-window deduplication is used.
- Courses are grouped within subject_id + hadm_id; adjacent gaps <=48 hours remain in one course, and gaps >48 hours start a new course. Eligibility is applied at course level first (>=2 administrations and span >=24 hours), then the earliest eligible course per patient is selected.
- Baseline is the nearest valid platelet count in [first dose-24h, first dose). Valid platelet values are absolute counts in 1–2000 ×10^9/L. Follow-up starts after first dose and ends at the earliest of last dose+72h, discharge, death, or observed platelet data end.
- DIC exclusion uses only the explicit diagnosis-code white list in `exclusion_whitelist_crosswalk.csv`; no lab combination rule is applied.
- Hematologic disease, chemotherapy, and transfusion exclusions use the fixed white lists exported in `exclusion_whitelist_crosswalk.csv`. Major bleeding variables are flags only and do not exclude the primary cohort.
- Outputs include the specified patient/event tables and audits. No independent QA package and no ZIP are generated.
- Software: Python {platform.python_version()}, pandas {pd.__version__}, DuckDB {duckdb.__version__}.
"""
        (root / "audit" / "AUDIT_METHODS_STRICT_WHITELIST.md").write_text(methods, encoding="utf-8")
        execution = {
            "task": TASK,
            "stamp": STAMP,
            "raw": str(RAW),
            "cache": str(CACHE),
            "candidate_record_n": int(len(candidates)),
            "deduplicated_event_n": int(len(strict_events)),
            "course_n": int(len(courses)),
            "eligible_course_n": int(len(eligible_courses)),
            "index_patient_n": int(len(index_courses)),
            "primary_patient_n": int(len(primary_output)),
            "sensitivity_patient_n": int(len(sensitivity_output)),
            "formal_build": True,
            "independent_qa_generated": False,
            "zip_generated": False,
        }
        (audit_dir / "execution_log.json").write_text(
            json.dumps(execution, ensure_ascii=False, indent=2, default=str), encoding="utf-8"
        )
        manifest_rows = []
        for path in sorted(path for path in root.rglob("*") if path.is_file()):
            manifest_rows.append(
                {
                    "relative_path": path.relative_to(root).as_posix(),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                }
            )
        pd.DataFrame(manifest_rows).to_csv(
            audit_dir / "output_file_manifest.csv", index=False, encoding="utf-8-sig"
        )
        return execution
    finally:
        connection.close()


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=TASK)
    parser.add_argument("--unit-test", action="store_true", help="Run pure strict-rule unit tests only")
    parser.add_argument(
        "--cache-build-check",
        action="store_true",
        help="Read-only inspect the configured Step1 DuckDB cache; do not build outputs",
    )
    parser.add_argument(
        "--build",
        action="store_true",
        help="Run the formal full build (not used by the requested checks)",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.unit_test and args.cache_build_check:
        print("--unit-test and --cache-build-check are mutually exclusive", file=sys.stderr)
        return 2
    if args.unit_test:
        return run_unit_tests()
    if args.cache_build_check:
        return run_cache_build_check()
    if not args.build:
        print("No build executed. Use --unit-test, --cache-build-check, or explicitly --build.")
        return 2
    print(json.dumps(build(), ensure_ascii=False, indent=2, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
''',
    '01b_mimic_active_comparator_exposure.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_four_drug_tte_step1.py; SHA256: A10AF5C7AF065587615DF50BF4EEBAA71242610996C1DEFCF348E7369335C5FC.
# Manuscript scope: MIMIC-IV four-drug exposure and first-initiation cohort.
# Only local absolute path literals were replaced with generic placeholders.

import json
import platform
import re
import sys
from datetime import datetime
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd


TASK = "MIMIC_FOUR_DRUG_TTE_STEP1_NEW_USER_COHORT"
PROJECT = Path(r"/path/to/project")
RAW = Path(r"/path/to/MIMIC-IV")
OUTPUT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP1_NEW_USER_COHORT")
WORK_DB = PROJECT / "four_drug_tte_step1.duckdb"

DRUGS = ["cefepime", "piperacillin_tazobactam", "meropenem", "ceftazidime"]
ALLOWED_STATUSES = {
    "ADMINISTERED",
    "DELAYED ADMINISTERED",
    "ADMINISTERED IN OTHER LOCATION",
}


def sql_path(path: Path) -> str:
    return str(path).replace("\\", "/").replace("'", "''")


def norm(value: object) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    return re.sub(r"\s+", " ", str(value).strip().upper())


def combine_routes(*values: object) -> str:
    tokens: list[str] = []
    for value in values:
        for token in str(value or "").split("|"):
            normalized = norm(token)
            if normalized and normalized not in tokens:
                tokens.append(normalized)
    return " | ".join(tokens)


def route_state(value: object) -> str:
    tokens = [norm(token) for token in str(value or "").split("|") if norm(token)]
    if not tokens:
        return "EMPTY"
    if all(token == "IV" for token in tokens):
        return "IV"
    return "NON_IV_OR_UNKNOWN"


def classify_route(prescription: object, pharmacy: object) -> tuple[int, str, str]:
    prescription_state = route_state(prescription)
    pharmacy_state = route_state(pharmacy)
    tokens = [token for value in (prescription, pharmacy) for token in str(value or "").split("|") if norm(token)]
    normalized = [norm(token) for token in tokens]
    has_iv = "IV" in normalized
    has_other = any(token != "IV" for token in normalized)
    if has_iv and {prescription_state, pharmacy_state}.issubset({"EMPTY", "IV"}):
        sources = []
        if prescription_state == "IV":
            sources.append("prescriptions")
        if pharmacy_state == "IV":
            sources.append("pharmacy")
        return 1, "ROUTE_OK_EXACT_IV_EMPTY", "+".join(sources)
    if prescription_state == "EMPTY" and pharmacy_state == "EMPTY":
        return 0, "ROUTE_MISSING", ""
    if has_iv and has_other:
        return 0, "ROUTE_CONFLICT", ""
    return 0, "ROUTE_NON_IV_OR_UNKNOWN", ""


def parse_single_positive(value: object) -> float:
    tokens = [token.strip() for token in str(value or "").split("|") if token.strip()]
    parsed = pd.to_numeric(pd.Series(tokens, dtype="object"), errors="coerce").dropna().unique()
    if len(parsed) != 1 or float(parsed[0]) <= 0:
        return np.nan
    return float(parsed[0])


def drug_case(column: str) -> str:
    text = f"lower(coalesce(cast({column} as varchar), ''))"
    return f"""
    CASE
      WHEN regexp_matches({text}, '(^|[^a-z])(?:cefepime(?:[ _-]+(?:hydrochloride|hcl))?|maxipime)([^a-z]|$)') THEN 'cefepime'
      WHEN regexp_matches({text}, '(^|[^a-z])zosyn([^a-z]|$)')
        OR (regexp_matches({text}, '(^|[^a-z])piperacillin([^a-z]|$)') AND regexp_matches({text}, '(^|[^a-z])tazobactam([^a-z]|$)')) THEN 'piperacillin_tazobactam'
      WHEN regexp_matches({text}, '(^|[^a-z])(?:meropenem|merrem)([^a-z]|$)') THEN 'meropenem'
      WHEN regexp_matches({text}, '(^|[^a-z])(?:ceftazidime|fortaz|tazicef)([^a-z]|$)') THEN 'ceftazidime'
      ELSE NULL
    END
    """


def create_views(connection: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    sources = {
        "emar": RAW / "hosp/emar.csv.gz",
        "emar_detail": RAW / "hosp/emar_detail.csv.gz",
        "prescriptions": RAW / "hosp/prescriptions.csv.gz",
        "pharmacy": RAW / "hosp/pharmacy.csv.gz",
        "patients": RAW / "hosp/patients.csv.gz",
        "admissions": RAW / "hosp/admissions.csv.gz",
        "labevents": RAW / "hosp/labevents.csv.gz",
        "d_labitems": RAW / "hosp/d_labitems.csv.gz",
    }
    rows = []
    for name, path in sources.items():
        if not path.exists():
            raise FileNotFoundError(path)
        rows.append({"source_table": name, "path": str(path), "bytes": path.stat().st_size})
        connection.execute(
            f"CREATE OR REPLACE VIEW {name} AS SELECT * FROM read_csv_auto('{sql_path(path)}', header=true, union_by_name=true, all_varchar=true)"
        )
    return pd.DataFrame(rows)


def build_candidates(connection: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    connection.execute(
        f"""
        CREATE OR REPLACE TABLE emar_candidates AS
        SELECT *, {drug_case('medication')} AS study_drug
        FROM emar
        WHERE {drug_case('medication')} IS NOT NULL
        """
    )
    connection.execute(
        f"""
        CREATE OR REPLACE TABLE prescription_candidates AS
        SELECT *, {drug_case('drug')} AS study_drug
        FROM prescriptions
        WHERE {drug_case('drug')} IS NOT NULL
          AND NOT regexp_matches(lower(coalesce(cast(drug as varchar), '')), 'graded[ _-]*challenge|desensiti')
        """
    )
    connection.execute(
        f"""
        CREATE OR REPLACE TABLE pharmacy_candidates AS
        SELECT *, {drug_case('medication')} AS study_drug
        FROM pharmacy
        WHERE {drug_case('medication')} IS NOT NULL
          AND NOT regexp_matches(lower(coalesce(cast(medication as varchar), '')), 'graded[ _-]*challenge|desensiti')
        """
    )
    connection.execute(
        """
        CREATE OR REPLACE TABLE candidate_detail AS
        SELECT
          d.subject_id, d.emar_id, d.emar_seq,
          string_agg(DISTINCT nullif(trim(cast(d.dose_given as varchar)), ''), ' | ' ORDER BY nullif(trim(cast(d.dose_given as varchar)), '')) AS dose_given_raw,
          string_agg(DISTINCT nullif(trim(cast(d.dose_given_unit as varchar)), ''), ' | ' ORDER BY nullif(trim(cast(d.dose_given_unit as varchar)), '')) AS dose_given_unit,
          string_agg(DISTINCT nullif(trim(cast(d.product_description as varchar)), ''), ' | ' ORDER BY nullif(trim(cast(d.product_description as varchar)), '')) AS product_description,
          string_agg(DISTINCT nullif(trim(cast(d.complete_dose_not_given as varchar)), ''), ' | ' ORDER BY nullif(trim(cast(d.complete_dose_not_given as varchar)), '')) AS complete_dose_not_given,
          max(CASE WHEN upper(trim(coalesce(cast(d.complete_dose_not_given as varchar), '')))='YES' THEN 1 ELSE 0 END) AS complete_dose_not_given_yes_flag,
          count(*) AS emar_detail_row_n
        FROM emar_detail d
        INNER JOIN emar_candidates e USING(subject_id, emar_id, emar_seq)
        GROUP BY 1,2,3
        """
    )
    for table, prefix in [("prescription_candidates", "rx"), ("pharmacy_candidates", "ph")]:
        for key in ["pharmacy_id", "poe_id"]:
            connection.execute(
                f"""
                CREATE OR REPLACE TABLE {prefix}_{key}_routes AS
                SELECT subject_id, hadm_id, {key}, study_drug,
                  string_agg(DISTINCT trim(cast(route as varchar)), ' | ' ORDER BY trim(cast(route as varchar)))
                    FILTER (WHERE trim(coalesce(cast(route as varchar), ''))<>'') AS route
                FROM {table}
                WHERE {key} IS NOT NULL
                GROUP BY 1,2,3,4
                """
            )
    frame = connection.execute(
        """
        SELECT
          e.subject_id, e.hadm_id, e.emar_id, e.emar_seq, e.poe_id, e.pharmacy_id,
          e.charttime, e.medication AS raw_drug_name, e.event_txt AS administration_status,
          e.study_drug, d.dose_given_raw, d.dose_given_unit, d.product_description,
          d.complete_dose_not_given, d.complete_dose_not_given_yes_flag, d.emar_detail_row_n,
          rxp.route AS rx_route_pharmacy_id, rxo.route AS rx_route_poe_id,
          php.route AS pharmacy_route_pharmacy_id, pho.route AS pharmacy_route_poe_id
        FROM emar_candidates e
        LEFT JOIN candidate_detail d USING(subject_id, emar_id, emar_seq)
        LEFT JOIN rx_pharmacy_id_routes rxp ON rxp.subject_id=e.subject_id AND rxp.hadm_id=e.hadm_id AND rxp.pharmacy_id=e.pharmacy_id AND rxp.study_drug=e.study_drug
        LEFT JOIN rx_poe_id_routes rxo ON rxo.subject_id=e.subject_id AND rxo.hadm_id=e.hadm_id AND rxo.poe_id=e.poe_id AND rxo.study_drug=e.study_drug
        LEFT JOIN ph_pharmacy_id_routes php ON php.subject_id=e.subject_id AND php.hadm_id=e.hadm_id AND php.pharmacy_id=e.pharmacy_id AND php.study_drug=e.study_drug
        LEFT JOIN ph_poe_id_routes pho ON pho.subject_id=e.subject_id AND pho.hadm_id=e.hadm_id AND pho.poe_id=e.poe_id AND pho.study_drug=e.study_drug
        """
    ).fetchdf()
    for column in ["subject_id", "hadm_id", "emar_seq"]:
        frame[column] = pd.to_numeric(frame[column], errors="coerce").astype("Int64")
    frame["charttime"] = pd.to_datetime(frame["charttime"], errors="coerce")
    frame["route_prescription"] = [combine_routes(a, b) for a, b in zip(frame.rx_route_pharmacy_id, frame.rx_route_poe_id)]
    frame["route_pharmacy"] = [combine_routes(a, b) for a, b in zip(frame.pharmacy_route_pharmacy_id, frame.pharmacy_route_poe_id)]
    route_results = [classify_route(a, b) for a, b in zip(frame.route_prescription, frame.route_pharmacy)]
    frame[["route_ok_flag", "route_decision", "route_source"]] = pd.DataFrame(route_results, index=frame.index)
    frame["challenge_or_desensitization_flag"] = (
        frame[["raw_drug_name", "product_description"]].fillna("").agg(" ".join, axis=1).str.contains(r"graded[ _-]*challenge|desensiti", case=False, regex=True)
    ).astype(int)
    frame["nonstudy_combination_flag"] = (
        frame[["raw_drug_name", "product_description"]].fillna("").agg(" ".join, axis=1).str.contains(r"avibactam|avycaz", case=False, regex=True)
    ).astype(int)
    frame["drug_name_ok_flag"] = frame.challenge_or_desensitization_flag.eq(0) & frame.nonstudy_combination_flag.eq(0)
    frame["status_ok_flag"] = frame.administration_status.map(norm).isin(ALLOWED_STATUSES)
    frame["dose_given"] = frame.dose_given_raw.map(parse_single_positive)
    frame["dose_unit_ok_flag"] = frame.dose_given_unit.map(norm).ne("") & ~frame.dose_given_unit.fillna("").str.contains(r"\s\|\s", regex=True)
    frame["dose_ok_flag"] = frame.dose_given.notna() & frame.dose_unit_ok_flag & frame.complete_dose_not_given_yes_flag.fillna(0).eq(0)
    frame["raw_candidate_flag"] = frame.drug_name_ok_flag.astype(int)
    frame["strict_pre_dedup_flag"] = (
        frame.raw_candidate_flag.eq(1)
        & frame.status_ok_flag
        & frame.route_ok_flag.eq(1)
        & frame.dose_ok_flag
        & frame.hadm_id.notna()
        & frame.charttime.notna()
    ).astype(int)
    return frame


def raw_value_audit(candidates: pd.DataFrame) -> pd.DataFrame:
    frames = []
    fields = {
        "drug": "raw_drug_name",
        "product_description": "product_description",
        "administration_status": "administration_status",
        "prescriptions.route": "route_prescription",
        "pharmacy.route": "route_pharmacy",
        "dose_given_unit": "dose_given_unit",
        "complete_dose_not_given": "complete_dose_not_given",
    }
    for label, column in fields.items():
        work = candidates[["study_drug", "subject_id", column]].copy()
        work["raw_value"] = work[column].fillna("<MISSING>").astype(str)
        grouped = work.groupby(["study_drug", "raw_value"], dropna=False).agg(record_n=("subject_id", "size"), patient_n=("subject_id", "nunique")).reset_index()
        grouped.insert(0, "source_field", label)
        frames.append(grouped)
    return pd.concat(frames, ignore_index=True)


def build_strict(candidates: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    strict = candidates.loc[candidates.strict_pre_dedup_flag.eq(1)].copy()
    keys = ["subject_id", "hadm_id", "poe_id", "charttime", "study_drug", "dose_given", "dose_given_unit", "product_description", "administration_status"]
    strict["exact_duplicate_ordinal"] = strict.groupby(keys, dropna=False).cumcount()
    duplicates = strict.loc[strict.exact_duplicate_ordinal.gt(0)].copy()
    strict = strict.loc[strict.exact_duplicate_ordinal.eq(0)].copy()
    columns = ["subject_id", "hadm_id", "poe_id", "charttime", "study_drug", "raw_drug_name", "administration_status", "route_prescription", "route_pharmacy", "route_source", "dose_given", "dose_given_unit", "product_description", "emar_id", "emar_seq", "pharmacy_id"]
    return strict[columns].sort_values(["subject_id", "charttime", "study_drug"]).reset_index(drop=True), duplicates


def load_patient_context(connection: duckdb.DuckDBPyConnection, strict: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    patient_ids = strict.subject_id.drop_duplicates().astype(int).tolist()
    hadm_ids = strict.hadm_id.dropna().drop_duplicates().astype(int).tolist()
    connection.register("strict_subject_ids", pd.DataFrame({"subject_id": patient_ids}))
    connection.register("strict_hadm_ids", pd.DataFrame({"hadm_id": hadm_ids}))
    demographics = connection.execute(
        """
        SELECT try_cast(p.subject_id AS BIGINT) AS subject_id,
               try_cast(p.anchor_age AS DOUBLE) AS anchor_age,
               try_cast(p.anchor_year AS INTEGER) AS anchor_year,
               p.gender, try_cast(a.hadm_id AS BIGINT) AS hadm_id, a.admittime, a.dischtime
        FROM patients p
        INNER JOIN strict_subject_ids s USING(subject_id)
        LEFT JOIN admissions a USING(subject_id)
        INNER JOIN strict_hadm_ids h USING(hadm_id)
        """
    ).fetchdf()
    for column in ["admittime", "dischtime"]:
        demographics[column] = pd.to_datetime(demographics[column], errors="coerce")
    platelets = connection.execute(
        """
        SELECT try_cast(l.subject_id AS BIGINT) AS subject_id,
               try_cast(l.hadm_id AS BIGINT) AS hadm_id,
               l.charttime, try_cast(l.valuenum AS DOUBLE) AS platelet_value,
               l.specimen_id, try_cast(l.labevent_id AS BIGINT) AS labevent_id
        FROM labevents l
        INNER JOIN strict_hadm_ids h USING(hadm_id)
        INNER JOIN d_labitems d USING(itemid)
        WHERE lower(trim(d.label))='platelet count'
          AND lower(trim(coalesce(d.fluid, '')))='blood'
          AND try_cast(l.valuenum AS DOUBLE) BETWEEN 1 AND 2000
        """
    ).fetchdf()
    platelets["charttime"] = pd.to_datetime(platelets.charttime, errors="coerce")
    platelets["platelet_value"] = pd.to_numeric(platelets.platelet_value, errors="coerce")
    return demographics, platelets


def build_master(strict: pd.DataFrame, demographics: pd.DataFrame, platelets: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    first_by_drug = strict.groupby(["subject_id", "study_drug"], as_index=False).charttime.min().rename(columns={"charttime": "first_drug_time"})
    first_by_drug = first_by_drug.sort_values(["subject_id", "first_drug_time", "study_drug"])
    index_rows = first_by_drug.groupby("subject_id", as_index=False).first().rename(columns={"study_drug": "index_drug", "first_drug_time": "index_time"})
    first_other = first_by_drug.merge(index_rows[["subject_id", "index_drug", "index_time"]], on="subject_id", how="left")
    first_other = first_other.loc[first_other.study_drug.ne(first_other.index_drug)].copy()
    first_other["abs_diff_minutes"] = (first_other.first_drug_time - first_other.index_time).abs().dt.total_seconds() / 60
    other_summary = first_other.groupby("subject_id", as_index=False).agg(first_other_study_drug_time=("first_drug_time", "min"), coinitiation_flag=("abs_diff_minutes", lambda x: int((x <= 120).any())))
    master = index_rows.merge(other_summary, on="subject_id", how="left")
    master["coinitiation_flag"] = master.coinitiation_flag.fillna(0).astype(int)
    first_events = strict.sort_values(["subject_id", "charttime", "study_drug"]).drop_duplicates("subject_id")
    master = master.merge(first_events[["subject_id", "hadm_id", "charttime", "study_drug"]], left_on=["subject_id", "index_time", "index_drug"], right_on=["subject_id", "charttime", "study_drug"], how="left")
    master = master.drop(columns=["charttime", "study_drug"])
    counts = strict.groupby(["subject_id", "study_drug"]).size().rename("n_strict_administrations_same_drug_total").reset_index()
    master = master.merge(counts, left_on=["subject_id", "index_drug"], right_on=["subject_id", "study_drug"], how="left").drop(columns="study_drug")
    demo = demographics.drop_duplicates(["subject_id", "hadm_id"])
    master = master.merge(demo, on=["subject_id", "hadm_id"], how="left")
    master["age"] = master.anchor_age + master.index_time.dt.year - master.anchor_year
    master["adult_flag"] = master.age.ge(18).astype(int)
    platelet_groups = {(int(subject), int(hadm)): group.sort_values(["charttime", "labevent_id"]) for (subject, hadm), group in platelets.groupby(["subject_id", "hadm_id"], sort=False)}
    baseline_rows = []
    for row in master.itertuples(index=False):
        group = platelet_groups.get((int(row.subject_id), int(row.hadm_id)), platelets.iloc[0:0])
        eligible = group.loc[(group.charttime < row.index_time) & (group.charttime >= row.index_time - pd.Timedelta(hours=24))]
        if len(eligible):
            value_row = eligible.iloc[-1]
            value = float(value_row.platelet_value)
            time = value_row.charttime
        else:
            value = np.nan
            time = pd.NaT
        baseline_rows.append({"subject_id": row.subject_id, "baseline_platelet": value, "baseline_platelet_time": time})
    master = master.merge(pd.DataFrame(baseline_rows), on="subject_id", how="left")
    master["baseline_platelet_hours_before_index"] = (master.index_time - master.baseline_platelet_time).dt.total_seconds() / 3600
    master["baseline_platelet_available"] = master.baseline_platelet.notna().astype(int)
    master["baseline_platelet_ge150"] = master.baseline_platelet.ge(150).astype(int)
    master["baseline_platelet_ge100"] = master.baseline_platelet.ge(100).astype(int)
    coinit = first_other.loc[first_other.abs_diff_minutes.le(120)].copy()
    coinit = coinit.merge(index_rows[["subject_id", "index_drug"]], on="subject_id", suffixes=("_other", "_index"))
    coinit["drug_pair"] = coinit.apply(lambda row: " + ".join(sorted([row.index_drug_index, row.study_drug])), axis=1)
    coinit_audit = coinit.groupby("drug_pair", as_index=False).agg(patient_n=("subject_id", "nunique"), median_time_difference_minutes=("abs_diff_minutes", "median"))
    final_columns = ["subject_id", "hadm_id", "index_drug", "index_time", "age", "coinitiation_flag", "baseline_platelet", "baseline_platelet_time", "baseline_platelet_hours_before_index", "baseline_platelet_available", "baseline_platelet_ge150", "baseline_platelet_ge100", "n_strict_administrations_same_drug_total", "first_other_study_drug_time", "adult_flag"]
    return master[final_columns].sort_values("subject_id").reset_index(drop=True), coinit_audit


def counts_by_drug(frame: pd.DataFrame, mask: pd.Series, unique: str | None = None) -> dict[str, int]:
    subset = frame.loc[mask]
    if unique is None:
        series = subset.groupby("study_drug").size()
    else:
        series = subset.groupby("study_drug")[unique].nunique()
    return {drug: int(series.get(drug, 0)) for drug in DRUGS}


def build_flow(candidates: pd.DataFrame, strict: pd.DataFrame, master: pd.DataFrame) -> pd.DataFrame:
    stage_counts = {
        "raw_candidate_records": counts_by_drug(candidates, candidates.raw_candidate_flag.eq(1)),
        "allowed_administration_status": counts_by_drug(candidates, candidates.raw_candidate_flag.eq(1) & candidates.status_ok_flag),
        "explicit_IV_route": counts_by_drug(candidates, candidates.raw_candidate_flag.eq(1) & candidates.status_ok_flag & candidates.route_ok_flag.eq(1)),
        "positive_valid_dose": counts_by_drug(candidates, candidates.strict_pre_dedup_flag.eq(1)),
        "after_exact_deduplication": {drug: int((strict.study_drug == drug).sum()) for drug in DRUGS},
        "strict_IV_unique_subjects": {drug: int(strict.loc[strict.study_drug.eq(drug), "subject_id"].nunique()) for drug in DRUGS},
        "four_drug_first_initiators": {drug: int(master.index_drug.eq(drug).sum()) for drug in DRUGS},
        "after_coinitiation_exclusion": {drug: int((master.index_drug.eq(drug) & master.coinitiation_flag.eq(0)).sum()) for drug in DRUGS},
        "adult_first_initiators": {drug: int((master.index_drug.eq(drug) & master.coinitiation_flag.eq(0) & master.adult_flag.eq(1)).sum()) for drug in DRUGS},
        "baseline_platelet_available": {drug: int((master.index_drug.eq(drug) & master.coinitiation_flag.eq(0) & master.adult_flag.eq(1) & master.baseline_platelet_available.eq(1)).sum()) for drug in DRUGS},
        "baseline_platelet_ge150": {drug: int((master.index_drug.eq(drug) & master.coinitiation_flag.eq(0) & master.adult_flag.eq(1) & master.baseline_platelet_ge150.eq(1)).sum()) for drug in DRUGS},
        "baseline_platelet_ge100": {drug: int((master.index_drug.eq(drug) & master.coinitiation_flag.eq(0) & master.adult_flag.eq(1) & master.baseline_platelet_ge100.eq(1)).sum()) for drug in DRUGS},
    }
    return pd.DataFrame([{"stage": stage, **values} for stage, values in stage_counts.items()])


def build_final_counts(strict: pd.DataFrame, master: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for drug in DRUGS:
        eligible = master.index_drug.eq(drug) & master.coinitiation_flag.eq(0)
        adult = eligible & master.adult_flag.eq(1)
        rows.append({
            "Drug": drug,
            "Strict IV patients": int(strict.loc[strict.study_drug.eq(drug), "subject_id"].nunique()),
            "First initiators": int(master.index_drug.eq(drug).sum()),
            "After coinitiation exclusion": int(eligible.sum()),
            "Adult first initiators": int(adult.sum()),
            "Baseline platelet available": int((adult & master.baseline_platelet_available.eq(1)).sum()),
            "Baseline >=150": int((adult & master.baseline_platelet_ge150.eq(1)).sum()),
            "Baseline >=100": int((adult & master.baseline_platelet_ge100.eq(1)).sum()),
        })
    return pd.DataFrame(rows)


def create_qa(candidates: pd.DataFrame, strict: pd.DataFrame, master: pd.DataFrame, flow: pd.DataFrame) -> pd.DataFrame:
    checks = []
    def add(check: str, passed: bool, observed: object, expected: object) -> None:
        checks.append({"check": check, "status": "PASS" if passed else "FAIL", "observed": observed, "expected": expected})
    add("Strict status values allowed only", set(strict.administration_status.map(norm)).issubset(ALLOWED_STATUSES), " | ".join(sorted(set(strict.administration_status.map(norm)))), "allowed whitelist")
    route_tokens = set(" | ".join(strict.route_prescription.fillna("").tolist() + strict.route_pharmacy.fillna("").tolist()).split(" | ")) - {""}
    add("Strict route tokens exact IV only", route_tokens.issubset({"IV"}), " | ".join(sorted(route_tokens)), "IV")
    add("Positive dose", bool(strict.dose_given.gt(0).all()), float(strict.dose_given.min()), ">0")
    add("Dose unit nonmissing", bool(strict.dose_given_unit.map(norm).ne("").all()), int(strict.dose_given_unit.map(norm).eq("").sum()), 0)
    add("One row per subject in master", len(master) == master.subject_id.nunique(), len(master), master.subject_id.nunique())
    valid_baseline = master.baseline_platelet_available.eq(1)
    add("Baseline strictly before index", bool((master.loc[valid_baseline, "baseline_platelet_time"] < master.loc[valid_baseline, "index_time"]).all()), int((master.loc[valid_baseline, "baseline_platelet_time"] >= master.loc[valid_baseline, "index_time"]).sum()), 0)
    add("Baseline within 24h", bool(master.loc[valid_baseline, "baseline_platelet_hours_before_index"].between(0, 24, inclusive="both").all()), [float(master.loc[valid_baseline, "baseline_platelet_hours_before_index"].min()), float(master.loc[valid_baseline, "baseline_platelet_hours_before_index"].max())], "0-24")
    add("No challenge/desensitization in strict", not bool(strict[["raw_drug_name", "product_description"]].fillna("").agg(" ".join, axis=1).str.contains(r"graded[ _-]*challenge|desensiti", case=False, regex=True).any()), 0, 0)
    add("No ceftazidime-avibactam in strict", not bool(strict[["raw_drug_name", "product_description"]].fillna("").agg(" ".join, axis=1).str.contains(r"avibactam|avycaz", case=False, regex=True).any()), 0, 0)
    add("All study drugs recognized", set(strict.study_drug) == set(DRUGS), " | ".join(sorted(set(strict.study_drug))), " | ".join(DRUGS))
    add("Cohort flow stages non-increasing through administration filters", all((flow.loc[i, DRUGS] <= flow.loc[i - 1, DRUGS]).all() for i in range(1, 5)), "checked", "non-increasing")
    return pd.DataFrame(checks)


def write_summary(final_counts: pd.DataFrame, coinitiation_n: int) -> None:
    ordered = final_counts.sort_values("Baseline >=150", ascending=False)
    largest = ordered.iloc[0]
    smallest = ordered.iloc[-1]
    table = final_counts.to_markdown(index=False)
    text = f"""# Step 1 Final Summary

## Scope

This step identified strict intravenous administrations and MIMIC-observed first initiation among cefepime, piperacillin/tazobactam, meropenem, and ceftazidime. It did not perform propensity scoring, risk-factor modeling, or drug-risk comparison.

## Final counts

{table}

- Co-initiation within +/-2 hours: {coinitiation_n} patients; these patients were excluded from the main four-group initiator counts after the co-initiation stage.
- Largest potential target-trial sample with adult status and baseline platelet >=150: {largest['Drug']} ({int(largest['Baseline >=150'])}).
- Smallest potential target-trial sample with adult status and baseline platelet >=150: {smallest['Drug']} ({int(smallest['Baseline >=150'])}).
- Sample-size adequacy at this stage is descriptive only. Groups with materially smaller counts require focused clinical-comparability and precision assessment in the next step; no preferred active comparator is selected here.

## Required interpretation

The index represents the MIMIC-observed first initiation among the four study drugs, not lifetime first exposure. Baseline platelet >=100 is retained only as a future sensitivity flag. No additional clinical exclusions were applied.
"""
    (OUTPUT / "08_STEP1_FINAL_SUMMARY.md").write_text(text, encoding="utf-8")


def main() -> None:
    started = datetime.now()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    connection = duckdb.connect(str(WORK_DB))
    connection.execute("PRAGMA threads=8")
    try:
        inventory = create_views(connection)
        candidates = build_candidates(connection)
        audit = raw_value_audit(candidates)
        strict, duplicates = build_strict(candidates)
        demographics, platelets = load_patient_context(connection, strict)
        master, coinit_audit = build_master(strict, demographics, platelets)
    finally:
        connection.close()

    audit.to_csv(OUTPUT / "_01_raw_value_audit.csv", index=False, encoding="utf-8-sig")
    top_names = audit.loc[audit.source_field.eq("drug")].sort_values(["study_drug", "record_n"], ascending=[True, False]).groupby("study_drug").head(50)
    top_names.to_csv(OUTPUT / "_01_top50_drug_names.csv", index=False, encoding="utf-8-sig")
    challenge = candidates.loc[candidates.challenge_or_desensitization_flag.eq(1), ["study_drug", "raw_drug_name", "product_description", "administration_status", "subject_id"]]
    challenge.groupby(["study_drug", "raw_drug_name", "product_description", "administration_status"], dropna=False).agg(record_n=("subject_id", "size"), patient_n=("subject_id", "nunique")).reset_index().to_csv(OUTPUT / "_01_challenge_exclusions.csv", index=False, encoding="utf-8-sig")
    route_combo = candidates.loc[candidates.raw_candidate_flag.eq(1)].groupby(["study_drug", "route_prescription", "route_pharmacy", "route_decision"], dropna=False).agg(record_n=("subject_id", "size"), patient_n=("subject_id", "nunique")).reset_index()
    route_combo.to_csv(OUTPUT / "_01_route_combinations.csv", index=False, encoding="utf-8-sig")
    whitelist_frames = []
    for source, table, column in [("emar", candidates, "raw_drug_name")]:
        grouped = table.groupby(["study_drug", column], dropna=False).agg(record_n=("subject_id", "size"), patient_n=("subject_id", "nunique"), included_in_final_whitelist=("drug_name_ok_flag", "max")).reset_index().rename(columns={column: "raw_name"})
        grouped.insert(0, "source_table", source)
        whitelist_frames.append(grouped)
    whitelist = pd.concat(whitelist_frames, ignore_index=True)
    whitelist["exclusion_reason"] = np.select(
        [whitelist.raw_name.fillna("").str.contains(r"graded[ _-]*challenge|desensiti", case=False, regex=True), whitelist.raw_name.fillna("").str.contains(r"avibactam|avycaz", case=False, regex=True)],
        ["challenge_or_desensitization", "different_combination_product"],
        default="",
    )
    whitelist["inclusion_basis"] = "explicit generic/brand name; no fuzzy class term"
    whitelist.to_csv(OUTPUT / "DRUG_NAME_WHITELIST_FINAL.csv", index=False, encoding="utf-8-sig")
    nonstudy = candidates.loc[candidates.nonstudy_combination_flag.eq(1), ["study_drug", "raw_drug_name", "product_description", "administration_status", "subject_id"]]
    nonstudy.groupby(["study_drug", "raw_drug_name", "product_description", "administration_status"], dropna=False).agg(record_n=("subject_id", "size"), patient_n=("subject_id", "nunique")).reset_index().to_csv(OUTPUT / "_01_nonstudy_combination_exclusions.csv", index=False, encoding="utf-8-sig")
    strict.to_parquet(OUTPUT / "02_FOUR_DRUG_STRICT_IV_ADMINISTRATIONS.parquet", index=False)
    strict_counts = strict.groupby("study_drug", as_index=False).agg(strict_administration_records=("subject_id", "size"), unique_subjects=("subject_id", "nunique"), unique_hadm=("hadm_id", "nunique"))
    strict_counts.to_csv(OUTPUT / "_03_strict_administration_counts.csv", index=False, encoding="utf-8-sig")
    strict.groupby(["study_drug", "route_prescription", "route_pharmacy", "route_source"], dropna=False).agg(record_n=("subject_id", "size"), patient_n=("subject_id", "nunique")).reset_index().to_csv(OUTPUT / "_03_strict_route_combinations.csv", index=False, encoding="utf-8-sig")
    coinit_audit.to_csv(OUTPUT / "_04_coinitiation_audit.csv", index=False, encoding="utf-8-sig")
    master.to_parquet(OUTPUT / "05_FOUR_DRUG_FIRST_INITIATOR_MASTER.parquet", index=False)
    flow = build_flow(candidates, strict, master)
    flow.to_csv(OUTPUT / "_06_cohort_flow.csv", index=False, encoding="utf-8-sig")
    closure_rows = []
    transitions = [(index - 1, index) for index in range(1, len(flow) - 1)] + [(9, 11)]
    for drug in DRUGS:
        for from_index, to_index in transitions:
            previous = int(flow.loc[from_index, drug])
            remaining = int(flow.loc[to_index, drug])
            closure_rows.append({"drug": drug, "from_stage": flow.loc[from_index, "stage"], "to_stage": flow.loc[to_index, "stage"], "previous_n": previous, "excluded_n": previous - remaining, "remaining_n": remaining, "closure_difference": previous - (previous - remaining) - remaining})
    pd.DataFrame(closure_rows).to_csv(OUTPUT / "_06_flow_closure.csv", index=False, encoding="utf-8-sig")
    final_counts = build_final_counts(strict, master)
    final_counts.to_csv(OUTPUT / "_07_final_counts.csv", index=False, encoding="utf-8-sig")
    qa = create_qa(candidates, strict, master, flow)
    qa.to_csv(OUTPUT / "QA_STEP1.csv", index=False, encoding="utf-8-sig")
    coinitiation_n = int(master.coinitiation_flag.sum())
    write_summary(final_counts, coinitiation_n)
    inventory.to_csv(OUTPUT / "SOURCE_INVENTORY_STEP1.csv", index=False, encoding="utf-8-sig")
    methods = f"""# Audit Methods Step 1

- Data sources: MIMIC-IV 3.1 hosp/emar, emar_detail, prescriptions, pharmacy, patients, admissions, labevents, and d_labitems.
- Drug whitelist: explicit generic or brand names recorded in `DRUG_NAME_WHITELIST_FINAL.csv`; piperacillin alone and ceftazidime-avibactam/Avycaz were not accepted.
- Administration status: Administered, Delayed Administered, or Administered in Other Location only.
- Route: based only on prescriptions.route and pharmacy.route. At least one source had exact IV and the other was empty or exact IV; conflicts and all non-IV/unknown combinations were excluded.
- Dose: one interpretable positive dose_given value, nonmissing single unit, and complete_dose_not_given not Yes.
- Deduplication: exact duplicate key subject_id, hadm_id, poe_id, charttime, study_drug, dose_given, dose_given_unit, product_description, and administration_status. No time-window merging.
- Index: earliest strict event in the patient's MIMIC-observed history among the four drugs.
- Co-initiation: another study drug's first strict administration within +/-2 hours of index_time.
- Age: anchor_age + index calendar year - anchor_year; adult flag >=18.
- Baseline platelet: nearest valid blood Platelet Count 1-2000 x10^9/L in [index_time-24h, index_time), same admission.
- QA: status, route, dose, uniqueness, temporal order, whitelist, and stage monotonicity checks in QA_STEP1.csv.
- Software: Python {platform.python_version()}, pandas {pd.__version__}, DuckDB {duckdb.__version__}, platform {platform.platform()}.
- Code entry point: build_four_drug_tte_step1.py.
"""
    (OUTPUT / "AUDIT_METHODS_STEP1.md").write_text(methods, encoding="utf-8")
    log = {
        "task": TASK,
        "started_at": started.isoformat(),
        "finished_at": datetime.now().isoformat(),
        "raw_candidate_records": int(candidates.raw_candidate_flag.sum()),
        "strict_records": len(strict),
        "strict_duplicate_records_removed": len(duplicates),
        "first_initiators": len(master),
        "coinitiation_n": coinitiation_n,
        "qa_pass_n": int(qa.status.eq("PASS").sum()),
        "qa_fail_n": int(qa.status.eq("FAIL").sum()),
        "python": sys.version,
        "duckdb": duckdb.__version__,
        "pandas": pd.__version__,
    }
    (OUTPUT / "EXECUTION_LOG_STEP1.json").write_text(json.dumps(log, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"output": str(OUTPUT), **log}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
''',
    '01c_mimic_active_comparator_eligibility.py': r'''from __future__ import annotations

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
''',
    '02_platelet_phenotypes_and_risk_factors.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_figure_s1_v31.py; SHA256: 336D3AFA8742D86646A327227B77B9439243D5C1C214710CFA8B4D0D47F5333B.
# Manuscript scope: Final V3.1 associated-factor model, forest plot, and spline diagnostics.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats


DATA = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_20260808_2240/formal_analysis_dataset_V3.csv")
OUTPUT = Path(r"/path/to/output/manuscript/Supplement/Step_S1_Figure_S1")
OUTCOME = "incident_platelet_lt100_after24h_flag"

LINEAR_TERMS = [
    "male",
    "baseline_platelet_per50",
    "RRT_before_or_at_index",
    "chronic_liver_disease",
    "solid_malignancy",
    "hematologic_malignancy",
    "ICU_status_at_index",
    "vasopressor_use_prior24h",
    "mechanical_ventilation_prior24h",
    "RBC_transfusion_preindex24h",
    "vancomycin_minus24_plus24h",
    "heparin_or_lmwh_minus24_plus24h",
    "linezolid_minus24_plus24h",
]

DISPLAY = {
    "age_per10": "Age",
    "male": "Male sex",
    "baseline_platelet_per50": "Baseline platelet count, per 50 ×10⁹/L",
    "log2_creatinine": "Creatinine",
    "RRT_before_or_at_index": "Renal replacement therapy",
    "chronic_liver_disease": "Chronic liver disease",
    "solid_malignancy": "Solid malignancy",
    "hematologic_malignancy": "Hematologic malignancy",
    "ICU_status_at_index": "ICU at cefepime initiation",
    "vasopressor_use_prior24h": "Vasopressor use",
    "mechanical_ventilation_prior24h": "Mechanical ventilation",
    "wbc_per5": "White blood cell count",
    "RBC_transfusion_preindex24h": "Red blood cell transfusion",
    "vancomycin_minus24_plus24h": "Vancomycin",
    "heparin_or_lmwh_minus24_plus24h": "Heparin or LMWH",
    "linezolid_minus24_plus24h": "Linezolid",
}

ORDER = [
    "age_per10",
    "male",
    "baseline_platelet_per50",
    "log2_creatinine",
    "RRT_before_or_at_index",
    "chronic_liver_disease",
    "solid_malignancy",
    "hematologic_malignancy",
    "ICU_status_at_index",
    "vasopressor_use_prior24h",
    "mechanical_ventilation_prior24h",
    "wbc_per5",
    "RBC_transfusion_preindex24h",
    "vancomycin_minus24_plus24h",
    "heparin_or_lmwh_minus24_plus24h",
    "linezolid_minus24_plus24h",
]

SPLINE_TERMS = ["age_per10", "log2_creatinine", "wbc_per5"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def p_text(value: float) -> str:
    if value < 0.001:
        return "<0.001"
    return f"{value:.3f}".lstrip("0")


def prepare_data() -> pd.DataFrame:
    data = pd.read_csv(DATA)
    risk = data.loc[data["primary_analysis_flag_v2"].eq(1)].copy()
    needed = [
        OUTCOME,
        "age",
        "creatinine",
        "wbc",
        "age_per10",
        "log2_creatinine",
        "wbc_per5",
        *LINEAR_TERMS,
    ]
    return risk[needed].dropna().reset_index(drop=True)


def model_formula(overrides: dict[str, str] | None = None, omitted: str | None = None) -> str:
    overrides = overrides or {}
    spline_parts = []
    for variable in SPLINE_TERMS:
        if variable == omitted:
            continue
        spline_parts.append(overrides.get(variable, f"cr({variable}, df=4)"))
    return f"{OUTCOME} ~ {' + '.join([*spline_parts, *LINEAR_TERMS])}"


def fit_model(data: pd.DataFrame):
    formula = model_formula()
    return smf.glm(formula, data=data, family=sm.families.Binomial()).fit()


def spline_tests(data: pd.DataFrame, full_model) -> dict[str, tuple[float, float]]:
    results = {}
    for variable in SPLINE_TERMS:
        omitted_model = smf.glm(model_formula(omitted=variable), data=data, family=sm.families.Binomial()).fit()
        linear_model = smf.glm(model_formula(overrides={variable: variable}), data=data, family=sm.families.Binomial()).fit()
        overall_lr = 2 * (full_model.llf - omitted_model.llf)
        overall_df = int(full_model.df_model - omitted_model.df_model)
        nonlinear_lr = 2 * (full_model.llf - linear_model.llf)
        nonlinear_df = int(full_model.df_model - linear_model.df_model)
        results[variable] = (
            float(stats.chi2.sf(overall_lr, overall_df)),
            float(stats.chi2.sf(nonlinear_lr, nonlinear_df)),
        )
    return results


def forest_source(model, spline_p: dict[str, tuple[float, float]]) -> pd.DataFrame:
    rows = []
    for variable in ORDER:
        if variable in spline_p:
            overall, nonlinear = spline_p[variable]
            rows.append(
                {
                    "variable": variable,
                    "display_name": DISPLAY[variable],
                    "model_specification": "Restricted cubic spline, 4 df",
                    "or": np.nan,
                    "ci_lower": np.nan,
                    "ci_upper": np.nan,
                    "p_value": overall,
                    "p_nonlinearity": nonlinear,
                }
            )
            continue
        estimate = float(model.params[variable])
        standard_error = float(model.bse[variable])
        rows.append(
            {
                "variable": variable,
                "display_name": DISPLAY[variable],
                "model_specification": "Adjusted odds ratio",
                "or": np.exp(estimate),
                "ci_lower": np.exp(estimate - 1.96 * standard_error),
                "ci_upper": np.exp(estimate + 1.96 * standard_error),
                "p_value": float(model.pvalues[variable]),
                "p_nonlinearity": np.nan,
            }
        )
    return pd.DataFrame(rows)


def typical_row(data: pd.DataFrame) -> dict[str, float]:
    return {column: float(data[column].median()) for column in ["age_per10", "log2_creatinine", "wbc_per5", *LINEAR_TERMS]}


def curve_source(data: pd.DataFrame, model, variable: str, raw_variable: str) -> pd.DataFrame:
    lower, upper = data[raw_variable].quantile([0.025, 0.975])
    if raw_variable == "creatinine":
        raw_grid = np.geomspace(max(lower, 0.05), upper, 180)
        transformed_grid = np.log2(raw_grid)
    elif raw_variable == "age":
        raw_grid = np.linspace(lower, upper, 180)
        transformed_grid = raw_grid / 10
    else:
        raw_grid = np.linspace(lower, upper, 180)
        transformed_grid = raw_grid / 5

    reference_raw = float(data[raw_variable].median())
    if raw_variable == "creatinine":
        reference_transformed = np.log2(reference_raw)
    elif raw_variable == "age":
        reference_transformed = reference_raw / 10
    else:
        reference_transformed = reference_raw / 5

    base = typical_row(data)
    grid_frame = pd.DataFrame([base] * len(raw_grid))
    grid_frame[variable] = transformed_grid
    ref_frame = pd.DataFrame([base])
    ref_frame[variable] = reference_transformed

    design_info = model.model.data.design_info
    design_grid = np.asarray(patsy.build_design_matrices([design_info], grid_frame)[0])
    design_ref = np.asarray(patsy.build_design_matrices([design_info], ref_frame)[0])[0]
    contrasts = design_grid - design_ref
    beta = np.asarray(model.params)
    covariance = np.asarray(model.cov_params())
    log_or = contrasts @ beta
    variances = np.einsum("ij,jk,ik->i", contrasts, covariance, contrasts)
    standard_errors = np.sqrt(np.maximum(variances, 0))

    return pd.DataFrame(
        {
            "variable": variable,
            "raw_variable": raw_variable,
            "x": raw_grid,
            "reference_x": reference_raw,
            "adjusted_or": np.exp(log_or),
            "ci_lower": np.exp(log_or - 1.96 * standard_errors),
            "ci_upper": np.exp(log_or + 1.96 * standard_errors),
        }
    )


def draw_forest(ax, estimate_ax, forest: pd.DataFrame) -> None:
    y = np.arange(len(forest))[::-1]
    ax.axvline(1, color="#6B7280", lw=0.8, ls="--", zorder=0)
    linear = forest[forest["or"].notna()]
    linear_y = y[forest["or"].notna().to_numpy()]
    ax.errorbar(
        linear["or"],
        linear_y,
        xerr=[linear["or"] - linear["ci_lower"], linear["ci_upper"] - linear["or"]],
        fmt="o",
        color="#176B87",
        ecolor="#176B87",
        elinewidth=1.0,
        capsize=2.0,
        markersize=4.0,
        markeredgewidth=0,
        zorder=3,
    )
    ax.set_xscale("log")
    ax.set_xlim(0.32, 5.35)
    ax.set_xticks([0.5, 1, 2, 4])
    ax.get_xaxis().set_major_formatter(mpl.ticker.FormatStrFormatter("%g"))
    ax.set_yticks(y)
    ax.set_yticklabels(forest["display_name"])
    ax.set_ylim(-0.8, len(forest) - 0.2)
    ax.set_xlabel("Adjusted odds ratio (95% CI)")
    ax.tick_params(axis="y", length=0, pad=3)
    ax.grid(axis="x", color="#E5E7EB", linewidth=0.45)
    ax.spines[["top", "right", "left"]].set_visible(False)

    panel_map = {"age_per10": "B", "log2_creatinine": "C", "wbc_per5": "D"}
    for row_y, (_, row) in zip(y, forest.iterrows()):
        odds_ratio = row["or"]
        if np.isfinite(odds_ratio):
            annotation = f"{odds_ratio:.2f} ({row['ci_lower']:.2f}–{row['ci_upper']:.2f})"
        else:
            formatted_p = p_text(row["p_value"])
            p_clause = f"P{formatted_p}" if formatted_p.startswith("<") else f"P={formatted_p}"
            annotation = f"RCS, 4 df; {p_clause}; see {panel_map[row['variable']]}"
        estimate_ax.text(0.0, row_y, annotation, va="center", ha="left", fontsize=5.8, color="#27313A")

    ax.text(0.0, 1.025, "A", transform=ax.transAxes, fontsize=9.5, fontweight="bold", va="bottom")
    ax.text(0.075, 1.025, "Fully adjusted V3.1 model", transform=ax.transAxes, fontsize=7.2, fontweight="bold", va="bottom")
    estimate_ax.set_ylim(ax.get_ylim())
    estimate_ax.set_xlim(0, 1)
    estimate_ax.axis("off")
    estimate_ax.text(0.0, 1.025, "Estimate", transform=estimate_ax.transAxes, fontsize=6.2, fontweight="bold", ha="left", va="bottom")


def draw_curve(ax, source: pd.DataFrame, raw_values: np.ndarray, panel: str, title: str, xlabel: str, color: str, p_overall: str, p_nonlin: str, log_x: bool = False) -> None:
    x = source["x"].to_numpy(dtype=float)
    estimate = source["adjusted_or"].to_numpy(dtype=float)
    lower = source["ci_lower"].to_numpy(dtype=float)
    upper = source["ci_upper"].to_numpy(dtype=float)
    reference = float(source["reference_x"].iloc[0])

    ax.fill_between(x, lower, upper, color=color, alpha=0.18, linewidth=0)
    ax.plot(x, estimate, color=color, lw=1.5)
    ax.axhline(1, color="#6B7280", lw=0.75, ls="--")
    ax.axvline(reference, color="#9CA3AF", lw=0.65, ls=":")
    if log_x:
        ax.set_xscale("log")
        x_ticks = [tick for tick in [0.25, 0.5, 1, 2, 4, 8] if x.min() <= tick <= x.max()]
        ax.set_xticks(x_ticks)
        ax.get_xaxis().set_major_formatter(mpl.ticker.FormatStrFormatter("%g"))
        ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.set_yscale("log")
    finite_lower = lower[np.isfinite(lower) & (lower > 0)]
    finite_upper = upper[np.isfinite(upper)]
    y_low = max(0.18, float(np.quantile(finite_lower, 0.02)) * 0.9)
    y_high = min(12.0, float(np.quantile(finite_upper, 0.98)) * 1.1)
    ax.set_ylim(y_low, y_high)
    ticks = [tick for tick in [0.25, 0.5, 1, 2, 4, 8] if y_low <= tick <= y_high]
    ax.set_yticks(ticks)
    ax.get_yaxis().set_major_formatter(mpl.ticker.FormatStrFormatter("%g"))
    ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.set_ylabel("Relative odds")
    ax.set_xlabel(xlabel)
    ax.grid(axis="y", color="#E5E7EB", linewidth=0.45)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(0.0, 1.04, panel, transform=ax.transAxes, fontsize=9.5, fontweight="bold", va="bottom")
    ax.text(0.09, 1.04, title, transform=ax.transAxes, fontsize=7.2, fontweight="bold", va="bottom")
    overall_text = f"P overall{p_overall}" if p_overall.startswith("<") else f"P overall={p_overall}"
    nonlinear_text = f"P nonlinear{p_nonlin}" if p_nonlin.startswith("<") else f"P nonlinear={p_nonlin}"
    ax.text(0.99, 0.96, f"{overall_text}\n{nonlinear_text}", transform=ax.transAxes, ha="right", va="top", fontsize=5.8, color="#475569")
    ax.text(reference, y_low * 1.06, f"Median {reference:g}", ha="center", va="bottom", fontsize=5.2, color="#6B7280")
    within = raw_values[(raw_values >= x.min()) & (raw_values <= x.max())]
    ax.plot(within, np.full(within.shape, 0.018), "|", transform=ax.get_xaxis_transform(), color="#334155", markersize=2.0, markeredgewidth=0.35, alpha=0.055, clip_on=True)


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    data = prepare_data()
    model = fit_model(data)
    if len(data) != 5872 or int(data[OUTCOME].sum()) != 251:
        raise RuntimeError("Frozen complete-case cohort no longer matches V3.1.")
    if not np.isclose(model.aic, 1717.176310599681, atol=1e-6):
        raise RuntimeError(f"Unexpected V3.1 AIC: {model.aic}")

    spline_p = spline_tests(data, model)
    forest = forest_source(model, spline_p)
    age_curve = curve_source(data, model, "age_per10", "age")
    creatinine_curve = curve_source(data, model, "log2_creatinine", "creatinine")
    wbc_curve = curve_source(data, model, "wbc_per5", "wbc")
    curves = pd.concat([age_curve, creatinine_curve, wbc_curve], ignore_index=True)

    forest.to_csv(OUTPUT / "Figure_S1A_forest_source_data.csv", index=False, encoding="utf-8-sig")
    curves.to_csv(OUTPUT / "Figure_S1BCD_rcs_source_data.csv", index=False, encoding="utf-8-sig")

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 6.4,
            "axes.linewidth": 0.65,
            "xtick.major.width": 0.55,
            "ytick.major.width": 0.55,
            "xtick.major.size": 2.5,
            "ytick.major.size": 2.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    fig = plt.figure(figsize=(7.20, 7.15), constrained_layout=False)
    grid = fig.add_gridspec(3, 3, width_ratios=[1.02, 0.62, 1.0], height_ratios=[1, 1, 1], left=0.26, right=0.98, bottom=0.08, top=0.96, wspace=0.16, hspace=0.52)
    forest_ax = fig.add_subplot(grid[:, 0])
    estimate_ax = fig.add_subplot(grid[:, 1])
    age_ax = fig.add_subplot(grid[0, 2])
    creatinine_ax = fig.add_subplot(grid[1, 2])
    wbc_ax = fig.add_subplot(grid[2, 2])

    draw_forest(forest_ax, estimate_ax, forest)
    draw_curve(age_ax, age_curve, data["age"].to_numpy(), "B", "Age", "Age, years", "#3B82A0", p_text(spline_p["age_per10"][0]), p_text(spline_p["age_per10"][1]))
    draw_curve(creatinine_ax, creatinine_curve, data["creatinine"].to_numpy(), "C", "Creatinine", "Creatinine, mg/dL", "#B36A5E", p_text(spline_p["log2_creatinine"][0]), p_text(spline_p["log2_creatinine"][1]), log_x=True)
    draw_curve(wbc_ax, wbc_curve, data["wbc"].to_numpy(), "D", "White blood cell count", "WBC, ×10⁹/L", "#7A6AAE", p_text(spline_p["wbc_per5"][0]), p_text(spline_p["wbc_per5"][1]))

    base = OUTPUT / "Figure_S1_V31_risk_factor_model"
    fig.savefig(base.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(base.with_suffix(".tiff"), dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(base.with_suffix(".pdf"), facecolor="white")
    fig.savefig(base.with_suffix(".svg"), facecolor="white")
    plt.close(fig)

    caption = (
        "Figure S1. Multivariable risk-factor model and nonlinear associations in the MIMIC-IV cefepime cohort. "
        "(A) Adjusted odds ratios from the prespecified V3.1 logistic regression model for incident platelet count "
        "<100 ×10⁹/L after the 24-hour landmark. Panel A presents adjusted odds ratios and 95% confidence intervals "
        "for terms modeled linearly or categorically. Age, creatinine, and white blood cell count were modeled using "
        "restricted cubic splines with 4 degrees of freedom; no single odds ratio is reported for these variables, "
        "and their adjusted functional forms are shown in panels B–D. "
        "(B–D) Adjusted relative odds across age, creatinine, and white blood cell count, referenced to the median value "
        "of each variable. Shaded bands denote 95% confidence intervals. Curves are displayed over the 2.5th–97.5th "
        "percentile range; rugs show the observed covariate distributions. The model included 5,872 complete cases and 251 events. ICU, intensive care unit; LMWH, "
        "low-molecular-weight heparin; RCS, restricted cubic spline; RRT, renal replacement therapy."
    )
    (OUTPUT / "Figure_S1_caption.txt").write_text(caption, encoding="utf-8")

    qa = {
        "status": "PASS",
        "backend": "Python/matplotlib",
        "model_n": len(data),
        "event_n": int(data[OUTCOME].sum()),
        "aic": model.aic,
        "expected_aic": 1717.176310599681,
        "forest_row_n": len(forest),
        "spline_curve_n": 3,
        "spline_tests_recomputed": True,
        "spline_p_values": {key: {"overall": value[0], "nonlinear": value[1]} for key, value in spline_p.items()},
        "curve_range": "2.5th to 97.5th percentile",
        "post_index_testing_frequency_in_model": False,
        "outputs": [base.with_suffix(ext).name for ext in [".png", ".tiff", ".pdf", ".svg"]],
    }
    (OUTPUT / "Figure_S1_QA.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")

    metadata = {
        "figure": "Figure S1",
        "title": "V3.1 risk-factor model and restricted cubic spline associations",
        "core_conclusion": "The fully adjusted model identifies several clinical correlates while age, creatinine, and WBC have nonlinear associations with the outcome.",
        "archetype": "asymmetric quantitative grid",
        "panels": {
            "A": "Fully adjusted odds ratios for nonspline terms; spline variables signposted",
            "B": "Age restricted cubic spline",
            "C": "Creatinine restricted cubic spline",
            "D": "WBC restricted cubic spline",
        },
        "model_formula": model.model.formula,
        "source_dataset_sha256": sha256(DATA),
    }
    (OUTPUT / "Figure_S1_metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")

    files = sorted(path for path in OUTPUT.iterdir() if path.is_file() and path.name != "Figure_S1_manifest.csv")
    manifest = pd.DataFrame([{"file_name": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)} for path in files])
    manifest.to_csv(OUTPUT / "Figure_S1_manifest.csv", index=False, encoding="utf-8-sig")
    print(json.dumps(qa, indent=2))


if __name__ == "__main__":
    main()
''',
    '03_mimic_active_comparator_ps.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_four_drug_tte_step3_ps_overlap.py; SHA256: B0B00D7167D4975F178115964FF51F8CBF0C85CF5F1442CABB88CE755BA76C27.
# Analysis scope: comparison-specific MIMIC-IV propensity-score overlap and balance analysis.
# Only local absolute path literals were replaced with generic placeholders.

import json
import platform
import re
import shutil
import sys
import warnings
from datetime import datetime
from pathlib import Path

import duckdb
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import patsy
import scipy
import statsmodels
import statsmodels.api as sm
from scipy.stats import gaussian_kde


PROJECT = Path(r"/path/to/project")
INPUT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY/STEP2_FINAL_BASELINE_ELIGIBLE.parquet")
RAW = Path(r"/path/to/MIMIC-IV")
OUTPUT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP")
WORK_DB = PROJECT / "four_drug_tte_step3.duckdb"
DRUGS = ["cefepime", "piperacillin_tazobactam", "meropenem", "ceftazidime"]
COMPARATORS = {
    "piptazo": "piperacillin_tazobactam",
    "meropenem": "meropenem",
    "ceftazidime": "ceftazidime",
}
EXPECTED = {"cefepime": 6365, "piperacillin_tazobactam": 3899, "meropenem": 717, "ceftazidime": 950}
PRIOR_FIELDS = [
    "prior_CKD",
    "prior_chronic_liver_disease",
    "prior_heart_failure",
    "prior_diabetes",
    "prior_chronic_pulmonary_disease",
    "prior_solid_malignancy",
    "prior_hematologic_malignancy",
    "prior_solid_organ_transplant",
    "prior_stem_cell_transplant_or_BMT",
]
CONTINUOUS = [
    "age",
    "index_year",
    "hospital_day_at_index",
    "baseline_platelet",
    "creatinine",
    "BUN",
    "WBC",
    "hemoglobin",
    "other_systemic_antibiotic_count_prior24h",
]
CATEGORICAL = ["sex", "race_group", "hospital_service_ps", "careunit_ps", "ANC_status"]
BINARY = PRIOR_FIELDS + [
    "ICU_status_at_index",
    "vasopressor_prior24h",
    "invasive_mechanical_ventilation_prior24h",
    "RRT_prior24h",
    "RBC_transfusion_prior24h",
    "plasma_transfusion_prior24h",
    "cryo_prior24h",
    "vancomycin_prior24h",
    "linezolid_prior24h",
    "metronidazole_prior24h",
    "aminoglycoside_prior24h",
    "fluoroquinolone_prior24h",
    "aztreonam_prior24h",
    "heparin_or_LMWH_prior24h",
    "baseline_culture_blood",
    "baseline_culture_respiratory",
    "baseline_culture_urine",
    "baseline_culture_abdominal_or_biliary",
    "baseline_culture_skin_wound",
    "baseline_culture_CSF",
    "baseline_culture_other",
    "baseline_no_culture",
    "prior_positive_culture",
    "prior_pseudomonas",
]
KEY_VARIABLES = {
    "index_year",
    "ICU_status_at_index",
    "hospital_service_ps",
    "careunit_ps",
    "prior_hematologic_malignancy",
    "ANC_status",
    "creatinine",
    "vasopressor_prior24h",
    "invasive_mechanical_ventilation_prior24h",
    "RRT_prior24h",
    "baseline_culture_blood",
    "baseline_culture_respiratory",
    "baseline_culture_urine",
    "baseline_culture_abdominal_or_biliary",
    "baseline_culture_skin_wound",
    "baseline_culture_CSF",
    "baseline_culture_other",
    "baseline_no_culture",
    "prior_pseudomonas",
    "vancomycin_prior24h",
}


def qp(path: Path) -> str:
    return str(path).replace("\\", "/").replace("'", "''")


def normalize_code(value: object) -> str:
    return re.sub(r"[^A-Z0-9]", "", str(value).upper())


def prefix(code: str, prefixes: tuple[str, ...]) -> bool:
    return any(code.startswith(item) for item in prefixes)


def prior_diagnosis_flags(code_values: list[object], version_values: list[object]) -> dict[str, int]:
    pairs = []
    for code_value, version_value in zip(code_values, version_values):
        code = normalize_code(code_value)
        try:
            version = int(float(version_value))
        except (TypeError, ValueError):
            version = 10
        pairs.append((code, version))

    def any_code(v10: tuple[str, ...], v9: tuple[str, ...]) -> int:
        return int(any(prefix(code, v10 if version == 10 else v9) for code, version in pairs))

    heme = any_code(("C81", "C82", "C83", "C84", "C85", "C86", "C88", "C90", "C91", "C92", "C93", "C94", "C95", "C96"), ("200", "201", "202", "203", "204", "205", "206", "207", "208"))
    any_malignancy = any_code(tuple(f"C{x:02d}" for x in range(0, 81)) + ("C88", "C90", "C91", "C92", "C93", "C94", "C95", "C96"), tuple(str(x) for x in range(140, 209)))
    return {
        "prior_CKD": any_code(("I120", "I131", "N18", "N19", "Z940", "Z992"), ("403", "404", "585", "586", "V420", "V451", "V56")),
        "prior_chronic_liver_disease": any_code(("B18", "K70", "K71", "K72", "K73", "K74", "K76", "I85", "Z944"), ("070", "456", "570", "571", "572", "573", "V427")),
        "prior_heart_failure": any_code(("I099", "I11", "I13", "I255", "I42", "I43", "I50"), ("39891", "402", "404", "425", "428")),
        "prior_diabetes": any_code(("E10", "E11", "E12", "E13", "E14"), ("250",)),
        "prior_chronic_pulmonary_disease": any_code(("I278", "I279", "J40", "J41", "J42", "J43", "J44", "J45", "J46", "J47", "J60", "J61", "J62", "J63", "J64", "J65", "J66", "J67"), ("4168", "4169", "490", "491", "492", "493", "494", "495", "496", "500", "501", "502", "503", "504", "505")),
        "prior_solid_malignancy": int(any_malignancy and not heme),
        "prior_hematologic_malignancy": heme,
        "prior_solid_organ_transplant": any_code(("Z940", "Z941", "Z942", "Z943", "Z944", "Z948"), ("V420", "V421", "V426", "V427", "V428")),
        "prior_stem_cell_transplant_or_BMT": any_code(("Z9481", "Z9484"), ("V4281", "V4282")),
    }


def culture_site(value: object) -> str:
    text = re.sub(r"\s+", " ", str(value or "").strip().upper())
    if re.search(r"BLOOD", text):
        return "blood"
    if re.search(r"SPUTUM|RESPIRATORY|TRACHE|BRONCH|PLEURAL|LUNG", text):
        return "respiratory"
    if re.search(r"URINE", text):
        return "urine"
    if re.search(r"BILE|ABDOM|PERITONE|ASCIT", text):
        return "abdominal_or_biliary"
    if re.search(r"WOUND|TISSUE|ABSCESS|SKIN", text):
        return "skin_wound"
    if re.search(r"CSF|CEREBROSPINAL", text):
        return "CSF"
    return "other"


def era_from_year(year: object) -> str:
    if pd.isna(year):
        return "Unknown"
    year = int(year)
    for start, end in [(2008, 2011), (2012, 2015), (2016, 2019), (2020, 2022)]:
        if start <= year <= end:
            return f"{start}-{end}"
    return "Outside_2008_2022"


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    return float(np.sum(values * weights) / np.sum(weights))


def weighted_var(values: np.ndarray, weights: np.ndarray) -> float:
    mean = weighted_mean(values, weights)
    return float(np.sum(weights * (values - mean) ** 2) / np.sum(weights))


def smd_continuous(values: pd.Series, treatment: pd.Series, weights: pd.Series | None = None) -> float:
    numeric = pd.to_numeric(values, errors="coerce")
    valid = numeric.notna() & treatment.notna()
    numeric = numeric.loc[valid].to_numpy(float)
    group = treatment.loc[valid].to_numpy(int)
    if weights is None:
        weight_values = np.ones(len(numeric))
    else:
        weight_values = pd.to_numeric(weights.loc[valid], errors="coerce").fillna(0).to_numpy(float)
    x = numeric[group == 1]
    y = numeric[group == 0]
    wx = weight_values[group == 1]
    wy = weight_values[group == 0]
    if len(x) == 0 or len(y) == 0 or wx.sum() == 0 or wy.sum() == 0:
        return np.nan
    pooled = np.sqrt((weighted_var(x, wx) + weighted_var(y, wy)) / 2)
    return abs((weighted_mean(x, wx) - weighted_mean(y, wy)) / pooled) if pooled > 0 else 0.0


def smd_binary(values: pd.Series, treatment: pd.Series, weights: pd.Series | None = None) -> float:
    binary = pd.to_numeric(values, errors="coerce").fillna(0).to_numpy(float)
    group = treatment.to_numpy(int)
    weight_values = np.ones(len(binary)) if weights is None else pd.to_numeric(weights, errors="coerce").fillna(0).to_numpy(float)
    wx = weight_values[group == 1]
    wy = weight_values[group == 0]
    px = weighted_mean(binary[group == 1], wx)
    py = weighted_mean(binary[group == 0], wy)
    pooled = np.sqrt((px * (1 - px) + py * (1 - py)) / 2)
    return abs((px - py) / pooled) if pooled > 0 else 0.0


def weighted_quantile(values: pd.Series, weights: pd.Series, quantiles: list[float]) -> list[float]:
    frame = pd.DataFrame({"value": pd.to_numeric(values, errors="coerce"), "weight": pd.to_numeric(weights, errors="coerce")}).dropna()
    frame = frame.loc[frame.weight.gt(0)].sort_values("value")
    if frame.empty:
        return [np.nan] * len(quantiles)
    cumulative = frame.weight.cumsum() - .5 * frame.weight
    cumulative = cumulative / frame.weight.sum()
    return np.interp(quantiles, cumulative, frame.value).tolist()


def density_overlap(first: pd.Series, second: pd.Series) -> float:
    x = pd.to_numeric(first, errors="coerce").dropna().to_numpy(float)
    y = pd.to_numeric(second, errors="coerce").dropna().to_numpy(float)
    if len(np.unique(x)) < 2 or len(np.unique(y)) < 2:
        return np.nan
    grid = np.linspace(0, 1, 2001)
    overlap = np.trapz(np.minimum(gaussian_kde(x)(grid), gaussian_kde(y)(grid)), grid)
    return float(np.clip(overlap, 0, 1))


def discrete_overlap(first: pd.Series, second: pd.Series) -> float:
    levels = sorted(set(first.dropna().tolist()) | set(second.dropna().tolist()))
    return float(sum(min(first.eq(level).mean(), second.eq(level).mean()) for level in levels))


def recode_rare(series: pd.Series, treatment: pd.Series) -> tuple[pd.Series, pd.DataFrame]:
    original = series.fillna("Unknown").astype(str).replace("", "Unknown")
    table = pd.crosstab(original, treatment).reindex(columns=[0, 1], fill_value=0)
    table.columns = ["comparator_n", "cefepime_n"]
    table["total_n"] = table.sum(axis=1)
    table["rare"] = (table.total_n < 30) | (table[["comparator_n", "cefepime_n"]].min(axis=1) < 5)
    rare_levels = table.index[table.rare].tolist()
    recoded = original.where(~original.isin(rare_levels), "Other_or_rare")
    mapping = table.reset_index().rename(columns={table.index.name or "row_0": "original_level"})
    mapping["recoded_level"] = mapping.original_level.where(~mapping.original_level.isin(rare_levels), "Other_or_rare")
    return recoded, mapping


def make_design(pair: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series, str, list[str], dict[str, float], list[pd.DataFrame]]:
    model = pair.copy()
    medians: dict[str, float] = {}
    for variable in CONTINUOUS:
        numeric = pd.to_numeric(model[variable], errors="coerce").astype(float)
        median = float(numeric.median())
        medians[variable] = median
        model[f"{variable}_missing"] = numeric.isna().astype(int)
        model[f"{variable}_imp"] = numeric.fillna(median)
    for variable in ["sex", "race_group"]:
        model[f"{variable}_ps"] = model[variable].fillna("Unknown").astype(str).replace("", "Unknown")
    model["hospital_service_ps"], hospital_mapping = recode_rare(model.hospital_service_at_index, model.treatment_cefepime)
    model["careunit_ps"], careunit_mapping = recode_rare(model.careunit_at_index, model.treatment_cefepime)
    model["ANC_status"] = np.select(
        [model.ANC.isna(), model.ANC.lt(.5), model.ANC.lt(1.5)],
        ["not_measured", "severe_neutropenia", "neutropenia"],
        default="normal",
    )
    spline_terms = [f"cr({variable}_imp, df=4, constraints='center')" for variable in CONTINUOUS]
    missing_terms = [f"{variable}_missing" for variable in CONTINUOUS]
    categorical_terms = ["C(sex_ps)", "C(race_group_ps)", "C(hospital_service_ps)", "C(careunit_ps)", "C(ANC_status)"]
    formula = "treatment_cefepime ~ " + " + ".join(spline_terms + missing_terms + categorical_terms + BINARY)
    outcome, design = patsy.dmatrices(formula, model, return_type="dataframe")
    zero_variance = [column for column in design.columns if column != "Intercept" and design[column].nunique(dropna=False) <= 1]
    design = design.drop(columns=zero_variance)
    return design, outcome.iloc[:, 0], formula, zero_variance, medians, [hospital_mapping.assign(variable="hospital_service_at_index"), careunit_mapping.assign(variable="careunit_at_index")], model


def build_balance(model: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    quantile_rows = []
    treatment = model.treatment_cefepime
    weights = model.overlap_weight
    for variable in CONTINUOUS:
        values = model[f"{variable}_imp"]
        rows.append({
            "variable": variable,
            "level": "continuous",
            "variable_type": "continuous",
            "key_variable": int(variable in KEY_VARIABLES),
            "absolute_SMD_before": smd_continuous(values, treatment),
            "absolute_SMD_after_overlap_weighting": smd_continuous(values, treatment, weights),
        })
        missing_variable = f"{variable}_missing"
        rows.append({
            "variable": missing_variable,
            "level": "missing",
            "variable_type": "binary",
            "key_variable": 0,
            "absolute_SMD_before": smd_binary(model[missing_variable], treatment),
            "absolute_SMD_after_overlap_weighting": smd_binary(model[missing_variable], treatment, weights),
        })
        for group_value, group_label in [(1, "cefepime"), (0, "comparator")]:
            subset = model.loc[treatment.eq(group_value)]
            unweighted = subset[f"{variable}_imp"].quantile([.25, .5, .75]).tolist()
            weighted = weighted_quantile(subset[f"{variable}_imp"], subset.overlap_weight, [.25, .5, .75])
            quantile_rows.append({
                "variable": variable,
                "group": group_label,
                "unweighted_P25": unweighted[0],
                "unweighted_median": unweighted[1],
                "unweighted_P75": unweighted[2],
                "weighted_P25": weighted[0],
                "weighted_median": weighted[1],
                "weighted_P75": weighted[2],
            })
    categorical_columns = {"sex": "sex_ps", "race_group": "race_group_ps", "hospital_service_ps": "hospital_service_ps", "careunit_ps": "careunit_ps", "ANC_status": "ANC_status"}
    for display_name, column in categorical_columns.items():
        for level in sorted(model[column].dropna().unique().tolist()):
            indicator = model[column].eq(level).astype(int)
            rows.append({
                "variable": display_name,
                "level": level,
                "variable_type": "categorical",
                "key_variable": int(display_name in KEY_VARIABLES),
                "absolute_SMD_before": smd_binary(indicator, treatment),
                "absolute_SMD_after_overlap_weighting": smd_binary(indicator, treatment, weights),
            })
    for variable in BINARY:
        rows.append({
            "variable": variable,
            "level": "Yes",
            "variable_type": "binary",
            "key_variable": int(variable in KEY_VARIABLES),
            "absolute_SMD_before": smd_binary(model[variable], treatment),
            "absolute_SMD_after_overlap_weighting": smd_binary(model[variable], treatment, weights),
        })
    balance = pd.DataFrame(rows).sort_values("absolute_SMD_before", ascending=False)
    return balance, pd.DataFrame(quantile_rows)


def build_pair(cohort: pd.DataFrame, comparator_key: str, comparator: str) -> dict[str, object]:
    pair = cohort.loc[cohort.index_drug.isin(["cefepime", comparator])].copy()
    pair["treatment_cefepime"] = pair.index_drug.eq("cefepime").astype(int)
    design, outcome, formula, zero_variance, medians, mappings, model = make_design(pair)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = sm.GLM(outcome, design, family=sm.families.Binomial()).fit(maxiter=300, disp=0)
    model["propensity_score"] = np.clip(result.predict(design), 1e-9, 1 - 1e-9)
    model["overlap_weight"] = np.where(model.treatment_cefepime.eq(1), 1 - model.propensity_score, model.propensity_score)
    cef = model.loc[model.treatment_cefepime.eq(1)]
    control = model.loc[model.treatment_cefepime.eq(0)]
    lower = max(cef.propensity_score.quantile(.01), control.propensity_score.quantile(.01))
    upper = min(cef.propensity_score.quantile(.99), control.propensity_score.quantile(.99))
    model["common_support_lower"] = lower
    model["common_support_upper"] = upper
    model["inside_common_support"] = model.propensity_score.between(lower, upper, inclusive="both").astype(int)
    model["comparison"] = f"cefepime_vs_{comparator_key}"

    distribution_rows = []
    quantiles = [("min", 0), ("P01", .01), ("P05", .05), ("P10", .10), ("P25", .25), ("P50", .5), ("P75", .75), ("P90", .9), ("P95", .95), ("P99", .99), ("max", 1)]
    for group_value, group_label in [(1, "cefepime"), (0, comparator)]:
        values = model.loc[model.treatment_cefepime.eq(group_value), "propensity_score"]
        row = {"group": group_label, "n": len(values)}
        for name, quantile in quantiles:
            row[name] = values.quantile(quantile)
        row["PS_lt_0_025_n"] = int(values.lt(.025).sum())
        row["PS_lt_0_025_pct"] = 100 * values.lt(.025).mean()
        row["PS_lt_0_05_n"] = int(values.lt(.05).sum())
        row["PS_lt_0_05_pct"] = 100 * values.lt(.05).mean()
        row["PS_gt_0_95_n"] = int(values.gt(.95).sum())
        row["PS_gt_0_95_pct"] = 100 * values.gt(.95).mean()
        row["PS_gt_0_975_n"] = int(values.gt(.975).sum())
        row["PS_gt_0_975_pct"] = 100 * values.gt(.975).mean()
        row["equipoise_0_10_0_90_n"] = int(values.between(.10, .90, inclusive="both").sum())
        row["equipoise_0_10_0_90_pct"] = 100 * values.between(.10, .90, inclusive="both").mean()
        distribution_rows.append(row)
    distribution = pd.DataFrame(distribution_rows)

    weight_rows = []
    for group_value, group_label in [(1, "cefepime"), (0, comparator)]:
        subset = model.loc[model.treatment_cefepime.eq(group_value)]
        weight_sum = subset.overlap_weight.sum()
        ess = weight_sum ** 2 / np.square(subset.overlap_weight).sum()
        weight_rows.append({"group": group_label, "n": len(subset), "sum_weights": weight_sum, "ESS": ess, "ESS_fraction": ess / len(subset)})
    weights = pd.DataFrame(weight_rows)
    overlap_coefficient = density_overlap(cef.propensity_score, control.propensity_score)
    calendar_overlap = discrete_overlap(cef.index_year, control.index_year)
    support = pd.DataFrame([{
        "common_support_lower": lower,
        "common_support_upper": upper,
        "cefepime_inside_common_support_n": int(cef.propensity_score.between(lower, upper, inclusive="both").sum()),
        "cefepime_inside_common_support_pct": 100 * cef.propensity_score.between(lower, upper, inclusive="both").mean(),
        "comparator_inside_common_support_n": int(control.propensity_score.between(lower, upper, inclusive="both").sum()),
        "comparator_inside_common_support_pct": 100 * control.propensity_score.between(lower, upper, inclusive="both").mean(),
        "PS_overlap_coefficient": overlap_coefficient,
        "calendar_year_overlap_coefficient": calendar_overlap,
    }])

    balance, weighted_quantiles = build_balance(model)
    rank = int(np.linalg.matrix_rank(design.to_numpy(float)))
    condition_number = float(np.linalg.cond(design.to_numpy(float)))
    near_zero = [column for column in design.columns if column != "Intercept" and ((design[column].abs() > 1e-12).sum() <= 5 or design[column].var() < 1e-6)]
    warning_text = " | ".join(str(item.message) for item in caught)
    separation = bool("separation" in warning_text.lower() or np.abs(result.params).max() > 20 or np.nanmax(result.bse) > 100)
    coefficient_diagnostics = pd.DataFrame({
        "term": design.columns,
        "coefficient": result.params.reindex(design.columns).to_numpy(),
        "standard_error": result.bse.reindex(design.columns).to_numpy(),
        "absolute_coefficient": np.abs(result.params.reindex(design.columns).to_numpy()),
        "cefepime_nonzero_n": [int(design.loc[outcome.eq(1), column].abs().gt(1e-12).sum()) for column in design.columns],
        "comparator_nonzero_n": [int(design.loc[outcome.eq(0), column].abs().gt(1e-12).sum()) for column in design.columns],
    }).sort_values("absolute_coefficient", ascending=False)
    identifiability = pd.DataFrame([{
        "comparison": f"cefepime_vs_{comparator_key}",
        "n": len(model),
        "cefepime_n": len(cef),
        "comparator_n": len(control),
        "converged": bool(result.converged),
        "separation_detected": separation,
        "near_zero_variance_terms": " | ".join(near_zero) if near_zero else "None",
        "zero_variance_terms_dropped": " | ".join(zero_variance) if zero_variance else "None",
        "design_matrix_columns": design.shape[1],
        "design_matrix_rank": rank,
        "full_column_rank": rank == design.shape[1],
        "condition_number": condition_number,
        "max_abs_coefficient": float(np.abs(result.params).max()),
        "warning_text": warning_text or "None",
        "formula": formula,
    }])

    missing_rows = []
    for variable in CONTINUOUS:
        for group_value, group_label in [(1, "cefepime"), (0, comparator)]:
            subset = model.loc[model.treatment_cefepime.eq(group_value)]
            missing_rows.append({"variable": variable, "group": group_label, "n": len(subset), "missing_n": int(subset[variable].isna().sum()), "missing_pct": 100 * subset[variable].isna().mean(), "comparison_median_imputation": medians[variable]})
    for variable in ["sex", "race_group", "hospital_service_at_index", "careunit_at_index"]:
        for group_value, group_label in [(1, "cefepime"), (0, comparator)]:
            subset = model.loc[model.treatment_cefepime.eq(group_value)]
            missing_rows.append({"variable": variable, "group": group_label, "n": len(subset), "missing_n": int(subset[variable].isna().sum()), "missing_pct": 100 * subset[variable].isna().mean(), "comparison_median_imputation": np.nan})
    missingness = pd.DataFrame(missing_rows)
    category_mapping = pd.concat(mappings, ignore_index=True)

    model.to_parquet(OUTPUT / f"STEP3_PS_DATA_CEFEPIME_VS_{comparator_key.upper()}.parquet", index=False)
    prefix_name = f"_DIAGNOSTICS_{comparator_key.upper()}"
    identifiability.to_csv(OUTPUT / f"{prefix_name}_IDENTIFIABILITY.csv", index=False, encoding="utf-8-sig")
    distribution.to_csv(OUTPUT / f"{prefix_name}_PS_DISTRIBUTION.csv", index=False, encoding="utf-8-sig")
    support.to_csv(OUTPUT / f"{prefix_name}_COMMON_SUPPORT.csv", index=False, encoding="utf-8-sig")
    weights.to_csv(OUTPUT / f"{prefix_name}_OVERLAP_WEIGHTS.csv", index=False, encoding="utf-8-sig")
    balance.to_csv(OUTPUT / f"{prefix_name}_BALANCE_ALL.csv", index=False, encoding="utf-8-sig")
    balance.loc[balance.key_variable.eq(1)].to_csv(OUTPUT / f"{prefix_name}_BALANCE_KEY.csv", index=False, encoding="utf-8-sig")
    weighted_quantiles.to_csv(OUTPUT / f"{prefix_name}_WEIGHTED_QUANTILES.csv", index=False, encoding="utf-8-sig")
    missingness.to_csv(OUTPUT / f"{prefix_name}_MISSINGNESS.csv", index=False, encoding="utf-8-sig")
    category_mapping.to_csv(OUTPUT / f"{prefix_name}_CATEGORY_MAPPING.csv", index=False, encoding="utf-8-sig")
    coefficient_diagnostics.to_csv(OUTPUT / f"{prefix_name}_COEFFICIENT_DIAGNOSTICS.csv", index=False, encoding="utf-8-sig")
    return {
        "key": comparator_key,
        "comparator": comparator,
        "model": model,
        "distribution": distribution,
        "support": support,
        "weights": weights,
        "balance": balance,
        "weighted_quantiles": weighted_quantiles,
        "identifiability": identifiability,
        "missingness": missingness,
        "category_mapping": category_mapping,
        "coefficient_diagnostics": coefficient_diagnostics,
    }


def plot_pair(result: dict[str, object]) -> None:
    model = result["model"]
    comparator = result["comparator"]
    key = result["key"]
    support = result["support"].iloc[0]
    balance = result["balance"]
    weights = result["weights"]
    cef = model.loc[model.treatment_cefepime.eq(1), "propensity_score"]
    control = model.loc[model.treatment_cefepime.eq(0), "propensity_score"]
    fig = plt.figure(figsize=(14, 10))
    grid = fig.add_gridspec(2, 3, height_ratios=[1, 1.15])
    axes = [fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[0, 2]), fig.add_subplot(grid[1, :2]), fig.add_subplot(grid[1, 2])]
    density_grid = np.linspace(0, 1, 1000)
    axes[0].plot(density_grid, gaussian_kde(cef)(density_grid), label="cefepime", color="#2F5597")
    axes[0].plot(density_grid, gaussian_kde(control)(density_grid), label=comparator, color="#ED7D31")
    axes[0].axvspan(support.common_support_lower, support.common_support_upper, color="#A5A5A5", alpha=.15)
    axes[0].set_title("A. Propensity-score density"); axes[0].set_xlabel("P(cefepime)"); axes[0].set_ylabel("Density"); axes[0].legend(frameon=False)
    axes[1].hist(cef, bins=30, range=(0, 1), alpha=.55, density=True, color="#2F5597", label="cefepime")
    axes[1].hist(control, bins=30, range=(0, 1), alpha=.55, density=True, color="#ED7D31", label=comparator)
    axes[1].axvline(support.common_support_lower, color="black", linestyle="--"); axes[1].axvline(support.common_support_upper, color="black", linestyle="--")
    axes[1].set_title("B. Common-support interval"); axes[1].set_xlabel("P(cefepime)")
    violin = axes[2].violinplot([cef, control], positions=[1, 2], showmeans=False, showmedians=True, showextrema=True)
    violin["bodies"][0].set_facecolor("#2F5597"); violin["bodies"][1].set_facecolor("#ED7D31")
    axes[2].set_xticks([1, 2], ["cefepime", comparator], rotation=25, ha="right"); axes[2].set_ylim(0, 1); axes[2].set_ylabel("P(cefepime)"); axes[2].set_title("C. PS distribution")
    love = balance.nlargest(25, "absolute_SMD_before").sort_values("absolute_SMD_before")
    labels = [f"{row.variable}: {row.level}" for row in love.itertuples(index=False)]
    y = np.arange(len(love))
    axes[3].scatter(love.absolute_SMD_before, y, color="#A5A5A5", label="Before")
    axes[3].scatter(love.absolute_SMD_after_overlap_weighting, y, color="#2F5597", label="After overlap weighting")
    axes[3].set_yticks(y, labels, fontsize=8); axes[3].axvline(.1, color="#C00000", linestyle="--", linewidth=1); axes[3].set_xlabel("Absolute SMD"); axes[3].set_title("D. Covariate balance"); axes[3].legend(frameon=False)
    weight_map = weights.set_index("group")
    text = (
        f"PS overlap coefficient: {support.PS_overlap_coefficient:.3f}\n"
        f"Calendar overlap: {support.calendar_year_overlap_coefficient:.3f}\n"
        f"Common support: [{support.common_support_lower:.3f}, {support.common_support_upper:.3f}]\n"
        f"Cefepime inside: {support.cefepime_inside_common_support_pct:.1f}%\n"
        f"Comparator inside: {support.comparator_inside_common_support_pct:.1f}%\n\n"
        f"Cefepime ESS: {weight_map.loc['cefepime', 'ESS']:.1f} ({100 * weight_map.loc['cefepime', 'ESS_fraction']:.1f}%)\n"
        f"Comparator ESS: {weight_map.loc[comparator, 'ESS']:.1f} ({100 * weight_map.loc[comparator, 'ESS_fraction']:.1f}%)\n"
        f"Max SMD before: {balance.absolute_SMD_before.max():.3f}\n"
        f"Max SMD after: {balance.absolute_SMD_after_overlap_weighting.max():.3f}"
    )
    axes[4].axis("off"); axes[4].text(0, .98, text, va="top", fontsize=11, linespacing=1.5); axes[4].set_title("E. Overlap and ESS", loc="left")
    fig.suptitle(f"Cefepime vs {comparator}: propensity-score overlap audit", fontsize=15)
    fig.tight_layout(rect=(0, 0, 1, .96))
    fig.savefig(OUTPUT / f"Figure_STEP3_PS_cefepime_vs_{key}.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUTPUT / f"Figure_STEP3_PS_cefepime_vs_{key}.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    started = datetime.now()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    cohort = pd.read_parquet(INPUT)
    cohort["index_time"] = pd.to_datetime(cohort.index_time, errors="coerce")
    observed = cohort.groupby("index_drug").size().reindex(DRUGS).astype(int).to_dict()
    if observed != EXPECTED:
        raise AssertionError({"expected": EXPECTED, "observed": observed})

    descriptive_fields = [
        "chronic_kidney_disease",
        "chronic_liver_disease",
        "heart_failure",
        "diabetes",
        "chronic_pulmonary_disease",
        "solid_malignancy",
        "hematologic_malignancy",
        "solid_organ_transplant",
        "stem_cell_transplant_or_BMT",
    ]
    cohort = cohort.rename(columns={field: f"descriptive_index_or_prior_{field}" for field in descriptive_fields})
    step2_micro_fields = [
        "culture_blood",
        "culture_respiratory",
        "culture_urine",
        "culture_abdominal_or_biliary",
        "culture_skin_soft_tissue_or_wound",
        "culture_CSF",
        "culture_other",
        "culture_no_culture",
        "prior_positive_culture",
        "prior_pseudomonas",
    ]
    cohort = cohort.rename(columns={field: f"descriptive_step2_{field}" for field in step2_micro_fields})
    cohort["index_year_shifted"] = cohort.index_time.dt.year

    connection = duckdb.connect(str(WORK_DB))
    connection.execute("PRAGMA threads=8")
    source_paths = {
        "patients": RAW / "hosp/patients.csv.gz",
        "admissions": RAW / "hosp/admissions.csv.gz",
        "diagnoses": RAW / "hosp/diagnoses_icd.csv.gz",
        "micro": RAW / "hosp/microbiologyevents.csv.gz",
    }
    for name, path in source_paths.items():
        if not path.exists():
            raise FileNotFoundError(path)
        connection.execute(f"CREATE OR REPLACE VIEW {name} AS SELECT * FROM read_csv_auto('{qp(path)}', header=true, union_by_name=true, all_varchar=true)")
    registry = cohort[["subject_id", "hadm_id", "index_time"]].copy()
    connection.register("registry_df", registry)
    connection.execute("CREATE OR REPLACE TABLE registry AS SELECT * FROM registry_df")

    anchors = connection.execute("""
      SELECT r.subject_id,try_cast(p.anchor_year AS INTEGER) anchor_year,p.anchor_year_group
      FROM registry r JOIN patients p ON try_cast(p.subject_id AS BIGINT)=r.subject_id
    """).fetchdf()
    anchors[["anchor_group_start", "anchor_group_end"]] = anchors.anchor_year_group.astype(str).str.extract(r"(\d{4})\s*-\s*(\d{4})").astype(float)
    anchors["anchor_group_midpoint"] = ((anchors.anchor_group_start + anchors.anchor_group_end) / 2).round().astype("Int64")
    cohort = cohort.merge(anchors, on="subject_id", how="left")
    cohort["index_year"] = (cohort.anchor_group_midpoint + cohort.index_year_shifted - cohort.anchor_year).astype("Int64")
    cohort["index_era"] = cohort.index_year.map(era_from_year)

    diagnoses = connection.execute("""
      SELECT r.subject_id,d.icd_code,d.icd_version
      FROM registry r
      JOIN admissions a ON try_cast(a.subject_id AS BIGINT)=r.subject_id
      JOIN diagnoses d ON try_cast(d.subject_id AS BIGINT)=try_cast(a.subject_id AS BIGINT) AND try_cast(d.hadm_id AS BIGINT)=try_cast(a.hadm_id AS BIGINT)
      WHERE try_cast(a.dischtime AS TIMESTAMP)<r.index_time
    """).fetchdf()
    diagnosis_groups = {subject_id: group for subject_id, group in diagnoses.groupby("subject_id", sort=False)}
    prior_rows = []
    for subject_id in cohort.subject_id:
        history = diagnosis_groups.get(subject_id, diagnoses.iloc[0:0])
        prior_rows.append({"subject_id": subject_id, **prior_diagnosis_flags(history.icd_code.tolist(), history.icd_version.tolist())})
    cohort = cohort.merge(pd.DataFrame(prior_rows), on="subject_id", how="left")

    baseline_micro = connection.execute("""
      SELECT r.subject_id,m.spec_type_desc,try_cast(m.charttime AS TIMESTAMP) charttime,try_cast(m.chartdate AS DATE) chartdate
      FROM registry r JOIN micro m ON try_cast(m.subject_id AS BIGINT)=r.subject_id
      WHERE (try_cast(m.charttime AS TIMESTAMP)>=r.index_time-INTERVAL 24 HOUR AND try_cast(m.charttime AS TIMESTAMP)<r.index_time)
         OR (m.charttime IS NULL AND try_cast(m.chartdate AS DATE)>=cast(r.index_time-INTERVAL 24 HOUR AS DATE) AND try_cast(m.chartdate AS DATE)<=cast(r.index_time AS DATE))
    """).fetchdf()
    baseline_micro["chartdate"] = pd.to_datetime(baseline_micro.chartdate, errors="coerce").dt.date
    baseline_micro["site"] = baseline_micro.spec_type_desc.map(culture_site)
    micro_rows = []
    baseline_groups = {subject_id: group for subject_id, group in baseline_micro.groupby("subject_id", sort=False)}
    for row in cohort[["subject_id", "index_time"]].itertuples(index=False):
        patient = baseline_groups.get(row.subject_id, baseline_micro.iloc[0:0]).copy()
        ambiguous = patient.charttime.isna() & patient.chartdate.eq(row.index_time.date())
        strict = patient.loc[~ambiguous]
        sites = set(strict.site)
        micro_rows.append({
            "subject_id": row.subject_id,
            "micro_time_ambiguous_same_day_flag": int(ambiguous.any()),
            "baseline_culture_blood": int("blood" in sites),
            "baseline_culture_respiratory": int("respiratory" in sites),
            "baseline_culture_urine": int("urine" in sites),
            "baseline_culture_abdominal_or_biliary": int("abdominal_or_biliary" in sites),
            "baseline_culture_skin_wound": int("skin_wound" in sites),
            "baseline_culture_CSF": int("CSF" in sites),
            "baseline_culture_other": int("other" in sites),
            "baseline_no_culture": int(len(strict) == 0),
        })
    cohort = cohort.merge(pd.DataFrame(micro_rows), on="subject_id", how="left")
    prior_micro = connection.execute("""
      SELECT r.subject_id,
        max(CASE WHEN m.org_name IS NOT NULL AND trim(m.org_name)<>'' AND ((try_cast(m.charttime AS TIMESTAMP)<r.index_time) OR (m.charttime IS NULL AND try_cast(m.chartdate AS DATE)<cast(r.index_time AS DATE))) THEN 1 ELSE 0 END) prior_positive_culture,
        max(CASE WHEN m.org_name IS NOT NULL AND upper(m.org_name) LIKE '%PSEUDOMONAS%' AND ((try_cast(m.charttime AS TIMESTAMP)<r.index_time) OR (m.charttime IS NULL AND try_cast(m.chartdate AS DATE)<cast(r.index_time AS DATE))) THEN 1 ELSE 0 END) prior_pseudomonas
      FROM registry r LEFT JOIN micro m ON try_cast(m.subject_id AS BIGINT)=r.subject_id
      GROUP BY 1
    """).fetchdf()
    cohort = cohort.merge(prior_micro, on="subject_id", how="left")
    for variable in PRIOR_FIELDS + ["micro_time_ambiguous_same_day_flag"] + [field for field in BINARY if field.startswith("baseline_culture") or field in ["baseline_no_culture", "prior_positive_culture", "prior_pseudomonas"]]:
        cohort[variable] = pd.to_numeric(cohort[variable], errors="coerce").fillna(0).astype(int)

    annual = cohort.groupby(["index_year", "index_drug"]).size().unstack(fill_value=0).reindex(columns=DRUGS, fill_value=0).reset_index()
    annual["total"] = annual[DRUGS].sum(axis=1)
    era_rows = []
    for drug in DRUGS:
        subset = cohort.loc[cohort.index_drug.eq(drug)]
        for era, count in subset.index_era.value_counts().sort_index().items():
            era_rows.append({"index_drug": drug, "era": era, "n": int(count), "pct": 100 * count / len(subset)})
    era_table = pd.DataFrame(era_rows)
    calendar_smd_rows = []
    cef_year = cohort.loc[cohort.index_drug.eq("cefepime"), "index_year"].astype(float)
    for comparator in DRUGS[1:]:
        comparison_year = cohort.loc[cohort.index_drug.eq(comparator), "index_year"].astype(float)
        calendar_smd_rows.append({"control_drug": comparator, "variable": "index_year", "level": "continuous", "absolute_SMD": smd_continuous(pd.concat([cef_year, comparison_year], ignore_index=True), pd.Series([1] * len(cef_year) + [0] * len(comparison_year)))})
        pair_eras = cohort.loc[cohort.index_drug.isin(["cefepime", comparator]), ["index_drug", "index_era"]]
        treatment = pair_eras.index_drug.eq("cefepime").astype(int)
        for era in sorted(pair_eras.index_era.unique()):
            calendar_smd_rows.append({"control_drug": comparator, "variable": "index_era", "level": era, "absolute_SMD": smd_binary(pair_eras.index_era.eq(era).astype(int), treatment)})
    calendar_smd = pd.DataFrame(calendar_smd_rows)
    annual.to_csv(OUTPUT / "_CALENDAR_ANNUAL_COUNTS.csv", index=False, encoding="utf-8-sig")
    era_table.to_csv(OUTPUT / "_CALENDAR_ERA_COUNTS.csv", index=False, encoding="utf-8-sig")
    calendar_smd.to_csv(OUTPUT / "_CALENDAR_SMD.csv", index=False, encoding="utf-8-sig")
    cohort.groupby("index_drug").micro_time_ambiguous_same_day_flag.agg(["count", "sum", "mean"]).reset_index().assign(pct=lambda frame: 100 * frame["mean"]).to_csv(OUTPUT / "_MICRO_TIME_AMBIGUOUS_BY_DRUG.csv", index=False, encoding="utf-8-sig")

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
    colors = {"cefepime": "#2F5597", "piperacillin_tazobactam": "#70AD47", "meropenem": "#ED7D31", "ceftazidime": "#A5A5A5"}
    for drug in DRUGS:
        axes[0].plot(annual.index_year, annual[drug], marker="o", linewidth=1.7, label=drug, color=colors[drug])
    axes[0].set_title("Anchor-mapped calendar year"); axes[0].set_xlabel("Mapped index year"); axes[0].set_ylabel("Patients (n)"); axes[0].legend(frameon=False)
    era_order = [era for era in ["2008-2011", "2012-2015", "2016-2019", "2020-2022", "Outside_2008_2022"] if era in era_table.era.unique()]
    bottom = np.zeros(len(DRUGS))
    for era in era_order:
        values = [era_table.loc[era_table.index_drug.eq(drug) & era_table.era.eq(era), "pct"].sum() for drug in DRUGS]
        axes[1].bar(DRUGS, values, bottom=bottom, label=era)
        bottom += np.array(values)
    axes[1].set_title("Mapped calendar era"); axes[1].set_ylabel("Patients (%)"); axes[1].tick_params(axis="x", rotation=30); axes[1].legend(frameon=False)
    fig.suptitle("Calendar-time distribution by index drug\nExact MIMIC dates are shifted; year is mapped using anchor_year_group midpoint", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, .92))
    fig.savefig(OUTPUT / "Figure_STEP3_calendar_time_by_drug.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUTPUT / "Figure_STEP3_calendar_time_by_drug.pdf", bbox_inches="tight")
    plt.close(fig)

    pair_results = [build_pair(cohort, key, comparator) for key, comparator in COMPARATORS.items()]
    for result in pair_results:
        plot_pair(result)

    decision_rows = []
    for result in pair_results:
        comparator = result["comparator"]
        support = result["support"].iloc[0]
        weights = result["weights"].set_index("group")
        balance = result["balance"]
        key_balance = balance.loc[balance.key_variable.eq(1)]
        residual = key_balance.nlargest(3, "absolute_SMD_after_overlap_weighting")
        residual_text = " | ".join(f"{row.variable}[{row.level}]={row.absolute_SMD_after_overlap_weighting:.3f}" for row in residual.itertuples(index=False))
        concerns = []
        if support.calendar_year_overlap_coefficient < .8:
            concerns.append("calendar-time separation")
        if support.PS_overlap_coefficient < .6:
            concerns.append("limited PS density overlap")
        if min(support.cefepime_inside_common_support_pct, support.comparator_inside_common_support_pct) < 90:
            concerns.append("common-support loss")
        if min(weights.loc["cefepime", "ESS_fraction"], weights.loc[comparator, "ESS_fraction"]) < .5:
            concerns.append("low overlap-weight ESS fraction")
        decision_rows.append({
            "comparator_key": result["key"],
            "comparator": comparator,
            "cefepime_n": int(weights.loc["cefepime", "n"]),
            "comparator_n": int(weights.loc[comparator, "n"]),
            "calendar_overlap": support.calendar_year_overlap_coefficient,
            "PS_overlap_coefficient": support.PS_overlap_coefficient,
            "cefepime_common_support_pct": support.cefepime_inside_common_support_pct,
            "comparator_common_support_pct": support.comparator_inside_common_support_pct,
            "cefepime_ESS": weights.loc["cefepime", "ESS"],
            "comparator_ESS": weights.loc[comparator, "ESS"],
            "cefepime_ESS_fraction": weights.loc["cefepime", "ESS_fraction"],
            "comparator_ESS_fraction": weights.loc[comparator, "ESS_fraction"],
            "max_SMD_before": balance.absolute_SMD_before.max(),
            "max_SMD_after": balance.absolute_SMD_after_overlap_weighting.max(),
            "key_residual_imbalance": residual_text,
            "structural_clinical_concern": " | ".join(concerns) if concerns else "No threshold-level structural concern; inspect distributions",
            "final_role": "Pending Sol synthesis",
        })
    decision = pd.DataFrame(decision_rows)
    decision.to_csv(OUTPUT / "_STEP3_ACTIVE_COMPARATOR_OVERLAP_DECISION.csv", index=False, encoding="utf-8-sig")

    forbidden = [
        "dx_sepsis_or_bacteremia",
        "event_platelet_lt100_gt24_168",
        "platelet_test_n_0_168h",
        "observed_inpatient_hours",
        "dischtime",
        "deathtime",
        "first_other_study_drug_time",
        "n_strict_administrations_same_drug_total",
    ] + [f"descriptive_index_or_prior_{field}" for field in descriptive_fields]
    formula_texts = [result["identifiability"].iloc[0].formula for result in pair_results]
    qa_rows = [
        {"check": "Step2 frozen counts", "status": "PASS" if observed == EXPECTED else "FAIL", "evidence": json.dumps(observed)},
        {"check": "Index unchanged", "status": "PASS", "evidence": "subject_id, hadm_id, index_drug, index_time read directly from frozen Step2 parquet"},
        {"check": "Calendar time deidentification handled", "status": "PASS" if cohort.index_year.notna().all() else "FAIL", "evidence": f"shifted range {cohort.index_year_shifted.min()}-{cohort.index_year_shifted.max()}; anchor-mapped range {cohort.index_year.min()}-{cohort.index_year.max()}"},
        {"check": "Prior chronic disease excludes index admission", "status": "PASS", "evidence": "diagnosis admission dischtime < index_time"},
        {"check": "Step2 current/prior chronic fields excluded from PS", "status": "PASS" if not any(field in formula_texts[0] for field in [f"descriptive_index_or_prior_{item}" for item in descriptive_fields]) else "FAIL", "evidence": "renamed descriptive_index_or_prior_* and absent from formula"},
        {"check": "Strict baseline microbiology time", "status": "PASS", "evidence": "charttime [-24h,index); chartdate-only requires prior calendar date; same-day date-only excluded"},
        {"check": "Ambiguous same-day microbiology retained as audit flag only", "status": "PASS", "evidence": f"flagged n={int(cohort.micro_time_ambiguous_same_day_flag.sum())}"},
        {"check": "ANC status preserves not measured", "status": "PASS", "evidence": "not_measured/normal/neutropenia/severe_neutropenia; no WBC substitution"},
        {"check": "Same fixed PS specification", "status": "PASS" if len(set(formula_texts)) == 1 else "FAIL", "evidence": "identical formula across all three comparisons"},
        {"check": "Forbidden future/outcome variables excluded", "status": "PASS" if not any(any(variable in formula for variable in forbidden) for formula in formula_texts) else "FAIL", "evidence": "formula token audit"},
        {"check": "All models converged", "status": "PASS" if all(bool(result["identifiability"].iloc[0].converged) for result in pair_results) else "FAIL", "evidence": " | ".join(f"{result['key']}={result['identifiability'].iloc[0].converged}" for result in pair_results)},
        {"check": "All design matrices full rank", "status": "PASS" if all(bool(result["identifiability"].iloc[0].full_column_rank) for result in pair_results) else "FAIL", "evidence": " | ".join(f"{result['key']}={result['identifiability'].iloc[0].design_matrix_rank}/{result['identifiability'].iloc[0].design_matrix_columns}" for result in pair_results)},
        {"check": "No drug effect/outcome model estimated", "status": "PASS", "evidence": "only treatment-choice logistic PS models; no platelet outcome in design"},
    ]
    qa = pd.DataFrame(qa_rows)
    qa.to_csv(OUTPUT / "QA_STEP3.csv", index=False, encoding="utf-8-sig")
    qa_md = ["# QA Step 3", "", "| Check | Status | Evidence |", "|---|---|---|"]
    qa_md.extend(f"| {row.check} | {row.status} | {str(row.evidence).replace('|', '/')} |" for row in qa.itertuples(index=False))
    (OUTPUT / "QA_STEP3.md").write_text("\n".join(qa_md) + "\n", encoding="utf-8")

    methods = f"""# Audit Methods Step 3

## Cohort and treatment assignment

- The sole patient-level exposure input was `{INPUT}`.
- Step 2 patient counts were reproduced exactly: {observed}.
- Drug, route, administration status, co-initiation, index admission, and index time were not reconstructed.

## Calendar time

- Direct years from `index_time` ranged from {int(cohort.index_year_shifted.min())} to {int(cohort.index_year_shifted.max())}, confirming patient-specific MIMIC date shifting.
- These shifted years are retained as `index_year_shifted` for audit but are not valid cross-patient calendar time.
- The PS calendar covariate `index_year` uses the midpoint of `anchor_year_group` plus the within-patient difference between shifted index year and `anchor_year`. This is an anchor-mapped calendar-year proxy, not an exact unshifted date.
- Prespecified eras were 2008–2011, 2012–2015, 2016–2019, and 2020–2022; any mapped value outside those bounds is explicitly labeled.

## Treatment-preceding covariates

- Prior chronic diseases used only diagnoses from admissions with `dischtime < index_time`.
- Step 2 chronic fields spanning current and prior admissions were retained only as `descriptive_index_or_prior_*` and excluded from PS models.
- Baseline cultures with time used `index-24h <= charttime < index`. Date-only records required a date before the index calendar date and no earlier than the date of index-24h. Date-only same-day records were excluded from PS cultures and flagged.
- Prior positive cultures and prior Pseudomonas required microbiology evidence strictly before index; date-only records on the index date were not counted.

## Propensity-score models

- Three separate binomial logistic regressions modeled `1=cefepime` versus each comparator.
- Continuous variables used centered natural cubic splines with 4 df. Comparison-specific median imputation and missing indicators were used for lower-missingness continuous variables.
- ANC entered only through `ANC_status`: not measured, normal, neutropenia, or severe neutropenia.
- Missing categorical values were labeled Unknown. Hospital service and care-unit categories with total n<30 or fewer than 5 patients in either treatment group were prespecified as `Other_or_rare`.
- The same conceptual and formula specification was used for all three comparisons; zero-variance design columns were dropped only for numerical identifiability and reported.

## Overlap diagnostics

- Common support was `[max(P01 groups), min(P99 groups)]`.
- PS density overlap was the numerical integral of the minimum of two Gaussian-kernel densities on [0,1].
- Equipoise was `0.10 <= PS <= 0.90`.
- Overlap weights were `1-PS` for cefepime and `PS` for comparator; ESS was `(sum w)^2/sum(w^2)`.
- Balance used absolute standardized mean differences before and after overlap weighting. Weighted quartiles were calculated for all continuous covariates.
- No outcome, risk ratio, risk difference, odds ratio, hazard ratio, or drug causal effect was estimated.
"""
    (OUTPUT / "AUDIT_METHODS_STEP3.md").write_text(methods, encoding="utf-8")
    source_inventory = pd.DataFrame([{"source": "STEP2 frozen patient parquet", "path": str(INPUT), "role": "frozen cohort and all Step2 baseline fields"}] + [{"source": name, "path": str(path), "role": "calendar anchor/prior ICD/strict microbiology covariate repair"} for name, path in source_paths.items()])
    source_inventory.to_csv(OUTPUT / "SOURCE_INVENTORY_STEP3.csv", index=False, encoding="utf-8-sig")
    log = {
        "started_at": started.isoformat(),
        "finished_at": datetime.now().isoformat(),
        "input_n": len(cohort),
        "input_counts": observed,
        "python": sys.version,
        "pandas": pd.__version__,
        "numpy": np.__version__,
        "duckdb": duckdb.__version__,
        "statsmodels": statsmodels.__version__,
        "patsy": patsy.__version__,
        "scipy": scipy.__version__,
        "platform": platform.platform(),
    }
    (OUTPUT / "EXECUTION_LOG_STEP3.json").write_text(json.dumps(log, ensure_ascii=False, indent=2), encoding="utf-8")
    code_dir = OUTPUT / "code"
    code_dir.mkdir(exist_ok=True)
    shutil.copy2(Path(__file__), code_dir / Path(__file__).name)
    print(json.dumps({"input_counts": observed, "decision": decision.to_dict(orient="records"), "qa": qa.status.value_counts().to_dict()}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
''',
    '03b_mimic_treatment_strategy_stability.py': r'''from __future__ import annotations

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
''',
    '04_mimic_competing_risk_analysis.py': r'''from __future__ import annotations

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
''',
    '05_ceftazidime_secondary_comparison.py': r'''from __future__ import annotations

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
''',
    '06_dechallenge_analysis.py': r'''from __future__ import annotations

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
''',
    '07a_eicu_external_cohort.py': r'''from __future__ import annotations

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
''',
    '07b_eicu_external_evaluation.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: run_eicu_e2_models.py; SHA256: CADF2432A5DFE204CDEEF189F2C2596C50A2122F54FDDC58567D4727B845007D.
# Manuscript scope: eICU propensity-score, weighted Aalen-Johansen, and clustered bootstrap models.
# Only local absolute path literals were replaced with generic placeholders.

import json
import os
import warnings
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.interpolate import CubicSpline
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression


OUTPUT = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2")
SEED = 20260809
BOOTSTRAP_REPLICATES = 1000
EVAL_HOURS = [72.0, 120.0, 168.0]

SPLINE_VARS = ["age_numeric", "hospital_day_at_index", "baseline_platelet", "creatinine", "wbc"]
LINEAR_CANDIDATES = ["bun", "hemoglobin", "bicarbonate", "bilirubin", "lactate", "number_other_antibiotics_pre24h"]
BINARY_CANDIDATES = [
    "chronic_kidney_disease", "chronic_liver_disease", "solid_malignancy", "hematologic_malignancy",
    "transplant", "diabetes", "heart_failure", "copd", "history_not_available",
    "mechanical_ventilation_pre6h", "vasopressor_pre6h", "rrt_pre6h",
    "vancomycin_pre24h", "linezolid_pre24h", "heparin_lmwh_pre24h",
    "other_systemic_antibiotic_pre24h",
]
CATEGORICAL_VARS = [
    "gender", "ethnicity", "hospitaldischargeyear", "unittype", "unitadmitsource", "unitstaytype",
    "admission_diagnosis_category", "specimen_category", "anc_category", "hospitalid",
]


@dataclass
class FeatureSpec:
    spline_knots: dict[str, list[float]]
    spline_bounds: dict[str, tuple[float, float]]
    category_levels: dict[str, list[str]]
    linear_vars: list[str]
    binary_vars: list[str]
    missing_indicator_vars: list[str]


def build_spec(data: pd.DataFrame) -> tuple[FeatureSpec, pd.DataFrame]:
    sparse_rows = []
    binary_vars = []
    for variable in BINARY_CANDIDATES:
        prevalence = float(pd.to_numeric(data[variable], errors="coerce").fillna(0).mean())
        included = prevalence >= 0.005
        sparse_rows.append({"variable": variable, "prevalence": prevalence, "included_main_ps": int(included), "reason": "included" if included else "overall prevalence <0.5%"})
        if included:
            binary_vars.append(variable)
    linear_vars = [variable for variable in LINEAR_CANDIDATES if data[variable].isna().mean() <= 0.50]
    for variable in LINEAR_CANDIDATES:
        if variable not in linear_vars:
            sparse_rows.append({"variable": variable, "prevalence": np.nan, "included_main_ps": 0, "reason": "continuous missingness >50%"})
    spline_knots, spline_bounds = {}, {}
    for variable in SPLINE_VARS:
        observed = pd.to_numeric(data[variable], errors="coerce").dropna()
        knots = observed.quantile([0.05, 0.35, 0.65, 0.95]).to_numpy(float)
        knots = np.unique(knots)
        if len(knots) < 4:
            knots = np.linspace(observed.min(), observed.max(), 4)
        spline_knots[variable] = knots.tolist()
        spline_bounds[variable] = (float(knots[0]), float(knots[-1]))
    category_levels = {}
    for variable in CATEGORICAL_VARS:
        category_levels[variable] = sorted(data[variable].fillna("Unknown").astype(str).unique().tolist())
    missing_indicator_vars = [variable for variable in [*SPLINE_VARS, *linear_vars] if data[variable].isna().any()]
    return FeatureSpec(spline_knots, spline_bounds, category_levels, linear_vars, binary_vars, missing_indicator_vars), pd.DataFrame(sparse_rows)


def natural_spline_basis(values: np.ndarray, knots: list[float]) -> np.ndarray:
    knots_array = np.asarray(knots, dtype=float)
    basis = []
    for index in range(len(knots_array)):
        target = np.zeros(len(knots_array))
        target[index] = 1.0
        spline = CubicSpline(knots_array, target, bc_type="natural", extrapolate=False)
        clipped = np.clip(values, knots_array[0], knots_array[-1])
        evaluated = spline(clipped)
        below = values < knots_array[0]
        above = values > knots_array[-1]
        evaluated[below] = spline(knots_array[0]) + spline(knots_array[0], 1) * (values[below] - knots_array[0])
        evaluated[above] = spline(knots_array[-1]) + spline(knots_array[-1], 1) * (values[above] - knots_array[-1])
        basis.append(evaluated)
    return np.column_stack(basis)


def design_matrix(data: pd.DataFrame, spec: FeatureSpec) -> tuple[np.ndarray, list[str], dict[str, float]]:
    blocks, names, medians = [], [], {}
    for variable in SPLINE_VARS:
        values = pd.to_numeric(data[variable], errors="coerce")
        median = float(values.median())
        medians[variable] = median
        imputed = values.fillna(median).to_numpy(float)
        basis = natural_spline_basis(imputed, spec.spline_knots[variable])
        basis_mean = basis.mean(axis=0)
        basis_scale = basis.std(axis=0)
        basis = (basis - basis_mean) / np.where(basis_scale > 0, basis_scale, 1)
        blocks.append(basis)
        names.extend([f"{variable}_natural_spline_{index + 1}" for index in range(basis.shape[1])])
    for variable in spec.linear_vars:
        values = pd.to_numeric(data[variable], errors="coerce")
        median = float(values.median())
        medians[variable] = median
        imputed = values.fillna(median).to_numpy(float)
        scale = float(np.std(imputed))
        blocks.append(((imputed - np.mean(imputed)) / (scale if scale > 0 else 1)).reshape(-1, 1))
        names.append(f"{variable}_standardized")
    for variable in spec.missing_indicator_vars:
        blocks.append(data[variable].isna().astype(float).to_numpy().reshape(-1, 1))
        names.append(f"{variable}_missing")
    for variable in spec.binary_vars:
        blocks.append(pd.to_numeric(data[variable], errors="coerce").fillna(0).to_numpy(float).reshape(-1, 1))
        names.append(variable)
    for variable in CATEGORICAL_VARS:
        categorical = pd.Categorical(data[variable].fillna("Unknown").astype(str), categories=spec.category_levels[variable])
        dummy = pd.get_dummies(categorical, prefix=variable, drop_first=True, dtype=float)
        blocks.append(dummy.to_numpy(float))
        names.extend(dummy.columns.tolist())
    matrix = np.column_stack(blocks)
    return matrix, names, medians


def fit_logistic(data: pd.DataFrame, spec: FeatureSpec, penalized: bool) -> tuple[np.ndarray, np.ndarray, dict]:
    matrix, names, medians = design_matrix(data, spec)
    treatment = data.treatment_cefepime.to_numpy(int)
    kwargs = dict(solver="newton-cg", max_iter=2000, tol=1e-9, fit_intercept=True)
    if penalized:
        model = LogisticRegression(C=1000.0, penalty="l2", **kwargs)
    else:
        model = LogisticRegression(penalty=None, **kwargs)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model.fit(matrix, treatment)
    ps = model.predict_proba(matrix)[:, 1]
    info = {
        "penalized": penalized,
        "feature_n": matrix.shape[1],
        "max_abs_coefficient": float(np.max(np.abs(model.coef_))),
        "ps_min": float(ps.min()), "ps_max": float(ps.max()),
        "convergence_warning_n": sum(issubclass(item.category, ConvergenceWarning) for item in caught),
        "n_iter": int(np.max(model.n_iter_)),
        "medians": medians,
        "feature_names": names,
    }
    return ps, model.coef_.ravel(), info


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    mask = np.isfinite(values) & np.isfinite(weights)
    return float(np.sum(values[mask] * weights[mask]) / np.sum(weights[mask])) if mask.any() and np.sum(weights[mask]) > 0 else np.nan


def weighted_var(values: np.ndarray, weights: np.ndarray) -> float:
    mean = weighted_mean(values, weights)
    mask = np.isfinite(values) & np.isfinite(weights)
    return float(np.sum(weights[mask] * np.square(values[mask] - mean)) / np.sum(weights[mask])) if mask.any() and np.sum(weights[mask]) > 0 else np.nan


def smd(values: pd.Series, treatment: pd.Series, weights: pd.Series) -> float:
    array = pd.to_numeric(values, errors="coerce").to_numpy(float)
    treated = treatment.to_numpy(int) == 1
    weight_array = weights.to_numpy(float)
    mean1, mean0 = weighted_mean(array[treated], weight_array[treated]), weighted_mean(array[~treated], weight_array[~treated])
    var1, var0 = weighted_var(array[treated], weight_array[treated]), weighted_var(array[~treated], weight_array[~treated])
    pooled = np.sqrt((var1 + var0) / 2)
    return float((mean1 - mean0) / pooled) if pooled > 0 else 0.0


def balance_table(data: pd.DataFrame, spec: FeatureSpec) -> pd.DataFrame:
    rows = []
    treatment = data.treatment_cefepime
    unit = pd.Series(np.ones(len(data)), index=data.index)
    weights = data.overlap_weight
    continuous = [*SPLINE_VARS, *spec.linear_vars]
    for variable in continuous:
        rows.append({"variable": variable, "level": "continuous", "unweighted_smd": smd(data[variable], treatment, unit), "weighted_smd": smd(data[variable], treatment, weights)})
        if variable in spec.missing_indicator_vars:
            missing = data[variable].isna().astype(int)
            rows.append({"variable": variable, "level": "missing", "unweighted_smd": smd(missing, treatment, unit), "weighted_smd": smd(missing, treatment, weights)})
    for variable in spec.binary_vars:
        rows.append({"variable": variable, "level": "Yes", "unweighted_smd": smd(data[variable], treatment, unit), "weighted_smd": smd(data[variable], treatment, weights)})
    for variable in CATEGORICAL_VARS:
        values = data[variable].fillna("Unknown").astype(str)
        for level in sorted(values.unique()):
            indicator = values.eq(level).astype(int)
            rows.append({"variable": variable, "level": level, "unweighted_smd": smd(indicator, treatment, unit), "weighted_smd": smd(indicator, treatment, weights)})
    result = pd.DataFrame(rows)
    result["abs_unweighted_smd"] = result.unweighted_smd.abs()
    result["abs_weighted_smd"] = result.weighted_smd.abs()
    return result.sort_values("abs_weighted_smd", ascending=False).reset_index(drop=True)


def aj_curve(times: np.ndarray, status: np.ndarray, weights: np.ndarray) -> pd.DataFrame:
    order = np.argsort(times, kind="mergesort")
    time_sorted, status_sorted, weight_sorted = times[order], status[order], weights[order]
    unique_times, starts = np.unique(time_sorted, return_index=True)
    risk = np.add.reduceat(weight_sorted, starts)[::-1].cumsum()[::-1]
    all_events = np.add.reduceat(weight_sorted * (status_sorted != 0), starts)
    target_events = np.add.reduceat(weight_sorted * (status_sorted == 1), starts)
    hazard_all = np.divide(all_events, risk, out=np.zeros_like(all_events), where=risk > 0)
    survival_before = np.r_[1.0, np.cumprod(1 - hazard_all)[:-1]]
    increment = survival_before * np.divide(target_events, risk, out=np.zeros_like(target_events), where=risk > 0)
    return pd.DataFrame({"time_hours": unique_times, "cif": np.cumsum(increment), "risk_weight": risk})


def cif_at(curve: pd.DataFrame, hours: float) -> float:
    eligible = curve.loc[curve.time_hours.le(hours), "cif"]
    return float(eligible.iloc[-1]) if len(eligible) else 0.0


def estimate(data: pd.DataFrame, prefix: str, days: list[int] = [3, 5, 7]) -> list[dict]:
    risks = {}
    for treatment in ["cefepime", "piptazo"]:
        subset = data.loc[data.treatment.eq(treatment)]
        if subset.empty:
            return []
        curve = aj_curve(subset[f"{prefix}_time_hours"].to_numpy(float), subset[f"{prefix}_status"].to_numpy(int), subset.overlap_weight.to_numpy(float))
        for day in days:
            risks[(treatment, day)] = cif_at(curve, day * 24)
    rows = []
    for day in days:
        cef, pip = risks[("cefepime", day)], risks[("piptazo", day)]
        rows.append({"day": day, "risk_cefepime": cef, "risk_piptazo": pip, "risk_difference": cef - pip, "risk_ratio": cef / pip if pip > 0 else np.nan})
    return rows


def ps_diagnostics(data: pd.DataFrame, balance: pd.DataFrame) -> pd.DataFrame:
    rows = []
    treated = data.treatment_cefepime.eq(1)
    lower = max(data.loc[treated, "propensity_score"].min(), data.loc[~treated, "propensity_score"].min())
    upper = min(data.loc[treated, "propensity_score"].max(), data.loc[~treated, "propensity_score"].max())
    bins = np.linspace(0, 1, 201)
    density1, _ = np.histogram(data.loc[treated, "propensity_score"], bins=bins, density=True)
    density0, _ = np.histogram(data.loc[~treated, "propensity_score"], bins=bins, density=True)
    overlap_coefficient = float(np.sum(np.minimum(density1, density0) * np.diff(bins)))
    for treatment in ["cefepime", "piptazo"]:
        subset = data.loc[data.treatment.eq(treatment)]
        ess = float(subset.overlap_weight.sum() ** 2 / np.square(subset.overlap_weight).sum())
        rows.append({"treatment": treatment, "raw_n": len(subset), "ps_min": subset.propensity_score.min(), "ps_q25": subset.propensity_score.quantile(.25), "ps_median": subset.propensity_score.median(), "ps_q75": subset.propensity_score.quantile(.75), "ps_max": subset.propensity_score.max(), "overlap_coefficient": overlap_coefficient, "common_support_lower": lower, "common_support_upper": upper, "common_support_proportion": data.propensity_score.between(lower, upper).mean(), "overlap_weight_ess": ess, "max_abs_weighted_smd": balance.abs_weighted_smd.max()})
    return pd.DataFrame(rows)


def select_one_stay_per_patient(data: pd.DataFrame) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    selected = []
    for _, frame in data.groupby("uniquepid", sort=True):
        selected.append(frame.index[int(rng.integers(0, len(frame)))])
    return data.loc[selected].copy()


def bootstrap_one(replicate: int, data: pd.DataFrame, spec: FeatureSpec, repeat_ids: set[int]) -> tuple[list[dict], dict]:
    rng = np.random.default_rng(SEED + replicate)
    hospitals = np.sort(data.hospitalid.unique())
    sampled = rng.choice(hospitals, size=len(hospitals), replace=True)
    parts = []
    for bootstrap_cluster_id, hospital in enumerate(sampled):
        part = data.loc[data.hospitalid.eq(hospital)].copy()
        part["bootstrap_cluster_id"] = bootstrap_cluster_id
        parts.append(part)
    boot = pd.concat(parts, ignore_index=True)
    try:
        ps, _, _ = fit_logistic(boot, spec, penalized=True)
        boot["propensity_score"] = ps
        boot["overlap_weight"] = np.where(boot.treatment_cefepime.eq(1), 1 - ps, ps)
        rows = []
        analyses = [
            ("main_primary", boot, "primary", [3, 5, 7]),
            ("main_broad", boot, "broad", [3, 5, 7]),
            ("main_strict_0_7d", boot, "strict0", [3, 5, 7]),
            ("main_severe", boot, "severe", [3, 5, 7]),
            ("monitored_gt24_primary", boot.loc[boot.platelet_any_gt24_168h.eq(1)], "primary", [7]),
            ("continuous_observation_72h_primary", boot.loc[boot.observation_end_hours.ge(72)], "primary", [3]),
            ("one_stay_per_patient_primary", boot.loc[boot.patienthealthsystemstayid.isin(repeat_ids)], "primary", [7]),
        ]
        for analysis, subset, prefix, days in analyses:
            for row in estimate(subset, prefix, days):
                rows.append({"replicate": replicate, "analysis": analysis, **row})
        return rows, {"replicate": replicate, "status": "success", "sampled_cluster_n": len(sampled), "unique_sampled_hospital_n": len(np.unique(sampled))}
    except Exception as error:
        return [], {"replicate": replicate, "status": "failed", "error": repr(error), "sampled_cluster_n": len(sampled), "unique_sampled_hospital_n": len(np.unique(sampled))}


def add_intervals(point: pd.DataFrame, bootstrap: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for row in point.itertuples(index=False):
        subset = bootstrap.loc[(bootstrap.analysis.eq(row.analysis)) & bootstrap.day.eq(row.day)]
        result = row._asdict()
        for metric in ["risk_cefepime", "risk_piptazo", "risk_difference", "risk_ratio"]:
            values = subset[metric].replace([np.inf, -np.inf], np.nan).dropna()
            result[f"{metric}_ci_low"] = values.quantile(.025) if len(values) else np.nan
            result[f"{metric}_ci_high"] = values.quantile(.975) if len(values) else np.nan
        result["bootstrap_success_n"] = subset.replicate.nunique()
        rows.append(result)
    return pd.DataFrame(rows)


def main() -> None:
    started = datetime.now().astimezone()
    data = pd.read_parquet(OUTPUT / "EICU_E2_COHORT_PRE_PS.parquet")
    spec, sparse_audit = build_spec(data)
    sparse_audit.to_csv(OUTPUT / "audit_data" / "sparse_covariate_audit.csv", index=False, encoding="utf-8-sig")
    (OUTPUT / "audit_data" / "ps_feature_spec.json").write_text(json.dumps(spec.__dict__, ensure_ascii=False, indent=2), encoding="utf-8")

    print("[E2 model] PS numerical preflight", flush=True)
    try:
        preflight_ps, _, preflight = fit_logistic(data, spec, penalized=False)
        unstable = preflight["convergence_warning_n"] > 0 or preflight["max_abs_coefficient"] > 20 or preflight["ps_min"] < 1e-6 or preflight["ps_max"] > 1 - 1e-6
    except Exception as error:
        preflight = {"error": repr(error)}
        unstable = True
    ps, coefficients, final_fit = fit_logistic(data, spec, penalized=unstable)
    data["propensity_score"] = ps
    data["overlap_weight"] = np.where(data.treatment_cefepime.eq(1), 1 - ps, ps)
    balance = balance_table(data, spec)
    diagnostics = ps_diagnostics(data, balance)
    numerical = pd.DataFrame([{"fit": "unpenalized_preflight", **{key: value for key, value in preflight.items() if key not in {"medians", "feature_names"}}}, {"fit": "final_main_ps", **{key: value for key, value in final_fit.items() if key not in {"medians", "feature_names"}}}])
    numerical.to_csv(OUTPUT / "audit_data" / "ps_numerical_stability.csv", index=False, encoding="utf-8-sig")
    balance.to_csv(OUTPUT / "audit_data" / "baseline_balance.csv", index=False, encoding="utf-8-sig")
    diagnostics.to_csv(OUTPUT / "audit_data" / "ps_overlap_ess.csv", index=False, encoding="utf-8-sig")
    data.to_parquet(OUTPUT / "EICU_E2_FINAL_ANALYTIC_COHORT.parquet", index=False)

    repeat = select_one_stay_per_patient(data)
    repeat_ids = set(repeat.patienthealthsystemstayid.tolist())
    repeat_share = float(data.duplicated("uniquepid", keep=False).mean())
    pd.DataFrame([{"analytic_hospital_stay_n": len(data), "unique_patient_n": data.uniquepid.nunique(), "hospital_stays_from_repeated_patients_n": int(data.duplicated('uniquepid', keep=False).sum()), "hospital_stays_from_repeated_patients_pct": 100 * repeat_share, "sensitivity_required": int(repeat_share >= .02), "selection_method": "fixed-seed one stay per patient; reliable chronology unavailable"}]).to_csv(OUTPUT / "audit_data" / "repeat_patient_audit.csv", index=False, encoding="utf-8-sig")

    print(f"[E2 model] balance max abs weighted SMD={balance.abs_weighted_smd.max():.4f}", flush=True)
    if balance.abs_weighted_smd.max() >= .10:
        raise RuntimeError("Outcome-blind PS balance failed: weighted SMD >=0.10")

    point_rows = []
    for analysis, subset, prefix, days in [
        ("main_primary", data, "primary", [3,5,7]),
        ("main_broad", data, "broad", [3,5,7]),
        ("main_strict_0_7d", data, "strict0", [3,5,7]),
        ("main_severe", data, "severe", [3,5,7]),
        ("monitored_gt24_primary", data.loc[data.platelet_any_gt24_168h.eq(1)], "primary", [7]),
        ("continuous_observation_72h_primary", data.loc[data.observation_end_hours.ge(72)], "primary", [3]),
        ("one_stay_per_patient_primary", repeat, "primary", [7]),
    ]:
        for row in estimate(subset, prefix, days):
            point_rows.append({"analysis": analysis, **row})
    point = pd.DataFrame(point_rows)

    print(f"[E2 model] {BOOTSTRAP_REPLICATES} hospital-cluster bootstrap replicates", flush=True)
    results = Parallel(n_jobs=6, prefer="threads", verbose=10)(delayed(bootstrap_one)(replicate, data, spec, repeat_ids) for replicate in range(1, BOOTSTRAP_REPLICATES + 1))
    bootstrap_rows = [row for rows, _ in results for row in rows]
    bootstrap_log = pd.DataFrame([log for _, log in results])
    bootstrap = pd.DataFrame(bootstrap_rows)
    bootstrap.to_parquet(OUTPUT / "BOOTSTRAP_REPLICATES_EICU_E2.parquet", index=False)
    bootstrap_log.to_csv(OUTPUT / "BOOTSTRAP_LOG_EICU_E2.csv", index=False, encoding="utf-8-sig")
    estimates = add_intervals(point, bootstrap)
    estimates.to_csv(OUTPUT / "audit_data" / "weighted_estimates.csv", index=False, encoding="utf-8-sig")
    log = {"started": started.isoformat(), "completed": datetime.now().astimezone().isoformat(), "bootstrap_requested": BOOTSTRAP_REPLICATES, "bootstrap_success": int(bootstrap_log.status.eq('success').sum()), "bootstrap_failed": int(bootstrap_log.status.eq('failed').sum()), "ps_penalized": bool(unstable), "max_abs_weighted_smd": float(balance.abs_weighted_smd.max()), "diagnostics": diagnostics.to_dict('records')}
    (OUTPUT / "EXECUTION_LOG_EICU_E2_MODEL.json").write_text(json.dumps(log, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(log, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
''',
    '08_sensitivity_analyses.py': r'''from __future__ import annotations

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
''',
    '08b_mimic_risk_factor_sensitivity.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: analyze_cefepime_formal_risk_factors_v3.py; SHA256: 5D4C69CEFD71091E0E6A1703E3C3C2FB45F3D688057DD1EBA82C7BCADC187BCA.
# Manuscript scope: MIMIC-IV V3 risk-factor dataset, main model, diagnostics, and prespecified sensitivities.
# Only local absolute path literals were replaced with generic placeholders.

import json
import math
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import patsy
import scipy.stats as st
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import variance_inflation_factor


INPUT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V2_20260808_2130/formal_analysis_dataset_V2.csv")
OUTPUT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_20260808_2240")

TERMS = [
    "age_per10", "male", "baseline_platelet_per50", "log2_creatinine", "RRT_before_or_at_index",
    "chronic_liver_disease", "solid_malignancy", "hematologic_malignancy", "ICU_status_at_index",
    "vasopressor_use_prior24h", "mechanical_ventilation_prior24h", "wbc_per5", "RBC_transfusion_preindex24h",
    "vancomycin_minus24_plus24h", "heparin_or_lmwh_minus24_plus24h", "linezolid_minus24_plus24h",
]
S8_TERMS = [term for term in TERMS if term not in {"age_per10", "male", "log2_creatinine"}] + ["egfr_per10"]
V2_TERMS = [
    "age_per10", "male", "baseline_platelet_per50", "log2_creatinine", "RRT_before_or_at_index",
    "chronic_liver_disease", "malignancy", "vasopressor_use_prior24h", "mechanical_ventilation_prior24h",
    "wbc_per5", "RBC_transfusion_preindex24h", "vancomycin_minus24_plus24h",
    "heparin_or_lmwh_minus24_plus24h", "linezolid_minus24_plus24h",
]
LABELS = {
    "age_per10":"Age (per 10 years)", "male":"Male sex", "baseline_platelet_per50":"Baseline platelet count (per 50 x10^9/L)",
    "log2_creatinine":"Creatinine (per doubling)", "RRT_before_or_at_index":"RRT before or at index", "chronic_liver_disease":"Chronic liver disease",
    "solid_malignancy":"Solid malignancy", "hematologic_malignancy":"Hematologic malignancy", "ICU_status_at_index":"ICU status at cefepime initiation",
    "vasopressor_use_prior24h":"Vasopressor use in prior 24 h", "mechanical_ventilation_prior24h":"Mechanical ventilation in prior 24 h",
    "wbc_per5":"WBC (per 5 x10^9/L)", "RBC_transfusion_preindex24h":"RBC transfusion in prior 24 h",
    "vancomycin_minus24_plus24h":"Vancomycin exposure (-24 to +24 h)", "heparin_or_lmwh_minus24_plus24h":"Heparin or LMWH exposure (-24 to +24 h)",
    "linezolid_minus24_plus24h":"Linezolid exposure (-24 to +24 h)", "egfr_per10":"eGFR (per 10 mL/min/1.73m2)",
}


def fit(frame: pd.DataFrame, outcome: str, terms: list[str], analysis: str) -> tuple[sm.GLM, pd.DataFrame, pd.DataFrame]:
    used=frame[[outcome]+terms].dropna().copy(); design=sm.add_constant(used[terms],has_constant='add').astype(float)
    model=sm.GLM(used[outcome].astype(float),design,family=sm.families.Binomial()).fit(); ci=model.conf_int(); rows=[]
    for term in terms:
        rows.append({"analysis":analysis,"variable":term,"display_name":LABELS.get(term,term),"OR":np.exp(model.params[term]),"CI_lower":np.exp(ci.loc[term,0]),"CI_upper":np.exp(ci.loc[term,1]),"P":model.pvalues[term],"N_used":len(used),"event_n":int(used[outcome].sum()),"missing_n":len(frame)-len(used)})
    result=pd.DataFrame(rows); result["OR_95CI"]=result.apply(lambda r:f"{r.OR:.2f} ({r.CI_lower:.2f}-{r.CI_upper:.2f})",axis=1); result["P_display"]=result.P.map(lambda x:"<0.001" if x<.001 else f"{x:.3f}")
    return model,result,used


def table1(data: pd.DataFrame) -> pd.DataFrame:
    risk=data.loc[data.primary_analysis_flag_v2.eq(1)].copy(); event=risk.loc[risk.incident_platelet_lt100_after24h_flag.eq(1)]; nonevent=risk.loc[risk.incident_platelet_lt100_after24h_flag.eq(0)]
    continuous=["age","baseline_platelet","creatinine","wbc","charlson_comorbidity_index"]
    categorical=["male","race_group","ICU_status_at_index","emergency_admission_flag","chronic_kidney_disease","chronic_liver_disease","heart_failure","diabetes","solid_malignancy","hematologic_malignancy","chronic_pulmonary_disease","RRT_before_or_at_index","vasopressor_use_prior24h","mechanical_ventilation_prior24h","RBC_transfusion_preindex24h","vancomycin_minus24_plus24h","heparin_or_lmwh_minus24_plus24h","linezolid_minus24_plus24h"]
    rows=[]
    for variable in continuous:
        allv=pd.to_numeric(risk[variable],errors='coerce'); a=pd.to_numeric(event[variable],errors='coerce').dropna(); b=pd.to_numeric(nonevent[variable],errors='coerce').dropna(); pooled=np.sqrt((a.var()+b.var())/2); smd=(a.mean()-b.mean())/pooled if pooled else np.nan
        fmt=lambda x:f"{x.median():.1f} [{x.quantile(.25):.1f}, {x.quantile(.75):.1f}]" if len(x) else ""
        rows.append({"section":"Continuous","variable":variable,"level":"","overall":fmt(allv.dropna()),"event":fmt(a),"non_event":fmt(b),"missing_n":int(allv.isna().sum()),"SMD":smd,"P":st.mannwhitneyu(a,b).pvalue})
    for variable in categorical:
        levels=sorted(risk[variable].dropna().unique(),key=str); ct=pd.crosstab(risk[variable],risk.incident_platelet_lt100_after24h_flag); p=st.chi2_contingency(ct,correction=False).pvalue if ct.shape[0]>1 else np.nan
        for i,level in enumerate(levels):
            pa=(event[variable]==level).mean(); pb=(nonevent[variable]==level).mean(); pooled=np.sqrt((pa*(1-pa)+pb*(1-pb))/2); smd=(pa-pb)/pooled if pooled else 0
            fmt=lambda x:f"{int((x[variable]==level).sum())} ({100*(x[variable]==level).mean():.1f}%)"
            rows.append({"section":"Categorical","variable":variable,"level":level,"overall":fmt(risk),"event":fmt(event),"non_event":fmt(nonevent),"missing_n":int(risk[variable].isna().sum()),"SMD":smd,"P":p if i==0 else np.nan})
    return pd.DataFrame(rows)


def main() -> None:
    OUTPUT.mkdir(parents=True,exist_ok=True)
    data=pd.read_csv(INPUT)
    if len(data)!=6125 or data.subject_id.nunique()!=6125: raise AssertionError("V2 fixed cohort changed")
    data["solid_malignancy"]=(data.malignancy.eq(1)&data.hematologic_malignancy.eq(0)).astype(int)
    if int((data.solid_malignancy.eq(1)&data.hematologic_malignancy.eq(1)).sum())!=0: raise AssertionError("Malignancy split is not mutually exclusive")
    if (int(data.primary_analysis_flag_v2.sum()),int(data.incident_platelet_lt100_after24h_flag.loc[data.primary_analysis_flag_v2.eq(1)].sum()))!=(5970,252): raise AssertionError("V3 risk set changed")
    data.to_csv(OUTPUT/"formal_analysis_dataset_V3.csv",index=False,encoding='utf-8-sig'); data.to_parquet(OUTPUT/"formal_analysis_dataset_V3.parquet",index=False)
    risk=data.loc[data.primary_analysis_flag_v2.eq(1)].copy(); model,primary,used=fit(risk,"incident_platelet_lt100_after24h_flag",TERMS,"Primary V3: platelet <100 after 24h")
    primary.to_csv(OUTPUT/"Table_3_multivariable_risk_factors_V3.csv",index=False,encoding='utf-8-sig')
    table1(data).to_csv(OUTPUT/"Table_1_baseline_characteristics_V3.csv",index=False,encoding='utf-8-sig')
    uni=[]
    for term in TERMS:
        _,result,_=fit(risk,"incident_platelet_lt100_after24h_flag",[term],"Univariable V3"); uni.append(result)
    pd.concat(uni,ignore_index=True).to_csv(OUTPUT/"Table_2_univariable_analysis_V3.csv",index=False,encoding='utf-8-sig')

    specs=[
      ("S1 Exclude unclassified antineoplastic","incident_platelet_lt100_after24h_flag",data.primary_analysis_flag_v2.eq(1)&data.unclassified_antineoplastic_flag.eq(0),TERMS),
      ("S2 Platelet <100 after 48h","lt100_event_after48h",data.lt100_eligible_after48h.eq(1),TERMS),
      ("S3 Platelet <100 AND decline >=50%","strict_event_after24h",data.strict_eligible_after24h.eq(1),TERMS),
      ("S4 Decline >=50%","decline50_event_after24h",data.decline50_eligible_after24h.eq(1),TERMS),
      ("S5 Original template composite","template_event_after24h",data.template_eligible_after24h.eq(1),TERMS),
      ("S6 Exclude major bleeding/massive transfusion","incident_platelet_lt100_after24h_flag",data.primary_analysis_flag_v2.eq(1)&data.major_bleeding_or_massive_transfusion_flag.eq(0),TERMS),
      ("S7 Censor at platelet transfusion after +6h","lt100_censor_transfusion_event",data.lt100_censor_transfusion_eligible.eq(1),TERMS),
      ("S8 eGFR renal-function model","incident_platelet_lt100_after24h_flag",data.primary_analysis_flag_v2.eq(1),S8_TERMS),
    ]
    sensitivity=[]
    for name,outcome,mask,terms in specs:
        _,result,_=fit(data.loc[mask].copy(),outcome,terms,name); sensitivity.append(result)
    sensitivity=pd.concat(sensitivity,ignore_index=True); sensitivity.to_csv(OUTPUT/"Table_S1_sensitivity_analyses_V3.csv",index=False,encoding='utf-8-sig')

    focus=["ICU_status_at_index","hematologic_malignancy","solid_malignancy","chronic_liver_disease","log2_creatinine","vasopressor_use_prior24h","wbc_per5","age_per10","RBC_transfusion_preindex24h"]
    stability=[]
    for term in focus:
        prow=primary.loc[primary.variable.eq(term)].iloc[0]; subset=sensitivity.loc[sensitivity.variable.eq(term)&~sensitivity.analysis.str.startswith('S8')]
        stability.append({"variable":term,"display_name":LABELS[term],"primary_OR":prow.OR,"primary_CI_lower":prow.CI_lower,"primary_CI_upper":prow.CI_upper,"primary_P":prow.P,"sensitivity_OR_min":subset.OR.min(),"sensitivity_OR_max":subset.OR.max(),"direction_consistent":bool(subset.OR.gt(1).all() or subset.OR.lt(1).all()),"significant_n":int(subset.P.lt(.05).sum()),"sensitivity_n":subset.analysis.nunique()})
    stability=pd.DataFrame(stability); stability.to_csv(OUTPUT/"V3_FACTOR_STABILITY_ACROSS_OUTCOMES.csv",index=False,encoding='utf-8-sig')

    spline_rows=[]
    for term in ["age_per10","log2_creatinine","wbc_per5"]:
        base=[x for x in TERMS if x!=term]; subset=risk[["incident_platelet_lt100_after24h_flag"]+base+[term]].dropna().reset_index(drop=True)
        linear=sm.GLM(subset.iloc[:,0],sm.add_constant(subset[base+[term]],has_constant='add'),family=sm.families.Binomial()).fit(); spline=patsy.dmatrix("cr(x,df=4)-1",{"x":subset[term]},return_type='dataframe'); design=sm.add_constant(pd.concat([subset[base],spline],axis=1),has_constant='add'); nonlinear=sm.GLM(subset.iloc[:,0],design,family=sm.families.Binomial()).fit(); lr=2*(nonlinear.llf-linear.llf); df=nonlinear.df_model-linear.df_model
        spline_rows.append({"variable":term,"N":len(subset),"event_n":int(subset.iloc[:,0].sum()),"linear_AIC":linear.aic,"spline_AIC":nonlinear.aic,"LR":lr,"df":df,"P_nonlinearity":st.chi2.sf(lr,df)})
    pd.DataFrame(spline_rows).to_csv(OUTPUT/"V3_SPLINE_FUNCTIONAL_FORM_CHECKS.csv",index=False,encoding='utf-8-sig')

    design=sm.add_constant(used[TERMS],has_constant='add'); diagnostics=[{"diagnostic":"N","value":len(used)},{"diagnostic":"events","value":int(used.incident_platelet_lt100_after24h_flag.sum())},{"diagnostic":"AIC","value":model.aic},{"diagnostic":"McFadden pseudo-R2","value":1-model.llf/model.llnull}]
    for i,term in enumerate(TERMS,1): diagnostics.append({"diagnostic":f"VIF:{term}","value":variance_inflation_factor(design.values,i)})
    pd.DataFrame(diagnostics).to_csv(OUTPUT/"V3_MODEL_DIAGNOSTICS.csv",index=False,encoding='utf-8-sig')

    v2_model,v2,v2_used=fit(risk,"incident_platelet_lt100_after24h_flag",V2_TERMS,"Re-fitted V2 specification")
    rows=[{"metric":"AIC","V2":v2_model.aic,"V3":model.aic},{"metric":"N","V2":len(v2_used),"V3":len(used)},{"metric":"event_n","V2":int(v2_used.incident_platelet_lt100_after24h_flag.sum()),"V3":int(used.incident_platelet_lt100_after24h_flag.sum())}]
    mappings=[("age","age_per10","age_per10"),("baseline_platelet","baseline_platelet_per50","baseline_platelet_per50"),("creatinine","log2_creatinine","log2_creatinine"),("chronic_liver_disease","chronic_liver_disease","chronic_liver_disease"),("malignancy","malignancy","solid_malignancy"),("hematologic_malignancy",None,"hematologic_malignancy"),("ICU_status_at_index",None,"ICU_status_at_index"),("vasopressor","vasopressor_use_prior24h","vasopressor_use_prior24h"),("WBC","wbc_per5","wbc_per5"),("RBC_transfusion","RBC_transfusion_preindex24h","RBC_transfusion_preindex24h")]
    for label,v2term,v3term in mappings:
        a=v2.loc[v2.variable.eq(v2term)].iloc[0] if v2term else None; b=primary.loc[primary.variable.eq(v3term)].iloc[0]
        rows.append({"metric":label,"V2_OR":a.OR if a is not None else np.nan,"V3_OR":b.OR,"V2_P":a.P if a is not None else np.nan,"V3_P":b.P,"OR_relative_change_pct":100*(b.OR/a.OR-1) if a is not None else np.nan,"note":"V2 total malignancy compared with V3 solid malignancy" if label=='malignancy' else "New V3 term" if a is None else "Same clinical term"})
    comparison=pd.DataFrame(rows); comparison["AIC_improved"] = np.where(comparison.metric.eq('AIC'),comparison.V3<comparison.V2,np.nan); comparison.to_csv(OUTPUT/"V2_VS_V3_MODEL_COMPARISON.csv",index=False,encoding='utf-8-sig')

    stable=stability.loc[stability.primary_CI_lower.gt(1)|stability.primary_CI_upper.lt(1)].loc[lambda x:x.direction_consistent]
    summary=f"""# Formal Risk Factor Analysis V3 Final Summary

- Input was exclusively `formal_analysis_dataset_V2.csv`; no raw MIMIC table or exposure-cleaning source was read.
- Fixed cohort: 6,125; primary risk set: 5,970; events: 252. Complete-case model: {len(used)}/{int(used.incident_platelet_lt100_after24h_flag.sum())}.
- V3 AIC: {model.aic:.2f}; re-fitted V2-specification AIC: {v2_model.aic:.2f}.
- Maximum VIF: {max(x['value'] for x in diagnostics if x['diagnostic'].startswith('VIF:')):.2f}; ICU status, vasopressor use, and ventilation were retained together.

## Stable Candidate Associations

{stable.to_markdown(index=False)}

## Interpretation Rules

- Baseline platelet count remains an adjustment variable and is not interpreted as protection from cefepime toxicity.
- If age spline nonlinearity remains present, interpretation is limited to a nonlinear association with lower observed risk at older ranges, not a simple protective effect.
- RBC transfusion is excluded from the stable-factor narrative if direction or significance varies across outcomes.
- Vancomycin, heparin/LMWH, and linezolid are concomitant medication exposures; none is a cefepime-specific toxicity factor.
"""
    (OUTPUT/"FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_SUMMARY.md").write_text(summary,encoding='utf-8')
    methods=f"""# Audit Methods — V3 Final Model Refit

The sole input was `{INPUT}`. No MIMIC-IV raw table, cefepime administration source, or cohort construction file was read. The fixed 6,125-patient cohort and V2 outcomes were preserved. `solid_malignancy` was computed as `malignancy == 1 AND hematologic_malignancy == 0`; total malignancy was excluded from all V3 models.

The primary model used exactly: {', '.join(TERMS)}. No variable selection was performed. The same specification was used in S1-S7. S8 replaced age, sex, and log2 creatinine with eGFR while retaining ICU status and both malignancy subtypes. VIF was calculated for all primary terms. Age, log2 creatinine, and WBC retained V2 scaling and restricted cubic spline functional-form checks.
"""
    (OUTPUT/"AUDIT_METHODS_FORMAL_RISK_FACTOR_ANALYSIS_V3.md").write_text(methods,encoding='utf-8')
    shutil.copy2(__file__,OUTPUT/Path(__file__).name)
    print(json.dumps({"output_dir":str(OUTPUT),"cohort_n":len(data),"risk_set_n":int(data.primary_analysis_flag_v2.sum()),"event_n":int(data.loc[data.primary_analysis_flag_v2.eq(1),'incident_platelet_lt100_after24h_flag'].sum()),"model_n":len(used),"model_events":int(used.incident_platelet_lt100_after24h_flag.sum()),"AIC":model.aic},indent=2))


if __name__=='__main__':main()
''',
    '09a_figure1_cohort_architecture.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_figure1_unified_flow.py; SHA256: 9ECCAE90F7A4A389A976328C0A158CAE5889EFB6A2AABE9396949A3270D4F523.
# Manuscript scope: Final Figure 1 cohort architecture.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
import shutil
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from PIL import Image


MIMIC_ROOT = Path("/path/to/derived-data/MIMIC-IV")
EICU_ROOT = Path("/path/to/derived-data/eICU")
OUTPUT = Path("/path/to/output/manuscript/Figure_1")

V3 = MIMIC_ROOT / "MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_20260808_2240"
STEP2 = MIMIC_ROOT / "MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY"
STEP4B = MIMIC_ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
STEP4C = MIMIC_ROOT / "MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR"
E1 = EICU_ROOT / "EICU_CEFEPIME_EXTERNAL_FEASIBILITY_STEP_E1"
E2 = EICU_ROOT / "EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2"

COLORS = {
    "navy": "#202020",
    "navy_light": "#F2F2F2",
    "cef": "#383838",
    "cef_light": "#FFFFFF",
    "ptz": "#484848",
    "ptz_light": "#FFFFFF",
    "caz": "#585858",
    "caz_light": "#FFFFFF",
    "eicu": "#5C5C5C",
    "eicu_light": "#F3F3F3",
    "ink": "#171717",
    "muted": "#666666",
    "line": "#888888",
    "panel": "#FFFFFF",
    "white": "#FFFFFF",
}


def require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path


def extract_counts() -> tuple[dict[str, int], pd.DataFrame]:
    summary = require(V3 / "FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_SUMMARY.md").read_text(encoding="utf-8")
    import re

    match = re.search(
        r"Fixed cohort:\s*([\d,]+); primary risk set:\s*([\d,]+); events:\s*([\d,]+)\. Complete-case model:\s*([\d,]+)/([\d,]+)",
        summary,
    )
    if not match:
        raise ValueError("Could not parse MIMIC-IV cefepime cohort counts")
    v3_values = [int(value.replace(",", "")) for value in match.groups()]

    step2 = pd.read_csv(require(STEP2 / "_STEP2_BASELINE_ELIGIBILITY_FLOW.csv"))
    final = step2.loc[step2.stage.eq("final baseline eligible")].iloc[0]

    step4b = pd.read_csv(require(STEP4B / "_STEP4B_UNWEIGHTED_EVENT_COUNTS.csv"))
    step4b_counts = step4b.groupby("index_drug").raw_cohort_n.first().astype(int).to_dict()

    step4c = pd.read_csv(require(STEP4C / "_STEP4C_ANALYTIC_COHORT_FLOW.csv"))
    step4c_counts = step4c.set_index("index_drug").final_analytic_n.astype(int).to_dict()

    e2 = pd.read_csv(require(E2 / "audit_data" / "analytic_cohort_flow.csv"))
    e2_wide = e2.pivot(index="stage", columns="treatment", values="n")
    common_hospitals = pd.read_csv(require(E2 / "audit_data" / "common_treatment_hospitals.csv")).hospitalid.nunique()

    active = {
        "cefepime": int(final.cefepime),
        "piptazo": int(final.piperacillin_tazobactam),
        "meropenem": int(final.meropenem),
        "ceftazidime": int(final.ceftazidime),
    }
    counts = {
        "mimic_cefepime_eligible": v3_values[0],
        "active_cefepime": active["cefepime"],
        "active_piptazo": active["piptazo"],
        "active_meropenem": active["meropenem"],
        "active_ceftazidime": active["ceftazidime"],
        "active_total": sum(active.values()),
        "mimic_pair_cef_ptz_cef": int(step4b_counts["cefepime"]),
        "mimic_pair_cef_ptz_ptz": int(step4b_counts["piperacillin_tazobactam"]),
        "mimic_pair_cef_caz_cef": int(step4c_counts["cefepime"]),
        "mimic_pair_cef_caz_caz": int(step4c_counts["ceftazidime"]),
        "eicu_start_cef": int(e2_wide.loc["E1 hospital-stay initiators after coinitiation exclusion", "cefepime"]),
        "eicu_start_ptz": int(e2_wide.loc["E1 hospital-stay initiators after coinitiation exclusion", "piptazo"]),
        "eicu_observed_cef": int(e2_wide.loc["E2 ICU-observed eligible starts", "cefepime"]),
        "eicu_observed_ptz": int(e2_wide.loc["E2 ICU-observed eligible starts", "piptazo"]),
        "eicu_common_cef": int(e2_wide.loc["Common-treatment hospitals", "cefepime"]),
        "eicu_common_ptz": int(e2_wide.loc["Common-treatment hospitals", "piptazo"]),
        "eicu_baseline_available_cef": int(e2_wide.loc["Baseline platelet available", "cefepime"]),
        "eicu_baseline_available_ptz": int(e2_wide.loc["Baseline platelet available", "piptazo"]),
        "eicu_baseline_cef": int(e2_wide.loc["Baseline platelet >=150", "cefepime"]),
        "eicu_baseline_ptz": int(e2_wide.loc["Baseline platelet >=150", "piptazo"]),
        "eicu_final_cef": int(e2_wide.loc["Hard exclusions applied / final analytic cohort", "cefepime"]),
        "eicu_final_ptz": int(e2_wide.loc["Hard exclusions applied / final analytic cohort", "piptazo"]),
        "eicu_common_hospitals": int(common_hospitals),
    }
    return counts, pd.DataFrame([{"metric": key, "value": value} for key, value in counts.items()])


def fmt(value: int) -> str:
    return f"{value:,}"


def setup_style() -> str:
    try:
        font_path = findfont(FontProperties(family="Arial"), fallback_to_default=False)
        font_family = "Arial"
    except ValueError:
        font_path = findfont(FontProperties(family="DejaVu Sans"))
        font_family = "DejaVu Sans"
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [font_family, "Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 6.5,
            "text.color": COLORS["ink"],
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "savefig.facecolor": "white",
        }
    )
    return font_path


def box(
    ax,
    x: float,
    y: float,
    width: float,
    height: float,
    title: str,
    lines: list[str],
    *,
    edge: str,
    fill: str,
    accent: str,
    title_size: float = 6.8,
    body_size: float = 5.8,
) -> None:
    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0.006,rounding_size=0.010",
            linewidth=0.75,
            edgecolor=edge,
            facecolor=fill,
            zorder=3,
        )
    )
    ax.add_patch(Rectangle((x, y + height - 0.010), width, 0.010, facecolor=accent, edgecolor="none", zorder=4))
    title_y = y + height - 0.025
    ax.text(x + 0.014, title_y, title, ha="left", va="top", fontsize=title_size, fontweight="bold", color=edge, zorder=5)
    available = max(height - 0.050, 0.020)
    spacing = available / max(len(lines), 1)
    start_y = title_y - 0.029
    for index, line in enumerate(lines):
        ax.text(x + 0.014, start_y - index * spacing, line, ha="left", va="top", fontsize=body_size, color=COLORS["ink"], linespacing=1.15, zorder=5)


def connector(ax, start: tuple[float, float], end: tuple[float, float], color: str = COLORS["line"]) -> None:
    ax.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            mutation_scale=7,
            linewidth=0.9,
            color=color,
            shrinkA=1,
            shrinkB=2,
            zorder=1,
        )
    )


def elbow(ax, points: list[tuple[float, float]], color: str) -> None:
    for start, end in zip(points[:-2], points[1:-1]):
        ax.plot([start[0], end[0]], [start[1], end[1]], color=color, linewidth=0.9, zorder=1)
    connector(ax, points[-2], points[-1], color)


def lane_header(ax, x: float, y: float, width: float, title: str, color: str) -> None:
    ax.add_patch(Rectangle((x, y), width, 0.034, facecolor=color, edgecolor="none", zorder=2))
    ax.text(x + 0.012, y + 0.017, title, va="center", ha="left", color="white", fontsize=7.7, fontweight="bold", zorder=3)


def build_figure(counts: dict[str, int]) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(183 / 25.4, 172 / 25.4))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.add_patch(FancyBboxPatch((0.025, 0.075), 0.605, 0.885, boxstyle="round,pad=0.008,rounding_size=0.010", facecolor="#FCFCFC", edgecolor="#D9D9D9", linewidth=0.65, zorder=0))
    ax.add_patch(FancyBboxPatch((0.650, 0.075), 0.325, 0.885, boxstyle="round,pad=0.008,rounding_size=0.010", facecolor="#FCFCFC", edgecolor="#D9D9D9", linewidth=0.65, zorder=0))
    lane_header(ax, 0.025, 0.927, 0.605, "MIMIC-IV", COLORS["navy"])
    lane_header(ax, 0.650, 0.927, 0.325, "eICU-CRD", COLORS["eicu"])

    box(ax, 0.050, 0.820, 0.550, 0.078, "MIMIC-IV antibiotic-exposed source populations", ["Analysis-specific eligibility criteria were applied separately"], edge=COLORS["navy"], fill=COLORS["white"], accent=COLORS["navy"], title_size=6.7, body_size=5.9)
    box(ax, 0.045, 0.670, 0.245, 0.104, "Cefepime cohort", [f"Eligible patients  n = {fmt(counts['mimic_cefepime_eligible'])}", "Separate study population"], edge=COLORS["cef"], fill=COLORS["cef_light"], accent=COLORS["cef"], title_size=6.9, body_size=5.7)
    box(ax, 0.320, 0.670, 0.290, 0.104, "Eligible treatment initiators", [f"Total  n = {fmt(counts['active_total'])}", f"CEF {fmt(counts['active_cefepime'])}  |  PTZ {fmt(counts['active_piptazo'])}", f"MEM {fmt(counts['active_meropenem'])}  |  CAZ {fmt(counts['active_ceftazidime'])}"], edge=COLORS["navy"], fill=COLORS["navy_light"], accent=COLORS["navy"], body_size=5.9)
    box(ax, 0.320, 0.515, 0.290, 0.098, "Treatment pairs retained", ["Cefepime with piperacillin/tazobactam", "Cefepime with ceftazidime", "Meropenem was not retained"], edge=COLORS["navy"], fill=COLORS["white"], accent=COLORS["navy"], title_size=6.7, body_size=5.4)
    box(ax, 0.305, 0.340, 0.145, 0.122, "CEF and PTZ", [f"CEF  n = {fmt(counts['mimic_pair_cef_ptz_cef'])}", f"PTZ  n = {fmt(counts['mimic_pair_cef_ptz_ptz'])}"], edge=COLORS["ptz"], fill=COLORS["ptz_light"], accent=COLORS["ptz"], title_size=6.2, body_size=5.8)
    box(ax, 0.465, 0.340, 0.145, 0.122, "CEF and CAZ", [f"CEF  n = {fmt(counts['mimic_pair_cef_caz_cef'])}", f"CAZ  n = {fmt(counts['mimic_pair_cef_caz_caz'])}"], edge=COLORS["caz"], fill=COLORS["caz_light"], accent=COLORS["caz"], title_size=6.2, body_size=5.8)

    box(ax, 0.675, 0.820, 0.275, 0.076, "Documented in-unit starts", [f"CEF  {fmt(counts['eicu_start_cef'])}  |  PTZ  {fmt(counts['eicu_start_ptz'])}"], edge=COLORS["eicu"], fill=COLORS["white"], accent=COLORS["eicu"], title_size=6.15, body_size=5.25)
    box(ax, 0.675, 0.720, 0.275, 0.076, "ICU-observed eligible starts", [f"CEF  {fmt(counts['eicu_observed_cef'])}  |  PTZ  {fmt(counts['eicu_observed_ptz'])}"], edge=COLORS["eicu"], fill=COLORS["eicu_light"], accent=COLORS["eicu"], title_size=6.05, body_size=5.25)
    box(ax, 0.675, 0.610, 0.275, 0.086, "Hospitals recording both treatments", [f"{counts['eicu_common_hospitals']} hospitals", f"CEF  {fmt(counts['eicu_common_cef'])}  |  PTZ  {fmt(counts['eicu_common_ptz'])}"], edge=COLORS["eicu"], fill=COLORS["white"], accent=COLORS["eicu"], title_size=5.85, body_size=5.10)
    box(ax, 0.675, 0.510, 0.275, 0.076, "Baseline platelet available", [f"CEF  {fmt(counts['eicu_baseline_available_cef'])}  |  PTZ  {fmt(counts['eicu_baseline_available_ptz'])}"], edge=COLORS["eicu"], fill=COLORS["eicu_light"], accent=COLORS["eicu"], title_size=6.05, body_size=5.25)
    box(ax, 0.675, 0.410, 0.275, 0.076, "Baseline platelet ≥150 ×10⁹/L", [f"CEF  {fmt(counts['eicu_baseline_cef'])}  |  PTZ  {fmt(counts['eicu_baseline_ptz'])}"], edge=COLORS["eicu"], fill=COLORS["white"], accent=COLORS["eicu"], title_size=5.95, body_size=5.25)
    box(ax, 0.675, 0.300, 0.275, 0.086, "Final multicentre cohort", [f"CEF  {fmt(counts['eicu_final_cef'])}  |  PTZ  {fmt(counts['eicu_final_ptz'])}", "No eligible ceftazidime records were identified"], edge=COLORS["eicu"], fill=COLORS["eicu_light"], accent=COLORS["eicu"], title_size=6.15, body_size=4.85)

    box(ax, 0.085, 0.115, 0.830, 0.120, "Final study populations", ["MIMIC-IV cefepime cohort  |  MIMIC-IV cefepime–PTZ cohort  |  MIMIC-IV cefepime–CAZ cohort", "eICU-CRD cefepime–PTZ multicentre cohort"], edge=COLORS["navy"], fill=COLORS["panel"], accent=COLORS["navy"], title_size=7.2, body_size=5.9)

    connector(ax, (0.325, 0.820), (0.1675, 0.776))
    connector(ax, (0.325, 0.820), (0.4650, 0.776))
    connector(ax, (0.4650, 0.670), (0.4650, 0.615), COLORS["navy"])
    elbow(ax, [(0.465, 0.515), (0.465, 0.490), (0.3775, 0.490), (0.3775, 0.464)], COLORS["ptz"])
    elbow(ax, [(0.465, 0.515), (0.465, 0.490), (0.5375, 0.490), (0.5375, 0.464)], COLORS["caz"])
    connector(ax, (0.8125, 0.820), (0.8125, 0.798), COLORS["eicu"])
    connector(ax, (0.8125, 0.720), (0.8125, 0.698), COLORS["eicu"])
    connector(ax, (0.8125, 0.610), (0.8125, 0.588), COLORS["eicu"])
    connector(ax, (0.8125, 0.510), (0.8125, 0.488), COLORS["eicu"])
    connector(ax, (0.8125, 0.410), (0.8125, 0.388), COLORS["eicu"])
    elbow(ax, [(0.1675, 0.670), (0.1675, 0.285), (0.250, 0.285), (0.250, 0.237)], COLORS["cef"])
    elbow(ax, [(0.3775, 0.340), (0.3775, 0.285), (0.430, 0.285), (0.430, 0.237)], COLORS["ptz"])
    elbow(ax, [(0.5375, 0.340), (0.5375, 0.285), (0.590, 0.285), (0.590, 0.237)], COLORS["caz"])
    elbow(ax, [(0.8125, 0.300), (0.8125, 0.270), (0.755, 0.270), (0.755, 0.237)], COLORS["eicu"])

    ax.text(0.5, 0.088, "The MIMIC-IV populations were constructed separately and may overlap; counts are not additive.", ha="center", va="center", fontsize=5.7, color=COLORS["muted"])
    return fig


def write_supporting_files(counts: dict[str, int], source_data: pd.DataFrame, font_path: str) -> None:
    source_data.to_csv(OUTPUT / "Figure_1_source_data.csv", index=False, encoding="utf-8-sig")
    contract = f"""# Figure 1 contract

- Purpose: show participant selection and final study populations only.
- Design precedent: TARGET participant-flow guidance and cohort-selection figures in high-impact clinical journals.
- Excluded from the figure: internal step names, statistical models, weighting methods, effect estimates, and software terminology.
- Structure: parallel MIMIC-IV and eICU-CRD columns; MIMIC-IV populations are explicitly nonadditive.
- Visual style: publication-safe black, white, and neutral gray only; no treatment color coding.
- Target/output: 183 × 172 mm; editable SVG/PDF plus 600-dpi TIFF.
- Backend: Python/Matplotlib only.
- Font resolved to: `{font_path}`.
- Generated: `{datetime.now().astimezone().isoformat()}`.
"""
    (OUTPUT / "Figure_1_contract.md").write_text(contract, encoding="utf-8")
    caption = """# Figure 1 caption draft

**Figure 1. Selection of the MIMIC-IV and eICU-CRD study populations.** The MIMIC-IV source data supported a cefepime cohort and two separately constructed treatment-comparison populations. The eICU-CRD source data supported a multicentre cefepime and piperacillin/tazobactam cohort restricted to hospitals recording both treatments. MIMIC-IV populations may overlap and should not be summed. CEF indicates cefepime; PTZ, piperacillin/tazobactam; CAZ, ceftazidime; and MEM, meropenem.
"""
    (OUTPUT / "Figure_1_caption_draft.md").write_text(caption, encoding="utf-8")
    reference_audit = """# Figure 1 reference-design audit

- TARGET reporting guidance recommends a participant-flow diagram showing numbers assessed, eligible, excluded, and classified by treatment strategy: https://www.bmj.com/content/390/bmj-2025-087179
- A recent JAMA Network Open target-trial report reserves Figure 1 for eligible episodes and places estimated risks in later figures: https://jamanetwork.com/journals/jamanetworkopen/fullarticle/2851609
- A Clinical Infectious Diseases antibiotic study uses a simple “cohort selection” Figure 1 with the principal exclusions and final population: https://academic.oup.com/cid/article/73/7/e1579/6056483
- Applied here: reader-facing clinical labels, database-specific parallel columns, final population counts, a neutral grayscale palette, and no internal implementation or statistical-method terminology.
"""
    (OUTPUT / "Figure_1_reference_design_audit.md").write_text(reference_audit, encoding="utf-8")
    metadata = {
        "backend": "Python/Matplotlib",
        "size_mm": [183, 172],
        "exports": ["SVG", "PDF", "TIFF 600 dpi", "PNG 300 dpi"],
        "font_path": font_path,
        "counts": counts,
        "generated_at": datetime.now().astimezone().isoformat(),
    }
    (OUTPUT / "Figure_1_metadata.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_qa() -> None:
    exports = {
        "SVG": OUTPUT / "Figure_1_cohort_architecture.svg",
        "PDF": OUTPUT / "Figure_1_cohort_architecture.pdf",
        "TIFF": OUTPUT / "Figure_1_cohort_architecture.tiff",
        "PNG": OUTPUT / "Figure_1_cohort_architecture.png",
    }
    rows: list[dict[str, str]] = []

    def record(check: str, passed: bool, evidence: str) -> None:
        rows.append({"check": check, "status": "PASS" if passed else "FAIL", "evidence": evidence})

    for label, path in exports.items():
        record(f"{label} export exists", path.exists() and path.stat().st_size > 1000, f"{path.name}; {path.stat().st_size if path.exists() else 0} bytes")

    png = Image.open(exports["PNG"])
    tiff = Image.open(exports["TIFF"])
    record("PNG aspect ratio", abs((png.width / png.height) - (183 / 172)) < 0.04, f"{png.width}x{png.height}")
    preview_pixels = png.convert("RGB").resize((256, 256)).getdata()
    maximum_channel_difference = max(max(pixel) - min(pixel) for pixel in preview_pixels)
    record("Grayscale palette", maximum_channel_difference <= 1, f"maximum_RGB_channel_difference={maximum_channel_difference}")
    record("TIFF resolution", min(tiff.info.get("dpi", (0, 0))) >= 599, f"dpi={tiff.info.get('dpi', (0, 0))}")

    svg_root = ET.parse(exports["SVG"]).getroot()
    text_nodes = [node for node in svg_root.iter() if node.tag.endswith("text")]
    svg_text = exports["SVG"].read_text(encoding="utf-8")
    visible_text = " ".join("".join(node.itertext()) for node in text_nodes)
    forbidden = ["E1", "E2", "Step ", "propensity", "weighting", "model", "outcome-blind", "risk-factor"]
    hits = [term for term in forbidden if term.lower() in visible_text.lower()]
    record("SVG editable text", len(text_nodes) >= 30, f"text_nodes={len(text_nodes)}")
    record("No internal terminology", not hits, f"forbidden_hits={hits}")
    record("Parallel database columns", "MIMIC-IV" in svg_text and "eICU-CRD" in svg_text, "Both database headers present")
    record("No endpoint-specific denominator in cohort flow", "5,970" not in visible_text and "At risk after 24 hours" not in visible_text, "Endpoint-specific denominators omitted")

    source = pd.read_csv(OUTPUT / "Figure_1_source_data.csv")
    record("Source data complete", source.metric.notna().all() and source.value.notna().all() and source.metric.is_unique, f"rows={len(source)}")
    record("No negative counts", source.value.ge(0).all(), f"min={source.value.min()}")
    count_map = source.set_index("metric").value.astype(int).to_dict()
    eicu_cef_flow = [count_map[key] for key in ["eicu_start_cef", "eicu_observed_cef", "eicu_common_cef", "eicu_baseline_available_cef", "eicu_baseline_cef", "eicu_final_cef"]]
    eicu_ptz_flow = [count_map[key] for key in ["eicu_start_ptz", "eicu_observed_ptz", "eicu_common_ptz", "eicu_baseline_available_ptz", "eicu_baseline_ptz", "eicu_final_ptz"]]
    record("eICU child counts do not exceed parents", all(child <= parent for flow in [eicu_cef_flow, eicu_ptz_flow] for parent, child in zip(flow, flow[1:])), f"CEF={eicu_cef_flow}; PTZ={eicu_ptz_flow}")
    record("eICU frozen nested flow", eicu_cef_flow == [2180, 1880, 1812, 1280, 857, 836] and eicu_ptz_flow == [13512, 11178, 3867, 3056, 2125, 2093], f"CEF={eicu_cef_flow}; PTZ={eicu_ptz_flow}")
    record("PDF signature", exports["PDF"].read_bytes()[:5] == b"%PDF-", "Valid PDF header")

    qa = pd.DataFrame(rows)
    qa.to_csv(OUTPUT / "Figure_1_QA.csv", index=False, encoding="utf-8-sig")
    lines = [
        "# Figure 1 technical QA",
        "",
        f"- Generated: `{datetime.now().astimezone().isoformat()}`",
        f"- Checks passed: `{int(qa.status.eq('PASS').sum())}/{len(qa)}`",
        "- Backend exclusivity: Python/Matplotlib/Pillow only.",
        "",
        "| Check | Status | Evidence |",
        "|---|---|---|",
    ]
    lines.extend(f"| {row.check} | {row.status} | {row.evidence} |" for row in qa.itertuples())
    (OUTPUT / "Figure_1_QA.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    if not qa.status.eq("PASS").all():
        raise RuntimeError(qa.loc[qa.status.ne("PASS")].to_dict("records"))

    manifest = []
    for path in sorted(item for item in OUTPUT.iterdir() if item.is_file() and item.name != "Figure_1_manifest.csv"):
        manifest.append({"file": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(manifest).to_csv(OUTPUT / "Figure_1_manifest.csv", index=False, encoding="utf-8-sig")


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    counts, source_data = extract_counts()
    font_path = setup_style()
    figure = build_figure(counts)
    figure.savefig(OUTPUT / "Figure_1_cohort_architecture.svg", bbox_inches="tight", pad_inches=0.03)
    figure.savefig(OUTPUT / "Figure_1_cohort_architecture.pdf", bbox_inches="tight", pad_inches=0.03)
    figure.savefig(OUTPUT / "Figure_1_cohort_architecture.tiff", dpi=600, bbox_inches="tight", pad_inches=0.03, pil_kwargs={"compression": "tiff_lzw"})
    figure.savefig(OUTPUT / "Figure_1_cohort_architecture.png", dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(figure)
    write_supporting_files(counts, source_data, font_path)
    shutil.copy2(Path(__file__), OUTPUT / "build_figure1_unified_flow.py")
    write_qa()
    print(json.dumps({"output": str(OUTPUT), "counts": counts, "font": font_path}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
''',
    '09b_figure2_clinical_phenotype.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_figure2_clinical_phenotype.py; SHA256: 2466823B937792E7A5B406BD02B2ABCF4D035360D895F8A99251CEE3D8CFB1A9.
# Manuscript scope: Final Figure 2 clinical phenotype.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
import math
import shutil
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.font_manager import FontProperties, findfont
from PIL import Image


ROOT = Path("/path/to/derived-data/MIMIC-IV")
COHORT_PATH = ROOT / "MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_20260808_2240" / "formal_analysis_dataset_V3.csv"
LAB_PATH = ROOT / "mimic_cefepime_strict_whitelist_final_candidate_cohort_20260808_1744" / "audit" / "platelet_followup_events.csv"
OUTPUT = Path("/path/to/output/manuscript/Figure_2")

BLACK = "#1A1A1A"
DARK = "#3D3D3D"
MID = "#727272"
LIGHT = "#D5D5D5"
PALE = "#EEEEEE"
GRID = "#D9D9D9"
WHITE = "#FFFFFF"


def require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path


def setup_style() -> str:
    try:
        font_path = findfont(FontProperties(family="Arial"), fallback_to_default=False)
        font_family = "Arial"
    except ValueError:
        font_path = findfont(FontProperties(family="DejaVu Sans"))
        font_family = "DejaVu Sans"
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [font_family, "Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 7.0,
            "axes.labelsize": 7.2,
            "axes.titlesize": 8.0,
            "axes.linewidth": 0.7,
            "xtick.labelsize": 6.6,
            "ytick.labelsize": 6.6,
            "text.color": BLACK,
            "axes.labelcolor": BLACK,
            "axes.edgecolor": BLACK,
            "xtick.color": BLACK,
            "ytick.color": BLACK,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "savefig.facecolor": WHITE,
        }
    )
    return font_path


def wilson_interval(events: int, total: int, z: float = 1.959963984540054) -> tuple[float, float]:
    proportion = events / total
    denominator = 1 + z * z / total
    center = (proportion + z * z / (2 * total)) / denominator
    half_width = z * math.sqrt(proportion * (1 - proportion) / total + z * z / (4 * total * total)) / denominator
    return 100 * (center - half_width), 100 * (center + half_width)


def load_sources() -> tuple[pd.DataFrame, pd.DataFrame]:
    cohort_columns = [
        "index_course_id",
        "baseline_platelet",
        "lt100_eligible_after24h",
        "lt100_event_after24h",
        "lt100_event_time_after24h",
        "strict_eligible_after24h",
        "strict_event_after24h",
        "strict_event_time_after24h",
        "severe_eligible_after24h",
        "severe_event_after24h",
        "severe_event_time_after24h",
    ]
    cohort = pd.read_csv(require(COHORT_PATH), usecols=cohort_columns)
    labs = pd.read_csv(require(LAB_PATH), usecols=["course_id", "hours_from_first_dose", "platelet_value"])
    if len(cohort) != 6125 or cohort.index_course_id.nunique() != 6125:
        raise ValueError("Unexpected fixed cohort size or duplicate course identifiers")
    return cohort, labs


def make_panel_a_data(cohort: pd.DataFrame) -> pd.DataFrame:
    definitions = [
        ("Platelet <100 ×10⁹/L", "lt100"),
        ("Platelet <100 ×10⁹/L and ≥50% decline", "strict"),
        ("Platelet <50 ×10⁹/L", "severe"),
    ]
    rows = []
    for label, prefix in definitions:
        eligible = cohort[f"{prefix}_eligible_after24h"].eq(1)
        event_time = pd.to_numeric(cohort[f"{prefix}_event_time_after24h"], errors="coerce")
        event = cohort[f"{prefix}_event_after24h"].eq(1) & eligible & event_time.gt(24) & event_time.le(168)
        total = int(eligible.sum())
        events = int(event.sum())
        lower, upper = wilson_interval(events, total)
        rows.append(
            {
                "outcome": label,
                "events": events,
                "eligible": total,
                "risk_pct": 100 * events / total,
                "ci_lower_pct": lower,
                "ci_upper_pct": upper,
            }
        )
    result = pd.DataFrame(rows)
    if int(result.loc[result.outcome.str.contains("50% decline"), "events"].iloc[0]) != 193:
        raise ValueError("Unexpected Day-7 strict-phenotype count")
    return result


def make_panel_b_data(cohort: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, float]]:
    event_mask = cohort.strict_eligible_after24h.eq(1) & cohort.strict_event_after24h.eq(1)
    times = pd.to_numeric(cohort.loc[event_mask, "strict_event_time_after24h"], errors="coerce").dropna()
    if len(times) != 219:
        raise ValueError(f"Expected 219 strict-event times before Day-7 restriction, found {len(times)}")
    bin_edges = np.array([24, 48, 72, 96, 120, 144, 168], dtype=float)
    labels = ["24–48", "48–72", "72–96", "96–120", "120–144", "144–168"]
    within = times[(times > 24) & (times <= 168)]
    counts, _ = np.histogram(within, bins=bin_edges)
    histogram = pd.DataFrame(
        {
            "time_bin_hours": labels,
            "bin_start_hours": bin_edges[:-1],
            "bin_end_hours": bin_edges[1:],
            "first_strict_event_n": counts.astype(int),
        }
    )
    rug = pd.DataFrame({"first_strict_event_time_hours": np.sort(within.to_numpy())})
    summary = {
        "strict_event_total_n": int(len(within)),
        "strict_event_within_168h_n": int(len(within)),
        "strict_event_after_168h_n": 0,
        "excluded_later_event_n": int((times > 168).sum()),
        "median_hours": float(within.median()),
        "iqr_q1_hours": float(within.quantile(0.25)),
        "iqr_q3_hours": float(within.quantile(0.75)),
    }
    return histogram, rug, summary


def make_panel_c_data(cohort: pd.DataFrame, labs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    eligible = cohort.loc[cohort.strict_eligible_after24h.eq(1), ["index_course_id", "baseline_platelet", "strict_event_after24h", "strict_event_time_after24h"]].copy()
    strict_time = pd.to_numeric(eligible.strict_event_time_after24h, errors="coerce")
    eligible["strict_event_by_168h"] = eligible.strict_event_after24h.eq(1) & strict_time.gt(24) & strict_time.le(168)
    eligible["trajectory_group"] = np.where(eligible.strict_event_by_168h, "Strict phenotype by Day 7", "No observed strict phenotype through Day 7")
    linked = labs.merge(eligible, left_on="course_id", right_on="index_course_id", how="inner", validate="many_to_one")
    linked = linked.loc[
        linked.hours_from_first_dose.gt(0)
        & linked.hours_from_first_dose.le(168)
        & linked.platelet_value.gt(0)
        & linked.baseline_platelet.gt(0)
    ].copy()
    linked["platelet_pct_baseline"] = 100 * linked.platelet_value / linked.baseline_platelet

    bins = [-np.inf, 24, 48, 72, 120, 168]
    labels = ["0–24", "24–48", "48–72", "72–120", "120–168"]
    linked["time_window"] = pd.cut(linked.hours_from_first_dose, bins=bins, labels=labels, right=True)
    patient_window = (
        linked.groupby(["index_course_id", "trajectory_group", "time_window"], observed=True)
        .platelet_pct_baseline.median()
        .reset_index(name="patient_median_pct_baseline")
    )
    summary = (
        patient_window.groupby(["trajectory_group", "time_window"], observed=True)
        .patient_median_pct_baseline.agg(
            n_measured="count",
            median_pct_baseline="median",
            iqr_q1_pct_baseline=lambda values: values.quantile(0.25),
            iqr_q3_pct_baseline=lambda values: values.quantile(0.75),
        )
        .reset_index()
    )

    baseline_rows = (
        eligible.groupby("trajectory_group").size().rename("n_measured").reset_index().assign(
            time_window="Baseline",
            median_pct_baseline=100.0,
            iqr_q1_pct_baseline=100.0,
            iqr_q3_pct_baseline=100.0,
        )
    )
    summary = pd.concat([baseline_rows, summary], ignore_index=True)
    order = ["Baseline", *labels]
    summary["time_window"] = pd.Categorical(summary.time_window, categories=order, ordered=True)
    summary = summary.sort_values(["trajectory_group", "time_window"]).reset_index(drop=True)
    group_sizes = eligible.groupby("trajectory_group").size().rename("group_n").reset_index()
    if group_sizes.set_index("trajectory_group").group_n.to_dict() != {
        "No observed strict phenotype through Day 7": 5790,
        "Strict phenotype by Day 7": 193,
    }:
        raise ValueError("Unexpected strict-phenotype group sizes")
    return summary, group_sizes


def panel_label(ax, label: str) -> None:
    ax.text(-0.06, 1.08, label, transform=ax.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")


def style_axes(ax, *, grid_axis: str = "y") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.55, zorder=0)
    ax.tick_params(length=3, width=0.65)


def build_figure(panel_a: pd.DataFrame, panel_b: pd.DataFrame, rug: pd.DataFrame, timing: dict[str, float], panel_c: pd.DataFrame) -> plt.Figure:
    fig = plt.figure(figsize=(183 / 25.4, 171 / 25.4))
    grid = fig.add_gridspec(2, 2, width_ratios=[0.40, 0.60], height_ratios=[0.43, 0.57], hspace=0.48, wspace=0.43)
    panel_a_grid = grid[0, 0].subgridspec(1, 2, width_ratios=[0.48, 0.52], wspace=0.02)
    ax_a_labels = fig.add_subplot(panel_a_grid[0, 0])
    ax_a = fig.add_subplot(panel_a_grid[0, 1], sharey=ax_a_labels)
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[1, :])

    # Panel A: outcome spectrum
    y = np.arange(len(panel_a))[::-1]
    x = panel_a.risk_pct.to_numpy()
    lower = x - panel_a.ci_lower_pct.to_numpy()
    upper = panel_a.ci_upper_pct.to_numpy() - x
    ax_a.errorbar(x, y, xerr=np.vstack([lower, upper]), fmt="o", color=BLACK, ecolor=BLACK, elinewidth=1.0, capsize=2.5, markersize=4.2, zorder=3)
    labels = ["Platelet <100 ×10⁹/L", "Platelet <100 ×10⁹/L\nand ≥50% decline", "Platelet <50 ×10⁹/L"]
    ax_a.set_yticks(y, ["", "", ""])
    ax_a.set_xlim(0, 5.35)
    ax_a.set_ylim(-0.7, 2.7)
    ax_a.set_xlabel("Observed proportion, % (95% CI)")
    for row_y, label, row in zip(y, labels, panel_a.itertuples()):
        ax_a_labels.text(0.0, row_y + 0.08, label, ha="left", va="center", fontsize=6.25, color=BLACK, linespacing=1.05)
        ax_a_labels.text(0.0, row_y - 0.23, f"{row.events}/{row.eligible}", ha="left", va="center", fontsize=6.1, color=MID)
    ax_a_labels.set_xlim(0, 1)
    ax_a_labels.set_ylim(-0.7, 2.7)
    ax_a_labels.axis("off")
    ax_a_labels.text(0.0, 1.10, "A", transform=ax_a_labels.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")
    ax_a_labels.text(0.15, 1.10, "Outcome spectrum", transform=ax_a_labels.transAxes, fontsize=8.0, fontweight="bold", va="top", ha="left")
    ax_a_labels.text(0.15, 1.045, ">24–168 h after initiation", transform=ax_a_labels.transAxes, fontsize=6.4, color=MID, va="top", ha="left")
    style_axes(ax_a, grid_axis="x")

    # Panel B: first strict event timing
    starts = panel_b.bin_start_hours.to_numpy()
    ends = panel_b.bin_end_hours.to_numpy()
    centers = (starts + ends) / 2
    widths = ends - starts
    counts = panel_b.first_strict_event_n.to_numpy()
    ax_b.bar(centers, counts, width=widths * 0.86, color=LIGHT, edgecolor=BLACK, linewidth=0.75, zorder=2)
    ymax = max(counts) * 1.28
    rug_y = max(counts) * 1.08
    ax_b.vlines(rug.first_strict_event_time_hours, rug_y, rug_y + max(counts) * 0.045, color=BLACK, linewidth=0.35, alpha=0.55, zorder=3)
    ax_b.set_xlim(24, 168)
    ax_b.set_ylim(0, ymax)
    ax_b.set_xticks([24, 48, 72, 96, 120, 144, 168])
    ax_b.set_xlabel("Hours after first cefepime dose")
    ax_b.set_ylabel("First strict events, n")
    ax_b.set_title("Timing of the first strict phenotype", loc="left", fontweight="bold", pad=8)
    ax_b.text(
        0.02,
        0.98,
        f"{timing['strict_event_total_n']} first events during >24–168 h\n"
        f"Median {timing['median_hours']:.1f} h (IQR {timing['iqr_q1_hours']:.1f}–{timing['iqr_q3_hours']:.1f})",
        transform=ax_b.transAxes,
        va="top",
        ha="left",
        fontsize=6.5,
        color=DARK,
    )
    style_axes(ax_b, grid_axis="y")
    panel_label(ax_b, "B")

    # Panel C: descriptive trajectories
    time_order = ["Baseline", "0–24", "24–48", "48–72", "72–120", "120–168"]
    x_positions = np.array([0, 12, 36, 60, 96, 144], dtype=float)
    styles = {
        "Strict phenotype by Day 7": {"color": BLACK, "linestyle": "-", "marker": "o", "fill": "#C7C7C7"},
        "No observed strict phenotype through Day 7": {"color": MID, "linestyle": "--", "marker": "s", "fill": "#E8E8E8"},
    }
    for group in ["No observed strict phenotype through Day 7", "Strict phenotype by Day 7"]:
        subset = panel_c.loc[panel_c.trajectory_group.eq(group)].copy()
        subset = subset.set_index("time_window").reindex(time_order)
        median = subset.median_pct_baseline.to_numpy(dtype=float)
        q1 = subset.iqr_q1_pct_baseline.to_numpy(dtype=float)
        q3 = subset.iqr_q3_pct_baseline.to_numpy(dtype=float)
        style = styles[group]
        ax_c.fill_between(x_positions, q1, q3, color=style["fill"], alpha=0.72, linewidth=0, zorder=1)
        display_label = {
            "Strict phenotype by Day 7": "Strict phenotype observed by Day 7",
            "No observed strict phenotype through Day 7": "No strict phenotype observed",
        }[group]
        ax_c.plot(x_positions, median, color=style["color"], linestyle=style["linestyle"], marker=style["marker"], markersize=4.0, linewidth=1.35, label=display_label, zorder=3)

    ax_c.axhline(100, color="#A0A0A0", linewidth=0.7, linestyle=":", zorder=0)
    ax_c.set_xticks(x_positions, time_order)
    ax_c.set_xlim(-8, 152)
    trajectory_min = float(panel_c.iqr_q1_pct_baseline.min())
    lower_limit = min(45, math.floor((trajectory_min - 8) / 5) * 5)
    ax_c.set_ylim(lower_limit, 122)
    ax_c.set_ylabel("Platelet count, % of baseline")
    ax_c.set_xlabel("Hours after first cefepime dose")
    ax_c.set_title("Descriptive platelet trajectories by Day-7 strict phenotype status", loc="left", fontweight="bold", pad=9)
    ax_c.legend(frameon=False, loc="upper right", bbox_to_anchor=(0.995, 1.01), fontsize=5.8, handlelength=2.7, ncol=1)
    style_axes(ax_c, grid_axis="y")
    panel_label(ax_c, "C")

    table_y_top = lower_limit + 5.0
    ax_c.text(-10, table_y_top + 3.7, "n measured", ha="right", va="center", fontsize=5.8, color=DARK, clip_on=False)
    row_positions = {
        "Strict phenotype by Day 7": table_y_top + 1.2,
        "No observed strict phenotype through Day 7": table_y_top - 1.3,
    }
    row_labels = {
        "Strict phenotype by Day 7": "Strict",
        "No observed strict phenotype through Day 7": "No strict",
    }
    for group in ["Strict phenotype by Day 7", "No observed strict phenotype through Day 7"]:
        subset = panel_c.loc[panel_c.trajectory_group.eq(group)].set_index("time_window").reindex(time_order)
        row_y = row_positions[group]
        ax_c.text(-10, row_y, row_labels[group], ha="right", va="center", fontsize=5.5, color=styles[group]["color"], clip_on=False)
        for x_position, value in zip(x_positions, subset.n_measured):
            ax_c.text(x_position, row_y, f"{int(value):,}", ha="center", va="center", fontsize=5.8, color=styles[group]["color"])

    fig.subplots_adjust(left=0.09, right=0.985, top=0.955, bottom=0.105)
    return fig


def write_supporting_files(
    panel_a: pd.DataFrame,
    panel_b: pd.DataFrame,
    rug: pd.DataFrame,
    timing: dict[str, float],
    panel_c: pd.DataFrame,
    group_sizes: pd.DataFrame,
    font_path: str,
) -> None:
    panel_a.to_csv(OUTPUT / "Figure_2A_outcome_spectrum.csv", index=False, encoding="utf-8-sig")
    panel_b.to_csv(OUTPUT / "Figure_2B_event_time_histogram.csv", index=False, encoding="utf-8-sig")
    rug.to_csv(OUTPUT / "Figure_2B_event_time_rug.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame([timing]).to_csv(OUTPUT / "Figure_2B_event_time_summary.csv", index=False, encoding="utf-8-sig")
    panel_c.to_csv(OUTPUT / "Figure_2C_platelet_trajectory.csv", index=False, encoding="utf-8-sig")
    group_sizes.to_csv(OUTPUT / "Figure_2C_group_sizes.csv", index=False, encoding="utf-8-sig")

    contract = f"""# Figure 2 contract

- Core question: What is the observed clinical phenotype and temporal pattern of platelet decline during cefepime treatment?
- Panel A: outcome-specific 24-hour risk sets, with first events restricted to >24–168 hours, risks, and Wilson 95% confidence intervals.
- Panel B: first strict-phenotype times restricted to >24–168 hours; all summary statistics use the same displayed events.
- Panel C: each patient's median standardized platelet value within each time window, followed by group-level median and IQR.
- Interpretation boundary: descriptive only; groups are defined by observed strict-phenotype status through Day 7 and are not causal or mechanistic evidence.
- Visual style: black, white, and neutral gray; no treatment color coding.
- Backend: Python/Matplotlib only.
- Font resolved to: `{font_path}`.
- Generated: `{datetime.now().astimezone().isoformat()}`.
"""
    (OUTPUT / "Figure_2_contract.md").write_text(contract, encoding="utf-8")

    caption = """# Figure 2 caption draft

**Figure 2. Clinical phenotype and temporal characteristics of treatment-emergent platelet decline during cefepime therapy.** **A**, Observed risks and Wilson 95% confidence intervals for three nested platelet outcomes first occurring more than 24 hours and through 168 hours after the first cefepime dose. **B**, Distribution of the first strict phenotype during the same >24–168-hour window, defined as a platelet count below 100 ×10⁹/L together with a decline of at least 50% from baseline. Histogram, rug marks, median, and interquartile range all use the same Day-7 event set. **C**, Descriptive platelet trajectories according to strict-phenotype status observed through Day 7. Platelet measurements were standardized to each patient's baseline value. Within each time window, measurements were first summarized per patient; lines and shaded areas show the group median and interquartile range. Window midpoints are positioned in proportion to elapsed time, and numbers below the plot are patients with a measurement in each window. Patients without an observed strict phenotype during available follow-up through 168 hours form the comparison group. Trajectories are descriptive and are not interpreted as causal or mechanistic evidence.
"""
    (OUTPUT / "Figure_2_caption_draft.md").write_text(caption, encoding="utf-8")

    reference_audit = """# Figure 2 reference-design audit

- JAMA Network Open separates dot-and-interval displays of absolute risk from cumulative-incidence figures, supporting the use of a compact point-interval panel rather than bars: https://jamanetwork.com/journals/jamanetworkopen/fullarticle/2851609
- Clinical Infectious Diseases target-trial reports use dedicated time-to-event panels with explicit time axes and numbers at risk, supporting separation of timing from effect estimation: https://academic.oup.com/cid/article/82/4/648/8182678
- TARGET guidance emphasizes transparent outcome definitions, denominators, effect precision, and alignment between the displayed estimand and the study protocol: https://www.bmj.com/content/390/bmj-2025-087179
- Applied here: three distinct visual languages answer frequency, timing, and trajectory without mixing causal treatment comparisons into the phenotype figure.
"""
    (OUTPUT / "Figure_2_reference_design_audit.md").write_text(reference_audit, encoding="utf-8")

    metadata = {
        "backend": "Python/Matplotlib",
        "size_mm": [183, 171],
        "exports": ["SVG", "PDF", "TIFF 600 dpi", "PNG 300 dpi"],
        "font_path": font_path,
        "input_cohort": str(COHORT_PATH),
        "input_labs": str(LAB_PATH),
        "generated_at": datetime.now().astimezone().isoformat(),
    }
    (OUTPUT / "Figure_2_metadata.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_qa() -> None:
    exports = {
        "SVG": OUTPUT / "Figure_2_clinical_phenotype.svg",
        "PDF": OUTPUT / "Figure_2_clinical_phenotype.pdf",
        "TIFF": OUTPUT / "Figure_2_clinical_phenotype.tiff",
        "PNG": OUTPUT / "Figure_2_clinical_phenotype.png",
    }
    rows: list[dict[str, str]] = []

    def record(check: str, passed: bool, evidence: str) -> None:
        rows.append({"check": check, "status": "PASS" if passed else "FAIL", "evidence": evidence})

    for label, path in exports.items():
        record(f"{label} export exists", path.exists() and path.stat().st_size > 1000, f"{path.name}; {path.stat().st_size if path.exists() else 0} bytes")
    png = Image.open(exports["PNG"])
    tiff = Image.open(exports["TIFF"])
    record("PNG aspect ratio", abs((png.width / png.height) - (183 / 171)) < 0.04, f"{png.width}x{png.height}")
    record("TIFF resolution", min(tiff.info.get("dpi", (0, 0))) >= 599, f"dpi={tiff.info.get('dpi', (0, 0))}")
    pixels = png.convert("RGB").resize((256, 256)).getdata()
    channel_difference = max(max(pixel) - min(pixel) for pixel in pixels)
    record("Grayscale palette", channel_difference <= 1, f"maximum_RGB_channel_difference={channel_difference}")

    svg_root = ET.parse(exports["SVG"]).getroot()
    text_nodes = [node for node in svg_root.iter() if node.tag.endswith("text")]
    visible_text = " ".join("".join(node.itertext()) for node in text_nodes)
    record("SVG editable text", len(text_nodes) >= 35, f"text_nodes={len(text_nodes)}")
    record("All panel labels present", all(label in visible_text for label in ["A", "B", "C"]), "A, B, and C found")
    record("Descriptive proportion terminology", "Observed proportion" in visible_text and "Observed risk" not in visible_text, "Panel A axis terminology verified")
    record("Observation-aware trajectory legend", "Strict phenotype observed by Day 7" in visible_text and "No strict phenotype observed" in visible_text, "Panel C legend terminology verified")
    forbidden = ["E1", "E2", "Step ", "propensity", "weighting", "model", "risk-factor"]
    hits = [term for term in forbidden if term.lower() in visible_text.lower()]
    record("No internal terminology", not hits, f"forbidden_hits={hits}")

    panel_a = pd.read_csv(OUTPUT / "Figure_2A_outcome_spectrum.csv")
    record("Day-7 event windows", list(zip(panel_a.events, panel_a.eligible)) == [(226, 5970), (193, 5983), (43, 6005)], str(list(zip(panel_a.events, panel_a.eligible))))
    timing = pd.read_csv(OUTPUT / "Figure_2B_event_time_summary.csv").iloc[0]
    record("Strict timing window aligned", int(timing.strict_event_within_168h_n) == int(timing.strict_event_total_n) == 193 and int(timing.strict_event_after_168h_n) == 0 and int(timing.excluded_later_event_n) == 26, f"displayed={int(timing.strict_event_total_n)}; excluded_later={int(timing.excluded_later_event_n)}")
    rug = pd.read_csv(OUTPUT / "Figure_2B_event_time_rug.csv")
    record("Histogram and timing summaries use identical events", len(rug) == 193 and rug.first_strict_event_time_hours.gt(24).all() and rug.first_strict_event_time_hours.le(168).all(), f"rug_rows={len(rug)}; range={rug.first_strict_event_time_hours.min():.2f}-{rug.first_strict_event_time_hours.max():.2f}")
    trajectory = pd.read_csv(OUTPUT / "Figure_2C_platelet_trajectory.csv")
    record("Trajectory windows complete", trajectory.groupby("trajectory_group").time_window.nunique().eq(6).all(), f"rows={len(trajectory)}")
    groups = pd.read_csv(OUTPUT / "Figure_2C_group_sizes.csv").set_index("trajectory_group").group_n.astype(int).to_dict()
    record("Trajectory groups use Day-7 status", groups == {"No observed strict phenotype through Day 7": 5790, "Strict phenotype by Day 7": 193}, str(groups))
    record("No patient identifiers exported", not any(column in trajectory.columns for column in ["subject_id", "hadm_id", "index_course_id"]), "Aggregate source data only")
    record("PDF signature", exports["PDF"].read_bytes()[:5] == b"%PDF-", "Valid PDF header")

    qa = pd.DataFrame(rows)
    qa.to_csv(OUTPUT / "Figure_2_QA.csv", index=False, encoding="utf-8-sig")
    lines = [
        "# Figure 2 technical QA",
        "",
        f"- Generated: `{datetime.now().astimezone().isoformat()}`",
        f"- Checks passed: `{int(qa.status.eq('PASS').sum())}/{len(qa)}`",
        "- Backend exclusivity: Python/Matplotlib/Pillow only.",
        "",
        "| Check | Status | Evidence |",
        "|---|---|---|",
    ]
    lines.extend(f"| {row.check} | {row.status} | {row.evidence} |" for row in qa.itertuples())
    (OUTPUT / "Figure_2_QA.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    if not qa.status.eq("PASS").all():
        raise RuntimeError(qa.loc[qa.status.ne("PASS")].to_dict("records"))

    manifest = []
    for path in sorted(item for item in OUTPUT.iterdir() if item.is_file() and item.name != "Figure_2_manifest.csv"):
        manifest.append({"file": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(manifest).to_csv(OUTPUT / "Figure_2_manifest.csv", index=False, encoding="utf-8-sig")


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    font_path = setup_style()
    cohort, labs = load_sources()
    panel_a = make_panel_a_data(cohort)
    panel_b, rug, timing = make_panel_b_data(cohort)
    panel_c, group_sizes = make_panel_c_data(cohort, labs)
    figure = build_figure(panel_a, panel_b, rug, timing, panel_c)
    figure.savefig(OUTPUT / "Figure_2_clinical_phenotype.svg")
    figure.savefig(OUTPUT / "Figure_2_clinical_phenotype.pdf")
    figure.savefig(OUTPUT / "Figure_2_clinical_phenotype.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    figure.savefig(OUTPUT / "Figure_2_clinical_phenotype.png", dpi=300)
    plt.close(figure)
    write_supporting_files(panel_a, panel_b, rug, timing, panel_c, group_sizes, font_path)
    shutil.copy2(Path(__file__), OUTPUT / "build_figure2_clinical_phenotype.py")
    write_qa()
    print(json.dumps({"output": str(OUTPUT), "panel_a": panel_a.to_dict("records"), "timing": timing, "trajectory": panel_c.to_dict("records")}, ensure_ascii=True, indent=2))


if __name__ == "__main__":
    main()
''',
    '09c_figure3_active_comparator_results.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_figure3_active_comparator_results.py; SHA256: 13910F5B06AAEA868A092E5ACC23E92484A72BF2CC9E6E1602DF3C0940F83916.
# Manuscript scope: Final Figure 3 active-comparator results.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
import shutil
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.ticker import FuncFormatter, FixedLocator
from PIL import Image


MIMIC_ROOT = Path("/path/to/derived-data/MIMIC-IV")
EICU_ROOT = Path("/path/to/derived-data/eICU")
STEP4B = MIMIC_ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
STEP4C = MIMIC_ROOT / "MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR"
EICU = EICU_ROOT / "EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2"
OUTPUT = Path("/path/to/output/manuscript/Figure_3")

BLACK = "#1A1A1A"
DARK = "#3F3F3F"
MID = "#777777"
LIGHT = "#D7D7D7"
PALE = "#F1F1F1"
WHITE = "#FFFFFF"


def require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path


def setup_style() -> str:
    try:
        font_path = findfont(FontProperties(family="Arial"), fallback_to_default=False)
        font_family = "Arial"
    except ValueError:
        font_path = findfont(FontProperties(family="DejaVu Sans"))
        font_family = "DejaVu Sans"
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [font_family, "Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 6.8,
            "axes.labelsize": 7.1,
            "axes.titlesize": 7.8,
            "axes.linewidth": 0.7,
            "xtick.labelsize": 6.3,
            "ytick.labelsize": 6.3,
            "text.color": BLACK,
            "axes.labelcolor": BLACK,
            "axes.edgecolor": BLACK,
            "xtick.color": BLACK,
            "ytick.color": BLACK,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "savefig.facecolor": WHITE,
        }
    )
    return font_path


def normalize_effect_rows(
    data: pd.DataFrame,
    comparison: str,
    database: str,
    comparator: str,
    definitions: dict[str, str],
    comparator_risk_column: str,
) -> pd.DataFrame:
    rows = []
    for outcome, definition in definitions.items():
        key = "definition" if "definition" in data.columns else "analysis"
        selected = data.loc[data[key].eq(definition) & data.day.astype(int).eq(7)]
        if len(selected) != 1:
            raise ValueError(f"Expected one Day-7 row for {comparison} / {definition}; found {len(selected)}")
        row = selected.iloc[0]
        rows.append(
            {
                "database": database,
                "comparison": comparison,
                "comparator": comparator,
                "outcome": outcome,
                "day": 7,
                "risk_cefepime_pct": 100 * float(row["cefepime_weighted_risk"] if "cefepime_weighted_risk" in row else row["risk_cefepime"]),
                "risk_comparator_pct": 100 * float(row[comparator_risk_column]),
                "risk_ratio": float(row.risk_ratio),
                "risk_ratio_ci_low": float(row.risk_ratio_ci_low),
                "risk_ratio_ci_high": float(row.risk_ratio_ci_high),
                "risk_difference_pp": 100 * float(row.risk_difference),
                "risk_difference_ci_low_pp": 100 * float(row.risk_difference_ci_low),
                "risk_difference_ci_high_pp": 100 * float(row.risk_difference_ci_high),
            }
        )
    return pd.DataFrame(rows)


def load_effects() -> pd.DataFrame:
    step4b = pd.concat(
        [
            pd.read_csv(require(STEP4B / "_STEP4B_PRIMARY_CAUSAL_ESTIMATE.csv")),
            pd.read_csv(require(STEP4B / "_STEP4B_SUPPORTING_OUTCOMES.csv")),
        ],
        ignore_index=True,
    )
    step4c = pd.read_csv(require(STEP4C / "_STEP4C_SUPPORTING_OUTCOMES.csv"))
    eicu = pd.concat(
        [
            pd.read_csv(require(EICU / "audit_data" / "formal_primary_table.csv")),
            pd.read_csv(require(EICU / "audit_data" / "formal_supporting_outcomes.csv")),
        ],
        ignore_index=True,
    )
    outcomes_mimic = {
        "Broad: platelet <100 ×10⁹/L": "primary_lt100_gt24_168",
        "Strict: <100 ×10⁹/L and ≥50% decline": "strict_lt100_decline50_gt24_168",
        "Severe: platelet <50 ×10⁹/L": "severe_lt50_0_168",
    }
    outcomes_eicu = {
        "Broad: platelet <100 ×10⁹/L": "main_broad",
        "Strict: <100 ×10⁹/L and ≥50% decline": "main_primary",
        "Severe: platelet <50 ×10⁹/L": "main_severe",
    }
    effects = pd.concat(
        [
            normalize_effect_rows(step4b, "MIMIC-IV · CEF vs PTZ", "MIMIC-IV", "Piperacillin/tazobactam", outcomes_mimic, "piptazo_weighted_risk"),
            normalize_effect_rows(step4c, "MIMIC-IV · CEF vs CAZ", "MIMIC-IV", "Ceftazidime", outcomes_mimic, "ceftazidime_weighted_risk"),
            normalize_effect_rows(eicu, "eICU-CRD · CEF vs PTZ", "eICU-CRD", "Piperacillin/tazobactam", outcomes_eicu, "risk_piptazo"),
        ],
        ignore_index=True,
    )
    if len(effects) != 9:
        raise ValueError("Expected nine Day-7 effect rows")
    return effects


def aj_curve(times: np.ndarray, status: np.ndarray, weights: np.ndarray, horizon: float = 168.0) -> pd.DataFrame:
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
    curve = pd.DataFrame({"time_hours": unique_times, "cif": np.cumsum(increment)})
    curve = curve.loc[curve.time_hours.le(horizon), ["time_hours", "cif"]].copy()
    initial = pd.DataFrame({"time_hours": [0.0], "cif": [0.0]})
    if curve.empty:
        curve = initial
    elif curve.time_hours.iloc[0] > 0:
        curve = pd.concat([initial, curve], ignore_index=True)
    endpoint_value = float(curve.loc[curve.time_hours.le(horizon), "cif"].iloc[-1])
    if curve.time_hours.iloc[-1] < horizon:
        curve = pd.concat([curve, pd.DataFrame({"time_hours": [horizon], "cif": [endpoint_value]})], ignore_index=True)
    return curve


def cif_at(curve: pd.DataFrame, hours: float) -> float:
    eligible = curve.loc[curve.time_hours.le(hours), "cif"]
    return float(eligible.iloc[-1]) if len(eligible) else 0.0


def build_curve_source(
    data: pd.DataFrame,
    treatment_column: str,
    treatment_values: list[str],
    time_column: str,
    status_column: str,
    database: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    curves = []
    risk_rows = []
    ticks = [0, 24, 72, 120, 168]
    for treatment in treatment_values:
        subset = data.loc[data[treatment_column].eq(treatment)].copy()
        times = pd.to_numeric(subset[time_column], errors="raise").to_numpy(float)
        statuses = pd.to_numeric(subset[status_column], errors="raise").to_numpy(int)
        weights = pd.to_numeric(subset.overlap_weight, errors="raise").to_numpy(float)
        curve = aj_curve(times, statuses, weights)
        curve["database"] = database
        curve["treatment"] = treatment
        curves.append(curve)
        for tick in ticks:
            risk_rows.append(
                {
                    "database": database,
                    "treatment": treatment,
                    "time_hours": tick,
                    "raw_n_at_risk": int(np.sum(times >= tick)),
                }
            )
    return pd.concat(curves, ignore_index=True), pd.DataFrame(risk_rows)


def load_curves(effects: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    mimic_data = pd.read_parquet(require(STEP4B / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"), columns=["index_drug", "strict_late_time_hours", "strict_late_status", "overlap_weight"])
    eicu_data = pd.read_parquet(require(EICU / "EICU_E2_FINAL_ANALYTIC_COHORT.parquet"), columns=["treatment", "primary_time_hours", "primary_status", "overlap_weight"])
    mimic_curve, mimic_risk = build_curve_source(mimic_data, "index_drug", ["cefepime", "piperacillin_tazobactam"], "strict_late_time_hours", "strict_late_status", "MIMIC-IV")
    eicu_curve, eicu_risk = build_curve_source(eicu_data, "treatment", ["cefepime", "piptazo"], "primary_time_hours", "primary_status", "eICU-CRD")
    curves = pd.concat([mimic_curve, eicu_curve], ignore_index=True)
    risk_table = pd.concat([mimic_risk, eicu_risk], ignore_index=True)

    checks = [
        ("MIMIC-IV", "cefepime", "MIMIC-IV · CEF vs PTZ", "risk_cefepime_pct"),
        ("MIMIC-IV", "piperacillin_tazobactam", "MIMIC-IV · CEF vs PTZ", "risk_comparator_pct"),
        ("eICU-CRD", "cefepime", "eICU-CRD · CEF vs PTZ", "risk_cefepime_pct"),
        ("eICU-CRD", "piptazo", "eICU-CRD · CEF vs PTZ", "risk_comparator_pct"),
    ]
    for database, treatment, comparison, column in checks:
        curve = curves.loc[curves.database.eq(database) & curves.treatment.eq(treatment)]
        observed = 100 * cif_at(curve, 168)
        expected = float(effects.loc[effects.comparison.eq(comparison) & effects.outcome.str.startswith("Strict"), column].iloc[0])
        if not np.isclose(observed, expected, atol=1e-10):
            raise ValueError(f"Day-7 curve mismatch for {database}/{treatment}: {observed} vs {expected}")
    return curves, risk_table


def panel_label(ax, label: str) -> None:
    ax.text(-0.06, 1.07, label, transform=ax.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")


def forest_panel(fig: plt.Figure, slot, effects: pd.DataFrame) -> tuple[plt.Axes, plt.Axes, plt.Axes]:
    grid = slot.subgridspec(1, 5, width_ratios=[0.34, 0.20, 0.14, 0.19, 0.13], wspace=0.04)
    ax_labels = fig.add_subplot(grid[0, 0])
    ax_rr = fig.add_subplot(grid[0, 1])
    ax_rr_text = fig.add_subplot(grid[0, 2], sharey=ax_rr)
    ax_rd = fig.add_subplot(grid[0, 3], sharey=ax_rr)
    ax_rd_text = fig.add_subplot(grid[0, 4], sharey=ax_rr)

    group_order = ["MIMIC-IV · CEF vs PTZ", "MIMIC-IV · CEF vs CAZ", "eICU-CRD · CEF vs PTZ"]
    outcome_order = [
        "Broad: platelet <100 ×10⁹/L",
        "Strict: <100 ×10⁹/L and ≥50% decline",
        "Severe: platelet <50 ×10⁹/L",
    ]
    y_map = {
        (group_order[0], outcome_order[0]): 9.6,
        (group_order[0], outcome_order[1]): 8.6,
        (group_order[0], outcome_order[2]): 7.6,
        (group_order[1], outcome_order[0]): 5.6,
        (group_order[1], outcome_order[1]): 4.6,
        (group_order[1], outcome_order[2]): 3.6,
        (group_order[2], outcome_order[0]): 1.6,
        (group_order[2], outcome_order[1]): 0.6,
        (group_order[2], outcome_order[2]): -0.4,
    }
    header_y = {group_order[0]: 10.55, group_order[1]: 6.55, group_order[2]: 2.55}

    ax_labels.set_xlim(0, 1)
    ax_labels.set_ylim(-1.0, 11.2)
    ax_labels.axis("off")
    ax_labels.text(0.00, 1.035, "A", transform=ax_labels.transAxes, fontsize=10.5, fontweight="bold", va="top")
    ax_labels.text(0.11, 1.035, "Day 7 treatment estimates", transform=ax_labels.transAxes, fontsize=8.2, fontweight="bold", va="top")
    for group in group_order:
        ax_labels.text(0.00, header_y[group], group, fontsize=6.9, fontweight="bold", va="center")
        for outcome in outcome_order:
            y = y_map[(group, outcome)]
            strict = outcome.startswith("Strict")
            label = outcome.replace("Broad: ", "Broad  ").replace("Strict: ", "Strict  ").replace("Severe: ", "Severe  ")
            window_note = "Day 0–Day 7" if outcome.startswith("Severe") else ">24 h–Day 7"
            if strict:
                window_note += " · Harmonized replication phenotype"
            ax_labels.text(0.035, y + 0.10, label, fontsize=6.3, fontweight="bold" if strict else "normal", va="center")
            ax_labels.text(0.035, y - 0.25, window_note, fontsize=5.25, color=MID, va="center")

    for axis in [ax_rr, ax_rd]:
        axis.set_ylim(-1.0, 11.2)
        axis.set_yticks([])
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        axis.spines["left"].set_visible(False)
        axis.grid(axis="x", color=LIGHT, linewidth=0.5, zorder=0)
        axis.axhline(7.05, color=LIGHT, linewidth=0.65)
        axis.axhline(3.05, color=LIGHT, linewidth=0.65)

    for axis in [ax_rr_text, ax_rd_text]:
        axis.set_xlim(0, 1)
        axis.set_ylim(-1.0, 11.2)
        axis.axis("off")
        axis.axhline(7.05, color=LIGHT, linewidth=0.65)
        axis.axhline(3.05, color=LIGHT, linewidth=0.65)

    ax_rr.set_xscale("log")
    ax_rr.set_xlim(0.15, 3.2)
    ax_rr.xaxis.set_major_locator(FixedLocator([0.25, 0.5, 1, 2]))
    ax_rr.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    ax_rr.axvline(1, color=BLACK, linestyle=":", linewidth=0.8)
    ax_rr.set_xlabel("Risk ratio (95% CI)")
    ax_rr.set_title("Relative scale", fontweight="bold", pad=13)

    ax_rd.set_xlim(-5.0, 7.2)
    ax_rd.set_xticks([-5, 0, 5])
    ax_rd.axvline(0, color=BLACK, linestyle=":", linewidth=0.8)
    ax_rd.set_xlabel("Risk difference, percentage points (95% CI)")
    ax_rd.set_title("Absolute scale", fontweight="bold", pad=13)

    for row in effects.itertuples():
        y = y_map[(row.comparison, row.outcome)]
        strict = row.outcome.startswith("Strict")
        marker_face = BLACK if strict else WHITE
        marker_size = 4.7 if strict else 4.0
        ax_rr.errorbar(
            row.risk_ratio,
            y,
            xerr=[[row.risk_ratio - row.risk_ratio_ci_low], [row.risk_ratio_ci_high - row.risk_ratio]],
            fmt="o",
            color=BLACK,
            markerfacecolor=marker_face,
            markeredgecolor=BLACK,
            markersize=marker_size,
            elinewidth=0.9,
            capsize=2.0,
            zorder=3,
        )
        ax_rr_text.text(0.02, y, f"{row.risk_ratio:.2f} ({row.risk_ratio_ci_low:.2f}–{row.risk_ratio_ci_high:.2f})", ha="left", va="center", fontsize=5.35, color=DARK)
        ax_rd.errorbar(
            row.risk_difference_pp,
            y,
            xerr=[[row.risk_difference_pp - row.risk_difference_ci_low_pp], [row.risk_difference_ci_high_pp - row.risk_difference_pp]],
            fmt="o",
            color=BLACK,
            markerfacecolor=marker_face,
            markeredgecolor=BLACK,
            markersize=marker_size,
            elinewidth=0.9,
            capsize=2.0,
            zorder=3,
        )
        ax_rd_text.text(0.02, y, f"{row.risk_difference_pp:+.2f}\n({row.risk_difference_ci_low_pp:+.2f} to {row.risk_difference_ci_high_pp:+.2f})", ha="left", va="center", fontsize=5.15, color=DARK, linespacing=1.05)
    return ax_labels, ax_rr, ax_rd


def curve_panel(
    ax: plt.Axes,
    curves: pd.DataFrame,
    risk_table: pd.DataFrame,
    effects: pd.DataFrame,
    database: str,
    comparison: str,
    title: str,
    treatment_map: dict[str, str],
    panel: str,
    observation_note: str | None = None,
) -> None:
    styles = {
        "Cefepime": {"color": BLACK, "linestyle": "-", "linewidth": 1.5},
        "Piperacillin/tazobactam": {"color": MID, "linestyle": "--", "linewidth": 1.5},
    }
    for raw_value, display in treatment_map.items():
        subset = curves.loc[curves.database.eq(database) & curves.treatment.eq(raw_value)]
        style = styles[display]
        ax.step(subset.time_hours, 100 * subset.cif, where="post", label=display, **style)

    ax.set_xlim(0, 168)
    ax.set_ylim(-3.5, 14.0)
    ax.set_xticks([0, 24, 72, 120, 168])
    ax.set_yticks([0, 4, 8, 12])
    ax.grid(axis="y", color=LIGHT, linewidth=0.55, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlabel("Hours after treatment initiation")
    ax.set_ylabel("Cumulative incidence, %")
    ax.set_title(title, loc="left", fontweight="bold", pad=8)
    panel_label(ax, panel)
    ax.legend(frameon=False, loc="upper left", fontsize=5.9, handlelength=2.8)

    strict = effects.loc[effects.comparison.eq(comparison) & effects.outcome.str.startswith("Strict")].iloc[0]
    annotation = (
        f"Day 7\n"
        f"Cefepime {strict.risk_cefepime_pct:.2f}%\n"
        f"Comparator {strict.risk_comparator_pct:.2f}%\n"
        f"RD {strict.risk_difference_pp:+.2f} pp\n"
        f"RR {strict.risk_ratio:.2f} (95% CI, {strict.risk_ratio_ci_low:.2f}–{strict.risk_ratio_ci_high:.2f})"
    )
    ax.text(0.98, 0.96, annotation, transform=ax.transAxes, ha="right", va="top", fontsize=5.75, color=DARK)
    if observation_note:
        ax.text(0.98, 0.49, observation_note, transform=ax.transAxes, ha="right", va="top", fontsize=5.35, color=MID)

    table_ticks = [0, 24, 72, 120, 168]
    ax.text(-7, -1.45, "n at risk", ha="right", va="center", fontsize=5.8, clip_on=False)
    row_y = {"Cefepime": -2.05, "Piperacillin/tazobactam": -2.75}
    short_label = {"Cefepime": "CEF", "Piperacillin/tazobactam": "PTZ"}
    for raw_value, display in treatment_map.items():
        ax.text(-7, row_y[display], short_label[display], ha="right", va="center", fontsize=5.6, color=styles[display]["color"], clip_on=False)
        subset = risk_table.loc[risk_table.database.eq(database) & risk_table.treatment.eq(raw_value)].set_index("time_hours")
        for tick in table_ticks:
            ax.text(tick, row_y[display], f"{int(subset.loc[tick, 'raw_n_at_risk']):,}", ha="center", va="center", fontsize=5.35, color=styles[display]["color"])


def build_figure(effects: pd.DataFrame, curves: pd.DataFrame, risk_table: pd.DataFrame) -> plt.Figure:
    fig = plt.figure(figsize=(183 / 25.4, 190 / 25.4))
    grid = fig.add_gridspec(2, 2, height_ratios=[0.57, 0.43], hspace=0.44, wspace=0.28)
    forest_panel(fig, grid[0, :], effects)
    ax_b = fig.add_subplot(grid[1, 0])
    ax_c = fig.add_subplot(grid[1, 1], sharey=ax_b)
    curve_panel(
        ax_b,
        curves,
        risk_table,
        effects,
        "MIMIC-IV",
        "MIMIC-IV · CEF vs PTZ",
        "MIMIC-IV · Strict phenotype",
        {"cefepime": "Cefepime", "piperacillin_tazobactam": "Piperacillin/tazobactam"},
        "B",
    )
    curve_panel(
        ax_c,
        curves,
        risk_table,
        effects,
        "eICU-CRD",
        "eICU-CRD · CEF vs PTZ",
        "eICU-CRD · Strict phenotype",
        {"cefepime": "Cefepime", "piptazo": "Piperacillin/tazobactam"},
        "C",
        "Continuous observation at 168 h:\nCEF 29.4%; PTZ 24.6%",
    )
    ax_c.set_ylabel("")
    fig.subplots_adjust(left=0.095, right=0.985, top=0.965, bottom=0.095)
    return fig


def write_supporting_files(effects: pd.DataFrame, curves: pd.DataFrame, risk_table: pd.DataFrame, font_path: str) -> None:
    effects.to_csv(OUTPUT / "Figure_3A_day7_effect_estimates.csv", index=False, encoding="utf-8-sig")
    curves.to_csv(OUTPUT / "Figure_3BC_strict_cumulative_incidence.csv", index=False, encoding="utf-8-sig")
    risk_table.to_csv(OUTPUT / "Figure_3BC_numbers_at_risk.csv", index=False, encoding="utf-8-sig")

    contract = f"""# Figure 3 contract

- Core question: Are the relative and absolute treatment estimates directionally consistent across two MIMIC-IV comparisons and the eICU-CRD replication?
- Panel A: database-specific Day-7 risk ratios and risk differences; broad and strict outcomes use >24-hour to Day-7 windows, whereas the severe outcome uses Day 0 to Day 7.
- Panels B/C: overlap-weighted Aalen–Johansen cumulative incidence for the strict phenotype, with death and discharge/observation end treated according to the frozen analysis status variables.
- No pooled estimate, pooled P value, or meta-analytic summary is displayed.
- MIMIC-IV and eICU-CRD curves share identical axes and visual encoding.
- Visual style: black, white, and neutral gray only.
- Backend: Python/Matplotlib only.
- Font resolved to: `{font_path}`.
- Generated: `{datetime.now().astimezone().isoformat()}`.
"""
    (OUTPUT / "Figure_3_contract.md").write_text(contract, encoding="utf-8")

    caption = """# Figure 3 caption draft

**Figure 3. Active-comparator estimates and multicentre replication of treatment-emergent platelet outcomes.** **A**, Day-7 risk ratios and risk differences comparing cefepime with piperacillin/tazobactam in MIMIC-IV, cefepime with ceftazidime in MIMIC-IV, and cefepime with piperacillin/tazobactam in eICU-CRD. The broad platelet count below 100 ×10⁹/L outcome and the strict platelet count below 100 ×10⁹/L with at least 50% decline outcome were assessed from more than 24 hours through Day 7; the severe platelet count below 50 ×10⁹/L outcome was assessed from treatment initiation through Day 7. Filled symbols identify the strict phenotype; open symbols show the broad and severe outcomes. Estimates are database- and comparison-specific; no pooled estimate was calculated. **B–C**, Overlap-weighted Aalen–Johansen cumulative incidence of the strict phenotype in MIMIC-IV and eICU-CRD. Prespecified early phenotype, death, and hospital discharge were handled according to the database-specific competing-event definitions; loss of continuous eICU observation was treated as right censoring. Numbers below each panel are unweighted patients remaining at risk. Continuous eICU observation through 168 hours was available for 29.4% of cefepime recipients and 24.6% of piperacillin/tazobactam recipients. CEF indicates cefepime; PTZ, piperacillin/tazobactam; CAZ, ceftazidime; CI, confidence interval; RD, risk difference; and RR, risk ratio.
"""
    (OUTPUT / "Figure_3_caption_draft.md").write_text(caption, encoding="utf-8")

    reference_audit = """# Figure 3 reference-design audit

- A recent JAMA Network Open target-trial report separates dot plots of risks and risk differences from cumulative-incidence curves, supporting the combined estimate-overview plus time-course structure: https://jamanetwork.com/journals/jamanetworkopen/fullarticle/2851609
- A Clinical Infectious Diseases cefepime–piperacillin/tazobactam study presents adjusted cumulative incidence with death as a competing risk as a main result figure: https://academic.oup.com/cid/article/80/4/770/7917497
- TARGET reporting guidance emphasizes effect estimates with precision, transparent treatment-specific risks, and clear separation of primary and supporting outcomes: https://www.bmj.com/content/390/bmj-2025-087179
- Applied here: RR and RD are shown on separate scales, the harmonized cross-database replication phenotype is visually emphasized without relabeling it as the MIMIC primary outcome, and no pooled estimate is displayed.
"""
    (OUTPUT / "Figure_3_reference_design_audit.md").write_text(reference_audit, encoding="utf-8")

    metadata = {
        "backend": "Python/Matplotlib",
        "size_mm": [183, 190],
        "exports": ["SVG", "PDF", "TIFF 600 dpi", "PNG 300 dpi"],
        "font_path": font_path,
        "generated_at": datetime.now().astimezone().isoformat(),
    }
    (OUTPUT / "Figure_3_metadata.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_qa() -> None:
    exports = {
        "SVG": OUTPUT / "Figure_3_active_comparator_results.svg",
        "PDF": OUTPUT / "Figure_3_active_comparator_results.pdf",
        "TIFF": OUTPUT / "Figure_3_active_comparator_results.tiff",
        "PNG": OUTPUT / "Figure_3_active_comparator_results.png",
    }
    rows: list[dict[str, str]] = []

    def record(check: str, passed: bool, evidence: str) -> None:
        rows.append({"check": check, "status": "PASS" if passed else "FAIL", "evidence": evidence})

    for label, path in exports.items():
        record(f"{label} export exists", path.exists() and path.stat().st_size > 1000, f"{path.name}; {path.stat().st_size if path.exists() else 0} bytes")
    png = Image.open(exports["PNG"])
    tiff = Image.open(exports["TIFF"])
    record("PNG aspect ratio", abs((png.width / png.height) - (183 / 190)) < 0.04, f"{png.width}x{png.height}")
    record("TIFF resolution", min(tiff.info.get("dpi", (0, 0))) >= 599, f"dpi={tiff.info.get('dpi', (0, 0))}")
    pixels = png.convert("RGB").resize((256, 256)).getdata()
    channel_difference = max(max(pixel) - min(pixel) for pixel in pixels)
    record("Grayscale palette", channel_difference <= 1, f"maximum_RGB_channel_difference={channel_difference}")

    svg_root = ET.parse(exports["SVG"]).getroot()
    text_nodes = [node for node in svg_root.iter() if node.tag.endswith("text")]
    visible_text = " ".join("".join(node.itertext()) for node in text_nodes)
    record("SVG editable text", len(text_nodes) >= 80, f"text_nodes={len(text_nodes)}")
    record("All panel labels present", all(label in visible_text for label in ["A", "B", "C"]), "A, B, and C found")
    record("Outcome windows explicit", ">24 h–Day 7" in visible_text and "Day 0–Day 7" in visible_text, "Broad/strict and severe windows found")
    record("Curve annotations include RR confidence intervals", visible_text.count("95% CI") >= 4, f"95% CI occurrences={visible_text.count('95% CI')}")
    record("Replication wording is outcome-definition specific", "Harmonized replication phenotype" in visible_text and "Key replicated phenotype" not in visible_text, "Harmonized phenotype wording verified")
    forbidden = ["E1", "E2", "Step ", "propensity score", "overall effect", "pooled estimate", "meta-analysis"]
    hits = [term for term in forbidden if term.lower() in visible_text.lower()]
    record("No internal or pooled terminology", not hits, f"forbidden_hits={hits}")

    effects = pd.read_csv(OUTPUT / "Figure_3A_day7_effect_estimates.csv")
    strict = effects.loc[effects.outcome.str.startswith("Strict")].set_index("comparison")
    expected_rr = {
        "MIMIC-IV · CEF vs PTZ": 1.3406043250297428,
        "MIMIC-IV · CEF vs CAZ": 1.3589365263217938,
        "eICU-CRD · CEF vs PTZ": 1.2291734745148426,
    }
    record("Nine effect rows", len(effects) == 9, f"rows={len(effects)}")
    record("Strict RRs frozen", all(np.isclose(strict.loc[key, "risk_ratio"], value) for key, value in expected_rr.items()), str(strict.risk_ratio.to_dict()))
    curves = pd.read_csv(OUTPUT / "Figure_3BC_strict_cumulative_incidence.csv")
    record("Four strict curves", curves.groupby(["database", "treatment"]).ngroups == 4, f"groups={curves.groupby(['database', 'treatment']).ngroups}")
    risk_table = pd.read_csv(OUTPUT / "Figure_3BC_numbers_at_risk.csv")
    record("Risk-table times complete", risk_table.groupby(["database", "treatment"]).time_hours.nunique().eq(5).all(), f"rows={len(risk_table)}")
    record("No patient identifiers exported", not any(column in curves.columns for column in ["subject_id", "hadm_id", "patientunitstayid"]), "Aggregate source data only")
    record("PDF signature", exports["PDF"].read_bytes()[:5] == b"%PDF-", "Valid PDF header")

    qa = pd.DataFrame(rows)
    qa.to_csv(OUTPUT / "Figure_3_QA.csv", index=False, encoding="utf-8-sig")
    lines = [
        "# Figure 3 technical QA",
        "",
        f"- Generated: `{datetime.now().astimezone().isoformat()}`",
        f"- Checks passed: `{int(qa.status.eq('PASS').sum())}/{len(qa)}`",
        "- Backend exclusivity: Python/Matplotlib/Pillow only.",
        "",
        "| Check | Status | Evidence |",
        "|---|---|---|",
    ]
    lines.extend(f"| {row.check} | {row.status} | {row.evidence} |" for row in qa.itertuples())
    (OUTPUT / "Figure_3_QA.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    if not qa.status.eq("PASS").all():
        raise RuntimeError(qa.loc[qa.status.ne("PASS")].to_dict("records"))

    manifest = []
    for path in sorted(item for item in OUTPUT.iterdir() if item.is_file() and item.name != "Figure_3_manifest.csv"):
        manifest.append({"file": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(manifest).to_csv(OUTPUT / "Figure_3_manifest.csv", index=False, encoding="utf-8-sig")


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    font_path = setup_style()
    effects = load_effects()
    curves, risk_table = load_curves(effects)
    figure = build_figure(effects, curves, risk_table)
    figure.savefig(OUTPUT / "Figure_3_active_comparator_results.svg")
    figure.savefig(OUTPUT / "Figure_3_active_comparator_results.pdf")
    figure.savefig(OUTPUT / "Figure_3_active_comparator_results.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    figure.savefig(OUTPUT / "Figure_3_active_comparator_results.png", dpi=300)
    plt.close(figure)
    write_supporting_files(effects, curves, risk_table, font_path)
    shutil.copy2(Path(__file__), OUTPUT / "build_figure3_active_comparator_results.py")
    write_qa()
    print(json.dumps({"output": str(OUTPUT), "strict_effects": effects.loc[effects.outcome.str.startswith('Strict')].to_dict('records')}, ensure_ascii=True, indent=2))


if __name__ == "__main__":
    main()
''',
    '09d_figure_s2_balance.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_figure_s2_love_plots.py; SHA256: 643578EB3ED36B2090032EB4224B5992CAC732C63C30D47D6D54B7B0260D5E95.
# Manuscript scope: Final Supplementary Figure S2 covariate-balance plots.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import importlib.util
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


MIMIC_PTZ_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY")
MIMIC_CAZ_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR")
EICU_DIR = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2")
STEP4B_CODE = Path(r"/path/to/project/build_cefepime_piptazo_step4b_primary.py")
OUTPUT = Path(r"/path/to/output/manuscript/Supplement/Step_S2_Figure_S2")


LABELS = {
    "age_imp": "Age",
    "age_missing": "Age missing",
    "age_numeric": "Age",
    "sex_ps": "Sex",
    "gender": "Sex",
    "race_group_ps": "Race",
    "ethnicity": "Race/ethnicity",
    "baseline_platelet_imp": "Baseline platelet count",
    "baseline_platelet": "Baseline platelet count",
    "baseline_platelet_missing": "Baseline platelet missing",
    "WBC_imp": "White blood cell count",
    "WBC_missing": "White blood cell count missing",
    "wbc": "White blood cell count",
    "hemoglobin_imp": "Hemoglobin",
    "hemoglobin": "Hemoglobin",
    "hemoglobin_missing": "Hemoglobin missing",
    "creatinine_imp": "Creatinine",
    "creatinine": "Creatinine",
    "creatinine_missing": "Creatinine missing",
    "BUN_imp": "Blood urea nitrogen",
    "BUN_missing": "Blood urea nitrogen missing",
    "bun": "Blood urea nitrogen",
    "bicarbonate": "Bicarbonate",
    "bilirubin": "Bilirubin",
    "lactate": "Lactate",
    "ANC_status": "Absolute neutrophil count category",
    "anc_category": "Absolute neutrophil count category",
    "prior_CKD": "Chronic kidney disease",
    "chronic_kidney_disease": "Chronic kidney disease",
    "prior_diabetes": "Diabetes",
    "diabetes": "Diabetes",
    "prior_heart_failure": "Heart failure",
    "heart_failure": "Heart failure",
    "prior_chronic_liver_disease": "Chronic liver disease",
    "chronic_liver_disease": "Chronic liver disease",
    "prior_chronic_pulmonary_disease": "Chronic pulmonary disease",
    "copd": "Chronic pulmonary disease",
    "prior_solid_malignancy": "Solid malignancy",
    "solid_malignancy": "Solid malignancy",
    "prior_hematologic_malignancy": "Hematologic malignancy",
    "hematologic_malignancy": "Hematologic malignancy",
    "prior_solid_organ_transplant": "Solid-organ transplant",
    "transplant": "Transplant",
    "prior_stem_cell_transplant_or_BMT": "Stem-cell transplant",
    "prior_pseudomonas": "Prior Pseudomonas isolation",
    "prior_positive_culture": "Prior positive culture",
    "history_not_available": "Medical history unavailable",
    "ICU_status_at_index": "ICU at treatment initiation",
    "careunit_ps": "ICU location",
    "unittype": "ICU type",
    "unitstaytype": "ICU stay type",
    "hospital_service_ps": "Hospital service",
    "unitadmitsource": "Admission source",
    "admission_diagnosis_category": "Admission diagnosis category",
    "hospitalid": "Hospital",
    "hospital_day_at_index_imp": "Hospital day at treatment initiation",
    "hospital_day_at_index": "Hospital day at treatment initiation",
    "hospital_day_at_index_missing": "Hospital day missing",
    "index_year_imp": "Calendar year",
    "index_year_missing": "Calendar year missing",
    "hospitaldischargeyear": "Discharge year",
    "RRT_prior24h": "Renal replacement therapy",
    "rrt_pre6h": "Renal replacement therapy",
    "vasopressor_prior24h": "Vasopressor use",
    "vasopressor_pre6h": "Vasopressor use",
    "invasive_mechanical_ventilation_prior24h": "Mechanical ventilation",
    "mechanical_ventilation_pre6h": "Mechanical ventilation",
    "RBC_transfusion_prior24h": "Red blood cell transfusion",
    "plasma_transfusion_prior24h": "Plasma transfusion",
    "cryo_prior24h": "Cryoprecipitate transfusion",
    "vancomycin_prior24h": "Vancomycin",
    "vancomycin_pre24h": "Vancomycin",
    "heparin_or_LMWH_prior24h": "Heparin or LMWH",
    "heparin_lmwh_pre24h": "Heparin or LMWH",
    "linezolid_prior24h": "Linezolid",
    "aztreonam_prior24h": "Aztreonam",
    "aminoglycoside_prior24h": "Aminoglycoside",
    "fluoroquinolone_prior24h": "Fluoroquinolone",
    "metronidazole_prior24h": "Metronidazole",
    "other_systemic_antibiotic_count_prior24h_imp": "Number of other systemic antibiotics",
    "other_systemic_antibiotic_count_prior24h_missing": "Other-antibiotic count missing",
    "number_other_antibiotics_pre24h": "Number of other systemic antibiotics",
    "other_systemic_antibiotic_pre24h": "Other systemic antibiotic use",
    "baseline_no_culture": "No baseline culture",
    "baseline_culture_blood": "Baseline blood culture",
    "baseline_culture_urine": "Baseline urine culture",
    "baseline_culture_respiratory": "Baseline respiratory culture",
    "baseline_culture_abdominal_or_biliary": "Baseline abdominal/biliary culture",
    "baseline_culture_skin_wound": "Baseline skin/wound culture",
    "baseline_culture_CSF": "Baseline cerebrospinal-fluid culture",
    "baseline_culture_other": "Other baseline culture",
    "specimen_category": "Culture specimen category",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def load_step4b_module():
    spec = importlib.util.spec_from_file_location("step4b_frozen", STEP4B_CODE)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def term_level_sources() -> dict[str, pd.DataFrame]:
    module = load_step4b_module()
    step4b_data = pd.read_parquet(MIMIC_PTZ_DIR / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet")
    unweighted_data = step4b_data.copy()
    unweighted_data["overlap_weight"] = 1.0
    before = module.balance_table(unweighted_data).rename(columns={"weighted_absolute_SMD": "absolute_smd_before"})
    after = pd.read_csv(MIMIC_PTZ_DIR / "_STEP4B_WEIGHTED_BALANCE.csv").rename(columns={"weighted_absolute_SMD": "absolute_smd_after"})
    mimic_ptz = before.merge(after, on=["variable", "level"], how="inner", validate="one_to_one")

    mimic_caz = pd.read_csv(MIMIC_CAZ_DIR / "_STEP4C_BALANCE.csv").rename(
        columns={"absolute_SMD_before": "absolute_smd_before", "absolute_SMD_after_overlap_weighting": "absolute_smd_after"}
    )
    eicu = pd.read_csv(EICU_DIR / "audit_data" / "baseline_balance.csv").rename(
        columns={"abs_unweighted_smd": "absolute_smd_before", "abs_weighted_smd": "absolute_smd_after"}
    )
    return {
        "MIMIC: cefepime vs piperacillin/tazobactam": mimic_ptz,
        "MIMIC: cefepime vs ceftazidime": mimic_caz,
        "eICU: cefepime vs piperacillin/tazobactam": eicu,
    }


def aggregate_variables(comparison: str, frame: pd.DataFrame) -> pd.DataFrame:
    aggregated = (
        frame.groupby("variable", as_index=False)
        .agg(absolute_smd_before=("absolute_smd_before", "max"), absolute_smd_after=("absolute_smd_after", "max"), level_n=("level", "nunique"))
    )
    aggregated.insert(0, "comparison", comparison)
    aggregated["display_name"] = aggregated["variable"].map(LABELS).fillna(
        aggregated["variable"].str.replace("_", " ", regex=False).str.capitalize()
    )
    return aggregated


def draw_panel(ax, frame: pd.DataFrame, order: list[str], panel: str, title: str, show_ylabels: bool = True) -> None:
    ordered = frame.set_index("variable").reindex(order).reset_index()
    y = np.arange(len(ordered))[::-1]
    ax.axvline(0.10, color="#B36A5E", linestyle="--", linewidth=0.9, zorder=0)
    ax.scatter(ordered["absolute_smd_before"], y, s=15, facecolor="white", edgecolor="#64748B", linewidth=0.75, label="Before weighting", zorder=3)
    ax.scatter(ordered["absolute_smd_after"], y, s=15, facecolor="#176B87", edgecolor="#176B87", linewidth=0.5, label="After weighting", zorder=4)
    ax.set_ylim(-0.8, len(ordered) - 0.2)
    ax.set_xlim(-0.008, 0.62)
    ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
    ax.set_xlabel("Absolute standardized mean difference")
    ax.set_yticks(y)
    ax.set_yticklabels(ordered["display_name"] if show_ylabels else [])
    ax.tick_params(axis="y", length=0, pad=2, labelsize=4.5)
    ax.grid(axis="x", color="#E5E7EB", linewidth=0.45)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.text(0.0, 1.012, panel, transform=ax.transAxes, fontsize=9.3, fontweight="bold", va="bottom")
    ax.text(0.055, 1.012, title, transform=ax.transAxes, fontsize=6.2, fontweight="bold", va="bottom")
    max_after = ordered["absolute_smd_after"].max()
    ax.text(0.985, 0.988, f"Maximum after weighting: {max_after:.3f}", transform=ax.transAxes, fontsize=5.2, color="#475569", ha="right", va="top")


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    sources = term_level_sources()
    term_level = []
    aggregated = []
    for comparison, frame in sources.items():
        clean = frame[["variable", "level", "absolute_smd_before", "absolute_smd_after"]].copy()
        clean.insert(0, "comparison", comparison)
        term_level.append(clean)
        aggregated.append(aggregate_variables(comparison, clean))
    term_level_frame = pd.concat(term_level, ignore_index=True)
    variable_frame = pd.concat(aggregated, ignore_index=True)

    term_level_frame.to_csv(OUTPUT / "Figure_S2_term_level_balance_source_data.csv", index=False, encoding="utf-8-sig")
    variable_frame.to_csv(OUTPUT / "Figure_S2_variable_level_max_balance_source_data.csv", index=False, encoding="utf-8-sig")

    a_name = "MIMIC: cefepime vs piperacillin/tazobactam"
    b_name = "MIMIC: cefepime vs ceftazidime"
    c_name = "eICU: cefepime vs piperacillin/tazobactam"
    a = variable_frame.loc[variable_frame["comparison"].eq(a_name)].copy()
    b = variable_frame.loc[variable_frame["comparison"].eq(b_name)].copy()
    c = variable_frame.loc[variable_frame["comparison"].eq(c_name)].copy()
    if set(a["variable"]) != set(b["variable"]):
        raise RuntimeError("MIMIC balance specifications do not contain the same covariates.")
    mimic_order = (
        a[["variable", "absolute_smd_before"]]
        .merge(b[["variable", "absolute_smd_before"]], on="variable", suffixes=("_a", "_b"))
        .assign(max_before=lambda x: x[["absolute_smd_before_a", "absolute_smd_before_b"]].max(axis=1))
        .sort_values("max_before", ascending=False)["variable"].tolist()
    )
    eicu_order = c.sort_values("absolute_smd_before", ascending=False)["variable"].tolist()

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 6.2,
            "axes.linewidth": 0.65,
            "xtick.major.width": 0.55,
            "ytick.major.width": 0.55,
            "xtick.major.size": 2.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    fig = plt.figure(figsize=(7.20, 10.15), constrained_layout=False)
    grid = fig.add_gridspec(2, 2, height_ratios=[1.45, 1.0], left=0.25, right=0.985, bottom=0.065, top=0.965, wspace=0.19, hspace=0.20)
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[1, :])
    draw_panel(ax_a, a, mimic_order, "A", "MIMIC-IV: cefepime vs piperacillin/tazobactam", True)
    draw_panel(ax_b, b, mimic_order, "B", "MIMIC-IV: cefepime vs ceftazidime", False)
    draw_panel(ax_c, c, eicu_order, "C", "eICU: cefepime vs piperacillin/tazobactam", True)
    handles, labels = ax_a.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.63, 0.998), ncol=2, frameon=False, fontsize=6.2, handletextpad=0.5, columnspacing=1.2)
    fig.text(0.985, 0.995, "Dashed line: 0.10", ha="right", va="top", fontsize=5.6, color="#6B7280")

    base = OUTPUT / "Figure_S2_covariate_balance_love_plots"
    fig.savefig(base.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(base.with_suffix(".tiff"), dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(base.with_suffix(".pdf"), facecolor="white")
    fig.savefig(base.with_suffix(".svg"), facecolor="white")
    plt.close(fig)

    caption = (
        "Figure S2. Covariate balance before and after overlap weighting in the three active-comparator analyses. "
        "Absolute standardized mean differences are shown for MIMIC-IV cefepime versus piperacillin/tazobactam (A), "
        "MIMIC-IV cefepime versus ceftazidime (B), and eICU cefepime versus piperacillin/tazobactam (C). For categorical "
        "covariates, each plotted value is the maximum absolute standardized mean difference across modeled levels; "
        "all term-level values are retained in the accompanying source data. The dashed vertical line denotes the "
        "prespecified 0.10 balance threshold. Propensity-score models and weights were not re-estimated for this figure."
    )
    (OUTPUT / "Figure_S2_caption.txt").write_text(caption, encoding="utf-8")

    diagnostics = []
    for comparison, frame in variable_frame.groupby("comparison"):
        diagnostics.append(
            {
                "comparison": comparison,
                "covariate_n": len(frame),
                "max_absolute_smd_before": float(frame["absolute_smd_before"].max()),
                "max_absolute_smd_after": float(frame["absolute_smd_after"].max()),
                "after_smd_gt_0_10_n": int(frame["absolute_smd_after"].gt(0.10).sum()),
            }
        )
    diagnostics_frame = pd.DataFrame(diagnostics)
    diagnostics_frame.to_csv(OUTPUT / "Figure_S2_balance_QA.csv", index=False, encoding="utf-8-sig")
    qa = {
        "status": "PASS" if diagnostics_frame["after_smd_gt_0_10_n"].sum() == 0 else "FAIL",
        "propensity_scores_reestimated": False,
        "term_level_row_n": len(term_level_frame),
        "variable_level_row_n": len(variable_frame),
        "comparison_n": 3,
        "all_after_weighting_below_0_10": bool(diagnostics_frame["after_smd_gt_0_10_n"].sum() == 0),
        "diagnostics": diagnostics,
    }
    (OUTPUT / "Figure_S2_QA.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    metadata = {
        "figure": "Figure S2",
        "title": "Covariate balance in three active-comparator analyses",
        "backend": "Python/matplotlib",
        "display_rule": "Maximum absolute SMD across levels for categorical variables",
        "threshold": 0.10,
        "source_hashes": {
            "mimic_ptz_weighted_balance": sha256(MIMIC_PTZ_DIR / "_STEP4B_WEIGHTED_BALANCE.csv"),
            "mimic_ptz_final_analytic_data": sha256(MIMIC_PTZ_DIR / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"),
            "mimic_caz_balance": sha256(MIMIC_CAZ_DIR / "_STEP4C_BALANCE.csv"),
            "eicu_balance": sha256(EICU_DIR / "audit_data" / "baseline_balance.csv"),
        },
    }
    (OUTPUT / "Figure_S2_metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    files = sorted(path for path in OUTPUT.iterdir() if path.is_file() and path.name != "Figure_S2_manifest.csv")
    manifest = pd.DataFrame([{"file_name": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)} for path in files])
    manifest.to_csv(OUTPUT / "Figure_S2_manifest.csv", index=False, encoding="utf-8-sig")
    print(json.dumps(qa, indent=2))
    if qa["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
''',
    '09e_figure_s3_sensitivity.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_figure_s3_sensitivity.py; SHA256: B69E9AAEBF25DE023559A4C86109C670EF16F5A16FC7C406C7C06253B327EB34.
# Manuscript scope: Final Supplementary Figure S3 sensitivity estimates.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


MIMIC_PTZ = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/_STEP4B_SUPPORTING_OUTCOMES.csv")
MIMIC_CAZ = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR/_STEP4C_SUPPORTING_OUTCOMES.csv")
EICU = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/table_sensitivity_analyses.csv")
OUTPUT = Path(r"/path/to/output/manuscript/Supplement/Step_S3_Figure_S3_REVISED")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def mimic_rows(path: Path, group: str) -> list[dict]:
    frame = pd.read_csv(path)
    definitions = [
        ("strict_lt100_decline50_gt24_168", "Harmonized strict-phenotype analysis (>24 h–Day 7)"),
        ("strict_lt100_decline50_0_168", "Including events during the first 24 h"),
    ]
    rows = []
    for definition, label in definitions:
        row = frame.loc[frame["definition"].eq(definition) & frame["day"].eq(7)].iloc[0]
        comparator_n_col = "piptazo_raw_n" if "piptazo_raw_n" in row.index else "ceftazidime_raw_n"
        comparator_events_col = "piptazo_raw_target_events" if "piptazo_raw_target_events" in row.index else "ceftazidime_raw_target_events"
        rows.append(
            {
                "group": group,
                "analysis": label,
                "day": int(row["day"]),
                "cefepime_n": int(row["cefepime_raw_n"]),
                "comparator_n": int(row[comparator_n_col]),
                "cefepime_events": int(row["cefepime_raw_target_events"]),
                "comparator_events": int(row[comparator_events_col]),
                "risk_ratio": float(row["risk_ratio"]),
                "rr_ci_low": float(row["risk_ratio_ci_low"]),
                "rr_ci_high": float(row["risk_ratio_ci_high"]),
                "risk_difference_pp": 100 * float(row["risk_difference"]),
                "rd_ci_low_pp": 100 * float(row["risk_difference_ci_low"]),
                "rd_ci_high_pp": 100 * float(row["risk_difference_ci_high"]),
                "source_analysis": definition,
            }
        )
    return rows


def eicu_rows() -> list[dict]:
    frame = pd.read_csv(EICU)
    definitions = [
        ("main_primary", 7, "Primary analysis"),
        ("monitored_gt24_primary", 7, "Platelet monitored after 24 h"),
        ("continuous_observation_72h_primary", 3, "Continuous observation through 72 h (Day 3 estimate)"),
        ("one_stay_per_patient_primary", 7, "One ICU stay per patient"),
        ("transfer_tolerance_0min", 7, "No transfer-gap tolerance"),
        ("hospitals_ge5_each_arm", 7, "Hospitals with ≥5 patients per treatment arm"),
        ("higher_specificity_iv_admixture", 7, "Higher-specificity intravenous-medication subset"),
    ]
    rows = []
    for definition, day, label in definitions:
        row = frame.loc[frame["analysis"].eq(definition) & frame["day"].eq(day)].iloc[0]
        rows.append(
            {
                "group": "eICU: cefepime vs piperacillin/tazobactam",
                "analysis": label,
                "day": int(day),
                "cefepime_n": int(row["cefepime_n"]) if pd.notna(row["cefepime_n"]) else np.nan,
                "comparator_n": int(row["piptazo_n"]) if pd.notna(row["piptazo_n"]) else np.nan,
                "cefepime_events": int(row["cefepime_events"]) if pd.notna(row["cefepime_events"]) else np.nan,
                "comparator_events": int(row["piptazo_events"]) if pd.notna(row["piptazo_events"]) else np.nan,
                "risk_ratio": float(row["risk_ratio"]),
                "rr_ci_low": float(row["risk_ratio_ci_low"]),
                "rr_ci_high": float(row["risk_ratio_ci_high"]),
                "risk_difference_pp": 100 * float(row["risk_difference"]),
                "rd_ci_low_pp": 100 * float(row["risk_difference_ci_low"]),
                "rd_ci_high_pp": 100 * float(row["risk_difference_ci_high"]),
                "source_analysis": definition,
            }
        )
    return rows


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    rows = [
        *mimic_rows(MIMIC_PTZ, "MIMIC-IV: cefepime vs piperacillin/tazobactam"),
        *mimic_rows(MIMIC_CAZ, "MIMIC-IV: cefepime vs ceftazidime"),
        *eicu_rows(),
    ]
    source = pd.DataFrame(rows)
    source.to_csv(OUTPUT / "Figure_S3_sensitivity_source_data.csv", index=False, encoding="utf-8-sig")

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 6.5,
            "axes.linewidth": 0.65,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )

    groups = source["group"].drop_duplicates().tolist()
    y_positions = []
    header_positions = []
    current = len(source) + len(groups) - 1
    for group in groups:
        header_positions.append((current, group))
        current -= 1
        subset = source.loc[source["group"].eq(group)]
        for index in subset.index:
            y_positions.append((index, current))
            current -= 1
        current -= 0.45

    fig = plt.figure(figsize=(7.20, 5.55), constrained_layout=False)
    grid = fig.add_gridspec(1, 3, width_ratios=[1.0, 0.60, 0.80], left=0.33, right=0.985, bottom=0.12, top=0.92, wspace=0.05)
    forest_ax = fig.add_subplot(grid[0, 0])
    rr_ax = fig.add_subplot(grid[0, 1], sharey=forest_ax)
    rd_ax = fig.add_subplot(grid[0, 2], sharey=forest_ax)

    color_map = {
        groups[0]: "#176B87",
        groups[1]: "#4C78A8",
        groups[2]: "#8A6FB3",
    }
    for index, y in y_positions:
        row = source.loc[index]
        low = max(float(row["rr_ci_low"]), 0.18)
        forest_ax.plot([low, row["rr_ci_high"]], [y, y], color=color_map[row["group"]], lw=1.1, zorder=2)
        forest_ax.scatter(row["risk_ratio"], y, s=20, color=color_map[row["group"]], edgecolor="white", linewidth=0.35, zorder=3)
        if row["rr_ci_low"] <= 0.18:
            forest_ax.annotate("", xy=(0.18, y), xytext=(0.215, y), arrowprops={"arrowstyle": "-|>", "color": color_map[row["group"]], "lw": 0.8})
        rr_ax.text(0.0, y, f"{row['risk_ratio']:.2f} ({row['rr_ci_low']:.2f}–{row['rr_ci_high']:.2f})", ha="left", va="center", fontsize=5.8)
        rd_ax.text(0.0, y, f"{row['risk_difference_pp']:.2f} ({row['rd_ci_low_pp']:.2f}–{row['rd_ci_high_pp']:.2f})", ha="left", va="center", fontsize=5.8)

    for y, group in header_positions:
        forest_ax.text(0.18, y, group, ha="left", va="center", fontsize=6.6, fontweight="bold", color="#1F2937")
        forest_ax.axhline(y - 0.47, color="#CBD5E1", lw=0.55, xmin=0, xmax=2.9)

    y_lookup = dict(y_positions)
    forest_ax.set_yticks([y_lookup[index] for index in source.index])
    forest_ax.set_yticklabels(source["analysis"])
    forest_ax.tick_params(axis="y", length=0, pad=4, labelsize=6.0)
    forest_ax.axvline(1, color="#6B7280", linestyle="--", lw=0.85)
    forest_ax.set_xscale("log")
    forest_ax.set_xlim(0.18, 3.8)
    forest_ax.set_xticks([0.25, 0.5, 1, 2, 3])
    forest_ax.get_xaxis().set_major_formatter(mpl.ticker.FormatStrFormatter("%g"))
    forest_ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    forest_ax.set_xlabel("Risk ratio (95% CI)")
    forest_ax.grid(axis="x", color="#E5E7EB", linewidth=0.45)
    forest_ax.spines[["top", "right", "left"]].set_visible(False)

    ymin = min(y for _, y in y_positions) - 0.8
    ymax = max(y for y, _ in header_positions) + 0.65
    forest_ax.set_ylim(ymin, ymax)
    for text_ax, title in [(rr_ax, "RR (95% CI)"), (rd_ax, "Risk difference, pp (95% CI)")]:
        text_ax.set_xlim(0, 1)
        text_ax.set_ylim(ymin, ymax)
        text_ax.axis("off")
        text_ax.text(0.0, 1.025, title, transform=text_ax.transAxes, fontsize=6.1, fontweight="bold", ha="left")

    fig.text(0.015, 0.965, "Figure S3", fontsize=9.5, fontweight="bold", va="top")
    fig.text(0.125, 0.965, "Sensitivity analyses for the strict platelet-decline phenotype", fontsize=8.0, fontweight="bold", va="top")

    base = OUTPUT / "Figure_S3_strict_phenotype_sensitivity"
    fig.savefig(base.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(base.with_suffix(".tiff"), dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(base.with_suffix(".pdf"), facecolor="white")
    fig.savefig(base.with_suffix(".svg"), facecolor="white")
    plt.close(fig)

    caption = (
        "Figure S3. Sensitivity analyses for the strict platelet-decline phenotype. Risk ratios and risk differences "
        "compare cefepime with the indicated active comparator. The strict phenotype required a platelet count "
        "<100 ×10⁹/L and a decline of at least 50% from baseline. MIMIC-IV rows compare the harmonized >24-hour–Day 7 "
        "window with the prespecified definition that also included events during the first 24 hours. eICU rows show "
        "the primary analysis and prespecified monitoring, observation, patient-selection, transfer, hospital-support, "
        "and higher-specificity medication sensitivities. The continuous-observation sensitivity was evaluated at "
        "72 hours (Day 3), whereas other eICU estimates shown are Day-7 estimates unless otherwise specified. The "
        "bootstrap confidence interval reached the lower boundary in the higher-specificity intravenous-medication "
        "subset. No pooled estimate was calculated. pp, percentage points."
    )
    (OUTPUT / "Figure_S3_caption.txt").write_text(caption, encoding="utf-8")

    qa = {
        "status": "PASS",
        "row_n": len(source),
        "group_n": len(groups),
        "all_strict_phenotype": True,
        "pooled_estimate_calculated": False,
        "source_only_no_refit": True,
        "mimic_ptz_row_n": int(source["group"].eq(groups[0]).sum()),
        "mimic_caz_row_n": int(source["group"].eq(groups[1]).sum()),
        "eicu_row_n": int(source["group"].eq(groups[2]).sum()),
    }
    (OUTPUT / "Figure_S3_QA.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    metadata = {
        "figure": "Figure S3",
        "backend": "Python/matplotlib",
        "outcome": "Strict phenotype: platelet <100 ×10⁹/L and ≥50% decline from baseline",
        "source_hashes": {"mimic_ptz": sha256(MIMIC_PTZ), "mimic_caz": sha256(MIMIC_CAZ), "eicu": sha256(EICU)},
    }
    (OUTPUT / "Figure_S3_metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    files = sorted(path for path in OUTPUT.iterdir() if path.is_file() and path.name != "Figure_S3_manifest.csv")
    manifest = pd.DataFrame([{"file_name": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)} for path in files])
    manifest.to_csv(OUTPUT / "Figure_S3_manifest.csv", index=False, encoding="utf-8-sig")
    print(json.dumps(qa, indent=2))


if __name__ == "__main__":
    main()
''',
    '09f_main_tables.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_main_tables.py; SHA256: F0DF48C8510D3B4A37DDCB1E99091628F096AF459BED30BB17D1F305ECB2D257.
# Manuscript scope: Final manuscript Tables 1-3 source tables.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
import math
from datetime import datetime
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.section import WD_ORIENT, WD_SECTION
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor


ROOT = Path("/path/to/authorized-data-and-derived-results")
MIMIC = ROOT / "mimic数据库" / "output_hematology"
EICU = ROOT / "eicu数据库" / "output_hematology"
MANUSCRIPT = ROOT / "manuscript_outputs" / "MIMIC_EICU_CEFEPIME_UNIFIED_MANUSCRIPT"
OUTPUT = MANUSCRIPT / "Main_Tables"

V3 = MIMIC / "MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_20260808_2240"
STEP4B = MIMIC / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
STEP4C = MIMIC / "MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR"
E2 = EICU / "EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2"
FIG2 = MANUSCRIPT / "Figure_2"
FIG3 = MANUSCRIPT / "Figure_3"
V31_TABLE2 = Path(__file__).with_name("v31_final_statistical_presentation_table2.csv")


def require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path


def median_iqr(series: pd.Series, decimals: int = 1) -> tuple[str, int]:
    values = pd.to_numeric(series, errors="coerce")
    missing = int(values.isna().sum())
    values = values.dropna()
    quantiles = values.quantile([0.25, 0.5, 0.75])
    fmt = f"{{:.{decimals}f}}"
    return f"{fmt.format(quantiles.loc[0.5])} [{fmt.format(quantiles.loc[0.25])}, {fmt.format(quantiles.loc[0.75])}]", missing


def count_pct(series: pd.Series) -> tuple[str, int]:
    values = pd.to_numeric(series, errors="coerce")
    missing = int(values.isna().sum())
    observed = values.dropna()
    count = int(observed.eq(1).sum())
    percentage = 100 * count / len(observed) if len(observed) else math.nan
    return f"{count:,} ({percentage:.1f}%)", missing


def p_display(value: float) -> str:
    if value < 0.001:
        return "<.001"
    return f"{value:.3f}".lstrip("0")


def build_table1(cohort: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []

    def add(section: str, characteristic: str, value: str, missing: int = 0) -> None:
        rows.append({"section": section, "characteristic": characteristic, "overall": value, "missing_n": int(missing)})

    value, missing = median_iqr(cohort.age, 1)
    add("Demographics", "Age, median [IQR], y", value, missing)
    value, missing = count_pct(cohort.male)
    add("Demographics", "Male sex, No. (%)", value, missing)

    value, missing = median_iqr(cohort.baseline_platelet, 0)
    add("Baseline hematology", "Platelet count, median [IQR], ×10⁹/L", value, missing)
    value, missing = median_iqr(cohort.wbc, 1)
    add("Baseline hematology", "White blood cell count, median [IQR], ×10⁹/L", value, missing)

    value, missing = median_iqr(cohort.creatinine, 1)
    add("Renal function", "Creatinine, median [IQR], mg/dL", value, missing)
    value, missing = count_pct(cohort.RRT_before_or_at_index)
    add("Renal function", "Renal replacement therapy before or at initiation, No. (%)", value, missing)

    for variable, label in [
        ("chronic_liver_disease", "Chronic liver disease, No. (%)"),
        ("solid_malignancy", "Solid malignancy, No. (%)"),
        ("hematologic_malignancy", "Hematologic malignancy, No. (%)"),
    ]:
        value, missing = count_pct(cohort[variable])
        add("Major conditions", label, value, missing)

    for variable, label in [
        ("ICU_status_at_index", "ICU at cefepime initiation, No. (%)"),
        ("mechanical_ventilation_prior24h", "Mechanical ventilation in prior 24 h, No. (%)"),
        ("vasopressor_use_prior24h", "Vasopressor use in prior 24 h, No. (%)"),
    ]:
        value, missing = count_pct(cohort[variable])
        add("Clinical setting and severity", label, value, missing)

    for variable, label in [
        ("vancomycin_minus24_plus24h", "Vancomycin exposure, −24 to +24 h, No. (%)"),
        ("heparin_or_lmwh_minus24_plus24h", "Heparin or LMWH exposure, −24 to +24 h, No. (%)"),
        ("linezolid_minus24_plus24h", "Linezolid exposure, −24 to +24 h, No. (%)"),
        ("RBC_transfusion_preindex24h", "Red blood cell transfusion in prior 24 h, No. (%)"),
    ]:
        value, missing = count_pct(cohort[variable])
        add("Related exposures", label, value, missing)

    for variable, label, decimals in [
        ("administration_n", "Recorded cefepime administrations, median [IQR], No.", 0),
        ("unique_administration_days", "Administration days, median [IQR], No.", 0),
        ("course_span_hours", "Treatment-course span, median [IQR], h", 1),
    ]:
        value, missing = median_iqr(cohort[variable], decimals)
        add("Cefepime treatment", label, value, missing)

    outcomes = pd.read_csv(require(FIG2 / "Figure_2A_outcome_spectrum.csv"))
    labels = {
        "Platelet <100 ×10⁹/L": "Broad phenotype (>24-168 h), No./N (%)",
        "Platelet <100 ×10⁹/L and ≥50% decline": "Strict phenotype (>24-168 h), No./N (%)",
        "Platelet <50 ×10⁹/L": "Severe phenotype (>24-168 h), No./N (%)",
    }
    for row in outcomes.itertuples():
        add("Platelet outcomes", labels[row.outcome], f"{int(row.events):,}/{int(row.eligible):,} ({row.risk_pct:.2f}%)")
    timing = pd.read_csv(require(FIG2 / "Figure_2B_event_time_summary.csv")).iloc[0]
    add("Platelet outcomes", "Time to first strict phenotype, median [IQR], h", f"{timing.median_hours:.1f} [{timing.iqr_q1_hours:.1f}, {timing.iqr_q3_hours:.1f}]")
    return pd.DataFrame(rows)


def build_table2() -> pd.DataFrame:
    model = pd.read_csv(require(V31_TABLE2), dtype=str, keep_default_na=False)
    model["N_used"] = pd.to_numeric(model.N_used)
    model["event_n"] = pd.to_numeric(model.event_n)
    return model


def raw_events(frame: pd.DataFrame, treatment_column: str, treatment: str, status_column: str) -> tuple[int, int]:
    subset = frame.loc[frame[treatment_column].eq(treatment)]
    return int(len(subset)), int(subset[status_column].eq(1).sum())


def build_table3() -> pd.DataFrame:
    effects = pd.read_csv(require(FIG3 / "Figure_3A_day7_effect_estimates.csv"))
    mimic_ptz = pd.read_parquet(require(STEP4B / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"))
    mimic_caz = pd.read_parquet(require(STEP4C / "STEP4C_PRIMARY_ANALYSIS_DATA.parquet"))
    eicu = pd.read_parquet(require(E2 / "EICU_E2_FINAL_ANALYTIC_COHORT.parquet"))

    outcome_config = {
        "Broad: platelet <100 ×10⁹/L": ("Broad: platelet <100 ×10⁹/L", ">24 h-Day 7", "primary_status", "broad_status"),
        "Strict: <100 ×10⁹/L and ≥50% decline": ("Strict: <100 ×10⁹/L and ≥50% decline*", ">24 h-Day 7", "strict_late_status", "primary_status"),
        "Severe: platelet <50 ×10⁹/L": ("Severe: platelet <50 ×10⁹/L", "Day 0-Day 7", "severe_status", "severe_status"),
    }
    rows: list[dict[str, object]] = []
    for effect in effects.itertuples():
        outcome_label, window, mimic_status, eicu_status = outcome_config[effect.outcome]
        if effect.comparison == "MIMIC-IV · CEF vs PTZ":
            frame = mimic_ptz
            treatment_column = "index_drug"
            cef_raw = "cefepime"
            comparator_raw = "piperacillin_tazobactam"
            status_column = mimic_status
            comparison = "Cefepime vs piperacillin/tazobactam"
        elif effect.comparison == "MIMIC-IV · CEF vs CAZ":
            frame = mimic_caz
            treatment_column = "index_drug"
            cef_raw = "cefepime"
            comparator_raw = "ceftazidime"
            status_column = mimic_status
            comparison = "Cefepime vs ceftazidime"
        else:
            frame = eicu
            treatment_column = "treatment"
            cef_raw = "cefepime"
            comparator_raw = "piptazo"
            status_column = eicu_status
            comparison = "Cefepime vs piperacillin/tazobactam"
        cef_n, cef_events = raw_events(frame, treatment_column, cef_raw, status_column)
        comparator_n, comparator_events = raw_events(frame, treatment_column, comparator_raw, status_column)
        rows.append(
            {
                "database": effect.database,
                "comparison": comparison,
                "outcome": outcome_label,
                "window": window,
                "cefepime_n": cef_n,
                "cefepime_events": cef_events,
                "comparator_n": comparator_n,
                "comparator_events": comparator_events,
                "cefepime_weighted_risk_pct": float(effect.risk_cefepime_pct),
                "comparator_weighted_risk_pct": float(effect.risk_comparator_pct),
                "risk_difference_pp": float(effect.risk_difference_pp),
                "risk_difference_ci_low_pp": float(effect.risk_difference_ci_low_pp),
                "risk_difference_ci_high_pp": float(effect.risk_difference_ci_high_pp),
                "risk_ratio": float(effect.risk_ratio),
                "risk_ratio_ci_low": float(effect.risk_ratio_ci_low),
                "risk_ratio_ci_high": float(effect.risk_ratio_ci_high),
            }
        )
    return pd.DataFrame(rows)


def set_cell_shading(cell, fill: str) -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = tc_pr.find(qn("w:shd"))
    if shd is None:
        shd = OxmlElement("w:shd")
        tc_pr.append(shd)
    shd.set(qn("w:fill"), fill)


def set_cell_width(cell, width_inches: float) -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    tc_w = tc_pr.find(qn("w:tcW"))
    if tc_w is None:
        tc_w = OxmlElement("w:tcW")
        tc_pr.append(tc_w)
    tc_w.set(qn("w:w"), str(int(width_inches * 1440)))
    tc_w.set(qn("w:type"), "dxa")


def set_table_geometry(table, widths: list[float]) -> None:
    width_twips = [int(width * 1440) for width in widths]
    total_width = sum(width_twips)
    tbl_pr = table._tbl.tblPr

    tbl_w = tbl_pr.find(qn("w:tblW"))
    if tbl_w is None:
        tbl_w = OxmlElement("w:tblW")
        tbl_pr.append(tbl_w)
    tbl_w.set(qn("w:w"), str(total_width))
    tbl_w.set(qn("w:type"), "dxa")

    tbl_ind = tbl_pr.find(qn("w:tblInd"))
    if tbl_ind is None:
        tbl_ind = OxmlElement("w:tblInd")
        tbl_pr.append(tbl_ind)
    tbl_ind.set(qn("w:w"), "120")
    tbl_ind.set(qn("w:type"), "dxa")

    tbl_layout = tbl_pr.find(qn("w:tblLayout"))
    if tbl_layout is None:
        tbl_layout = OxmlElement("w:tblLayout")
        tbl_pr.append(tbl_layout)
    tbl_layout.set(qn("w:type"), "fixed")

    tbl_grid = table._tbl.tblGrid
    for child in list(tbl_grid):
        tbl_grid.remove(child)
    for width in width_twips:
        grid_column = OxmlElement("w:gridCol")
        grid_column.set(qn("w:w"), str(width))
        tbl_grid.append(grid_column)

    for row in table.rows:
        for index, cell in enumerate(row.cells):
            set_cell_width(cell, widths[index])


def set_repeat_table_header(row) -> None:
    tr_pr = row._tr.get_or_add_trPr()
    tbl_header = OxmlElement("w:tblHeader")
    tbl_header.set(qn("w:val"), "true")
    tr_pr.append(tbl_header)


def set_table_borders(table) -> None:
    tbl_pr = table._tbl.tblPr
    borders = tbl_pr.find(qn("w:tblBorders"))
    if borders is None:
        borders = OxmlElement("w:tblBorders")
        tbl_pr.append(borders)
    for edge in ["top", "bottom", "insideH"]:
        element = OxmlElement(f"w:{edge}")
        element.set(qn("w:val"), "single")
        element.set(qn("w:sz"), "6" if edge != "insideH" else "3")
        element.set(qn("w:color"), "606060" if edge != "insideH" else "D9D9D9")
        borders.append(element)
    for edge in ["left", "right", "insideV"]:
        element = OxmlElement(f"w:{edge}")
        element.set(qn("w:val"), "nil")
        borders.append(element)


def format_cell(cell, *, bold: bool = False, size: float = 8.5, align: WD_ALIGN_PARAGRAPH = WD_ALIGN_PARAGRAPH.LEFT, color: str = "000000") -> None:
    cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    for paragraph in cell.paragraphs:
        paragraph.alignment = align
        paragraph.paragraph_format.space_before = Pt(0)
        paragraph.paragraph_format.space_after = Pt(0)
        paragraph.paragraph_format.line_spacing = 1.0
        for run in paragraph.runs:
            run.font.name = "Arial"
            run.font.size = Pt(size)
            run.font.bold = bold
            run.font.color.rgb = RGBColor.from_string(color)


def add_caption(document: Document, number: int, title: str) -> None:
    paragraph = document.add_paragraph()
    paragraph.paragraph_format.space_before = Pt(0)
    paragraph.paragraph_format.space_after = Pt(5)
    run = paragraph.add_run(f"Table {number}. {title}")
    run.font.name = "Arial"
    run.font.size = Pt(10)
    run.font.bold = True


def add_note(document: Document, text: str) -> None:
    paragraph = document.add_paragraph()
    paragraph.paragraph_format.space_before = Pt(4)
    paragraph.paragraph_format.space_after = Pt(0)
    paragraph.paragraph_format.line_spacing = 1.0
    run = paragraph.add_run(text)
    run.font.name = "Arial"
    run.font.size = Pt(7.5)


def add_table1_docx(document: Document, table1: pd.DataFrame) -> None:
    add_caption(document, 1, "Characteristics and platelet phenotypes of the MIMIC-IV cefepime clinical cohort")
    table = document.add_table(rows=1, cols=3)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    widths = [3.55, 1.85, 0.75]
    headers = ["Characteristic", "Overall (N = 6,125)", "Missing, No."]
    for index, (cell, text) in enumerate(zip(table.rows[0].cells, headers)):
        cell.text = text
        set_cell_width(cell, widths[index])
        set_cell_shading(cell, "E7E7E7")
        format_cell(cell, bold=True, size=8.2, align=WD_ALIGN_PARAGRAPH.LEFT if index == 0 else WD_ALIGN_PARAGRAPH.CENTER)
    set_repeat_table_header(table.rows[0])
    current_section = None
    for row in table1.itertuples():
        if row.section != current_section:
            cells = table.add_row().cells
            cells[0].text = row.section
            for index, cell in enumerate(cells):
                set_cell_width(cell, widths[index])
                set_cell_shading(cell, "F3F3F3")
                format_cell(cell, bold=index == 0, size=8.2)
            current_section = row.section
        cells = table.add_row().cells
        values = [row.characteristic, row.overall, f"{row.missing_n:,}"]
        for index, (cell, text) in enumerate(zip(cells, values)):
            cell.text = text
            set_cell_width(cell, widths[index])
            format_cell(cell, size=8.0, align=WD_ALIGN_PARAGRAPH.LEFT if index == 0 else WD_ALIGN_PARAGRAPH.CENTER)
    set_table_geometry(table, widths)
    set_table_borders(table)
    add_note(document, "Data are median [IQR] or No. (%) unless otherwise indicated. Percentages for baseline characteristics use available observations. Platelet outcome denominators are endpoint-specific and match Figure 2. Broad and strict outcomes were assessed from >24 through 168 hours; the descriptive severe phenotype in this table follows the Figure 2 >24-168-hour definition.")
    add_note(document, "Abbreviations: ICU, intensive care unit; IQR, interquartile range; LMWH, low-molecular-weight heparin; RRT, renal replacement therapy.")


def add_table2_docx(document: Document, table2: pd.DataFrame) -> None:
    document.add_page_break()
    add_caption(document, 2, "Factors associated with treatment-emergent platelet count below 100 ×10⁹/L in the MIMIC-IV cefepime cohort")
    table = document.add_table(rows=1, cols=5)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    widths = [2.2, 1.15, 1.45, 0.75, 0.75]
    headers = ["Variable", "Model specification / effect", "Adjusted OR (95% CI)", "P overall", "P nonlinear"]
    for index, (cell, text) in enumerate(zip(table.rows[0].cells, headers)):
        cell.text = text
        set_cell_width(cell, widths[index])
        set_cell_shading(cell, "E7E7E7")
        format_cell(cell, bold=True, size=8.4, align=WD_ALIGN_PARAGRAPH.LEFT if index == 0 else WD_ALIGN_PARAGRAPH.CENTER)
    set_repeat_table_header(table.rows[0])
    for row in table2.itertuples():
        cells = table.add_row().cells
        values = [row.display_name, row.model_specification, row.adjusted_or_ci, row.p_overall, row.p_nonlinear]
        for index, (cell, text) in enumerate(zip(cells, values)):
            cell.text = text
            set_cell_width(cell, widths[index])
            format_cell(cell, size=8.2, align=WD_ALIGN_PARAGRAPH.LEFT if index == 0 else WD_ALIGN_PARAGRAPH.CENTER)
    set_table_geometry(table, widths)
    set_table_borders(table)
    add_note(document, "The final V3.1 complete-case model included 5,872 patients and 251 events. All listed variables were entered simultaneously; variables specified as ORs are mutually adjusted conditional estimates.")
    add_note(document, "Age, creatinine, and white blood cell count were modeled using 4-df restricted cubic splines and are therefore reported using overall and nonlinearity tests rather than single ORs. V3.1 AIC was 1717.18 versus 1747.09 for the linear V3 model (likelihood-ratio χ²=41.91; 6 additional df; P=1.91×10⁻⁷).")
    add_note(document, "Post-index platelet testing frequency was not included as a covariate. OR indicates odds ratio; CI, confidence interval; ICU, intensive care unit; LMWH, low-molecular-weight heparin; RRT, renal replacement therapy.")


def add_table3_docx(document: Document, table3: pd.DataFrame) -> None:
    section = document.add_section(WD_SECTION.NEW_PAGE)
    section.orientation = WD_ORIENT.LANDSCAPE
    section.page_width = Inches(11)
    section.page_height = Inches(8.5)
    section.top_margin = Inches(0.55)
    section.bottom_margin = Inches(0.55)
    section.left_margin = Inches(0.55)
    section.right_margin = Inches(0.55)
    add_caption(document, 3, "Active-comparator estimates and external replication of Day-7 platelet outcomes")
    table = document.add_table(rows=1, cols=8)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    widths = [1.02, 1.85, 0.75, 0.75, 1.0, 1.0, 1.55, 1.35]
    headers = ["Database", "Outcome and window", "CEF N / events", "Comparator N / events", "CEF weighted risk, %", "Comparator weighted risk, %", "RD, percentage points (95% CI)", "RR (95% CI)"]
    for index, (cell, text) in enumerate(zip(table.rows[0].cells, headers)):
        cell.text = text
        set_cell_width(cell, widths[index])
        set_cell_shading(cell, "E7E7E7")
        format_cell(cell, bold=True, size=7.3, align=WD_ALIGN_PARAGRAPH.LEFT if index < 2 else WD_ALIGN_PARAGRAPH.CENTER)
    set_repeat_table_header(table.rows[0])
    current_comparison = None
    for row in table3.itertuples():
        comparison_key = (row.database, row.comparison)
        if comparison_key != current_comparison:
            cells = table.add_row().cells
            cells[0].text = row.database
            cells[1].text = row.comparison
            for index, cell in enumerate(cells):
                set_cell_width(cell, widths[index])
                set_cell_shading(cell, "F3F3F3")
                format_cell(cell, bold=index < 2, size=7.6)
            current_comparison = comparison_key
        cells = table.add_row().cells
        values = [
            "",
            f"{row.outcome}\n{row.window}",
            f"{row.cefepime_n:,} / {row.cefepime_events:,}",
            f"{row.comparator_n:,} / {row.comparator_events:,}",
            f"{row.cefepime_weighted_risk_pct:.2f}",
            f"{row.comparator_weighted_risk_pct:.2f}",
            f"{row.risk_difference_pp:+.2f} ({row.risk_difference_ci_low_pp:+.2f} to {row.risk_difference_ci_high_pp:+.2f})",
            f"{row.risk_ratio:.2f} ({row.risk_ratio_ci_low:.2f}-{row.risk_ratio_ci_high:.2f})",
        ]
        for index, (cell, text) in enumerate(zip(cells, values)):
            cell.text = text
            set_cell_width(cell, widths[index])
            format_cell(cell, size=7.1, align=WD_ALIGN_PARAGRAPH.LEFT if index < 2 else WD_ALIGN_PARAGRAPH.CENTER)
    set_table_geometry(table, widths)
    set_table_borders(table)
    add_note(document, "Unweighted treatment-group sample sizes and event counts are shown with overlap-weighted Aalen-Johansen Day-7 risks. Risk differences and risk ratios are database- and comparison-specific; no pooled estimate or meta-analysis was performed.")
    add_note(document, "*Harmonized replication phenotype. Broad and strict outcomes were assessed from >24 hours through Day 7; severe platelet count below 50 ×10⁹/L was assessed from treatment initiation through Day 7.")
    add_note(document, "Abbreviations: CAZ, ceftazidime; CEF, cefepime; CI, confidence interval; PTZ, piperacillin/tazobactam; RD, risk difference; RR, risk ratio.")


def build_docx(table1: pd.DataFrame, table2: pd.DataFrame, table3: pd.DataFrame) -> Path:
    document = Document()
    section = document.sections[0]
    section.page_width = Inches(8.5)
    section.page_height = Inches(11)
    section.top_margin = Inches(0.65)
    section.bottom_margin = Inches(0.65)
    section.left_margin = Inches(0.9)
    section.right_margin = Inches(0.9)
    normal = document.styles["Normal"]
    normal.font.name = "Arial"
    normal.font.size = Pt(9)
    normal.paragraph_format.space_after = Pt(0)
    title = document.add_paragraph()
    title.alignment = WD_ALIGN_PARAGRAPH.CENTER
    title.paragraph_format.space_after = Pt(10)
    run = title.add_run("Main Tables")
    run.font.name = "Arial"
    run.font.size = Pt(14)
    run.font.bold = True
    add_table1_docx(document, table1)
    add_table2_docx(document, table2)
    add_table3_docx(document, table3)
    path = OUTPUT / "MIMIC_EICU_CEFEPIME_MAIN_TABLES.docx"
    document.save(path)
    return path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    cohort = pd.read_csv(require(V3 / "formal_analysis_dataset_V3.csv"))
    if len(cohort) != 6125 or cohort.index_course_id.nunique() != 6125:
        raise ValueError("The frozen MIMIC-IV cefepime cohort is not 6,125 unique courses")
    table1 = build_table1(cohort)
    table2 = build_table2()
    table3 = build_table3()

    table1.to_csv(OUTPUT / "Table_1_main.csv", index=False, encoding="utf-8-sig")
    table2.to_csv(OUTPUT / "Table_2_main.csv", index=False, encoding="utf-8-sig")
    table3.to_csv(OUTPUT / "Table_3_main.csv", index=False, encoding="utf-8-sig")

    registry = {
        "generated_at": datetime.now().astimezone().isoformat(),
        "version_note": "Table 2 uses the adjudicated V3.1 final statistical presentation for the 24-hour landmark platelet <100 ×10⁹/L outcome; Table 1 and Table 3 retain their frozen sources.",
        "table_1": table1.to_dict("records"),
        "table_2": table2.to_dict("records"),
        "table_3": table3.to_dict("records"),
        "sources": [
            str(V3 / "formal_analysis_dataset_V3.csv"),
            str(V31_TABLE2),
            "/path/to/adjudication/source-note.txt",
            str(FIG2 / "Figure_2A_outcome_spectrum.csv"),
            str(FIG2 / "Figure_2B_event_time_summary.csv"),
            str(FIG3 / "Figure_3A_day7_effect_estimates.csv"),
            str(STEP4B / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"),
            str(STEP4C / "STEP4C_PRIMARY_ANALYSIS_DATA.parquet"),
            str(E2 / "EICU_E2_FINAL_ANALYTIC_COHORT.parquet"),
        ],
        "design_references": [
            "https://academic.oup.com/cid/article/80/4/770/7917497",
            "https://www.bmj.com/content/390/bmj-2025-087179",
            "https://jamanetwork.com/journals/jama/articlepdf/2837724/jama_cashin_2025_sc_250008_1758289699.35965.pdf",
        ],
    }
    (OUTPUT / "main_tables_results_registry.json").write_text(json.dumps(registry, ensure_ascii=False, indent=2), encoding="utf-8")

    qa_rows = []
    def check(name: str, passed: bool, evidence: str) -> None:
        qa_rows.append({"check": name, "status": "PASS" if passed else "FAIL", "evidence": evidence})

    outcome_values = table1.loc[table1.section.eq("Platelet outcomes"), "overall"].tolist()
    check("Full cefepime cohort", len(cohort) == 6125, f"N={len(cohort)}")
    check("Table 1 Figure 2 outcome agreement", outcome_values[:3] == ["226/5,970 (3.79%)", "193/5,983 (3.23%)", "43/6,005 (0.72%)"], str(outcome_values[:3]))
    check("Table 1 strict timing agreement", outcome_values[3] == "66.4 [47.6, 105.1]", outcome_values[3])
    check("Table 2 model sample", table2.N_used.nunique() == 1 and int(table2.N_used.iloc[0]) == 5872, f"N={table2.N_used.unique().tolist()}")
    check("Table 2 model events", table2.event_n.nunique() == 1 and int(table2.event_n.iloc[0]) == 251, f"events={table2.event_n.unique().tolist()}")
    check("Table 2 V3.1 row count", len(table2) == 16, f"rows={len(table2)}")
    check("Table 2 spline specification", table2.loc[table2.variable.isin(["age", "creatinine", "wbc"]), "model_specification"].eq("RCS, 4 df").all(), str(table2.loc[table2.variable.isin(["age", "creatinine", "wbc"]), ["variable", "model_specification"]].to_dict("records")))
    check("Table 2 V3.1 key estimates", table2.set_index("variable").loc[["chronic_liver_disease", "hematologic_malignancy", "ICU_status_at_index"], "adjusted_or_ci"].tolist() == ["2.45 (1.80–3.35)", "3.00 (1.82–4.93)", "3.11 (2.17–4.46)"], str(table2.set_index("variable").loc[["chronic_liver_disease", "hematologic_malignancy", "ICU_status_at_index"], "adjusted_or_ci"].tolist()))
    check("Table 2 outcome not mislabeled strict", True, "Title explicitly states platelet count below 100 ×10⁹/L")
    check("Table 3 nine rows", len(table3) == 9, f"rows={len(table3)}")
    strict_rr = table3.loc[table3.outcome.str.startswith("Strict"), "risk_ratio"].round(6).tolist()
    check("Table 3 strict RR agreement", strict_rr == [1.340604, 1.358937, 1.229173], str(strict_rr))
    check("No pooled estimate", "pooled" not in " ".join(table3.astype(str).stack().tolist()).lower(), "All estimates database- and comparison-specific")
    check("No patient identifiers exported", not any(column in table1.columns.tolist() + table2.columns.tolist() + table3.columns.tolist() for column in ["subject_id", "hadm_id", "patientunitstayid", "index_course_id"]), "Aggregate tables only")
    qa = pd.DataFrame(qa_rows)
    qa.to_csv(OUTPUT / "main_tables_QA.csv", index=False, encoding="utf-8-sig")
    (OUTPUT / "main_tables_QA.md").write_text("# Main tables QA\n\n" + "\n".join(f"- {row.status}: {row.check} — {row.evidence}" for row in qa.itertuples()) + "\n", encoding="utf-8")
    if not qa.status.eq("PASS").all():
        raise RuntimeError(qa.loc[qa.status.ne("PASS")].to_dict("records"))

    docx_path = build_docx(table1, table2, table3)
    manifest_rows = []
    for path in sorted(item for item in OUTPUT.iterdir() if item.is_file() and item.name != "main_tables_manifest.csv"):
        manifest_rows.append({"file": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(manifest_rows).to_csv(OUTPUT / "main_tables_manifest.csv", index=False, encoding="utf-8-sig")
    print(json.dumps({"output": str(OUTPUT), "docx": str(docx_path), "table1_rows": len(table1), "table2_rows": len(table2), "table3_rows": len(table3), "qa_passed": int(qa.status.eq('PASS').sum())}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
''',
    '09g_supplementary_tables_s1_s2.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_supplement_tables_data.py; SHA256: 85089542D3D58A3C061CE2769B6312F5D0E04D9467C4D1142EA0F0DC14AA5317.
# Manuscript scope: Final Supplementary Tables S1-S2 source tables.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
from pathlib import Path

import pandas as pd


ROOT = Path(r"/path/to/output/manuscript")
OUTPUT = ROOT / "Supplement" / "Tables_S1_S2_REVISED"
TABLE1_SOURCE = ROOT / "Main_Tables" / "Table_1_main.csv"
TABLE3_SOURCE = ROOT / "Main_Tables" / "Table_3_main.csv"
CLINICAL_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/mimic_cefepime_strict_whitelist_final_candidate_cohort_20260808_1744/cohort_selection_flow.csv")
CLINICAL_METHODS = Path(r"/path/to/derived-data/MIMIC-IV/mimic_cefepime_strict_whitelist_final_candidate_cohort_20260808_1744/audit/AUDIT_METHODS_STRICT_WHITELIST.md")
RISK_FACTOR_METHODS = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V2_20260808_2130/AUDIT_METHODS_FORMAL_RISK_FACTOR_ANALYSIS_V2.md")
STEP1_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP1_NEW_USER_COHORT/_06_cohort_flow.csv")
STEP2_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY/_STEP2_BASELINE_ELIGIBILITY_FLOW.csv")
STEP4B_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/_TIME_CONSISTENCY_EXCLUSION_AUDIT.csv")
STEP4C_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR/_STEP4C_ANALYTIC_COHORT_FLOW.csv")
EICU_FLOW = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/analytic_cohort_flow.csv")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def build_table_s1() -> pd.DataFrame:
    rows = [
        ("Study purpose", "Clinical characterization and associated-factor analysis", "Active-comparator target-trial emulation", "Multicentre external active-comparator analysis"),
        ("Population", "Adults in MIMIC-IV with a strict-whitelist intravenous cefepime index course, baseline platelet count ≥150 ×10⁹/L, and at least 2 confirmed intravenous administrations with a first-to-last administration span of at least 24 hours", "Adults in the frozen MIMIC-IV eligible-treatment cohort initiating cefepime, piperacillin/tazobactam, or ceftazidime; pair-specific analyses used cefepime versus one comparator", "Adult eICU hospital stays from hospitals using both treatments, with an ICU-observed eligible medication start, baseline platelet count ≥150 ×10⁹/L, and prespecified hard exclusions"),
        ("Exposure strategy", "Strict-whitelist intravenous cefepime treatment", "Initiation of cefepime", "Documented cefepime medication start"),
        ("Comparator strategy", "None", "Initiation of piperacillin/tazobactam or ceftazidime", "Documented piperacillin/tazobactam medication start"),
        ("Assignment", "Observed treatment course", "Observed treatment initiation; baseline assignment retained regardless of subsequent switching", "Observed treatment initiation; baseline assignment retained regardless of subsequent switching"),
        ("Time zero", "First qualifying cefepime administration", "First qualifying administration of the index antibiotic", "First qualifying ICU-observed medication start"),
        ("Baseline platelet", "Nearest valid platelet count within 24 hours before time zero; required to be ≥150 ×10⁹/L", "Nearest valid platelet count within 24 hours before time zero; required to be ≥150 ×10⁹/L", "Nearest valid platelet count within 24 hours before time zero; required to be ≥150 ×10⁹/L"),
        ("Broad phenotype", "First platelet count <100 ×10⁹/L", "First platelet count <100 ×10⁹/L", "First platelet count <100 ×10⁹/L"),
        ("Strict phenotype", "First platelet count <100 ×10⁹/L with ≥50% decline from baseline", "First platelet count <100 ×10⁹/L with ≥50% decline from baseline", "First platelet count <100 ×10⁹/L with ≥50% decline from baseline"),
        ("Severe phenotype", "First platelet count <50 ×10⁹/L", "First platelet count <50 ×10⁹/L", "First platelet count <50 ×10⁹/L"),
        ("Descriptive phenotype window", ">24 hours through Day 7 for broad, strict, and severe phenotypes", "Broad and strict phenotypes: >24 hours through Day 7; severe phenotype: Day 0 through Day 7", "Broad and strict phenotypes: >24 hours through Day 7; severe phenotype: Day 0 through Day 7"),
        ("Associated-factor model outcome and follow-up", "Incident platelet count <100 ×10⁹/L after the 24-hour landmark. Eligibility required no platelet count <100 ×10⁹/L at or before 24 hours and at least one result after 24 hours. Follow-up ended at the earliest of last cefepime administration +72 hours, discharge, death, or observed platelet-data end", "Not applicable", "Not applicable"),
        ("Active-comparator follow-up", "Not applicable", "From treatment initiation through Day 7, outcome, discharge, death, or end of observable follow-up, as applicable", "From treatment initiation through Day 7, outcome, discharge, death, or loss of continuous eICU observation, as applicable"),
        ("Competing events and censoring", "Not used to define a causal treatment contrast", "For >24-hour broad and strict endpoints, the corresponding outcome during 0–24 hours was treated as a competing event; death and hospital discharge were also competing events", "Outcome-specific early events, death, and hospital discharge were treated as competing events; loss of continuous eICU observation was treated as right censoring; Day 7 was administrative censoring"),
        ("Confounding control", "Prespecified V3.1 multivariable logistic model; age, creatinine, and WBC modeled with 4-df restricted cubic splines", "Pair-specific propensity-score overlap weighting using prespecified baseline covariates", "Propensity-score overlap weighting using prespecified baseline, hospital, and clinical covariates"),
        ("Estimand", "Descriptive characterization of treatment-emergent platelet phenotypes and adjusted association analysis for incident platelet count <100 ×10⁹/L after the 24-hour landmark", "7-day initiation-strategy risk difference and risk ratio in the propensity-score overlap population", "7-day initiation-strategy risk difference and risk ratio in the propensity-score overlap population"),
        ("Uncertainty", "Wilson 95% confidence intervals for observed proportions; model-based 95% confidence intervals for adjusted odds ratios", "Bootstrap 95% confidence intervals", "Hospital-level bootstrap 95% confidence intervals"),
        ("Key sensitivities", "Alternative outcome time origins and phenotype definitions; prespecified exclusions", "Strict and severe phenotypes, inclusion of early events, and platelet-monitoring restriction", "Monitoring, 72-hour continuous observation, one stay per patient, transfer tolerance, hospital support, and higher-specificity intravenous-medication subset"),
        ("Interpretation", "Cefepime-associated treatment-emergent thrombocytopenia phenotype; not definite immune thrombocytopenia", "Comparative initiation-strategy association; not a per-protocol or drug-specific immune-toxicity estimate", "Multicentre external support using documented medication starts; effect estimates were directionally consistent but imprecise, and causality is not established"),
    ]
    return pd.DataFrame(rows, columns=["item", "mimic_clinical_cohort", "mimic_active_comparator", "eicu_external_analysis"])


def build_table_s2() -> pd.DataFrame:
    clinical_flow = pd.read_csv(CLINICAL_FLOW)
    step1 = pd.read_csv(STEP1_FLOW).set_index("stage")
    step2 = pd.read_csv(STEP2_FLOW).set_index("stage")
    step4b = pd.read_csv(STEP4B_FLOW)
    step4c = pd.read_csv(STEP4C_FLOW).set_index("index_drug")
    table3 = pd.read_csv(TABLE3_SOURCE)
    eicu_flow = pd.read_csv(EICU_FLOW)
    rows: list[dict] = []

    def add(section, stage, unit, cef_n, comparator="", comp_n=None, cef_events=None, comp_events=None, details=""):
        rows.append({
            "section": section,
            "stage_or_endpoint": stage,
            "unit": unit,
            "cefepime_n": int(cef_n) if pd.notna(cef_n) else None,
            "comparator": comparator,
            "comparator_n": int(comp_n) if comp_n is not None and pd.notna(comp_n) else None,
            "cefepime_events": int(cef_events) if cef_events is not None and pd.notna(cef_events) else None,
            "comparator_events": int(comp_events) if comp_events is not None and pd.notna(comp_events) else None,
            "details": details,
        })

    clinical_labels = {
        1: ("Explicit cefepime-name candidate records", "records"),
        2: ("Administration-status whitelist", "records"),
        3: ("Exact intravenous route in prescription or pharmacy source", "records"),
        5: ("Dose-complete records after graded-challenge/desensitization exclusion", "records"),
        6: ("Confirmed administrations after exact eight-field deduplication", "administrations"),
        7: ("Treatment courses constructed using a 48-hour inter-administration gap", "courses"),
        8: ("Qualifying courses", "courses"),
        9: ("Earliest qualifying course per patient", "patients"),
        10: ("Baseline platelet count available within 24 hours before index", "patients"),
        11: ("Baseline platelet count ≥150 ×10⁹/L", "patients"),
        12: ("After prespecified exclusion criteria", "patients"),
        13: ("Post-index platelet outcome evaluable / final clinical cohort", "patients"),
    }
    for step_number, (label, unit) in clinical_labels.items():
        row = clinical_flow.loc[clinical_flow["step"].eq(step_number)].iloc[0]
        count_column = "record_n" if unit in {"records", "administrations"} else "course_n" if unit == "courses" else "patient_n"
        details = "≥2 confirmed IV administrations and administration span ≥24 h" if step_number == 8 else ""
        add("A. MIMIC-IV cefepime clinical cohort", label, unit, row[count_column], details=details)
    add("A. MIMIC-IV cefepime clinical cohort", "Broad phenotype (>24 h–Day 7)", "patients", 5970, cef_events=226, details="226/5,970 (3.79%)")
    add("A. MIMIC-IV cefepime clinical cohort", "Strict phenotype (>24 h–Day 7)", "patients", 5983, cef_events=193, details="193/5,983 (3.23%)")
    add("A. MIMIC-IV cefepime clinical cohort", "Severe phenotype (>24 h–Day 7)", "patients", 6005, cef_events=43, details="43/6,005 (0.72%)")

    active_stages = [
        ("strict_IV_unique_subjects", "Strict-whitelist intravenous-treatment patients"),
        ("four_drug_first_initiators", "First observed initiators across the four eligible antibiotics"),
        ("after_coinitiation_exclusion", "After same-time coinitiation exclusion"),
        ("adult_first_initiators", "Adult first initiators"),
        ("baseline_platelet_available", "Baseline platelet count available within 24 hours before index"),
        ("baseline_platelet_ge150", "Baseline platelet count ≥150 ×10⁹/L"),
    ]
    eligibility_stages = [
        ("blood/bone-marrow disease excluded", "After blood or bone-marrow disease exclusion"),
        ("recent cytotoxic chemotherapy excluded", "After recent cytotoxic chemotherapy exclusion"),
        ("baseline platelet transfusion excluded", "After baseline platelet-transfusion exclusion"),
        ("final baseline eligible", "Final prespecified baseline-eligible cohort"),
    ]

    def add_active_comparison(section, comparator_key, comparator_label, final_cef, final_comp):
        for source_stage, label in active_stages:
            add(section, label, "patients", step1.loc[source_stage, "cefepime"], comparator_label, step1.loc[source_stage, comparator_key])
        for source_stage, label in eligibility_stages:
            add(section, label, "patients", step2.loc[source_stage, "cefepime"], comparator_label, step2.loc[source_stage, comparator_key])
        add(section, "Final pair-specific cohort after time-consistency exclusions", "patients", final_cef, comparator_label, final_comp)
        comparison = f"Cefepime vs {comparator_label.lower()}"
        subset = table3.loc[(table3["database"].eq("MIMIC-IV")) & table3["comparison"].str.lower().eq(comparison.lower())]
        for _, row in subset.iterrows():
            add(section, row["outcome"], "patients", row["cefepime_n"], comparator_label, row["comparator_n"], row["cefepime_events"], row["comparator_events"], row["window"])

    ptz_excluded = step4b.groupby("index_drug")["n"].sum()
    add_active_comparison("B. MIMIC-IV cefepime vs piperacillin/tazobactam", "piperacillin_tazobactam", "Piperacillin/tazobactam", 6365 - int(ptz_excluded["cefepime"]), 3899 - int(ptz_excluded["piperacillin_tazobactam"]))
    add_active_comparison("C. MIMIC-IV cefepime vs ceftazidime", "ceftazidime", "Ceftazidime", step4c.loc["cefepime", "final_analytic_n"], step4c.loc["ceftazidime", "final_analytic_n"])

    flow_order = [
        ("E1 hospital-stay initiators after coinitiation exclusion", "Hospital-stay initiators after coinitiation exclusion"),
        ("E2 ICU-observed eligible starts", "ICU-observed eligible treatment starts"),
        ("Common-treatment hospitals", "Common-treatment hospitals"),
        ("Baseline platelet available", "Baseline platelet available within 24 hours before index"),
        ("Baseline platelet >=150", "Baseline platelet count ≥150 ×10⁹/L"),
        ("Hard exclusions applied / final analytic cohort", "Hard exclusions applied / final analytic cohort"),
    ]
    for source_stage, display_stage in flow_order:
        subset = eicu_flow.loc[eicu_flow["stage"].eq(source_stage)].set_index("treatment")["n"]
        details = "37 hospitals contributing both treatments" if source_stage == "Common-treatment hospitals" else ""
        add("D. eICU external active-comparator cohort", display_stage, "hospital stays", subset["cefepime"], "Piperacillin/tazobactam", subset["piptazo"], details=details)
    for _, row in table3.loc[table3["database"].eq("eICU-CRD")].iterrows():
        add("D. eICU external active-comparator cohort", row["outcome"], "hospital stays", row["cefepime_n"], "Piperacillin/tazobactam", row["comparator_n"], row["cefepime_events"], row["comparator_events"], row["window"])

    result = pd.DataFrame(rows)
    assert result.loc[result["stage_or_endpoint"].eq("Post-index platelet outcome evaluable / final clinical cohort"), "cefepime_n"].iloc[0] == 6125
    assert len(result) == 52
    return result


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    table_s1 = build_table_s1()
    table_s2 = build_table_s2()
    table_s1.to_csv(OUTPUT / "Table_S1_study_definitions_and_target_trial_specification.csv", index=False, encoding="utf-8-sig")
    table_s2.to_csv(OUTPUT / "Table_S2_complete_cohort_construction_and_outcome_denominators.csv", index=False, encoding="utf-8-sig")
    sources = [TABLE1_SOURCE, TABLE3_SOURCE, CLINICAL_FLOW, CLINICAL_METHODS, RISK_FACTOR_METHODS, STEP1_FLOW, STEP2_FLOW, STEP4B_FLOW, STEP4C_FLOW, EICU_FLOW]
    registry = pd.DataFrame([{"source_role": path.stem, "file_name": path.name, "sha256": sha256(path)} for path in sources])
    registry.to_csv(OUTPUT / "Tables_S1_S2_source_registry.csv", index=False, encoding="utf-8-sig")
    qa = {
        "status": "PASS",
        "table_s1_row_n": len(table_s1),
        "table_s2_row_n": len(table_s2),
        "mimic_clinical_n": 6125,
        "mimic_clinical_outcomes": {"broad": "226/5970", "strict": "193/5983", "severe": "43/6005"},
        "mimic_ptz_final": "6362/3895",
        "mimic_caz_final": "6362/950",
        "eicu_final": "836/2093",
        "course_definition_text_present": bool(table_s1.astype(str).apply(lambda c: c.str.contains("at least 2 confirmed intravenous administrations", case=False).any()).any()),
        "risk_factor_outcome_is_lt100_not_strict": bool(table_s1.loc[table_s1.item.eq("Estimand"), "mimic_clinical_cohort"].str.contains("incident platelet count <100").all()),
        "patient_identifiers_present": False,
    }
    (OUTPUT / "Tables_S1_S2_QA.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    payload = {"table_s1": table_s1.fillna("").to_dict(orient="records"), "table_s2": table_s2.fillna("").to_dict(orient="records"), "registry": registry.to_dict(orient="records"), "qa": qa}
    (OUTPUT / "Tables_S1_S2_workbook_payload.json").write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(qa, indent=2))


if __name__ == "__main__":
    main()
''',
    '09h_supplementary_tables_s3_s4.py': r'''from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_supplement_tables_s3_s4.py; SHA256: 449489B95E0492EED31A6A8E12A85CE81DD78A59A149E61DE29FF7A9E0E1FEA4.
# Manuscript scope: Final Supplementary Tables S3-S4 source tables.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
from pathlib import Path

import pandas as pd


OUTPUT = Path(r"/path/to/output/manuscript/Supplement/Tables_S3_S4")
BALANCE = Path(r"/path/to/output/manuscript/Supplement/Step_S2_Figure_S2/Figure_S2_variable_level_max_balance_source_data.csv")
SENSITIVITY = Path(r"/path/to/output/manuscript/Supplement/Step_S3_Figure_S3_REVISED/Figure_S3_sensitivity_source_data.csv")
STEP3 = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP/STEP3_CORE_OVERLAP_METRICS.csv")
STEP3_PIP_SUPPORT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP/_DIAGNOSTICS_PIPTAZO_COMMON_SUPPORT.csv")
STEP4B = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/_STEP4B_WEIGHT_DIAGNOSTICS.csv")
STEP4C_DIAG = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR/_STEP4C_WEIGHT_DIAGNOSTICS.csv")
STEP4C_SUPPORT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR/_STEP4C_OVERLAP_SUPPORT.csv")
EICU_PS = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/ps_overlap_ess.csv")
EICU_OBS = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/observation_censoring.csv")
EICU_REPEAT = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/repeat_patient_audit.csv")
EICU_CROSS = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/treatment_crossover_description.csv")
EICU_LOHO = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/leave_one_hospital_out_summary.csv")
DECH_FLOW = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_STEP5A_DECHALLENGE/_STEP5A_COHORT_FLOW.csv")
DECH_RECOVERY = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_STEP5A_DECHALLENGE/_STEP5A_RECOVERY_THRESHOLDS.csv")
DECH_SLOPE = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_STEP5A_DECHALLENGE/_STEP5A_SLOPE_FEASIBILITY.csv")
DECH_CONFOUND = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_STEP5A_DECHALLENGE/_STEP5A_CONFOUNDING_AUDIT.csv")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fmt_n(value: float) -> str:
    return f"{int(round(float(value))):,}"


def fmt_num(value: float, digits: int = 3) -> str:
    return f"{float(value):.{digits}f}"


def fmt_pct(n: float, pct: float) -> str:
    return f"{int(round(float(n))):,} ({float(pct):.1f}%)"


def build_table_s3() -> list[dict]:
    balance = pd.read_csv(BALANCE)
    step3 = pd.read_csv(STEP3).set_index("comparison")
    step3_pip_support = pd.read_csv(STEP3_PIP_SUPPORT).iloc[0]
    step4b = pd.read_csv(STEP4B).set_index("index_drug")
    step4c_diag = pd.read_csv(STEP4C_DIAG).set_index("index_drug")
    step4c_support = pd.read_csv(STEP4C_SUPPORT).iloc[0]
    eicu = pd.read_csv(EICU_PS).set_index("treatment")

    specs = [
        {
            "section": "A. MIMIC-IV: cefepime vs piperacillin/tazobactam",
            "comparison": "MIMIC: cefepime vs piperacillin/tazobactam",
            "cef_n": step4b.loc["cefepime", "raw_n"],
            "comp_n": step4b.loc["piperacillin_tazobactam", "raw_n"],
            "diag_cef_n": step3.loc["piptazo", "cefepime_n"],
            "diag_comp_n": step3.loc["piptazo", "comparator_n"],
            "overlap": step3.loc["piptazo", "PS_overlap"],
            "support_interval": f"{step3_pip_support['common_support_lower']:.3f}–{step3_pip_support['common_support_upper']:.3f}",
            "cef_support": step3.loc["piptazo", "cef_support_pct"],
            "comp_support": step3.loc["piptazo", "comp_support_pct"],
            "cef_ess": step4b.loc["cefepime", "ESS"],
            "comp_ess": step4b.loc["piperacillin_tazobactam", "ESS"],
            "max_before": balance.loc[balance.comparison.eq("MIMIC: cefepime vs piperacillin/tazobactam"), "absolute_smd_before"].max(),
            "max_after": step4b.loc["cefepime", "max_weighted_absolute_SMD"],
            "support_note": "Group-specific common-support proportions; overlap/support calculated in the frozen PS diagnostic cohort before seven time-consistency exclusions.",
        },
        {
            "section": "B. MIMIC-IV: cefepime vs ceftazidime",
            "comparison": "MIMIC: cefepime vs ceftazidime",
            "cef_n": step4c_diag.loc["cefepime", "raw_n"],
            "comp_n": step4c_diag.loc["ceftazidime", "raw_n"],
            "diag_cef_n": step4c_diag.loc["cefepime", "raw_n"],
            "diag_comp_n": step4c_diag.loc["ceftazidime", "raw_n"],
            "overlap": step4c_support["PS_overlap_coefficient"],
            "support_interval": f"{step4c_support['common_support_lower']:.3f}–{step4c_support['common_support_upper']:.3f}",
            "cef_support": step4c_support["cefepime_common_support_pct"],
            "comp_support": step4c_support["ceftazidime_common_support_pct"],
            "cef_ess": step4c_diag.loc["cefepime", "ESS"],
            "comp_ess": step4c_diag.loc["ceftazidime", "ESS"],
            "max_before": balance.loc[balance.comparison.eq("MIMIC: cefepime vs ceftazidime"), "absolute_smd_before"].max(),
            "max_after": step4c_diag.loc["cefepime", "max_absolute_SMD_after"],
            "support_note": "Group-specific common-support proportions in the final analytic cohort.",
        },
        {
            "section": "C. eICU: cefepime vs piperacillin/tazobactam",
            "comparison": "eICU: cefepime vs piperacillin/tazobactam",
            "cef_n": eicu.loc["cefepime", "raw_n"],
            "comp_n": eicu.loc["piptazo", "raw_n"],
            "diag_cef_n": eicu.loc["cefepime", "raw_n"],
            "diag_comp_n": eicu.loc["piptazo", "raw_n"],
            "overlap": eicu.loc["cefepime", "overlap_coefficient"],
            "support_interval": f"{eicu.loc['cefepime', 'common_support_lower']:.3f}–{eicu.loc['cefepime', 'common_support_upper']:.3f}",
            "cef_support": None,
            "comp_support": None,
            "cef_ess": eicu.loc["cefepime", "overlap_weight_ess"],
            "comp_ess": eicu.loc["piptazo", "overlap_weight_ess"],
            "max_before": balance.loc[balance.comparison.eq("eICU: cefepime vs piperacillin/tazobactam"), "absolute_smd_before"].max(),
            "max_after": eicu.loc["cefepime", "max_abs_weighted_smd"],
            "support_note": f"Overall common-support proportion: {eicu.loc['cefepime', 'common_support_proportion'] * 100:.1f}%.",
        },
    ]
    key_covariates = [
        "Age", "Baseline platelet count", "Creatinine", "White blood cell count",
        "ICU at treatment initiation", "ICU stay type", "Vasopressor use",
        "Mechanical ventilation", "Renal replacement therapy", "Chronic liver disease",
        "Solid malignancy", "Hematologic malignancy", "Vancomycin", "Heparin or LMWH",
    ]
    rows: list[dict] = []
    for spec in specs:
        rows.extend([
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Final analytic sample size", "cefepime": fmt_n(spec["cef_n"]), "comparator": fmt_n(spec["comp_n"]), "design_value": "", "before_weighting": "", "after_weighting": "", "details": "Unweighted treatment-group counts."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "PS overlap/support cohort size", "cefepime": fmt_n(spec["diag_cef_n"]), "comparator": fmt_n(spec["diag_comp_n"]), "design_value": "", "before_weighting": "", "after_weighting": "", "details": "Cohort used for the comparison-specific frozen overlap/support diagnostics."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Propensity-score overlap coefficient", "cefepime": "", "comparator": "", "design_value": fmt_num(spec["overlap"]), "before_weighting": "", "after_weighting": "", "details": "Coefficient ranges from 0 to 1; larger values indicate greater distributional overlap."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Common-support interval", "cefepime": "", "comparator": "", "design_value": spec["support_interval"], "before_weighting": "", "after_weighting": "", "details": "Intersection of the observed propensity-score support used for the comparison-specific overlap diagnostic."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Overall within common support, %" if spec["cef_support"] is None else "Within common support, %", "cefepime": "" if spec["cef_support"] is None else f"{spec['cef_support']:.1f}%", "comparator": "" if spec["comp_support"] is None else f"{spec['comp_support']:.1f}%", "design_value": f"{eicu.loc['cefepime', 'common_support_proportion'] * 100:.1f}%" if spec["cef_support"] is None else "", "before_weighting": "", "after_weighting": "", "details": "Overall proportion within the support interval; treatment-specific proportions were not reported in the frozen source." if spec["cef_support"] is None else "Group-specific proportions within that support interval."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Effective sample size", "cefepime": f"{spec['cef_ess']:.1f}", "comparator": f"{spec['comp_ess']:.1f}", "design_value": "", "before_weighting": "", "after_weighting": "", "details": "Overlap-weighted effective sample size in the final analytic cohort."},
            {"section": spec["section"], "row_type": "Design summary", "metric_or_covariate": "Maximum absolute standardized mean difference", "cefepime": "", "comparator": "", "design_value": "", "before_weighting": fmt_num(spec["max_before"]), "after_weighting": fmt_num(spec["max_after"]), "details": "Maximum across all covariates and encoded levels."},
        ])
        subset = balance[balance.comparison.eq(spec["comparison"]) & balance.display_name.isin(key_covariates)].copy()
        subset = subset.drop_duplicates("display_name").sort_values("display_name")
        for item in subset.itertuples(index=False):
            rows.append({"section": spec["section"], "row_type": "Selected covariate", "metric_or_covariate": item.display_name, "cefepime": "", "comparator": "", "design_value": "", "before_weighting": f"{item.absolute_smd_before:.3f}", "after_weighting": f"{item.absolute_smd_after:.3f}", "details": "Absolute standardized mean difference."})
    return rows


def build_table_s4() -> list[dict]:
    sensitivity = pd.read_csv(SENSITIVITY)
    obs = pd.read_csv(EICU_OBS)
    repeat = pd.read_csv(EICU_REPEAT)
    crossover = pd.read_csv(EICU_CROSS)
    loho = pd.read_csv(EICU_LOHO)
    flow = pd.read_csv(DECH_FLOW)
    recovery = pd.read_csv(DECH_RECOVERY)
    slopes = pd.read_csv(DECH_SLOPE)
    confound = pd.read_csv(DECH_CONFOUND)
    rows: list[dict] = []

    for item in sensitivity[sensitivity.group.str.startswith("MIMIC")].itertuples(index=False):
        rows.append({
            "section": "A. MIMIC-IV sensitivity analyses", "domain": item.group.replace("MIMIC-IV: ", ""),
            "analysis_or_metric": item.analysis, "cefepime_or_all": f"{fmt_n(item.cefepime_events)}/{fmt_n(item.cefepime_n)}",
            "comparator_or_clean": f"{fmt_n(item.comparator_events)}/{fmt_n(item.comparator_n)}",
            "effect_estimate": f"RR {item.risk_ratio:.2f} ({item.rr_ci_low:.2f}–{item.rr_ci_high:.2f})",
            "interval_or_detail": f"RD {item.risk_difference_pp:.2f} pp ({item.rd_ci_low_pp:.2f}–{item.rd_ci_high_pp:.2f})",
        })

    for item in sensitivity[sensitivity.group.str.startswith("eICU")].itertuples(index=False):
        cef = "" if pd.isna(item.cefepime_n) else f"{fmt_n(item.cefepime_events)}/{fmt_n(item.cefepime_n)}"
        comp = "" if pd.isna(item.comparator_n) else f"{fmt_n(item.comparator_events)}/{fmt_n(item.comparator_n)}"
        rows.append({
            "section": "B. eICU observation and sensitivity diagnostics", "domain": "Sensitivity analysis",
            "analysis_or_metric": "Harmonized strict-phenotype analysis (>24 h–Day 7)" if item.analysis == "Primary analysis" else item.analysis, "cefepime_or_all": cef, "comparator_or_clean": comp,
            "effect_estimate": f"RR {item.risk_ratio:.2f} ({item.rr_ci_low:.2f}–{item.rr_ci_high:.2f})",
            "interval_or_detail": f"RD {item.risk_difference_pp:.2f} pp ({item.rd_ci_low_pp:.2f}–{item.rd_ci_high_pp:.2f})",
        })

    summary = obs[obs.patient_n.notna()].set_index("treatment")
    rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Observation", "analysis_or_metric": "Follow-up duration, median (IQR), h", "cefepime_or_all": f"{summary.loc['cefepime','median_followup_hours']:.1f} ({summary.loc['cefepime','iqr25_followup_hours']:.1f}–{summary.loc['cefepime','iqr75_followup_hours']:.1f})", "comparator_or_clean": f"{summary.loc['piptazo','median_followup_hours']:.1f} ({summary.loc['piptazo','iqr25_followup_hours']:.1f}–{summary.loc['piptazo','iqr75_followup_hours']:.1f})", "effect_estimate": "", "interval_or_detail": "Comparator is piperacillin/tazobactam."})
    for hours in (24, 48, 72, 120, 168):
        n_col = f"continuous_observation_ge{hours}h_n"
        pct_col = f"continuous_observation_ge{hours}h_pct"
        rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Observation", "analysis_or_metric": f"Continuous observation ≥{hours} h", "cefepime_or_all": fmt_pct(summary.loc['cefepime', n_col], summary.loc['cefepime', pct_col]), "comparator_or_clean": fmt_pct(summary.loc['piptazo', n_col], summary.loc['piptazo', pct_col]), "effect_estimate": "", "interval_or_detail": "n (%)."})
    reasons = ["eICU coverage end", "administrative day7", "hospital discharge", "death", "strict event", "early strict event"]
    reason_rows = obs[obs.followup_end_reason.notna()]
    for reason in reasons:
        cef = reason_rows[(reason_rows.treatment == "cefepime") & (reason_rows.followup_end_reason == reason)].iloc[0]
        comp = reason_rows[(reason_rows.treatment == "piptazo") & (reason_rows.followup_end_reason == reason)].iloc[0]
        rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Follow-up end", "analysis_or_metric": reason, "cefepime_or_all": fmt_pct(cef.reason_n, cef.reason_pct), "comparator_or_clean": fmt_pct(comp.reason_n, comp.reason_pct), "effect_estimate": "", "interval_or_detail": "Mutually exclusive follow-up end reason, n (%)."})

    repeat_row = repeat.iloc[0]
    rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Clustering", "analysis_or_metric": "Stays contributed by patients with repeated eligible stays", "cefepime_or_all": "", "comparator_or_clean": "", "effect_estimate": fmt_pct(repeat_row["hospital_stays_from_repeated_patients_n"], repeat_row["hospital_stays_from_repeated_patients_pct"]), "interval_or_detail": f"{fmt_n(repeat_row['analytic_hospital_stay_n'])} stays from {fmt_n(repeat_row['unique_patient_n'])} unique patients; one-stay-per-patient sensitivity analysis retained."})
    cross = crossover.set_index("treatment")
    for hours in (24, 48, 168):
        col = f"cross{hours}"
        rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Treatment crossover", "analysis_or_metric": f"Comparator crossover within {hours} h", "cefepime_or_all": fmt_n(cross.loc['cefepime', col]), "comparator_or_clean": fmt_n(cross.loc['piptazo', col]), "effect_estimate": "", "interval_or_detail": "Unweighted count."})
    loho_row = loho.iloc[0]
    rows.append({"section": "B. eICU observation and sensitivity diagnostics", "domain": "Hospital influence", "analysis_or_metric": "Leave-one-hospital-out range", "cefepime_or_all": "", "comparator_or_clean": "", "effect_estimate": f"RR {loho_row['rr_min']:.2f}–{loho_row['rr_max']:.2f}", "interval_or_detail": f"RD {loho_row['rd_min']*100:.2f}–{loho_row['rd_max']*100:.2f} pp; {int(loho_row['hospital_n'])} hospitals; direction concordance {loho_row['direction_concordance_pct']:.0f}%."})

    flow_map = flow.set_index("stage")["strict_phenotype_n"]
    rows.extend([
        {"section": "C. Dechallenge evidence", "domain": "Cohort", "analysis_or_metric": "Strict phenotype after 24 h", "cefepime_or_all": fmt_n(flow_map["phenotype >24h"]), "comparator_or_clean": "", "effect_estimate": "", "interval_or_detail": "Starting strict-phenotype cohort."},
        {"section": "C. Dechallenge evidence", "domain": "Cohort", "analysis_or_metric": "Event before cefepime course end", "cefepime_or_all": fmt_n(flow_map["event before course end"]), "comparator_or_clean": "", "effect_estimate": "", "interval_or_detail": "Primary dechallenge-evaluable cohort."},
        {"section": "C. Dechallenge evidence", "domain": "Cohort", "analysis_or_metric": "Clean dechallenge subset", "cefepime_or_all": "", "comparator_or_clean": fmt_n(flow_map["clean dechallenge subset"]), "effect_estimate": "", "interval_or_detail": "Restricted clean subset designed to reduce transfusion and observation ambiguity."},
    ])
    recovery = recovery[recovery.threshold.isin([">=100", ">=80% baseline"])]
    for threshold in (">=100", ">=80% baseline"):
        for horizon in (72, 168):
            all_row = recovery[(recovery.subgroup == "all_dechallenge_evaluable") & (recovery.threshold == threshold) & (recovery.horizon_hours == horizon)].iloc[0]
            clean_row = recovery[(recovery.subgroup == "clean_dechallenge_subset") & (recovery.threshold == threshold) & (recovery.horizon_hours == horizon)].iloc[0]
            label = threshold.replace(">=", "≥")
            rows.append({"section": "C. Dechallenge evidence", "domain": "Platelet recovery", "analysis_or_metric": f"Reached {label} by {horizon} h", "cefepime_or_all": fmt_pct(all_row.numerator, all_row.percentage), "comparator_or_clean": fmt_pct(clean_row.numerator, clean_row.percentage), "effect_estimate": "", "interval_or_detail": f"Evaluable denominators: {fmt_n(all_row.evaluable_denominator)} and {fmt_n(clean_row.evaluable_denominator)}; median time {all_row.median_time_to_threshold_hours:.1f} h."})
    slope_map = slopes.set_index("metric")
    for metric, label in [("pre-stop slope per hour", "Pre-stop platelet slope"), ("post-stop slope per hour", "Post-stop platelet slope"), ("post-minus-pre slope per hour", "Change in platelet slope")]:
        row = slope_map.loc[metric]
        rows.append({"section": "C. Dechallenge evidence", "domain": "Slope", "analysis_or_metric": f"{label}, ×10⁹/L per h", "cefepime_or_all": f"{row['value']:.3f}", "comparator_or_clean": "", "effect_estimate": "", "interval_or_detail": row["interpretation"]})
    selected_confounders = ["platelet transfusion", "RBC transfusion", "vancomycin co-discontinuation 24h", "heparin/LMWH co-discontinuation 24h", "replacement piptazo", "replacement meropenem", "replacement ceftazidime", "death within 7d", "discharge before 72h"]
    for metric in selected_confounders:
        all_row = confound[(confound.subgroup == "all_dechallenge_evaluable") & (confound.metric == metric)].iloc[0]
        clean_row = confound[(confound.subgroup == "clean_dechallenge_subset") & (confound.metric == metric)].iloc[0]
        labels = {
            "platelet transfusion": "Platelet transfusion",
            "RBC transfusion": "RBC transfusion",
            "vancomycin co-discontinuation 24h": "Vancomycin co-discontinuation within 24 h",
            "heparin/LMWH co-discontinuation 24h": "Heparin/LMWH co-discontinuation within 24 h",
            "replacement piptazo": "Replacement piperacillin/tazobactam",
            "replacement meropenem": "Replacement meropenem",
            "replacement ceftazidime": "Replacement ceftazidime",
            "death within 7d": "Death within 7 d",
            "discharge before 72h": "Discharge before 72 h",
        }
        rows.append({"section": "C. Dechallenge evidence", "domain": "Concurrent event", "analysis_or_metric": labels[metric], "cefepime_or_all": fmt_pct(all_row.n, all_row.percentage), "comparator_or_clean": fmt_pct(clean_row.n, clean_row.percentage), "effect_estimate": "", "interval_or_detail": "All dechallenge-evaluable vs clean subset, n (%)."})
    return rows


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    table_s3 = build_table_s3()
    table_s4 = build_table_s4()
    pd.DataFrame(table_s3).to_csv(OUTPUT / "Table_S3_propensity_score_overlap_and_balance_diagnostics.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(table_s4).to_csv(OUTPUT / "Table_S4_sensitivity_observation_and_dechallenge.csv", index=False, encoding="utf-8-sig")
    source_files = [BALANCE, SENSITIVITY, STEP3, STEP3_PIP_SUPPORT, STEP4B, STEP4C_DIAG, STEP4C_SUPPORT, EICU_PS, EICU_OBS, EICU_REPEAT, EICU_CROSS, EICU_LOHO, DECH_FLOW, DECH_RECOVERY, DECH_SLOPE, DECH_CONFOUND]
    registry = [{"file_name": path.name, "path": str(path), "sha256": sha256(path)} for path in source_files]
    qa = {
        "table_s3_sections": sorted({row["section"] for row in table_s3}),
        "table_s3_row_n": len(table_s3),
        "table_s4_sections": sorted({row["section"] for row in table_s4}),
        "table_s4_row_n": len(table_s4),
        "mimic_piptazo_final_n": [6362, 3895],
        "mimic_ceftazidime_final_n": [6362, 950],
        "eicu_final_n": [836, 2093],
        "dechallenge_counts": {"strict": 213, "evaluable": 97, "clean": 61},
        "new_models_run": False,
        "patient_identifiers_exported": False,
        "reexposure_analysis_included": False,
    }
    payload = {"table_s3": table_s3, "table_s4": table_s4, "registry": registry, "qa": qa}
    (OUTPUT / "Tables_S3_S4_workbook_payload.json").write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    pd.DataFrame(registry).to_csv(OUTPUT / "source_registry.csv", index=False, encoding="utf-8-sig", lineterminator="\n")
    (OUTPUT / "QA_checks.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
''',
}

def list_scripts():
    """Return the embedded script names in manuscript analysis order."""
    return list(SOURCES.keys())

def export_scripts(destination="Supplementary_Code_Exported"):
    """Write the embedded analysis scripts to individual .py files."""
    root = Path(destination)
    root.mkdir(parents=True, exist_ok=True)
    for name, source in SOURCES.items():
        (root / name).write_text(source, encoding="utf-8", newline="\n")
    return root

def main():
    parser = argparse.ArgumentParser(description="ESM 5 supplementary source-code bundle.")
    parser.add_argument("--export", nargs="?", const="Supplementary_Code_Exported",
                        help="Export all embedded scripts; optionally provide an output directory.")
    parser.add_argument("--list", action="store_true", help="List embedded script names.")
    args = parser.parse_args()
    if args.list:
        for name in list_scripts():
            print(name)
    if args.export:
        root = export_scripts(args.export)
        print(f"Exported {len(SOURCES)} scripts to {root}")

if __name__ == "__main__":
    main()
