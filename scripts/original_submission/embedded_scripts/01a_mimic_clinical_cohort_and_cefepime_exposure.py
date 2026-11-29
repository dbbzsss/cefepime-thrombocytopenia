from __future__ import annotations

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
