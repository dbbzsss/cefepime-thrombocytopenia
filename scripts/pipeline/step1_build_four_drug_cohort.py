from __future__ import annotations

from public_config import *  # portable path configuration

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
PROJECT = MIMIC_PROJECT_ROOT
RAW = MIMICIV_ROOT
OUTPUT = MIMIC_ANALYSIS_ROOT / Path("MIMIC_FOUR_DRUG_TTE_STEP1_NEW_USER_COHORT")
WORK_DB = PROJECT / "four_drug_tte_step1.duckdb"
SPREADSHEET_SKILL = SPREADSHEET_SKILL_PATH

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
- Independent review: luna_worker reconciliation is added after formal outputs are frozen.
- Skill used: spreadsheets ({SPREADSHEET_SKILL}); rules applied: artifact-tool workbook authoring, scientific/healthcare tab separation, typed values, visual verification.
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
