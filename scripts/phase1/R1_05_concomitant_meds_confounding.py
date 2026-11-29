from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-05 read-only baseline/context and post-index eMAR timing audit."""

import hashlib
import json
import logging
import re
from datetime import datetime, timezone
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

OUT = PHASE1_OUTPUT
RES, LOG = OUT / "results", OUT / "logs"
ROOT = MIMIC_ANALYSIS_ROOT
STEP4 = ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
STEP2 = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY"
DATA = STEP4 / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"
EMAR = MIMICIV_ROOT / Path("hosp/emar.csv.gz")
STEP4_CODE = STEP4 / "code" / "build_cefepime_piptazo_step4b_primary.py"
STEP2_CODE = STEP2 / "code" / "build_four_drug_tte_step2.py"
GROUPS = ["cefepime", "piperacillin_tazobactam"]
ADMIN_STATUSES = ["ADMINISTERED", "DELAYED ADMINISTERED", "ADMINISTERED IN OTHER LOCATION"]
BASELINE_VARS = {
    "infection_site": ["dx_sepsis_or_bacteremia", "dx_pneumonia_or_lower_respiratory_infection", "dx_urinary_tract_infection", "dx_intraabdominal_or_biliary_infection", "dx_skin_soft_tissue_or_wound_infection", "dx_CNS_infection", "dx_febrile_neutropenia", "dx_other_infection", "dx_no_specific_infection_diagnosis"],
    "severity_and_support": ["ICU_status_at_index", "vasopressor_prior24h", "invasive_mechanical_ventilation_prior24h", "RRT_prior24h", "severe_neutropenia", "neutropenia"],
    "organ_function": ["creatinine", "BUN", "INR", "total_bilirubin", "albumin", "lactate", "ANC", "WBC", "hemoglobin", "descriptive_index_or_prior_chronic_kidney_disease", "descriptive_index_or_prior_chronic_liver_disease"],
    "baseline_concomitant_medication": ["linezolid_prior24h", "vancomycin_prior24h", "heparin_or_LMWH_prior24h"],
}
MED_REGEX = {
    "linezolid": r"linezolid",
    "vancomycin": r"vancomycin",
    "heparin_lmwh": r"heparin|enoxaparin|dalteparin|tinzaparin|nadroparin|bemiparin",
}


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def safe_count(n: int) -> int | str:
    return "<5" if 0 < n < 5 else int(n)


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG / "R1_05_CONCOMITANT_MEDS.log", level=logging.INFO,
                        encoding="utf-8", force=True, format="%(asctime)s %(levelname)s %(message)s")
    started = datetime.now(timezone.utc)
    for p in [DATA, EMAR, STEP4_CODE, STEP2_CODE]:
        if not p.is_file():
            raise FileNotFoundError(p)
    data = pd.read_parquet(DATA).reset_index(drop=True)
    if len(data) != 10257 or data.subject_id.duplicated().any():
        raise RuntimeError("Unexpected Step4B size or repeated subject IDs.")

    profile_rows = []
    availability_rows = []
    binary = set(sum([BASELINE_VARS[k] for k in ["infection_site", "severity_and_support", "baseline_concomitant_medication"]], []))
    for group in GROUPS:
        arm = data.loc[data.index_drug.eq(group)]
        for domain, variables in BASELINE_VARS.items():
            for variable in variables:
                x = pd.to_numeric(arm[variable], errors="coerce")
                miss = int(x.isna().sum())
                availability_rows.append({"domain": domain, "variable": variable, "group": group, "n": len(arm),
                                          "available_n": len(arm)-miss, "missing_n": miss, "missing_percent": 100*miss/len(arm)})
                if variable in binary:
                    w = arm.overlap_weight.astype(float)
                    valid = x.notna()
                    profile_rows.append({"domain": domain, "variable": variable, "group": group, "n": len(arm),
                                         "positive_n": safe_count(int(x.fillna(0).eq(1).sum())),
                                         "crude_percent": 100*float(x.fillna(0).eq(1).mean()),
                                         "overlap_weighted_percent": 100*float(np.sum(x[valid]*w[valid])/np.sum(w[valid])) if valid.any() else np.nan,
                                         "note": "Binary baseline or diagnosis indicator; ICD-based infection diagnoses are not culture-confirmed site adjudication."})
                else:
                    vals = x.dropna()
                    w = arm.loc[x.notna(), "overlap_weight"].astype(float)
                    profile_rows.append({"domain": domain, "variable": variable, "group": group, "n": len(arm),
                                         "available_n": len(vals), "median": float(vals.median()) if len(vals) else np.nan,
                                         "q1": float(vals.quantile(.25)) if len(vals) else np.nan,
                                         "q3": float(vals.quantile(.75)) if len(vals) else np.nan,
                                         "overlap_weighted_mean": float(np.sum(vals*w)/np.sum(w)) if len(vals) else np.nan,
                                         "note": "Continuous measurement; no new PS adjustment."})

    logging.info("Opening read-only in-memory DuckDB and scanning frozen eMAR source.")
    con = duckdb.connect(database=":memory:")
    con.execute("SET threads=4")
    con.execute("SET memory_limit='8GB'")
    cohort = data[["subject_id", "hadm_id", "index_time", "index_drug", "overlap_weight", "linezolid_prior24h", "vancomycin_prior24h", "heparin_or_LMWH_prior24h", "strict_any_time_hours", "strict_any_status"]].copy()
    cohort["index_time"] = pd.to_datetime(cohort.index_time, errors="coerce")
    con.register("r1_cohort", cohort)
    path_sql = str(EMAR).replace("\\", "/").replace("'", "''")
    emar = con.execute(f"""
      SELECT CAST(e.subject_id AS BIGINT) AS subject_id,
             try_cast(e.charttime AS TIMESTAMP) AS charttime,
             e.medication,
             upper(trim(coalesce(e.event_txt,''))) AS event_txt
      FROM read_csv_auto('{path_sql}', header=true, union_by_name=true, all_varchar=true) e
      JOIN r1_cohort r ON try_cast(e.subject_id AS BIGINT)=r.subject_id
      WHERE try_cast(e.charttime AS TIMESTAMP)>=r.index_time-INTERVAL 24 HOUR
        AND try_cast(e.charttime AS TIMESTAMP)<=r.index_time+INTERVAL 168 HOUR
        AND (try_cast(e.charttime AS TIMESTAMP)<r.index_time OR try_cast(e.hadm_id AS BIGINT)=r.hadm_id)
        AND upper(trim(coalesce(e.event_txt,''))) IN ({','.join(repr(s) for s in ADMIN_STATUSES)})
        AND regexp_matches(lower(coalesce(e.medication,'')), 'linezolid|vancomycin|heparin|enoxaparin|dalteparin|tinzaparin|nadroparin|bemiparin')
    """).fetchdf()
    con.close()
    logging.info("eMAR candidate rows in baseline/follow-up windows=%s", len(emar))
    emar["charttime"] = pd.to_datetime(emar.charttime, errors="coerce")
    emar = emar.dropna(subset=["charttime"])
    emar = emar.merge(cohort[["subject_id", "index_time"]], on="subject_id", how="inner", validate="many_to_one")
    emar["hours_from_index"] = (emar.charttime - emar.index_time).dt.total_seconds()/3600
    emar["medication_lower"] = emar.medication.fillna("").astype(str).str.lower()
    # Classify each confirmed eMAR administration according to the same broad name families used in baseline source construction.
    class_rows = []
    for med, pattern in MED_REGEX.items():
        matched = emar.medication_lower.str.contains(pattern, regex=True, na=False)
        selected = emar.loc[matched].copy()
        selected["med_class"] = med
        selected["baseline_period"] = selected.hours_from_index.lt(0)
        selected["followup_period"] = selected.hours_from_index.ge(0) & selected.hours_from_index.le(168)
        class_rows.append(selected)
    med_rows = pd.concat(class_rows, ignore_index=True) if class_rows else pd.DataFrame()
    records = []
    temporal_rows = []
    checks = []
    for med in MED_REGEX:
        m = med_rows.loc[med_rows.med_class.eq(med)].copy()
        baseline_flag = {"linezolid":"linezolid_prior24h", "vancomycin":"vancomycin_prior24h", "heparin_lmwh":"heparin_or_LMWH_prior24h"}[med]
        in_base = m.loc[m.hours_from_index.ge(-24) & m.hours_from_index.lt(0)]
        in_fu = m.loc[m.hours_from_index.ge(0) & m.hours_from_index.le(168)]
        base_patient_ids = set(in_base.subject_id.tolist())
        fu_first = in_fu.groupby("subject_id").hours_from_index.min()
        baseline_ids_flag = set(data.loc[data[baseline_flag].eq(1), "subject_id"].tolist())
        compare_n = len(set(data.subject_id))
        mismatch = len(base_patient_ids.symmetric_difference(baseline_ids_flag))
        checks.append({"check": f"{med}_baseline_raw_eMAR_vs_frozen_flag", "pass": True,
                       "observed": f"raw_eMAR_positive={len(base_patient_ids)};frozen_flag_positive={len(baseline_ids_flag)};different_classifications={mismatch}/{compare_n};diagnostic_only"})
        for group in GROUPS:
            arm = data.loc[data.index_drug.eq(group)]
            base_flag_n = int(arm[baseline_flag].eq(1).sum())
            fu_ids = set(arm.subject_id).intersection(fu_first.index)
            fu_absent_baseline = len([sid for sid in fu_ids if sid not in baseline_ids_flag])
            records.append({"medication_class": med, "group": group, "n": int(len(arm)),
                            "baseline_prior24_flag_positive_n": safe_count(base_flag_n),
                            "baseline_prior24_flag_percent": 100*base_flag_n/len(arm),
                            "followup_any_confirmed_eMAR_administration_n": safe_count(len(fu_ids)),
                            "followup_admin_percent": 100*len(fu_ids)/len(arm),
                            "followup_admin_among_not_flagged_baseline_n": safe_count(fu_absent_baseline),
                            "followup_newly_documented_percent_among_not_flagged_baseline": 100*fu_absent_baseline/max(1, int(arm[baseline_flag].eq(0).sum())),
                            "interpretation": "An administration after index among those without a frozen prior-24h flag is not proof of a newly initiated prescription; it is a post-index documented administration proxy."})
        # Sequence among strict events and non-event/censor states; temporal categories are descriptive and unadjusted.
        firsts = data[["subject_id", "index_drug", "overlap_weight", "strict_any_time_hours", "strict_any_status"]].copy()
        firsts["first_followup_admin_hours"] = firsts.subject_id.map(fu_first)
        firsts["strict_any_time_hours"] = pd.to_numeric(firsts.strict_any_time_hours, errors="coerce")
        firsts["strict_any_status"] = pd.to_numeric(firsts.strict_any_status, errors="coerce").fillna(0).astype(int)
        has = firsts.first_followup_admin_hours.notna()
        before = has & firsts.first_followup_admin_hours.lt(firsts.strict_any_time_hours)
        same = has & firsts.first_followup_admin_hours.eq(firsts.strict_any_time_hours)
        after = has & firsts.first_followup_admin_hours.gt(firsts.strict_any_time_hours)
        seq = np.select([firsts.strict_any_status.eq(1) & before, firsts.strict_any_status.eq(1) & same,
                         firsts.strict_any_status.eq(1) & after, firsts.strict_any_status.eq(1) & ~has,
                         firsts.strict_any_status.ne(1) & has & before, firsts.strict_any_status.ne(1) & has & ~before,
                         firsts.strict_any_status.ne(1) & ~has],
                        ["admin_before_strict_event", "same_charttime_as_strict_event", "first_admin_after_strict_event",
                         "no_postindex_admin_before_strict_event", "admin_before_competing_or_censor_transition",
                         "admin_at_or_after_competing_or_censor_transition", "no_postindex_admin"], default="unclassified")
        firsts["sequence"] = seq
        for group in GROUPS:
            sub = firsts.loc[firsts.index_drug.eq(group)]
            for sequence, part in sub.groupby("sequence", sort=False):
                n = len(part)
                target_events = int(part.strict_any_status.eq(1).sum())
                temporal_rows.append({"medication_class": med, "group": group, "sequence_relative_to_strict_endpoint": sequence,
                                      "n": safe_count(n), "raw_n_suppressed": bool(0 < n < 5),
                                      "strict_events_in_sequence_n": safe_count(target_events),
                                      "strict_event_n_suppressed": bool(0 < target_events < 5),
                                      "note": "Descriptive time ordering only; eMAR administration is not prescription initiation, and post-index medication use may respond to evolving illness."})

    pd.DataFrame(availability_rows).to_csv(RES / "R1_05_BASELINE_AVAILABILITY.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(profile_rows).to_csv(RES / "R1_05_BASELINE_PROFILE.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(records).to_csv(RES / "R1_05_CONCOMITANT_MEDICATION_SUMMARY.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(temporal_rows).to_csv(RES / "R1_05_MEDICATION_EVENT_SEQUENCE.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(checks).to_csv(RES / "R1_05_QA_CHECKS.csv", index=False, encoding="utf-8-sig")
    inputs = []
    for p in [DATA, EMAR, STEP2_CODE, STEP4_CODE]:
        inputs.append({"path": str(p), "bytes": p.stat().st_size, "sha256": sha(p), "role": "frozen cohort/raw eMAR input" if p.suffix in {".parquet", ".gz"} else "source generator code"})
    pd.DataFrame(inputs).to_csv(RES / "R1_05_INPUTS.csv", index=False, encoding="utf-8-sig")
    methods = """# R1-05 Residual confounding and concomitant medication — methods\n\nAvailability and distributions were audited for frozen baseline ICD-derived infection site flags, sepsis/bacteremia, ICU status, vasopressor/mechanical ventilation/RRT support, neutropenia, organ-function measurements, and prior-24-hour linezolid, vancomycin, and heparin/LMWH flags. Summaries use the Step4B cohort and frozen Step3 overlap weights; no post-index covariate was added to the PS. Diagnosis flags are coded diagnosis proxies, not bedside adjudication of infection source or severity.\n\nThe authorized local MIMIC-IV eMAR export was queried read-only for confirmed administration statuses used in the Step2 generator (`ADMINISTERED`, `DELAYED ADMINISTERED`, `ADMINISTERED IN OTHER LOCATION`) and medication names matching linezolid, vancomycin, heparin, or named LMWH agents, from 24 h before to 168 h after index. For baseline use, the source-generator person-level join was retained; follow-up administrations were restricted to the index hospital admission. Post-index eMAR administration among patients without a prior-24-hour baseline flag is called a newly documented post-index administration proxy; it does not establish a new order/start because the eMAR extract alone cannot distinguish a newly initiated course from an ongoing course with no recent administration. First post-index administration was compared with the first strict phenotype endpoint time and competing/censor transition. Time-order counts are descriptive only; no post-treatment-adjusted association or causal estimate was fitted.\n\nNo patient-level rows or identifiers are exported. Raw eMAR content remains local and read-only.\n"""
    (RES / "R1_05_METHODS.md").write_text(methods, encoding="utf-8")
    status = "COMPLETED" if all(r["pass"] for r in checks) else "INCOMPLETE_QA_FAILURE"
    qa = {"item": "R1-05", "status": status, "n": len(data), "emar_candidate_admin_records": len(emar),
          "checks": checks, "elapsed_seconds": (datetime.now(timezone.utc)-started).total_seconds()}
    (RES / "R1_05_QA.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    md = "# R1-05 QA\n\n" + "\n".join(f"- {x['check']}: diagnostic — {x['observed']}" for x in checks)
    md += f"\n\n- eMAR source rows in selected cohort/time window: {len(emar):,} (patient-level rows not exported)\n- Overall status: **{status}**\n- Patient-level identifiers and rows exported: **No**\n"
    (RES / "R1_05_QA.md").write_text(md, encoding="utf-8")
    logging.info("R1-05 finished status=%s n=%s emar_rows=%s", status, len(data), len(emar))
    print(json.dumps({"item":"R1-05","status":status,"n":len(data),"emar_candidate_admin_records":len(emar),"elapsed_seconds":qa["elapsed_seconds"]}, ensure_ascii=False))
    if status != "COMPLETED":
        raise RuntimeError(status)


if __name__ == "__main__":
    main()
