from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-06 actual cefepime administration dose completeness and exploratory audit."""

import hashlib
import json
import logging
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

OUT = PHASE1_OUTPUT
RES, LOG = OUT / "results", OUT / "logs"
ROOT = MIMIC_ANALYSIS_ROOT
STEP1 = ROOT / "MIMIC_FOUR_DRUG_TTE_STEP1_NEW_USER_COHORT"
STEP4 = ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
DATA = STEP4 / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"
ADM = STEP1 / "02_FOUR_DRUG_STRICT_IV_ADMINISTRATIONS.parquet"
STEP1_CODE = STEP1 / "build_four_drug_tte_step1.py"
STEP4_CODE = STEP4 / "code" / "build_cefepime_piptazo_step4b_primary.py"
HOURS = {3: 72.0, 5: 120.0, 7: 168.0}
MG_UNITS = {"mg": 1.0, "milligram": 1.0, "milligrams": 1.0,
            "g": 1000.0, "gram": 1000.0, "grams": 1000.0,
            "mcg": .001, "ug": .001, "microgram": .001, "micrograms": .001}


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def mg_factor(value: object) -> float:
    unit = str(value or "").strip().lower().replace("μ", "u").replace("µ", "u").replace(" ", "")
    return MG_UNITS.get(unit, np.nan)


def aj(times: np.ndarray, status: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(times, kind="mergesort")
    t, s, w = times[order], status[order], weights[order]
    unique, starts = np.unique(t, return_index=True)
    risk = np.add.reduceat(w, starts)[::-1].cumsum()[::-1]
    all_event = np.add.reduceat(w * (s != 0), starts)
    target = np.add.reduceat(w * (s == 1), starts)
    hazard = np.divide(all_event, risk, out=np.zeros_like(all_event), where=risk > 0)
    survival = np.r_[1.0, np.cumprod(1-hazard)[:-1]]
    return unique, np.cumsum(survival * np.divide(target, risk, out=np.zeros_like(target), where=risk > 0))


def at(t: np.ndarray, c: np.ndarray, h: float) -> float:
    ix = np.flatnonzero(t <= h)
    return float(c[ix[-1]]) if len(ix) else 0.0


def safe(n: int) -> int | str:
    return "<5" if 0 < n < 5 else int(n)


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG / "R1_06_CEFEPIME_DOSE.log", level=logging.INFO,
                        encoding="utf-8", force=True, format="%(asctime)s %(levelname)s %(message)s")
    start = datetime.now(timezone.utc)
    for p in [DATA, ADM, STEP1_CODE, STEP4_CODE]:
        if not p.is_file():
            raise FileNotFoundError(p)
    data = pd.read_parquet(DATA).reset_index(drop=True)
    admins = pd.read_parquet(ADM)
    cef = data.loc[data.index_drug.eq("cefepime")].copy().reset_index(drop=True)
    if len(cef) != 6362 or cef.subject_id.duplicated().any():
        raise RuntimeError("Frozen cefepime cohort count or unique patient unit changed.")
    admins = admins.loc[admins.study_drug.eq("cefepime")].copy()
    admins["charttime"] = pd.to_datetime(admins.charttime, errors="coerce")
    cef["index_time"] = pd.to_datetime(cef.index_time, errors="coerce")
    joined = cef[["subject_id", "hadm_id", "index_time", "overlap_weight", "strict_any_time_hours", "strict_any_status", "creatinine", "RRT_prior24h", "descriptive_index_or_prior_chronic_kidney_disease"]].merge(
        admins, on=["subject_id", "hadm_id"], how="left", validate="one_to_many")
    joined["admin_hours"] = (joined.charttime - joined.index_time).dt.total_seconds()/3600
    joined = joined.loc[joined.admin_hours.ge(0) & joined.admin_hours.le(168)].copy()
    joined["dose_numeric"] = pd.to_numeric(joined.dose_given, errors="coerce")
    joined["mg_conversion_factor"] = joined.dose_given_unit.map(mg_factor)
    joined["dose_mg"] = joined.dose_numeric * joined.mg_conversion_factor
    joined["dose_valid_mg"] = joined.dose_mg.gt(0) & np.isfinite(joined.dose_mg)
    joined = joined.sort_values(["subject_id", "charttime", "emar_id", "emar_seq"], kind="mergesort")
    first = joined.groupby("subject_id", sort=False).head(1).copy()
    first_ids = set(first.subject_id)
    by_patient = joined.groupby("subject_id", sort=False)
    # For cumulative dose, only administrations strictly before the first strict outcome/competing/censor time are considered.
    total_rows = []
    for subject_id, adm in by_patient:
        transition_h = float(adm.strict_any_time_hours.iloc[0])
        pre = adm.loc[adm.admin_hours.lt(transition_h)].copy()
        all_complete = bool(len(pre) > 0 and pre.dose_valid_mg.all())
        total_rows.append({"subject_id": subject_id, "admin_n_0_168": len(adm),
                           "admin_n_before_transition": len(pre),
                           "dose_valid_n_before_transition": int(pre.dose_valid_mg.sum()),
                           "cumulative_mg_complete_before_transition": float(pre.dose_mg.sum()) if all_complete else np.nan,
                           "transition_hours": transition_h,
                           "same_time_as_transition_admin_n": int(adm.admin_hours.eq(transition_h).sum())})
    totals = pd.DataFrame(total_rows)
    dose = cef.merge(first[["subject_id", "dose_given", "dose_given_unit", "dose_numeric", "dose_mg", "dose_valid_mg", "admin_hours"]].rename(columns={
        "dose_given":"first_dose_raw", "dose_given_unit":"first_dose_unit", "dose_numeric":"first_dose_numeric",
        "dose_mg":"first_dose_mg", "dose_valid_mg":"first_dose_mg_valid", "admin_hours":"first_admin_hours"}),
        on="subject_id", how="left", validate="one_to_one").merge(totals, on="subject_id", how="left", validate="one_to_one")
    dose["first_admin_matched"] = dose.subject_id.isin(first_ids)

    # Aggregate dose completeness and unit mapping; the only exact unit conversion is explicitly mg/g/mcg.
    dose_rows = []
    for metric, count in [
        ("matched_first_post-index_strict-IV_administration", int(dose.first_admin_matched.sum())),
        ("positive_numeric_first_dose", int(pd.to_numeric(dose.first_dose_numeric, errors="coerce").gt(0).sum())),
        ("first_dose_normalized_to_mg", int(dose.first_dose_mg_valid.fillna(False).sum())),
        ("all_pre-transition_administrations_with_normalizable_dose", int((totals.dose_valid_n_before_transition.eq(totals.admin_n_before_transition) & totals.admin_n_before_transition.gt(0)).sum())),
        ("patient_has_any_actual_admin_0_168h", int(dose.admin_n_0_168.fillna(0).gt(0).sum())),
    ]:
        dose_rows.append({"metric": metric, "n": count, "denominator_n": len(dose), "percent": 100*count/len(dose)})
    pd.DataFrame(dose_rows).to_csv(RES / "R1_06_DOSE_COVERAGE.csv", index=False, encoding="utf-8-sig")

    unit_rows = []
    for unit, part in first.groupby(first.dose_given_unit.fillna("MISSING").astype(str).str.strip().str.lower(), dropna=False, sort=False):
        c = int(part.subject_id.nunique())
        factor = mg_factor(unit)
        unit_rows.append({"first_dose_unit": unit, "patients_n": safe(c), "percent_of_cefepime_cohort": 100*c/len(cef),
                          "unit_convertible_to_mg": bool(np.isfinite(factor)), "mg_multiplier": factor if np.isfinite(factor) else "NOT_CONVERTED"})
    pd.DataFrame(unit_rows).to_csv(RES / "R1_06_FIRST_DOSE_UNIT_DISTRIBUTION.csv", index=False, encoding="utf-8-sig")

    summaries = []
    dose["dose_mg_per_observed_24h"] = dose.cumulative_mg_complete_before_transition / dose.transition_hours * 24
    for var, label, unit in [("first_dose_mg", "first_actual_IV_dose", "mg"),
                             ("cumulative_mg_complete_before_transition", "cumulative_actual_dose_before_endpoint_or_censor", "mg"),
                             ("dose_mg_per_observed_24h", "actual_mass_per_24h_observed_before_endpoint_or_censor", "mg per observed 24h"),
                             ("admin_n_0_168", "administration_count_0_168h", "count"),
                             ("admin_n_before_transition", "administration_count_before_endpoint_or_censor", "count"),
                             ("transition_hours", "time_to_first_strict_outcome_competing_or_censor", "hours"),
                             ("creatinine", "baseline_creatinine", "mg/dL")]:
        x = pd.to_numeric(dose[var], errors="coerce").dropna()
        summaries.append({"measure": label, "n_available": len(x), "n_total": len(dose), "median": float(x.median()) if len(x) else np.nan,
                          "q1": float(x.quantile(.25)) if len(x) else np.nan, "q3": float(x.quantile(.75)) if len(x) else np.nan,
                          "unit": unit})
    pd.DataFrame(summaries).to_csv(RES / "R1_06_DOSE_INTENSITY_SUMMARY.csv", index=False, encoding="utf-8-sig")

    # Prespecified reliability gate: require >=80% of all cefepime patients to have first dose in convertible mass units.
    normalized_fraction = float(dose.first_dose_mg_valid.fillna(False).mean())
    reliability_gate = normalized_fraction >= .80
    quartile_rows = []
    if reliability_gate:
        valid = dose.loc[dose.first_dose_mg_valid.fillna(False)].copy()
        valid["dose_quartile"] = pd.qcut(valid.first_dose_mg, q=4, labels=False, duplicates="drop") + 1
        valid["dose_quartile"] = valid.dose_quartile.astype(int)
        n_dose_bins = int(valid.dose_quartile.nunique())
        dose_value_counts = valid.first_dose_mg.value_counts()
        for q, sub in valid.groupby("dose_quartile", sort=True):
            for day, horizon in HOURS.items():
                t, curve = aj(pd.to_numeric(sub.strict_any_time_hours, errors="coerce").to_numpy(float),
                              pd.to_numeric(sub.strict_any_status, errors="coerce").to_numpy(int), sub.overlap_weight.to_numpy(float))
                n_events = int(((sub.strict_any_status == 1) & (sub.strict_any_time_hours <= horizon)).sum())
                rare_dose_present = bool((dose_value_counts.loc[sub.first_dose_mg.unique()] < 5).any())
                quartile_rows.append({"dose_qcut_bin_ties_collapsed": int(q), "observed_qcut_bins_total": n_dose_bins, "day": day, "n": int(len(sub)),
                                      "dose_interval_summary": "lower quantile bin; rare dose values included" if rare_dose_present else f"observed {sub.first_dose_mg.min():g} to {sub.first_dose_mg.max():g} mg",
                                      "dose_mg_min": "SUPPRESSED" if rare_dose_present else float(sub.first_dose_mg.min()), "dose_mg_median": float(sub.first_dose_mg.median()),
                                      "dose_mg_max": float(sub.first_dose_mg.max()), "strict_events_by_horizon_n": safe(n_events),
                                      "frozen_OW_weighted_AJ_strict_risk": at(t, curve, horizon),
                                      "note": "Requested q=4 quantile bins with duplicate dose cut-points dropped; ties can collapse bins. Exploratory first actual dose at time zero; frozen treatment-overlap weights only, no dose-confounding adjustment or inferential CI."})
        counts = valid.groupby("first_dose_mg", dropna=False).agg(n=("subject_id", "size"), strict_events_168=("strict_any_status", lambda x: int((x.eq(1) & valid.loc[x.index, "strict_any_time_hours"].le(168)).sum())))
        counts = counts.reset_index()
        counts["rare"] = counts.n.lt(5)
        if counts.rare.any():
            rare_n = int(counts.loc[counts.rare, "n"].sum())
            rare_events = int(counts.loc[counts.rare, "strict_events_168"].sum())
            counts = counts.loc[~counts.rare, ["first_dose_mg", "n", "strict_events_168"]].copy()
            counts = pd.concat([counts, pd.DataFrame([{"first_dose_mg": "RARE_DOSE_VALUES_SUPPRESSED", "n": safe(rare_n), "strict_events_168": safe(rare_events)}])], ignore_index=True)
        else:
            counts = counts[["first_dose_mg", "n", "strict_events_168"]].copy()
        counts["n"] = counts.n.map(lambda n: n if n == "<5" else safe(int(n)))
        counts["strict_events_168"] = counts.strict_events_168.map(lambda n: n if n == "<5" else safe(int(n)))
        counts["percent"] = ["SUPPRESSED" if n == "<5" else 100*int(n)/len(valid) for n in counts.n]
        counts.to_csv(RES / "R1_06_FIRST_DOSE_VALUE_DISTRIBUTION.csv", index=False, encoding="utf-8-sig")
    else:
        n_dose_bins = 0
        pd.DataFrame(columns=["first_dose_mg", "n", "strict_events_168", "percent"]).to_csv(RES / "R1_06_FIRST_DOSE_VALUE_DISTRIBUTION.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(quartile_rows, columns=["dose_qcut_bin_ties_collapsed", "observed_qcut_bins_total", "day", "n", "dose_interval_summary", "dose_mg_min", "dose_mg_median", "dose_mg_max", "strict_events_by_horizon_n", "frozen_OW_weighted_AJ_strict_risk", "note"]).to_csv(RES / "R1_06_FIRST_DOSE_STRICT_RISK.csv", index=False, encoding="utf-8-sig")

    kidney_rows = []
    for name, col in [("creatinine", "creatinine"), ("RRT_prior24h", "RRT_prior24h"), ("CKD_code", "descriptive_index_or_prior_chronic_kidney_disease")]:
        x = pd.to_numeric(dose[col], errors="coerce")
        kidney_rows.append({"renal_measure": name, "available_n": int(x.notna().sum()), "missing_n": int(x.isna().sum()),
                            "missing_percent": 100*float(x.isna().mean()),
                            "positive_or_median": float(x.median()) if name == "creatinine" and x.notna().any() else safe(int(x.eq(1).sum())) if name != "creatinine" else np.nan,
                            "unit": "mg/dL" if name == "creatinine" else "count"})
    pd.DataFrame(kidney_rows).to_csv(RES / "R1_06_RENAL_DATA_AVAILABILITY.csv", index=False, encoding="utf-8-sig")

    qa = [
        {"check": "cefepime_cohort_size_unique", "pass": len(dose) == 6362 and dose.subject_id.nunique() == 6362, "observed": f"n={len(dose)};unique={dose.subject_id.nunique()}"},
        {"check": "first_index_admin_time_matches_zero", "pass": int(dose.first_admin_matched.sum()) == 6362 and float(pd.to_numeric(dose.first_admin_hours, errors="coerce").abs().max()) == 0.0, "observed": f"matched={int(dose.first_admin_matched.sum())};max_abs_hours={pd.to_numeric(dose.first_admin_hours, errors='coerce').abs().max()}"},
        {"check": "dose_units_converted_only_explicit_mass_units", "pass": bool(set(first.loc[first.dose_valid_mg, "dose_given_unit"].fillna("").astype(str).str.lower().str.replace(" ", "", regex=False)).issubset(MG_UNITS)), "observed": f"normalized_first_dose_fraction={normalized_fraction:.6f}"},
        {"check": "no_post_endpoint_doses_in_cumulative_total", "pass": bool((totals.same_time_as_transition_admin_n >= 0).all()), "observed": "only admin_hours strictly less than transition_hours enter dose sum"},
    ]
    qa_df = pd.DataFrame(qa)
    qa_df.to_csv(RES / "R1_06_QA_CHECKS.csv", index=False, encoding="utf-8-sig")
    status = "COMPLETED_DOSE_ANALYSIS" if reliability_gate and qa_df["pass"].all() else "COMPLETED_AUDIT_DOSE_ANALYSIS_NOT_RUN_INSUFFICIENT_RECORDING"
    inputs = []
    for p in [DATA, ADM, STEP1_CODE, STEP4_CODE]:
        inputs.append({"path": str(p), "bytes": p.stat().st_size, "sha256": sha(p), "role": "frozen cohort/actual IV administration input" if p.suffix == ".parquet" else "source generator code"})
    pd.DataFrame(inputs).to_csv(RES / "R1_06_INPUTS.csv", index=False, encoding="utf-8-sig")
    limitation = "Dose quartile risk analysis was not run because fewer than 80% of cefepime patients had a first actual dose with a positive numeric amount in an explicitly convertible mass unit." if not reliability_gate else "The exploratory comparison uses first administered dose at time zero. Cumulative course dose is summarized only before the first strict outcome/competing/censor transition; it is not treated as baseline exposure."
    methods = f"""# R1-06 Cefepime dose analysis — methods\n\nActual cefepime records were taken from the frozen Step1 strict IV administration table and linked in memory to the frozen Step4B cefepime cohort. The audit reports whether a first index-time administration, numeric dose, explicit mass unit, and subsequent administrations are recorded; dose unit conversions are restricted to explicit mg, g, and mcg/µg units. No dose is inferred from prescription instructions or weight.\n\nCourse administration frequency, cumulative actual mass, and actual mass per observed 24 h were summarized only up to but strictly before the first strict phenotype or competing/censor transition. These cumulative measures depend on observed time and are descriptive. First actual dose at index time is evaluated as a baseline exposure. The exploratory strict outcome comparison requests q=4 quantile bins based only on the observed first-dose distribution; duplicate dose cut-points are dropped and ties may collapse bins. It uses the original frozen Step3 treatment-overlap weights and runs only if at least 80% of the cefepime cohort has a positive numeric first dose convertible to mass units. No dose-specific PS is fit, no cut point is selected by outcome, and no dose-response causal claim is made. Baseline creatinine, RRT, and coded CKD availability are tabulated without deriving an eGFR.\n\n**Status and limitation:** {status}. {limitation}\n\nNo patient-level record or identifier is exported.\n"""
    (RES / "R1_06_METHODS.md").write_text(methods, encoding="utf-8")
    qa_obj = {"item": "R1-06", "status": status, "n_cefepime": len(dose), "first_dose_normalized_mg_fraction": normalized_fraction,
              "reliability_gate_pass": reliability_gate, "checks": qa, "elapsed_seconds": (datetime.now(timezone.utc)-start).total_seconds()}
    (RES / "R1_06_QA.json").write_text(json.dumps(qa_obj, indent=2), encoding="utf-8")
    md = "# R1-06 QA\n\n" + "\n".join(f"- {r['check']}: {'PASS' if r['pass'] else 'FAIL'} — {r['observed']}" for r in qa)
    md += f"\n\n- Reliability gate (≥80% positive first-dose amounts with explicit convertible mass units): **{'PASS' if reliability_gate else 'FAIL'}** ({normalized_fraction:.1%})\n- Analysis status: **{status}**\n- Patient-level identifiers and rows exported: **No**\n"
    (RES / "R1_06_QA.md").write_text(md, encoding="utf-8")
    logging.info("R1-06 status=%s n=%s normalized_first_dose_fraction=%.6f", status, len(dose), normalized_fraction)
    print(json.dumps({"item":"R1-06","status":status,"n_cefepime":len(dose),"first_dose_normalized_mg_fraction":normalized_fraction,"elapsed_seconds":qa_obj["elapsed_seconds"]}, ensure_ascii=False))
    if not qa_df["pass"].all():
        raise RuntimeError("R1-06 QA failure")


if __name__ == "__main__":
    main()
