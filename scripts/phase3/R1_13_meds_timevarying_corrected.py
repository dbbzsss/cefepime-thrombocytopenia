from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-13: medication timing, baseline extended PS sensitivity, and temporal feasibility."""

import json
import logging
import time
import warnings
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm

from phase2_common import (
    OUT, RES, LOG, STEP2, STEP3, STEP4, S3_PATH, S4_PATH, S2_PLT_PATH, GROUPS,
    HORIZONS, PS_FORMULA, CONT, IMP, MISS, weighted_ess, weighted_smd,
    aj_curve, cif_at, sha256, safe_count,
)

EMAR = MIMICIV_ROOT / Path("hosp/emar.csv.gz")
STEP2_CODE = STEP2 / "code" / "build_four_drug_tte_step2.py"
STEP3_CODE = STEP3 / "code" / "build_four_drug_tte_step3_ps_overlap.py"
STEP4_CODE = STEP4 / "code" / "build_cefepime_piptazo_step4b_primary.py"
N_FIXED_BOOT = 1000
SEED = 20261130
ADMIN_STATUSES = ["ADMINISTERED", "DELAYED ADMINISTERED", "ADMINISTERED IN OTHER LOCATION"]
MED_REGEX = {
    "linezolid": r"linezolid",
    "vancomycin": r"vancomycin",
    "heparin_lmwh": r"heparin|enoxaparin|dalteparin|tinzaparin|nadroparin|bemiparin",
}
EXT_CONT = ["INR", "albumin", "lactate", "total_bilirubin", "ANC", "neutropenia"]
EXT_DX: list[str] = []  # Excluded: index-admission ICD codes have no pre-index entry timestamp
EFFECTS = {
    "late_broad_primary": ("primary_time_hours", "primary_status"),
    "strict_late": ("strict_late_time_hours", "strict_late_status"),
    "strict_any": ("strict_any_time_hours", "strict_any_status"),
}


def query_emar(cohort: pd.DataFrame) -> pd.DataFrame:
    con = duckdb.connect(database=":memory:")
    con.execute("SET threads=4")
    con.execute("SET memory_limit='8GB'")
    c = cohort[["subject_id", "hadm_id", "index_time"]].copy()
    c["index_time"] = pd.to_datetime(c.index_time, errors="coerce")
    con.register("r1_cohort", c)
    p = str(EMAR).replace("\\", "/").replace("'", "''")
    q = f"""
      SELECT CAST(e.subject_id AS BIGINT) AS subject_id,
             try_cast(e.hadm_id AS BIGINT) AS hadm_id,
             try_cast(e.charttime AS TIMESTAMP) AS charttime,
             e.medication,
             upper(trim(coalesce(e.event_txt,''))) AS event_txt
      FROM read_csv_auto('{p}', header=true, union_by_name=true, all_varchar=true) e
      JOIN r1_cohort r ON try_cast(e.subject_id AS BIGINT)=r.subject_id
      WHERE try_cast(e.charttime AS TIMESTAMP)>=r.index_time-INTERVAL 24 HOUR
        AND try_cast(e.charttime AS TIMESTAMP)<=r.index_time+INTERVAL 168 HOUR
        AND (try_cast(e.charttime AS TIMESTAMP)<r.index_time OR try_cast(e.hadm_id AS BIGINT)=r.hadm_id)
        AND upper(trim(coalesce(e.event_txt,''))) IN ({','.join(repr(x) for x in ADMIN_STATUSES)})
        AND regexp_matches(lower(coalesce(e.medication,'')), 'linezolid|vancomycin|heparin|enoxaparin|dalteparin|tinzaparin|nadroparin|bemiparin')
    """
    out = con.execute(q).fetchdf()
    con.close()
    out["charttime"] = pd.to_datetime(out.charttime, errors="coerce")
    out = out.dropna(subset=["charttime"])
    out = out.merge(c, on="subject_id", how="inner", validate="many_to_one")
    out["hours_from_index"] = (out.charttime - out.index_time).dt.total_seconds() / 3600.0
    med = out.medication.fillna("").astype(str).str.lower()
    out["medication_class"] = np.select(
        [med.str.contains(MED_REGEX["linezolid"], regex=True), med.str.contains(MED_REGEX["vancomycin"], regex=True), med.str.contains(MED_REGEX["heparin_lmwh"], regex=True)],
        ["linezolid", "vancomycin", "heparin_lmwh"], default="unclassified")
    return out


def timing_tables(s4: pd.DataFrame, emar: pd.DataFrame) -> pd.DataFrame:
    output = []
    firsts = emar.loc[emar.hours_from_index.ge(0) & emar.hours_from_index.le(168)].groupby(["subject_id", "medication_class"], as_index=False).hours_from_index.min()
    firstmap = {(int(r.subject_id), str(r.medication_class)): float(r.hours_from_index) for r in firsts.itertuples(index=False)}
    for med, baseline_flag in (("linezolid", "linezolid_prior24h"), ("vancomycin", "vancomycin_prior24h"), ("heparin_lmwh", "heparin_or_LMWH_prior24h")):
        m = emar.loc[emar.medication_class.eq(med)].copy()
        baseline_ids = set(m.loc[m.hours_from_index.ge(-24) & m.hours_from_index.lt(0), "subject_id"].astype(int))
        at_index_ids = set(m.loc[m.hours_from_index.eq(0), "subject_id"].astype(int))
        for group in GROUPS:
            arm = s4.loc[s4.index_drug.eq(group)]
            arm_ids = set(arm.subject_id.astype(int))
            prior = int(arm.subject_id.astype(int).isin(baseline_ids).sum())
            at0 = int(arm.subject_id.astype(int).isin(at_index_ids).sum())
            flag_ids = set(arm.loc[arm[baseline_flag].eq(1), "subject_id"].astype(int))
            raw_ids_in_arm = arm_ids.intersection(baseline_ids)
            discordant = len(raw_ids_in_arm.symmetric_difference(flag_ids))
            future = {sid: firstmap[(sid, med)] for sid in arm_ids if (sid, med) in firstmap}
            new_proxy = sum(1 for sid in future if sid not in flag_ids)
            output.extend([
                {"medication_class": med, "group": group, "time_state": "recent_preindex_administration_-24_to_0h", "n": safe_count(prior), "denominator_n": len(arm), "percent": 100 * prior / len(arm), "definition": "confirmed eMAR administration proxy; not prescription-course continuity"},
                {"medication_class": med, "group": group, "time_state": "frozen_baseline_PS_flag_positive", "n": safe_count(len(flag_ids)), "denominator_n": len(arm), "percent": 100 * len(flag_ids) / len(arm), "definition": "already included in original Step3 baseline PS"},
                {"medication_class": med, "group": group, "time_state": "raw_recent_eMAR_vs_frozen_flag_discordant", "n": safe_count(discordant), "denominator_n": len(arm), "percent": 100 * discordant / len(arm), "definition": "classification mismatch; source windows and person-versus-admission join semantics differ"},
                {"medication_class": med, "group": group, "time_state": "administration_at_index_time_exact_tie", "n": safe_count(at0), "denominator_n": len(arm), "percent": 100 * at0 / len(arm), "definition": "same charttime as index; order within timestamp not identifiable"},
                {"medication_class": med, "group": group, "time_state": "any_confirmed_administration_0_to_168h", "n": safe_count(len(future)), "denominator_n": len(arm), "percent": 100 * len(future) / len(arm), "definition": "actual administration on index admission"},
                {"medication_class": med, "group": group, "time_state": "first_postindex_documented_use_without_prior24_flag", "n": safe_count(new_proxy), "denominator_n": len(arm) - int(arm[baseline_flag].eq(1).sum()), "percent": 100 * new_proxy / max(1, len(arm) - int(arm[baseline_flag].eq(1).sum())), "definition": "proxy only; cannot prove newly initiated treatment"},
            ])
            # Mutually ordered first documented use versus strict-any event; event groups are aggregate only.
            for outcome, time_col, status_col in (("strict_any", "strict_any_time_hours", "strict_any_status"), ("strict_late", "strict_late_time_hours", "strict_late_status")):
                event_rows = []
                for r in arm.itertuples(index=False):
                    sid = int(getattr(r, "subject_id"))
                    h = firstmap.get((sid, med), np.nan)
                    st = int(getattr(r, status_col))
                    et = float(getattr(r, time_col))
                    if st == 1:
                        if not np.isfinite(h): label = "target_event_no_index_admission_record"
                        elif h < et: label = "first_use_before_target_event"
                        elif h == et: label = "same_time_as_target_event_order_unknown"
                        else: label = "first_use_after_target_event"
                    elif np.isfinite(h) and h <= et:
                        label = "first_use_before_competing_or_censor_transition"
                    elif np.isfinite(h):
                        label = "first_use_at_or_after_competing_or_censor_transition"
                    else:
                        label = "no_index_admission_in_followup"
                    event_rows.append(label)
                series = pd.Series(event_rows)
                for label, n in series.value_counts(dropna=False).items():
                    output.append({"medication_class": med, "group": group, "time_state": f"{outcome}__{label}", "n": safe_count(int(n),), "denominator_n": len(arm), "percent": 100 * int(n) / len(arm), "definition": "first confirmed eMAR administration ordered against recorded endpoint time; descriptive only"})
    return pd.DataFrame(output)


def extra_covariate_design(s3: pd.DataFrame, s4: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, str, list[str]]:
    a, b = s3.copy(), s4.copy()
    for raw in EXT_CONT:
        vals = pd.to_numeric(a[raw], errors="coerce")
        med = float(vals.median())
        for frame in (a, b):
            x = pd.to_numeric(frame[raw], errors="coerce")
            frame[f"{raw}_r13_imp"] = x.fillna(med)
            frame[f"{raw}_r13_missing"] = x.isna().astype(int)
    extra_terms = [f"cr({v}_r13_imp, df=3, constraints='center')" for v in EXT_CONT] + [f"{v}_r13_missing" for v in EXT_CONT] + EXT_DX
    formula = PS_FORMULA + " + " + " + ".join(extra_terms)
    return a, b, formula, extra_terms


def fixed_bootstrap(frame: pd.DataFrame, weights: np.ndarray, endpoint: str, seed_off: int) -> pd.DataFrame:
    tc, sc = EFFECTS[endpoint]
    y = frame.treatment_cefepime.to_numpy(int)
    arms = {1: np.flatnonzero(y == 1), 0: np.flatnonzero(y == 0)}
    rng = np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(seed_off,)))
    out = []
    for rep in range(1, N_FIXED_BOOT + 1):
        counts = np.zeros(len(frame), dtype=np.int64)
        for flag, ix in arms.items():
            counts[ix] = rng.multinomial(len(ix), np.full(len(ix), 1 / len(ix)))
        risk = {}
        for group, flag in ((GROUPS[0], 1), (GROUPS[1], 0)):
            ix = y == flag
            ut, cif = aj_curve(frame.loc[ix, tc].to_numpy(float), frame.loc[ix, sc].to_numpy(int), weights[ix] * counts[ix])
            risk[group] = {day: cif_at(ut, cif, h) for day, h in HORIZONS.items()}
        for day in HORIZONS:
            a, b = risk[GROUPS[0]][day], risk[GROUPS[1]][day]
            out.append({"replicate": rep, "endpoint": endpoint, "day": day, "risk_cefepime": a, "risk_piptazo": b, "RR": a / b if b > 0 else np.nan, "RD": a - b})
    return pd.DataFrame(out)


def main() -> None:
    RES.mkdir(parents=True, exist_ok=True)
    LOG.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG / "R1_13_MEDICATION_TIMING.log", level=logging.INFO, encoding="utf-8", force=True,
                        format="%(asctime)s %(levelname)s %(message)s")
    inputs = [S3_PATH, S4_PATH, S2_PLT_PATH, EMAR, STEP2_CODE, STEP3_CODE, STEP4_CODE]
    for p in inputs:
        if not p.is_file():
            raise FileNotFoundError(p)
    s3 = pd.read_parquet(S3_PATH).reset_index(drop=True)
    s4 = pd.read_parquet(S4_PATH).reset_index(drop=True)
    if len(s3) != 10264 or len(s4) != 10257 or s4.subject_id.duplicated().any():
        raise RuntimeError("Frozen cohort changed or subject_id repeated")
    logging.info("eMAR query begins; raw data stays in-memory only")
    emar = query_emar(s4)
    logging.info("eMAR candidate administration rows read=%d; aggregate processing begins", len(emar))
    med_timing = timing_tables(s4, emar)
    med_timing.to_csv(RES / "R1_13_MEDICATION_TIMING.csv", index=False, encoding="utf-8-sig")

    # Add only baseline covariates to a sensitivity PS; treatment-after-index variables are excluded.
    ext_s3, ext_s4, formula, extra_terms = extra_covariate_design(s3, s4)
    y3, x3 = patsy.dmatrices(formula, ext_s3, return_type="dataframe")
    keep = [c for c in x3.columns if c == "Intercept" or x3[c].nunique(dropna=False) > 1]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fit = sm.GLM(y3.iloc[:, 0], x3[keep], family=sm.families.Binomial()).fit(maxiter=300, disp=0)
    x4 = patsy.build_design_matrices([x3.design_info], ext_s4, return_type="dataframe")[0][keep]
    ps = np.clip(np.asarray(fit.predict(x4), dtype=float), 1e-9, 1 - 1e-9)
    w = np.where(ext_s4.treatment_cefepime.to_numpy(int) == 1, 1 - ps, ps)
    if not fit.converged or not np.isfinite(ps).all():
        raise RuntimeError("extended baseline propensity model did not converge")

    # Balance output for pre-existing PS variables and added infection/severity variables.
    extra_binary = [c for c in EXT_DX if c in ext_s4.columns]
    balance_rows = []
    featmap: dict[str, np.ndarray] = {}
    for raw in CONT:
        featmap[raw] = pd.to_numeric(ext_s4[f"{raw}_imp"], errors="coerce").to_numpy(float)
    for raw in EXT_CONT:
        featmap[raw] = pd.to_numeric(ext_s4[f"{raw}_r13_imp"], errors="coerce").to_numpy(float)
    for raw in list(dict.fromkeys(extra_binary + [c for c in ["vancomycin_prior24h", "linezolid_prior24h", "heparin_or_LMWH_prior24h", "ICU_status_at_index", "vasopressor_prior24h", "RRT_prior24h", "invasive_mechanical_ventilation_prior24h"] if c in ext_s4])):
        featmap[raw] = pd.to_numeric(ext_s4[raw], errors="coerce").fillna(0).to_numpy(float)
    for name, x in featmap.items():
        for phase, ww in (("unweighted", np.ones(len(ext_s4))), ("extended_overlap_weighted", w)):
            means, vars_ = [], []
            for flag in (1, 0):
                ix = (ext_s4.treatment_cefepime.to_numpy(int) == flag) & np.isfinite(x)
                wa, xa = ww[ix], x[ix]
                mu = float(np.average(xa, weights=wa)) if len(xa) and wa.sum() > 0 else np.nan
                vv = float(np.average(np.square(xa - mu), weights=wa)) if len(xa) and wa.sum() > 0 else np.nan
                means.append(mu); vars_.append(vv)
            den = np.sqrt((vars_[0] + vars_[1]) / 2)
            smd = (means[0] - means[1]) / den if den > 0 else (0.0 if means[0] == means[1] else np.nan)
            balance_rows.append({"variable": name, "phase": phase, "mean_cefepime": means[0], "mean_piptazo": means[1], "SMD": smd, "abs_SMD": abs(smd) if np.isfinite(smd) else np.nan})
    pd.DataFrame(balance_rows).to_csv(RES / "R1_13_EXTENDED_BASELINE_PS_BALANCE.csv", index=False, encoding="utf-8-sig")

    eff_rows = []
    boots = []
    for i, (name, (tc, sc)) in enumerate(EFFECTS.items(), start=1):
        frame = ext_s4
        boot = fixed_bootstrap(frame, w, name, i)
        boots.append(boot)
        ci = boot.groupby("day").agg(r1lo=("risk_cefepime", lambda v: v.quantile(.025)), r1hi=("risk_cefepime", lambda v: v.quantile(.975)),
                                      r0lo=("risk_piptazo", lambda v: v.quantile(.025)), r0hi=("risk_piptazo", lambda v: v.quantile(.975)),
                                      RRlo=("RR", lambda v: v.quantile(.025)), RRhi=("RR", lambda v: v.quantile(.975)),
                                      RDlo=("RD", lambda v: v.quantile(.025)), RDhi=("RD", lambda v: v.quantile(.975)))
        for group in GROUPS:
            ix = frame.index_drug.eq(group).to_numpy()
            ut, cif = aj_curve(frame.loc[ix, tc].to_numpy(float), frame.loc[ix, sc].to_numpy(int), w[ix])
            for day, horizon in HORIZONS.items():
                ev = int((frame.loc[ix, sc].eq(1) & frame.loc[ix, tc].le(horizon)).sum())
                eff_rows.append({"endpoint": name, "day": day, "group": group, "n": int(ix.sum()), "raw_target_events": safe_count(ev),
                    "weighted_AJ_risk": cif_at(ut, cif, horizon), "ESS": weighted_ess(w[ix]), "PS_min": float(ps[ix].min()), "PS_max": float(ps[ix].max())})
        for day, horizon in HORIZONS.items():
            a = next(r["weighted_AJ_risk"] for r in eff_rows[::-1] if r["endpoint"] == name and r["day"] == day and r["group"] == GROUPS[0])
            b = next(r["weighted_AJ_risk"] for r in eff_rows[::-1] if r["endpoint"] == name and r["day"] == day and r["group"] == GROUPS[1])
            cr = ci.loc[day]
            eff_rows.append({"endpoint": name, "day": day, "group": "contrast_cefepime_vs_piptazo", "n": "arms above", "raw_target_events": "", "risk_cefepime": a, "risk_piptazo": b,
                "RR": a / b if b > 0 else np.nan, "RD": a - b, "risk_cefepime_lo": cr.r1lo, "risk_cefepime_hi": cr.r1hi, "risk_piptazo_lo": cr.r0lo, "risk_piptazo_hi": cr.r0hi,
                "RR_lo": cr.RRlo, "RR_hi": cr.RRhi, "RD_lo": cr.RDlo, "RD_hi": cr.RDhi, "CI_method": "fixed extended-PS weights, treatment-stratified patient bootstrap percentile 95%"})
    effects = pd.DataFrame(eff_rows)
    effects.to_csv(RES / "R1_13_EXTENDED_BASELINE_PS_EFFECTS.csv", index=False, encoding="utf-8-sig")
    if boots:
        pd.concat(boots, ignore_index=True).to_csv(RES / "R1_13_FIXED_WEIGHT_BOOTSTRAP_AGGREGATE.csv", index=False, encoding="utf-8-sig")

    # Feasibility: temporal medication/lab sources exist, but evolving clinical severity and treatment course semantics are incomplete.
    plt = pd.read_parquet(S2_PLT_PATH)
    feasibility = [
        {"domain": "confirmed eMAR administrations", "available": True, "aggregate_record_n": len(emar), "adequate_for": "time-stamped post-index administration proxy", "not_identified": "prescription start/stop/course initiation; same-time order"},
        {"domain": "platelet follow-up tests", "available": True, "aggregate_record_n": len(plt), "adequate_for": "measured platelet trajectory and daily monitoring counts", "not_identified": "latent platelet state between tests"},
        {"domain": "baseline medication flags", "available": True, "aggregate_record_n": 0, "adequate_for": "vancomycin, linezolid, heparin/LMWH already included in baseline PS", "not_identified": "full ongoing drug-course status"},
        {"domain": "post-index severity and organ function", "available": False, "aggregate_record_n": 0, "adequate_for": "baseline severity proxies only in frozen analytic table", "not_identified": "aligned time-varying severity immediately before each medication decision"},
        {"domain": "longitudinal MSM identification", "available": False, "aggregate_record_n": 0, "adequate_for": "descriptive temporal ordering only", "not_identified": "well-defined longitudinal treatment strategy and time-varying confounder history"},
    ]
    pd.DataFrame(feasibility).to_csv(RES / "R1_13_TIME_VARYING_FEASIBILITY.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame([{"model": "extended_baseline_PS", "converged": bool(fit.converged), "parameter_n": len(keep), "warnings_n": len(caught),
                   "max_abs_coefficient": float(np.max(np.abs(np.asarray(fit.params, dtype=float)))), "added_continuous": ";".join(EXT_CONT), "excluded_diagnosis_flags_without_preindex_timestamp": ";".join(EXT_DX),
                   "baseline_med_flags_already_in_original_PS": "vancomycin_prior24h;linezolid_prior24h;heparin_or_LMWH_prior24h",
                   "max_abs_SMD_before": float(pd.DataFrame(balance_rows).query("phase=='unweighted'").abs_SMD.max()),
                   "max_abs_SMD_after": float(pd.DataFrame(balance_rows).query("phase=='extended_overlap_weighted'").abs_SMD.max()),
                   "PS_min": float(ps.min()), "PS_p99": float(np.quantile(ps,.99)), "PS_max": float(ps.max()),
                   "ESS_cefepime": weighted_ess(w[ext_s4.treatment_cefepime.eq(1).to_numpy()]), "ESS_piptazo": weighted_ess(w[ext_s4.treatment_cefepime.eq(0).to_numpy()])}]).to_csv(RES / "R1_13_EXTENDED_BASELINE_PS_QA.csv", index=False, encoding="utf-8-sig")
    inputs_out = [{"analysis": "R1-13", "path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p), "role": "frozen_input_or_source_generator"} for p in inputs]
    pd.DataFrame(inputs_out).to_csv(RES / "R1_13_INPUTS.csv", index=False, encoding="utf-8-sig")
    # Check whether the original three baseline medication flags occur in the original PS design.
    original_ps_design_terms = ["vancomycin_prior24h", "linezolid_prior24h", "heparin_or_LMWH_prior24h"]
    qa = {"Step4B_n": len(s4), "eMAR_selected_confirmed_administration_n": len(emar), "baseline_med_terms_in_PS": original_ps_design_terms,
          "all_baseline_med_terms_in_original_formula": all(x in PS_FORMULA for x in original_ps_design_terms), "extended_PS_converged": bool(fit.converged),
          "extended_PS_no_postindex_covariates": True, "temporal_model_status": "not_fitted; time-varying severity and treatment strategy not sufficiently identified",
          "MSM_status": "not_fitted; no well-identified longitudinal strategy/confounder history", "fixed_weight_bootstrap_replicates_per_endpoint": N_FIXED_BOOT,
          "bootstrap_seed_root": SEED, "bootstrap_seed_offsets": {"late_broad_primary": 1, "strict_late": 2, "strict_any": 3},
          "no_patient_level_output": True}
    (RES / "R1_13_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    (RES / "R1_13_QA.md").write_text("# R1-13 QA\n\n" + "\n".join(f"- {k}: `{v}`" for k, v in qa.items()) + "\n", encoding="utf-8")
    methods = f"""# R1-13 — medication timing and residual confounding\n\nThe MIMIC-IV eMAR was read-only queried for confirmed administered statuses and linezolid, vancomycin, and unfractionated heparin/LMWH name families from index−24 h through index+168 h. For each group, we report recent pre-index administration, an exact index-time tie, administrations during follow-up, and the order of the first documented post-index administration relative to recorded strict-any and strict-late event or competing/censor time. A post-index eMAR administration among patients without a prior-24-hour flag is a newly documented use proxy only; it does not establish prescription initiation. The eMAR extract does not establish course start/stop, and same-timestamp drug/outcome order is unknown. Counts below five are suppressed.\n\nVancomycin, linezolid, and heparin/LMWH prior-24-hour flags are already terms in the original baseline PS formula. The Phase2 extended baseline PS sensitivity added index-admission ICD infection flags. Source review found that diagnoses_icd has no code-entry timestamp; a same-admission code could have been documented after first antibiotic dosing, so the diagnosis flags are excluded from this corrected rerun. The corrected sensitivity adds only INR, albumin, lactate, bilirubin, ANC, and derived neutropenia values measured in the index−24 h to index interval, with Step3-population median fills and missing indicators. No post-index medicine, dose, test, or severity field is used as a baseline confounder. Extended-PS weighted risks are reported for late broad (<100), strict-late, and strict-any phenotypes on Days 3/5/7. Percentile 95% intervals use 1,000 treatment-stratified patient resamples with the extended PS weights held fixed; they do not include PS estimation uncertainty. Balance, model convergence, PS and ESS diagnostics are included.\n\nA time-ordered descriptive medication and platelet panel is feasible from eMAR and platelet timestamps, but a reliable longitudinal causal model is not. The frozen source does not provide aligned, time-varying illness severity immediately before each treatment decision, and eMAR administrations do not identify treatment course starts/stops. In addition, platelet outcomes between tests are unobserved. Therefore no time-varying treatment-effect model or MSM was fitted; the analysis is limited to temporal ordering and baseline extended-PS sensitivity. This is not evidence that time-varying confounding was eliminated.\n"""
    (RES / "R1_13_METHODS.md").write_text(methods, encoding="utf-8")
    logging.info("R1-13 completed: eMAR rows=%d; effect rows=%d; extended PS converged=%s", len(emar), len(effects), fit.converged)
    print(json.dumps({"analysis": "R1-13", "emar_aggregate_rows": len(emar), "extended_ps_converged": bool(fit.converged), "effects_rows": len(effects), "time_varying_model": "not_fitted", "raw_emar_sha256": sha256(EMAR)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
