from __future__ import annotations

from public_config import *  # portable path configuration

"""R1-01. Reproduce the fixed-weight bootstrap, then refit PS in bootstrap samples.

All patient-level inputs are read-only and remain in the local authorized data
environment. Only aggregate point estimates, percentile intervals, and QA are
written to the independent R1 output folder.
"""

import hashlib
import json
import logging
import math
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import patsy
import statsmodels
import statsmodels.api as sm


OUT = PHASE1_OUTPUT
RESULTS = OUT / "results"
LOGS = OUT / "logs"
STEP3_PATH = MIMIC_ANALYSIS_ROOT / Path("MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP/STEP3_PS_DATA_CEFEPIME_VS_PIPTAZO.parquet")
STEP3_DIAG = MIMIC_ANALYSIS_ROOT / Path("MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP/_DIAGNOSTICS_PIPTAZO_IDENTIFIABILITY.csv")
STEP4_PATH = MIMIC_ANALYSIS_ROOT / Path("MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/STEP4B_PRIMARY_ANALYSIS_DATA.parquet")
STEP4_BOOT = MIMIC_ANALYSIS_ROOT / Path("MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/BOOTSTRAP_REPLICATES_STEP4B.parquet")
STEP4_PRIMARY = MIMIC_ANALYSIS_ROOT / Path("MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/_STEP4B_PRIMARY_CAUSAL_ESTIMATE.csv")
STEP4_SUPPORT = MIMIC_ANALYSIS_ROOT / Path("MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/_STEP4B_SUPPORTING_OUTCOMES.csv")
STEP4_CODE = MIMIC_ANALYSIS_ROOT / Path("MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/code/build_cefepime_piptazo_step4b_primary.py")
STEP3_CODE = MIMIC_ANALYSIS_ROOT / Path("MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP/code/build_four_drug_tte_step3_ps_overlap.py")

SEED = 420240809
TARGET_VALID = 1000
MAX_ATTEMPTS = 2000
GROUPS = ["cefepime", "piperacillin_tazobactam"]
DAYS = [3, 5, 7]
HOURS = {3: 72.0, 5: 120.0, 7: 168.0}

CONTINUOUS = [
    "age", "index_year", "hospital_day_at_index", "baseline_platelet",
    "creatinine", "BUN", "WBC", "hemoglobin",
    "other_systemic_antibiotic_count_prior24h",
]
CONT_IMP = [
    "age_imp", "index_year_imp", "hospital_day_at_index_imp", "baseline_platelet_imp",
    "creatinine_imp", "BUN_imp", "WBC_imp", "hemoglobin_imp",
    "other_systemic_antibiotic_count_prior24h_imp",
]
CONT_MISS = [f"{x}_missing" for x in CONTINUOUS]
PRIOR_FIELDS = [
    "prior_CKD", "prior_chronic_liver_disease", "prior_heart_failure", "prior_diabetes",
    "prior_chronic_pulmonary_disease", "prior_solid_malignancy", "prior_hematologic_malignancy",
    "prior_solid_organ_transplant", "prior_stem_cell_transplant_or_BMT",
]
BINARY = PRIOR_FIELDS + [
    "ICU_status_at_index", "vasopressor_prior24h", "invasive_mechanical_ventilation_prior24h",
    "RRT_prior24h", "RBC_transfusion_prior24h", "plasma_transfusion_prior24h", "cryo_prior24h",
    "vancomycin_prior24h", "linezolid_prior24h", "metronidazole_prior24h", "aminoglycoside_prior24h",
    "fluoroquinolone_prior24h", "aztreonam_prior24h", "heparin_or_LMWH_prior24h",
    "baseline_culture_blood", "baseline_culture_respiratory", "baseline_culture_urine",
    "baseline_culture_abdominal_or_biliary", "baseline_culture_skin_wound", "baseline_culture_CSF",
    "baseline_culture_other", "baseline_no_culture", "prior_positive_culture", "prior_pseudomonas",
]
CATEGORICAL = ["sex_ps", "race_group_ps", "hospital_service_ps", "careunit_ps", "ANC_status"]
FORMULA = "treatment_cefepime ~ " + " + ".join(
    [f"cr({x}, df=4, constraints='center')" for x in CONT_IMP]
    + CONT_MISS + [f"C({x})" for x in CATEGORICAL] + BINARY
)
OUTCOME_PREFIX = {
    # Official main Step4B outcome: platelet <100 after 24 h, limited to Day 7.
    "primary": ("primary_time_hours", "primary_status"),
    "broad": ("any_lt100_time_hours", "any_lt100_status"),
    "strict_late": ("strict_late_time_hours", "strict_late_status"),
    "strict_any": ("strict_any_time_hours", "strict_any_status"),
    "severe": ("severe_time_hours", "severe_status"),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def setup_logging() -> None:
    LOGS.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        filename=LOGS / "R1_01_BOOTSTRAP_PS.log",
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        encoding="utf-8",
        force=True,
    )


def recode_rare(series: pd.Series, treatment: pd.Series) -> pd.Series:
    original = series.fillna("Unknown").astype(str).replace("", "Unknown")
    table = pd.crosstab(original, treatment).reindex(columns=[0, 1], fill_value=0)
    table.columns = ["comparator_n", "cefepime_n"]
    table["total_n"] = table.sum(axis=1)
    rare = (table.total_n < 30) | (table[["comparator_n", "cefepime_n"]].min(axis=1) < 5)
    return original.where(~original.isin(table.index[rare]), "Other_or_rare")


def prepare_design(step3: pd.DataFrame, analysis: pd.DataFrame) -> tuple[np.ndarray, patsy.DesignInfo, list[str], dict[str, slice], float]:
    """Recreate the archived Step3 basis once and align it to the Step4B analysis set."""
    y_full, design_full = patsy.dmatrices(FORMULA, step3, return_type="dataframe")
    zero = [c for c in design_full if c != "Intercept" and design_full[c].nunique(dropna=False) <= 1]
    kept = [c for c in design_full.columns if c not in zero]
    design_info = design_full.design_info
    original_fit = sm.GLM(y_full.iloc[:, 0], design_full[kept], family=sm.families.Binomial()).fit(maxiter=300, disp=0)
    original_score = np.clip(np.asarray(original_fit.predict(design_full[kept]), dtype=float), 1e-9, 1-1e-9)
    score_delta = float(np.max(np.abs(original_score - step3.propensity_score.to_numpy(float))))
    matrix_by_id = pd.DataFrame(design_full[kept].to_numpy(float), index=step3.subject_id.astype(int), columns=kept)
    x_analysis = matrix_by_id.loc[analysis.subject_id.astype(int)].to_numpy(float)
    slices = {f"cr({variable}_imp, df=4, constraints='center')": design_info.term_name_slices[f"cr({variable}_imp, df=4, constraints='center')"] for variable in CONTINUOUS}
    return x_analysis, design_info, kept, slices, score_delta


def weighted_median(values: np.ndarray, frequency: np.ndarray) -> float:
    ok = np.isfinite(values) & (frequency > 0)
    values, frequency = values[ok], frequency[ok].astype(np.int64)
    if not len(values):
        raise ValueError("all missing in bootstrap sample")
    order = np.argsort(values, kind="mergesort")
    values, frequency = values[order], frequency[order]
    cum = np.cumsum(frequency)
    n = int(cum[-1])
    lo = (n - 1) // 2
    hi = n // 2
    vlo = values[np.searchsorted(cum, lo + 1, side="left")]
    vhi = values[np.searchsorted(cum, hi + 1, side="left")]
    return float((vlo + vhi) / 2)


def imputation_specific_matrix(
    data: pd.DataFrame, x_base: np.ndarray, design_info: patsy.DesignInfo, kept: list[str], slices: dict[str, slice], counts: np.ndarray
) -> np.ndarray:
    """Recalculate bootstrap medians, changing only spline rows for missing values.

    Step3's spline knots, centering constraints, categorical levels and rare-level map
    remain frozen. Only missing continuous values are re-imputed within each sample.
    """
    medians = {}
    for variable in CONTINUOUS:
        vals = pd.to_numeric(data[variable], errors="coerce").to_numpy(float)
        medians[variable] = weighted_median(vals, counts)
    # Nine rows are sufficient to evaluate each saved spline basis at its sample median.
    small = pd.concat([data.iloc[[0]].copy() for _ in CONTINUOUS], ignore_index=True)
    for i, variable in enumerate(CONTINUOUS):
        for other in CONTINUOUS:
            base = pd.to_numeric(data.iloc[0:1][other], errors="coerce").to_numpy(float)[0]
            if pd.isna(base):
                base = medians[other]
            small.loc[i, f"{other}_imp"] = base
        small.loc[i, f"{variable}_imp"] = medians[variable]
    small_design = np.asarray(patsy.build_design_matrices([design_info], small, return_type="dataframe")[0], dtype=float)
    names = list(design_info.column_names)
    name_to_position = {name: i for i, name in enumerate(names)}
    out = x_base.copy()
    kept_pos = {name: i for i, name in enumerate(kept)}
    for i, variable in enumerate(CONTINUOUS):
        term = f"cr({variable}_imp, df=4, constraints='center')"
        sl = slices[term]
        design_columns = [names[j] for j in range(sl.start, sl.stop)]
        matrix_columns = [kept_pos[c] for c in design_columns if c in kept_pos]
        if len(matrix_columns) != len(design_columns):
            continue
        missing = pd.to_numeric(data[variable], errors="coerce").isna().to_numpy()
        if missing.any():
            out[np.ix_(missing, matrix_columns)] = small_design[i, sl]
    return out


def fit_ps_matrix(y: np.ndarray, x: np.ndarray, treatment: np.ndarray, counts: np.ndarray) -> tuple[np.ndarray, np.ndarray, dict[str, object]]:
    supported = counts > 0
    if not supported.any() or len(np.unique(treatment[supported])) != 2:
        raise RuntimeError("empty_or_single_arm_bootstrap")
    zero = np.ptp(x[supported], axis=0) == 0
    intercept = np.zeros(x.shape[1], dtype=bool)
    intercept[0] = True
    zero &= ~intercept
    keep = ~zero
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fit = sm.GLM(y, x[:, keep], family=sm.families.Binomial(), freq_weights=counts).fit(maxiter=300, disp=0)
    score = np.asarray(fit.predict(x[:, keep]), dtype=float)
    if not bool(fit.converged):
        raise RuntimeError("not_converged")
    if not np.isfinite(score).all():
        raise RuntimeError("nonfinite_score")
    score = np.clip(score, 1e-9, 1 - 1e-9)
    weights = np.where(treatment == 1, 1 - score, score)
    diag = {
        "converged": bool(fit.converged),
        "design_columns": int(keep.sum()),
        "zero_variance_dropped": int(zero.sum()),
        "max_abs_coefficient": float(np.max(np.abs(np.asarray(fit.params, dtype=float)))),
        "max_standard_error": float(np.nanmax(np.asarray(fit.bse, dtype=float))),
        "separation_warning": any("separation" in str(w.message).lower() for w in caught),
        "n_warnings": len(caught),
    }
    return score, weights, diag


def aj_curve(times: np.ndarray, status: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(times, kind="mergesort")
    t, s, w = times[order], status[order], weights[order]
    uniq, starts = np.unique(t, return_index=True)
    risk = np.add.reduceat(w, starts)[::-1].cumsum()[::-1]
    all_event = np.add.reduceat(w * (s != 0), starts)
    target_event = np.add.reduceat(w * (s == 1), starts)
    hazard = np.divide(all_event, risk, out=np.zeros_like(all_event), where=risk > 0)
    survival_before = np.r_[1.0, np.cumprod(1 - hazard)[:-1]]
    increments = survival_before * np.divide(target_event, risk, out=np.zeros_like(target_event), where=risk > 0)
    return uniq, np.cumsum(increments)


def cif_at(times: np.ndarray, cif: np.ndarray, hour: float) -> float:
    ix = np.flatnonzero(times <= hour)
    return float(cif[ix[-1]]) if len(ix) else 0.0


def point_estimates(data: pd.DataFrame, weight_col: str | None = None, weights_override: np.ndarray | None = None, multiplicity: np.ndarray | None = None) -> pd.DataFrame:
    rows = []
    base_weights = data[weight_col].to_numpy(float) if weights_override is None else np.asarray(weights_override, dtype=float)
    mult = np.ones(len(data), dtype=float) if multiplicity is None else np.asarray(multiplicity, dtype=float)
    for name, (time_col, status_col) in OUTCOME_PREFIX.items():
        risk_by: dict[str, dict[int, float]] = {}
        for group in GROUPS:
            mask = data.index_drug.eq(group).to_numpy()
            t, c = aj_curve(data.loc[mask, time_col].to_numpy(float), data.loc[mask, status_col].to_numpy(int), (base_weights * mult)[mask])
            risk_by[group] = {d: cif_at(t, c, HOURS[d]) for d in DAYS}
        for day in DAYS:
            r1, r0 = risk_by[GROUPS[0]][day], risk_by[GROUPS[1]][day]
            rows.append({"phenotype": name, "day": day, "risk_cefepime": r1, "risk_piptazo": r0, "RD": r1-r0, "RR": r1/r0 if r0 > 0 else np.nan})
    return pd.DataFrame(rows)


def weighted_quantile_frequency(values: np.ndarray, frequency: np.ndarray, q: float) -> float:
    ok = np.isfinite(values) & (frequency > 0)
    values, frequency = values[ok], frequency[ok].astype(np.int64)
    if not len(values):
        return np.nan
    order = np.argsort(values, kind="mergesort")
    values, frequency = values[order], frequency[order]
    target = q * int(frequency.sum())
    ix = min(int(np.searchsorted(np.cumsum(frequency), target, side="left")), len(values)-1)
    return float(values[ix])


def group_weight_diagnostics(treatment: np.ndarray, weights: np.ndarray, multiplicity: np.ndarray | None = None) -> list[dict[str, float]]:
    mult = np.ones(len(weights), dtype=float) if multiplicity is None else np.asarray(multiplicity, dtype=float)
    rows = []
    for flag, group in [(1, GROUPS[0]), (0, GROUPS[1])]:
        ix = treatment == flag
        w, m = weights[ix], mult[ix]
        sw, sw2 = float(np.sum(w*m)), float(np.sum(np.square(w)*m))
        ess = sw * sw / sw2 if sw2 > 0 else np.nan
        rows.append({
            "group": group, "n": int(len(w)), "sum_weights": sw, "ESS": ess, "ESS_fraction": ess/len(w) if len(w) else np.nan,
            "weight_min": float(w[m > 0].min()) if (m > 0).any() else np.nan,
            "weight_p01": weighted_quantile_frequency(w, m, .01), "weight_p50": weighted_quantile_frequency(w, m, .5),
            "weight_p99": weighted_quantile_frequency(w, m, .99), "weight_max": float(w[m > 0].max()) if (m > 0).any() else np.nan,
        })
    return rows


def bootstrap_fixed(data: pd.DataFrame, rng: np.random.Generator) -> tuple[list[dict[str, object]], list[dict[str, float]]]:
    groups_idx = {g: np.flatnonzero(data.index_drug.eq(g).to_numpy()) for g in GROUPS}
    prepared = {
        (phen, g): (
            data.iloc[groups_idx[g]][time_col].to_numpy(float),
            data.iloc[groups_idx[g]][status_col].to_numpy(int),
            data.iloc[groups_idx[g]].overlap_weight.to_numpy(float),
        )
        for phen, (time_col, status_col) in OUTCOME_PREFIX.items() for g in GROUPS
    }
    effect_rows, weight_rows = [], []
    for replicate in range(1, TARGET_VALID + 1):
        mult = {g: rng.multinomial(len(ix), np.full(len(ix), 1 / len(ix))) for g, ix in groups_idx.items()}
        counts = np.zeros(len(data), dtype=np.int64)
        for g in GROUPS:
            counts[groups_idx[g]] = mult[g]
        weight_rows.extend({"replicate": replicate, **r} for r in group_weight_diagnostics(data.treatment_cefepime.to_numpy(int), data.overlap_weight.to_numpy(float), counts))
        risks = {}
        for phenotype, _ in OUTCOME_PREFIX.items():
            for group in GROUPS:
                t, s, w = prepared[(phenotype, group)]
                tt, cc = aj_curve(t, s, w * mult[group])
                risks[(phenotype, group)] = {day: cif_at(tt, cc, HOURS[day]) for day in DAYS}
            for day in DAYS:
                a, b = risks[(phenotype, GROUPS[0])][day], risks[(phenotype, GROUPS[1])][day]
                effect_rows.append({"replicate": replicate, "phenotype": phenotype, "day": day, "risk_cefepime": a, "risk_piptazo": b, "RD": a-b, "RR": a/b if b > 0 else np.nan})
    return effect_rows, weight_rows


def bootstrap_ps_refit(
    data: pd.DataFrame, y: np.ndarray, treatment: np.ndarray, x_base: np.ndarray,
    design_info: patsy.DesignInfo, kept: list[str], slices: dict[str, slice],
    rng: np.random.Generator, mode: str, start_replicate: int = 1,
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, float]], dict[str, int]]:
    group_ix = {g: np.flatnonzero(data.index_drug.eq(g).to_numpy()) for g in GROUPS}
    effects: list[dict[str, object]] = []
    fit_qa: list[dict[str, object]] = []
    weight_qa: list[dict[str, float]] = []
    failures: dict[str, int] = {}
    attempts = 0
    valid = 0
    while valid < TARGET_VALID and attempts < MAX_ATTEMPTS:
        attempts += 1
        mult = {g: rng.multinomial(len(ix), np.full(len(ix), 1 / len(ix))) for g, ix in group_ix.items()}
        counts = np.zeros(len(data), dtype=np.int64)
        for g in GROUPS:
            counts[group_ix[g]] = mult[g]
        try:
            x = x_base if mode == "fixed_original_imputation" else imputation_specific_matrix(data, x_base, design_info, kept, slices, counts)
            ps, weights, diag = fit_ps_matrix(y, x, treatment, counts)
            local_effects = point_estimates(data, weights_override=weights, multiplicity=counts)
            if not np.isfinite(local_effects[["risk_cefepime", "risk_piptazo", "RD"]].to_numpy(float)).all():
                raise RuntimeError("nonfinite_effect")
            valid += 1
            rep = start_replicate + valid - 1
            for row in local_effects.to_dict("records"):
                effects.append({"replicate": rep, "attempt": attempts, "mode": mode, **row})
            fit_qa.append({"replicate": rep, "attempt": attempts, "mode": mode, **diag})
            weight_qa.extend({"replicate": rep, "mode": mode, **r} for r in group_weight_diagnostics(treatment, weights, counts))
        except Exception as exc:  # noqa: BLE001 - failures are counted by safe class/message only
            label = str(exc).split(":", 1)[0][:80] or type(exc).__name__
            failures[label] = failures.get(label, 0) + 1
        if attempts % 50 == 0:
            logging.info("mode=%s attempts=%d valid=%d failures=%s", mode, attempts, valid, json.dumps(failures, sort_keys=True))
    if valid < TARGET_VALID:
        raise RuntimeError(f"only {valid} valid replicates after {attempts} attempts; failures={failures}")
    return effects, fit_qa, weight_qa, {"attempts": attempts, "valid": valid, "failed": attempts-valid, **{f"failure_{k}": v for k, v in failures.items()}}


def summarize_bootstrap(point: pd.DataFrame, boot: pd.DataFrame, mode: str) -> pd.DataFrame:
    ci = boot.groupby(["phenotype", "day"], as_index=False).agg(
        cefepime_risk_lo=("risk_cefepime", lambda x: float(np.nanquantile(x, .025))),
        cefepime_risk_hi=("risk_cefepime", lambda x: float(np.nanquantile(x, .975))),
        piptazo_risk_lo=("risk_piptazo", lambda x: float(np.nanquantile(x, .025))),
        piptazo_risk_hi=("risk_piptazo", lambda x: float(np.nanquantile(x, .975))),
        RD_lo=("RD", lambda x: float(np.nanquantile(x, .025))),
        RD_hi=("RD", lambda x: float(np.nanquantile(x, .975))),
        RR_lo=("RR", lambda x: float(np.nanquantile(x, .025))),
        RR_hi=("RR", lambda x: float(np.nanquantile(x, .975))),
        valid_replicates=("replicate", "nunique"),
    )
    return point.merge(ci, on=["phenotype", "day"], validate="one_to_one").assign(interval_method="percentile 95%", imputation_mode=mode)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    setup_logging()
    start = time.time()
    logging.info("R1-01 start UTC=%s", datetime.now(timezone.utc).isoformat())
    for p in [STEP3_PATH, STEP3_DIAG, STEP4_PATH, STEP4_BOOT, STEP4_PRIMARY, STEP4_SUPPORT, STEP3_CODE, STEP4_CODE]:
        if not p.is_file():
            raise FileNotFoundError(p)
    step3 = pd.read_parquet(STEP3_PATH)
    step4 = pd.read_parquet(STEP4_PATH)
    if step3.subject_id.duplicated().any() or step4.subject_id.duplicated().any():
        raise RuntimeError("Repeated subject_id detected: this bootstrap script expects one row per patient.")
    if not set(step4.subject_id.astype(int)).issubset(set(step3.subject_id.astype(int))):
        raise RuntimeError("Step4B analytic cohort contains IDs absent from Step3 PS data.")
    # Step4B is the frozen outcome-analysis set after seven documented impossible-time records were excluded.
    data = step4.copy().reset_index(drop=True)
    if len(data) != 10257 or data.index_drug.value_counts().to_dict() != {"cefepime": 6362, "piperacillin_tazobactam": 3895}:
        raise RuntimeError("Step4B analytic population differs from the locator/validation counts.")
    # Confirm the stored PS/overlap-weight identity before using it.
    expected_w = np.where(data.treatment_cefepime.eq(1), 1-data.propensity_score, data.propensity_score)
    if not np.allclose(expected_w, data.overlap_weight, rtol=1e-10, atol=1e-12):
        raise RuntimeError("Stored Step3 overlap weights do not match the treatment-specific formula.")
    for _, (time_col, status_col) in OUTCOME_PREFIX.items():
        if time_col not in data or status_col not in data:
            raise RuntimeError(f"Missing outcome columns {time_col}/{status_col}")
    x_base, design_info, kept, spline_slices, full_step3_ps_delta = prepare_design(step3, data)
    y = data.treatment_cefepime.to_numpy(dtype=int)
    treatment = y.copy()
    unit_counts = np.ones(len(data), dtype=np.int64)
    if not np.isfinite(full_step3_ps_delta) or full_step3_ps_delta > 1e-7:
        raise RuntimeError(f"Recreated full Step3 PS differs from stored PS: max_abs={full_step3_ps_delta}")

    # Fixed-weight reproduction: same RNG algorithm, seed, group-stratified multinomial resampling,
    # patient-level unit, competing-risk AJ estimator, and fixed Step3 weights as archived Step4B.
    fixed_rng = np.random.default_rng(SEED)
    fixed_point = point_estimates(data, "overlap_weight")
    fixed_boot_rows, fixed_weight_rows = bootstrap_fixed(data, fixed_rng)
    fixed_boot = pd.DataFrame(fixed_boot_rows)
    saved_boot = pd.read_parquet(STEP4_BOOT)
    archived = saved_boot.loc[saved_boot.definition.isin({
        "primary_lt100_gt24_168": "primary",
        "any_lt100_0_168": "broad",
        "strict_lt100_decline50_gt24_168": "strict_late",
        "strict_lt100_decline50_0_168": "strict_any",
        "severe_lt50_0_168": "severe",
    })].copy()
    map_old_to_new = {
        "primary_lt100_gt24_168": "primary",
        "any_lt100_0_168": "broad",
        "strict_lt100_decline50_gt24_168": "strict_late",
        "strict_lt100_decline50_0_168": "strict_any",
        "severe_lt50_0_168": "severe",
    }
    archived["phenotype"] = archived.definition.map(map_old_to_new)
    archived = archived.rename(columns={"risk_difference": "RD", "risk_ratio": "RR"})
    comparisons = []
    fixed_sorted = fixed_boot.sort_values(["replicate", "phenotype", "day"]).reset_index(drop=True)
    archived_sorted = archived[["replicate", "phenotype", "day", "risk_cefepime", "risk_piptazo", "RD", "RR"]].sort_values(["replicate", "phenotype", "day"]).reset_index(drop=True)
    if len(fixed_sorted) != len(archived_sorted):
        raise RuntimeError(f"Fixed bootstrap replicate count mismatch: new={len(fixed_sorted)} archive={len(archived_sorted)}")
    max_abs = {}
    for col in ["risk_cefepime", "risk_piptazo", "RD", "RR"]:
        dif = np.abs(fixed_sorted[col].to_numpy(float) - archived_sorted[col].to_numpy(float))
        max_abs[col] = float(np.nanmax(dif))
        comparisons.append({"comparison": f"fixed-bootstrap-replications:{col}", "n": int(len(dif)), "max_abs_difference": max_abs[col], "allclose_1e-10": bool(np.allclose(fixed_sorted[col], archived_sorted[col], rtol=1e-10, atol=1e-12, equal_nan=True))})
    if not all(x["allclose_1e-10"] for x in comparisons):
        raise RuntimeError(f"Fixed-weight bootstrap does not exactly reproduce archived replicates: {comparisons}")
    fixed_summary = summarize_bootstrap(fixed_point, fixed_boot, "original_fixed_weights")

    # Fit the prescribed Step3 model in the final Step4B cohort for two imputing rules.
    full_fits: dict[str, tuple[np.ndarray, np.ndarray, dict[str, object]]] = {}
    for mode in ["fixed_original_imputation", "recomputed_imputation"]:
        x_point = x_base if mode == "fixed_original_imputation" else imputation_specific_matrix(data, x_base, design_info, kept, spline_slices, unit_counts)
        ps, w, diag = fit_ps_matrix(y, x_point, treatment, unit_counts)
        full_fits[mode] = ps, w, diag
        point = point_estimates(data, weights_override=w)
        point.to_csv(RESULTS / f"R1_01_PSFIT_POINT_{mode}.csv", index=False, encoding="utf-8-sig")
        diag_row = {"mode": mode, **diag, "n": int(len(data)), "cefepime_n": int(data.treatment_cefepime.sum()), "comparator_n": int((data.treatment_cefepime == 0).sum()), "median_abs_ps_change_vs_step3": float(np.median(np.abs(ps-data.propensity_score.to_numpy(float)))), "max_abs_ps_change_vs_step3": float(np.max(np.abs(ps-data.propensity_score.to_numpy(float)))), "full_step3_original_ps_max_abs_reconstruction_difference": full_step3_ps_delta}
        pd.DataFrame([diag_row]).to_csv(RESULTS / f"R1_01_PSFIT_MODEL_QA_{mode}.csv", index=False, encoding="utf-8-sig")

    refit_summaries = []
    refit_qa_rows = []
    refit_weight_rows = []
    for i, mode in enumerate(["fixed_original_imputation", "recomputed_imputation"]):
        # Independent reproducible seed stream for each imputation sensitivity.
        rng = np.random.default_rng(SEED + 101)
        effects, fit_qa, weight_qa, counts = bootstrap_ps_refit(data, y, treatment, x_base, design_info, kept, spline_slices, rng, mode)
        boot = pd.DataFrame(effects)
        boot_summary = summarize_bootstrap(point_estimates(data, weights_override=full_fits[mode][1]), boot, mode)
        refit_summaries.append(boot_summary)
        qa = {"mode": mode, "target_valid_replicates": TARGET_VALID, **counts, "convergence_rate": len(fit_qa)/counts["attempts"], "n_failure_types": len([k for k in counts if k.startswith("failure_")])}
        refit_qa_rows.append(qa)
        refit_weight_rows.extend(weight_qa)
        pd.DataFrame(fit_qa).to_csv(RESULTS / f"R1_01_PSFIT_BOOTSTRAP_MODEL_QA_{mode}.csv", index=False, encoding="utf-8-sig")
        logging.info("completed mode=%s attempts=%d valid=%d", mode, counts["attempts"], counts["valid"])

    fixed_summary.to_csv(RESULTS / "R1_01_FIXED_WEIGHT_BOOTSTRAP_ESTIMATES.csv", index=False, encoding="utf-8-sig")
    pd.concat(refit_summaries, ignore_index=True).to_csv(RESULTS / "R1_01_PSFIT_BOOTSTRAP_ESTIMATES.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(refit_qa_rows).to_csv(RESULTS / "R1_01_BOOTSTRAP_CONVERGENCE_QA.csv", index=False, encoding="utf-8-sig")

    # Summarize refitted-weight ESS and tails without retaining patient rows or replicate-level effect tables.
    weight_df = pd.DataFrame(refit_weight_rows)
    weight_summary = []
    for (mode, group), sub in weight_df.groupby(["mode", "group"]):
        for metric in ["ESS", "ESS_fraction", "sum_weights", "weight_p50", "weight_p99", "weight_max"]:
            values = sub[metric].to_numpy(float)
            weight_summary.append({"mode": mode, "group": group, "metric": metric, "mean": float(np.nanmean(values)), "median": float(np.nanmedian(values)), "p025": float(np.nanquantile(values, .025)), "p975": float(np.nanquantile(values, .975)), "replicates": int(len(values))})
    pd.DataFrame(weight_summary).to_csv(RESULTS / "R1_01_WEIGHT_DIAGNOSTICS.csv", index=False, encoding="utf-8-sig")

    # Compare point estimates and intervals with the published Step4B estimates and exact fixed bootstrap.
    old = pd.concat([pd.read_csv(STEP4_PRIMARY), pd.read_csv(STEP4_SUPPORT)], ignore_index=True)
    old_map = {
        "primary_lt100_gt24_168": "primary",
        "any_lt100_0_168": "broad",
        "strict_lt100_decline50_gt24_168": "strict_late",
        "strict_lt100_decline50_0_168": "strict_any",
        "severe_lt50_0_168": "severe",
    }
    old = old.loc[old.definition.isin(old_map)].copy()
    old["phenotype"] = old.definition.map(old_map)
    old_by = old.rename(columns={
        "cefepime_weighted_risk": "old_risk_cefepime", "piptazo_weighted_risk": "old_risk_piptazo",
        "risk_difference": "old_RD", "risk_ratio": "old_RR",
        "risk_difference_ci_low": "old_RD_lo", "risk_difference_ci_high": "old_RD_hi",
        "risk_ratio_ci_low": "old_RR_lo", "risk_ratio_ci_high": "old_RR_hi",
        "cefepime_risk_ci_low": "old_cefepime_risk_lo", "cefepime_risk_ci_high": "old_cefepime_risk_hi",
        "piptazo_risk_ci_low": "old_piptazo_risk_lo", "piptazo_risk_ci_high": "old_piptazo_risk_hi",
    })
    fixed_compare = fixed_summary.merge(old_by, on=["phenotype", "day"], how="left", validate="one_to_one")
    # Historical risk CI columns use group-name-specific names already; select all old/new values compactly.
    for _, row in fixed_compare.iterrows():
        comparisons.append({
            "comparison": f"historical-fixed-weight-summary:{row['phenotype']}:day{int(row['day'])}",
            "n": 1,
            "max_abs_difference": float(max(abs(row["risk_cefepime"]-row["old_risk_cefepime"]), abs(row["risk_piptazo"]-row["old_risk_piptazo"]), abs(row["RD"]-row["old_RD"]), abs(row["RR"]-row["old_RR"]))),
            "allclose_1e-8": bool(np.allclose([row["risk_cefepime"], row["risk_piptazo"], row["RD"], row["RR"]], [row["old_risk_cefepime"], row["old_risk_piptazo"], row["old_RD"], row["old_RR"]], rtol=1e-8, atol=1e-10)),
        })
    pd.DataFrame(comparisons).to_csv(RESULTS / "R1_01_FIXED_BOOTSTRAP_REPRODUCIBILITY.csv", index=False, encoding="utf-8-sig")

    source_rows = []
    for role, path in [
        ("Step3 frozen PS patient data", STEP3_PATH), ("Step3 identifiability/formula diagnostic", STEP3_DIAG),
        ("Step4B frozen outcome analysis data", STEP4_PATH), ("Step4B archived bootstrap replicates", STEP4_BOOT),
        ("Step4B original primary table", STEP4_PRIMARY), ("Step4B original supporting table", STEP4_SUPPORT),
        ("Step3 generator source", STEP3_CODE), ("Step4B generator source", STEP4_CODE),
    ]:
        source_rows.append({"role": role, "path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(source_rows).to_csv(RESULTS / "R1_01_INPUTS.csv", index=False, encoding="utf-8-sig")

    # Public-safe methods and QA contain no IDs or row-level output.
    methods = f"""# R1-01 — PS refit bootstrap

## Population and estimand
The analysis uses the frozen Step4B outcome set (N={len(data):,}: cefepime {int(data.treatment_cefepime.sum()):,}; piperacillin/tazobactam {int((data.treatment_cefepime==0).sum()):,}). The one-row-per-subject check passed in both Step3 and Step4B, so stratified patient resampling is equivalent to row resampling. Step4B excludes seven impossible time-order records identified in its frozen audit. The official main endpoint is the first platelet count <100 strictly after 24 h through 168 h (`primary_status`); it is reported separately from the requested broad any-time, strict-late, strict-any, and severe phenotypes. The estimand and cause-specific state definitions remain the original overlap-population initiation-strategy CIF at Days 3, 5, and 7, with early thrombocytopenia, death, and discharge as competing events.

## Original PS and weight implementation verified
Step3 used a binomial GLM with the exact archived formula: natural cubic regression splines `cr(x_imp, df=4, constraints='center')` for age, index year, hospital day, baseline platelet, creatinine, BUN, WBC, hemoglobin, and prior-24h systemic antibiotic count; median imputation plus one missing indicator per continuous variable; categorical sex, race, hospital service, care unit, and ANC status; and the archived binary prior-condition, severity, co-medication, and culture terms. Rare service/care-unit categories were collapsed under the archived n<30 or either-arm n<5 rule; zero-variance design columns were dropped. The stored overlap weights were checked against `1-PS` for cefepime and `PS` for comparator. No trimming or truncation was used.

## Bootstrap plans
First, the archived 1,000-replicate Step4B bootstrap was regenerated with seed {SEED}, treatment-stratified patient-level multinomial resampling, fixed Step3 propensity scores and overlap weights, and the archived weighted Aalen–Johansen calculation. Replicate estimates were compared directly with `BOOTSTRAP_REPLICATES_STEP4B.parquet`.

Then, each bootstrap replicate resampled the same Step4B patients within treatment strata and refitted the archived logistic PS coefficients before recalculating overlap weights and the same CIF estimand. Frequency weights represent the resampled patient multiplicities and are likelihood-equivalent to literal row duplication for this binomial GLM. Two imputation versions were kept distinct: (a) original patient-specific imputed values and missing flags carried from Step3; (b) continuous-variable medians recalculated within each bootstrap sample and applied only to missing values. The Step3 natural-spline df=4 basis (knots and centering), categorical levels, and rare-category map are held fixed across replicates so each bootstrap changes the patient sample, PS coefficients, predicted scores, and overlap weights while preserving the original design matrix. The full Step3 PS was reconstructed from the archived formula and stored preprocessing as a formula QA check. Refit intervals are percentile 95% intervals from {TARGET_VALID} valid replicates per version; attempts and convergence/failure counts are reported. Re-estimated model medians, predicted scores, overlap weights, and bootstrap strata never leave the local process.

## Scope
This is uncertainty propagation for the measured PS model, not a change to endpoint, treatment assignment, target population, or estimand. Results are descriptive R1 sensitivity estimates and do not establish absence of residual confounding. No selection by p-value was used.
"""
    (RESULTS / "R1_01_METHODS.md").write_text(methods, encoding="utf-8")
    qa = {
        "item": "R1-01",
        "status": "COMPLETED" if all(r["valid"] == TARGET_VALID for r in refit_qa_rows) else "INCOMPLETE",
        "step3_n": int(len(step3)), "step4b_n": int(len(data)),
        "duplicate_subject_rows_step3": int(step3.subject_id.duplicated().sum()),
        "duplicate_subject_rows_step4b": int(data.subject_id.duplicated().sum()),
        "stored_weight_formula_pass": True,
        "fixed_bootstrap_exact_replicate_reproduction_pass": True,
        "historical_point_estimate_comparison_allclose_1e_8": bool(all(r.get("allclose_1e-8", True) for r in comparisons if r["comparison"].startswith("historical-fixed-weight-summary"))),
        "bootstrap_valid_counts": refit_qa_rows,
        "failed_fits_by_reason": {row["mode"]: {k: v for k, v in row.items() if k.startswith("failure_")} for row in refit_qa_rows},
        "software": {"python": __import__("sys").version.split()[0], "pandas": pd.__version__, "numpy": np.__version__, "statsmodels": statsmodels.__version__, "patsy": patsy.__version__},
        "elapsed_seconds": round(time.time()-start, 3),
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "source_hashes": {r["role"]: r["sha256"] for r in source_rows},
    }
    (RESULTS / "R1_01_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    (RESULTS / "R1_01_QA.md").write_text(
        "# R1-01 QA\n\n"
        f"- Status: {qa['status']}\n"
        f"- Unique patient resampling unit: confirmed, no repeated subject IDs in Step3/Step4B.\n"
        f"- Archived fixed-weight bootstrap exact replicate comparison: PASS. Max absolute replicate difference: {max(max_abs.values()):.3g}.\n"
        f"- Each PS-refit imputation plan target: {TARGET_VALID} valid replicates. See `R1_01_BOOTSTRAP_CONVERGENCE_QA.csv` and JSON for attempts/failures.\n"
        f"- Stored PS/weight identity: PASS.\n"
        f"- Elapsed seconds: {qa['elapsed_seconds']}\n",
        encoding="utf-8",
    )
    logging.info("R1-01 done elapsed_sec=%.3f", time.time()-start)
    print(json.dumps({"item": "R1-01", "status": qa["status"], "valid_counts": refit_qa_rows, "max_fixed_replicate_abs_difference": max(max_abs.values()), "historical_point_estimate_comparison_allclose": qa["historical_point_estimate_comparison_allclose_1e_8"], "elapsed_seconds": qa["elapsed_seconds"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
