from __future__ import annotations

"""Shared methods for the independent, read-only Phase 2 analyses."""

import hashlib
import os
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm

BASE = Path(os.environ["MIMIC_HEMATOLOGY_ROOT"])
STEP1 = BASE / "MIMIC_FOUR_DRUG_TTE_STEP1_NEW_USER_COHORT"
STEP2 = BASE / "MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY"
STEP3 = BASE / "MIMIC_FOUR_DRUG_TTE_STEP3_PS_OVERLAP"
STEP4 = BASE / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
STEP5 = BASE / "MIMIC_CEFEPIME_STEP5A_DECHALLENGE"
EICU = Path(os.environ.get("EICU_ANALYSIS_ROOT", "."))
PHASE1 = Path(os.environ.get("SCIENTIFIC_REPORTS_R1_PHASE1_DIR", "."))
OUT = Path(os.environ["SCIENTIFIC_REPORTS_R1_OUTPUT_DIR"])
RES = OUT / "results"
LOG = OUT / "logs"
CODE = OUT / "code"

S3_PATH = STEP3 / "STEP3_PS_DATA_CEFEPIME_VS_PIPTAZO.parquet"
S4_PATH = STEP4 / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"
ADM_PATH = STEP1 / "02_FOUR_DRUG_STRICT_IV_ADMINISTRATIONS.parquet"
S2_BASE_PATH = STEP2 / "STEP2_FINAL_BASELINE_ELIGIBLE.parquet"
S2_PLT_PATH = STEP2 / "STEP2_PLATELET_FOLLOWUP_EVENTS.parquet"
S5_PATH = STEP5 / "STEP5A_DECHALLENGE_PATIENT_LEVEL.parquet"
EICU_PATH = EICU / "EICU_E2_FINAL_ANALYTIC_COHORT.parquet"
EICU_PLT_PATH = EICU / "EICU_E2_PLATELET_LONG.parquet"

GROUPS = ["cefepime", "piperacillin_tazobactam"]
HORIZONS = {3: 72.0, 5: 120.0, 7: 168.0}
CONT = ["age", "index_year", "hospital_day_at_index", "baseline_platelet", "creatinine", "BUN", "WBC", "hemoglobin", "other_systemic_antibiotic_count_prior24h"]
IMP = [f"{x}_imp" for x in CONT]
MISS = [f"{x}_missing" for x in CONT]
PRIOR = ["prior_CKD", "prior_chronic_liver_disease", "prior_heart_failure", "prior_diabetes", "prior_chronic_pulmonary_disease", "prior_solid_malignancy", "prior_hematologic_malignancy", "prior_solid_organ_transplant", "prior_stem_cell_transplant_or_BMT"]
BINARY = PRIOR + ["ICU_status_at_index", "vasopressor_prior24h", "invasive_mechanical_ventilation_prior24h", "RRT_prior24h", "RBC_transfusion_prior24h", "plasma_transfusion_prior24h", "cryo_prior24h", "vancomycin_prior24h", "linezolid_prior24h", "metronidazole_prior24h", "aminoglycoside_prior24h", "fluoroquinolone_prior24h", "aztreonam_prior24h", "heparin_or_LMWH_prior24h", "baseline_culture_blood", "baseline_culture_respiratory", "baseline_culture_urine", "baseline_culture_abdominal_or_biliary", "baseline_culture_skin_wound", "baseline_culture_CSF", "baseline_culture_other", "baseline_no_culture", "prior_positive_culture", "prior_pseudomonas"]
CATS = ["sex_ps", "race_group_ps", "hospital_service_ps", "careunit_ps", "ANC_status"]
PS_FORMULA = "treatment_cefepime ~ " + " + ".join([f"cr({x}, df=4, constraints='center')" for x in IMP] + MISS + [f"C({x})" for x in CATS] + BINARY)
CC_FORMULA = "treatment_cefepime ~ " + " + ".join([f"cr({x}, df=4, constraints='center')" for x in CONT] + [f"C({x})" for x in CATS] + BINARY)

OUTCOMES = {
    "broad_any_lt100": ("any_lt100_time_hours", "any_lt100_status"),
    "strict_late": ("strict_late_time_hours", "strict_late_status"),
    "strict_any": ("strict_any_time_hours", "strict_any_status"),
    "severe_lt50": ("severe_time_hours", "severe_status"),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def safe_count(n: int) -> int | str:
    return "<5" if 0 < int(n) < 5 else int(n)


def weighted_ess(w: np.ndarray) -> float:
    w = np.asarray(w, dtype=float)
    denom = float(np.square(w).sum())
    return float(w.sum() ** 2 / denom) if denom > 0 else float("nan")


def aj_curve(times: np.ndarray, status: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    t = np.asarray(times, dtype=float)
    s = np.asarray(status, dtype=int)
    w = np.asarray(weights, dtype=float)
    order = np.argsort(t, kind="mergesort")
    t, s, w = t[order], s[order], w[order]
    uniq, starts = np.unique(t, return_index=True)
    risk = np.add.reduceat(w, starts)[::-1].cumsum()[::-1]
    all_events = np.add.reduceat(w * (s != 0), starts)
    targets = np.add.reduceat(w * (s == 1), starts)
    hazards = np.divide(all_events, risk, out=np.zeros_like(all_events), where=risk > 0)
    surv = np.r_[1.0, np.cumprod(1.0 - hazards)[:-1]]
    cif = np.cumsum(surv * np.divide(targets, risk, out=np.zeros_like(targets), where=risk > 0))
    return uniq, cif


def cif_at(times: np.ndarray, cif: np.ndarray, horizon: float) -> float:
    idx = np.flatnonzero(np.asarray(times) <= float(horizon))
    return float(cif[idx[-1]]) if len(idx) else 0.0


def weighted_smd(frame: pd.DataFrame, treatment: np.ndarray, weights: np.ndarray | None = None) -> pd.DataFrame:
    """Absolute SMDs for original baseline variables and expanded categorical levels."""
    t = np.asarray(treatment, dtype=int)
    w = np.ones(len(frame), dtype=float) if weights is None else np.asarray(weights, dtype=float)
    features: dict[str, np.ndarray] = {}
    for raw, imp in zip(CONT, IMP):
        col = imp if imp in frame.columns else raw
        x = pd.to_numeric(frame[col], errors="coerce").to_numpy(float)
        if not np.isfinite(x).all():
            x = np.where(np.isfinite(x), x, np.nanmedian(x))
        features[raw] = x
    for c in BINARY:
        if c in frame.columns:
            features[c] = pd.to_numeric(frame[c], errors="coerce").fillna(0).to_numpy(float)
    for c in CATS:
        if c in frame.columns:
            v = frame[c].fillna("Unknown").astype(str).replace("", "Unknown")
            for level in sorted(v.unique()):
                features[f"{c}={level}"] = v.eq(level).to_numpy(float)

    rows = []
    for name, x in features.items():
        vals = []
        variances = []
        for arm in (1, 0):
            ix = (t == arm) & np.isfinite(x) & (w > 0)
            wa, xa = w[ix], x[ix]
            sw = wa.sum()
            mu = float(np.sum(wa * xa) / sw) if sw else np.nan
            var = float(np.sum(wa * np.square(xa - mu)) / sw) if sw else np.nan
            vals.append(mu)
            variances.append(var)
        denom = np.sqrt((variances[0] + variances[1]) / 2.0)
        smd = (vals[0] - vals[1]) / denom if denom > 0 else (0.0 if vals[0] == vals[1] else np.nan)
        rows.append({"variable": name, "mean_cefepime": vals[0], "mean_piptazo": vals[1], "SMD": smd, "abs_SMD": abs(smd) if np.isfinite(smd) else np.nan})
    return pd.DataFrame(rows)


def make_design(reference: pd.DataFrame, analytic: pd.DataFrame, formula: str = PS_FORMULA, complete_case: bool = False) -> tuple[np.ndarray, patsy.DesignInfo, list[str], float]:
    """Freeze Patsy spline/categories on a reference population and apply to analytic rows."""
    yref, xref = patsy.dmatrices(formula, reference, return_type="dataframe")
    keep = [c for c in xref.columns if c == "Intercept" or xref[c].nunique(dropna=False) > 1]
    info = xref.design_info
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model = sm.GLM(yref.iloc[:, 0], xref[keep], family=sm.families.Binomial()).fit(maxiter=300, disp=0)
    ref_ps = np.clip(np.asarray(model.predict(xref[keep]), float), 1e-9, 1 - 1e-9)
    if "propensity_score" in reference.columns and not complete_case:
        delta = float(np.max(np.abs(ref_ps - pd.to_numeric(reference.propensity_score, errors="coerce").to_numpy(float))))
    else:
        delta = float("nan")
    xa = patsy.build_design_matrices([info], analytic, return_type="dataframe")[0]
    matrix = xa[keep].to_numpy(float)
    return matrix, info, keep, delta


def fit_frequency_glm(y: np.ndarray, x: np.ndarray, treatment: np.ndarray, counts: np.ndarray) -> tuple[np.ndarray, np.ndarray, dict[str, float | int | bool]]:
    supported = counts > 0
    if len(np.unique(treatment[supported])) != 2:
        raise RuntimeError("single_arm_resample")
    zero = np.ptp(x[supported], axis=0) == 0
    zero[0] = False
    keep = ~zero
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fit = sm.GLM(y, x[:, keep], family=sm.families.Binomial(), freq_weights=counts).fit(maxiter=300, disp=0)
    score = np.asarray(fit.predict(x[:, keep]), dtype=float)
    if not fit.converged or not np.isfinite(score).all():
        raise RuntimeError("ps_nonconvergence_or_nonfinite")
    score = np.clip(score, 1e-9, 1 - 1e-9)
    weight = np.where(treatment == 1, 1 - score, score)
    qa = {
        "converged": bool(fit.converged),
        "design_columns": int(keep.sum()),
        "zero_variance_dropped": int(zero.sum()),
        "max_abs_coefficient": float(np.max(np.abs(np.asarray(fit.params, dtype=float)))),
        "n_warnings": int(len(caught)),
    }
    return score, weight, qa
