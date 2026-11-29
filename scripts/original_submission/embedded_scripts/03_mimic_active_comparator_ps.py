from __future__ import annotations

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
