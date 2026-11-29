from __future__ import annotations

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
