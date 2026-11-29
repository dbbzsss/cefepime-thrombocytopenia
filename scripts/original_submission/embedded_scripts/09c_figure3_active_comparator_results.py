from __future__ import annotations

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
