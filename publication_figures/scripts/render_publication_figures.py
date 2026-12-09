"""Render Figures 1-3 and S1-S5 from disclosure-reviewed aggregate CSVs.

All panels use Matplotlib/Agg. No statistical model is fit in this script.
"""
from __future__ import annotations

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.ticker import FixedFormatter, FixedLocator, NullFormatter, NullLocator


DATA = Path(os.environ.get("CEF_R1_FIGURE_DATA", "data"))
FIGURES = Path(os.environ.get("CEF_R1_FIGURE_OUTPUT", "figures"))
FIGURES.mkdir(parents=True, exist_ok=True)

COLORS = {
    "cefepime": "#0072B2",
    "piperacillin_tazobactam": "#D55E00",
    "piptazo": "#D55E00",
    "ceftazidime": "#009E73",
    "meropenem": "#CC79A7",
    "ink": "#202124",
    "muted": "#666A70",
    "grid": "#D8DDE3",
    "before": "#A6ADB4",
    "after": "#0072B2",
    "MIMIC-IV": "#6A3D9A",
    "eICU-CRD": "#E69F00",
}
METHODS = [
    ("fixed_original_weights", "original_fixed_weights", "Fixed original weights"),
    ("PS_refit", "fixed_original_imputation", "PS refit; frozen imputation"),
    ("PS_refit", "recomputed_imputation", "PS refit; recomputed imputation"),
]
PHENOTYPES = {
    "primary": "Primary strict",
    "broad": "Broad <100",
    "strict_late": "Strict late",
    "strict_any": "Strict any time",
    "severe": "Severe <50",
}


def read(name: str) -> pd.DataFrame:
    path = DATA / name
    if not path.exists():
        raise FileNotFoundError(f"Required aggregate plot data missing: {name}")
    return pd.read_csv(path)


def numeric(frame: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    result = frame.copy()
    for col in cols:
        result[col] = pd.to_numeric(result[col], errors="coerce")
    return result


def panel(ax: plt.Axes, letter: str, title: str | None = None) -> None:
    ax.text(-0.12, 1.03, letter, transform=ax.transAxes, ha="left", va="bottom", fontsize=10, fontweight="bold", color=COLORS["ink"])
    if title:
        ax.set_title(title, loc="center", pad=7, fontsize=8.2, fontweight="bold")


def style_axes(ax: plt.Axes, *, grid: str = "x") -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines["left"].set_color("#73777C")
    ax.spines["bottom"].set_color("#73777C")
    ax.tick_params(colors=COLORS["ink"], length=2.5, width=0.6, labelsize=6.7)
    if grid:
        ax.grid(axis=grid, color=COLORS["grid"], linewidth=0.55, zorder=0)
    ax.set_axisbelow(True)


def log_ticks(ax: plt.Axes, values: list[float], labels: list[str]) -> None:
    ax.xaxis.set_major_locator(FixedLocator(values))
    ax.xaxis.set_major_formatter(FixedFormatter(labels))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.tick_params(axis="x", which="minor", labelbottom=False)
    ax.xaxis.offsetText.set_visible(False)


def save_figure(fig: plt.Figure, stem: str) -> None:
    for ext in ("pdf", "eps", "tiff", "png"):
        path = FIGURES / f"{stem}.{ext}"
        if ext in {"pdf", "eps"}:
            fig.savefig(path, format=ext, bbox_inches="tight", facecolor="white")
        elif ext == "tiff":
            fig.savefig(path, format="tiff", dpi=600, bbox_inches="tight", facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
        else:
            fig.savefig(path, format="png", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def add_box(ax: plt.Axes, x: float, y: float, w: float, h: float, title: str, body: list[str], color: str, fontsize: float = 6.2, title_size: float = 7.1, body_offset: float = 0.075) -> None:
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.018", linewidth=0.9, edgecolor=color, facecolor="white", transform=ax.transAxes, clip_on=False)
    ax.add_patch(patch)
    ax.text(x + 0.018, y + h - 0.035, title, transform=ax.transAxes, va="top", ha="left", fontsize=title_size, fontweight="bold", color=color)
    ax.text(x + 0.018, y + h - body_offset, "\n".join(body), transform=ax.transAxes, va="top", ha="left", fontsize=fontsize, color=COLORS["ink"], linespacing=1.28)


def fig1() -> None:
    d = read("figure1_flow_aggregate.csv")
    fig = plt.figure(figsize=(7.2, 7.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.25])
    ax = fig.add_subplot(gs[0])
    ax.set_axis_off()
    panel(ax, "A", "MIMIC-IV cohorts")
    add_box(ax, 0.015, 0.31, 0.19, 0.44, "Separate cefepime cohort", ["V3.1 risk-factor analysis", "Eligible cohort", f"n = {int(d.loc[d.stage.eq('Standalone cefepime cohort'), 'n'].iloc[0]):,}"], COLORS["cefepime"], 6.4)
    init = d.loc[d.stage.eq("Step 2 eligible initiators")]
    init_body = [f"CEF  {int(init.loc[init.arm.eq('Cefepime'), 'n'].iloc[0]):,}", f"PTZ  {int(init.loc[init.arm.eq('Piperacillin/tazobactam'), 'n'].iloc[0]):,}", f"MEM  {int(init.loc[init.arm.eq('Meropenem'), 'n'].iloc[0]):,}", f"CAZ  {int(init.loc[init.arm.eq('Ceftazidime'), 'n'].iloc[0]):,}"]
    add_box(ax, 0.255, 0.25, 0.22, 0.56, "Step 2 eligible initiators", init_body, COLORS["ink"], 6.5)
    s4b = d.loc[d.stage.eq("Step 4B primary analytic cohort")]
    add_box(ax, 0.55, 0.51, 0.20, 0.30, "Step 4B primary", [f"CEF  {int(s4b.loc[s4b.arm.eq('Cefepime'), 'n'].iloc[0]):,}", f"PTZ  {int(s4b.loc[s4b.arm.eq('Piperacillin/tazobactam'), 'n'].iloc[0]):,}", "Overlap-weighted comparison"], COLORS["piperacillin_tazobactam"], 6.1)
    s4c = d.loc[d.stage.eq("Step 4C secondary analytic cohort")]
    add_box(ax, 0.78, 0.51, 0.20, 0.30, "Step 4C secondary", [f"CEF  {int(s4c.loc[s4c.arm.eq('Cefepime'), 'n'].iloc[0]):,}", f"CAZ  {int(s4c.loc[s4c.arm.eq('Ceftazidime'), 'n'].iloc[0]):,}", "Secondary comparator"], COLORS["ceftazidime"], 6.1)
    ax.add_patch(FancyArrowPatch((0.48, 0.60), (0.545, 0.66), transform=ax.transAxes, arrowstyle="-|>", mutation_scale=9, color="#7C8288", linewidth=0.8))
    ax.add_patch(FancyArrowPatch((0.48, 0.47), (0.775, 0.60), transform=ax.transAxes, arrowstyle="-|>", mutation_scale=9, color="#7C8288", linewidth=0.8))
    ax.text(0.55, 0.32, "Step 2 eligible counts and Step 4B counts are shown separately.\nSeven records were removed at final timestamp validation.", transform=ax.transAxes, fontsize=6.1, color=COLORS["muted"], va="top")

    ax = fig.add_subplot(gs[1])
    ax.set_axis_off()
    panel(ax, "B", "eICU-CRD external cohort flow")
    e = d.loc[d.panel.eq("B")]
    stages = e[["stage", "stage_order"]].drop_duplicates().sort_values("stage_order")
    x0, gap, w, h, y = 0.020, 0.012, 0.150, 0.50, 0.27
    colors = [COLORS["ink"], COLORS["ink"], COLORS["ink"], COLORS["ink"], COLORS["ink"], COLORS["eICU-CRD"]]
    prev_x = None
    for i, (_, stage_row) in enumerate(stages.iterrows()):
        x = x0 + i * (w + gap)
        rows = e.loc[e.stage.eq(stage_row.stage)]
        cef = int(rows.loc[rows.arm.eq("Cefepime"), "n"].iloc[0])
        ptz = int(rows.loc[rows.arm.eq("Piperacillin/tazobactam"), "n"].iloc[0])
        labels = {
            "Documented in-unit starts": "Documented\nstarts",
            "ICU-observed eligible starts": "ICU-observed\nstarts",
            "Common-treatment hospitals": "Common\nhospitals",
            "Baseline platelet available": "Baseline\nplatelet",
            "Baseline platelet ≥150": "Platelet\n≥150",
            "Final analytic cohort": "Final\ncohort",
        }
        label = labels[stage_row.stage]
        add_box(ax, x, y, w, h, label, [f"CEF  {cef:,}", f"PTZ  {ptz:,}"], colors[i], 5.2, title_size=4.9, body_offset=0.20)
        if prev_x is not None:
            ax.add_patch(FancyArrowPatch((prev_x, y + h / 2), (x - 0.006, y + h / 2), transform=ax.transAxes, arrowstyle="-|>", mutation_scale=8, color="#7C8288", linewidth=0.75))
        prev_x = x + w + 0.005
    ax.text(0.02, 0.14, "CEF, cefepime; PTZ, piperacillin/tazobactam. Counts are aggregate cohort-flow totals.", transform=ax.transAxes, fontsize=6.1, color=COLORS["muted"])
    save_figure(fig, "Figure_1")


def fig2() -> None:
    outcome = numeric(read("figure2_outcome_spectrum.csv"), ["events", "eligible", "risk_pct", "ci_lower_pct", "ci_upper_pct"])
    hist = numeric(read("figure2_event_time_bins.csv"), ["bin_start_hours", "bin_end_hours", "first_strict_event_n"])
    summary = numeric(read("figure2_event_time_summary.csv"), ["median_hours", "iqr_q1_hours", "iqr_q3_hours"])
    traj = read("figure2_platelet_trajectory.csv")
    traj = numeric(traj, ["n_measured", "median_pct_baseline", "iqr_q1_pct_baseline", "iqr_q3_pct_baseline"])
    order = ["Baseline", "0–24", "24–48", "48–72", "72–96", "96–120"]
    fig = plt.figure(figsize=(7.2, 5.7), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.1])
    ax = fig.add_subplot(gs[0, 0])
    yy = np.arange(len(outcome))
    ax.errorbar(outcome.risk_pct, yy, xerr=[outcome.risk_pct - outcome.ci_lower_pct, outcome.ci_upper_pct - outcome.risk_pct], fmt="o", color=COLORS["cefepime"], ecolor=COLORS["cefepime"], capsize=2.3, markersize=4.0, linewidth=1.0, zorder=3)
    short_outcomes = ["Platelet <100", "Strict: <100 + ≥50% decline", "Platelet <50"]
    ax.set_yticks(yy, short_outcomes)
    ax.invert_yaxis()
    ax.set_xlabel("Observed risk (%)")
    ax.set_xlim(0, max(outcome.ci_upper_pct) * 1.25)
    for i, row in outcome.reset_index(drop=True).iterrows():
        ax.text(row.ci_upper_pct + 0.035, i, f"{int(row.events)}/{int(row.eligible)}", va="center", fontsize=5.8, color=COLORS["muted"])
    panel(ax, "A", "Phenotype spectrum")
    style_axes(ax)

    ax = fig.add_subplot(gs[0, 1])
    hist = hist.sort_values("bin_start_hours")
    widths = hist.bin_end_hours - hist.bin_start_hours
    ax.bar(hist.bin_start_hours + widths / 2, hist.first_strict_event_n, width=widths * 0.88, align="center", color=COLORS["cefepime"], edgecolor="white", linewidth=0.7, zorder=2)
    med = float(summary.iloc[0].median_hours)
    ax.axvline(med, color=COLORS["piperacillin_tazobactam"], linestyle="--", linewidth=1.0, label=f"Median {med:.1f} h")
    ax.set_xlim(24, 168)
    ax.set_xlabel("Hours after first dose")
    ax.set_ylabel("First strict events")
    ax.legend(frameon=False, fontsize=6.2, loc="upper right")
    panel(ax, "B", "First strict events, 24–168 h")
    style_axes(ax)

    ax = fig.add_subplot(gs[1, :])
    times = [t for t in order if t in set(traj.time_window)]
    xmap = {t: i for i, t in enumerate(times)}
    for group, part in traj.groupby("trajectory_group", sort=False):
        part = part.copy()
        part["x"] = part.time_window.map(xmap)
        part = part.sort_values("x")
        is_event = "strict phenotype" in group.lower() and "no observed" not in group.lower()
        color = COLORS["piperacillin_tazobactam"] if is_event else COLORS["cefepime"]
        label = "Observed strict phenotype by Day 7" if is_event else "No observed strict phenotype by Day 7"
        light = "#D9EBF5" if color == COLORS["cefepime"] else "#FBE3D3"
        ax.fill_between(part.x, part.iqr_q1_pct_baseline, part.iqr_q3_pct_baseline, color=light, linewidth=0)
        ax.plot(part.x, part.median_pct_baseline, marker="o", markersize=3.3, color=color, linewidth=1.35, label=label)
    ax.set_xticks(range(len(times)), times, rotation=35, ha="right")
    ax.set_ylabel("Platelet count (% of baseline)")
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, fontsize=5.5, loc="best")
    panel(ax, "C", "Platelet trajectory")
    style_axes(ax)
    save_figure(fig, "Figure_2")


def fig3() -> None:
    effects = read("figure3_day7_effects.csv")
    effects = numeric(effects, ["risk_ratio", "risk_ratio_ci_low", "risk_ratio_ci_high", "risk_difference_pp", "risk_difference_ci_low_pp", "risk_difference_ci_high_pp"])
    labels = []
    for row in effects.itertuples(index=False):
        db = "eICU" if row.database == "eICU-CRD" else "MIMIC"
        comp = "CEF vs CAZ" if "ceftazidime" in row.comparison.lower() else "CEF vs PTZ"
        out = "Broad <100" if row.outcome.startswith("Broad") else ("Strict <100 + ≥50%" if row.outcome.startswith("Strict") else "Severe <50")
        labels.append(f"{db}, {comp}  |  {out}")
    effects["label"] = labels
    effects = effects.iloc[::-1].reset_index(drop=True)
    fig = plt.figure(figsize=(7.2, 9.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0])
    ax = fig.add_subplot(gs[0, 0])
    yy = np.arange(len(effects))
    ax.errorbar(effects.risk_ratio, yy, xerr=[effects.risk_ratio - effects.risk_ratio_ci_low, effects.risk_ratio_ci_high - effects.risk_ratio], fmt="o", markersize=3.4, capsize=2.0, color=COLORS["cefepime"], ecolor=COLORS["muted"], linewidth=0.9)
    ax.axvline(1, color=COLORS["ink"], linestyle="--", linewidth=0.85)
    ax.set_xscale("log")
    ax.set_xlim(0.15, 5)
    log_ticks(ax, [0.25, 0.5, 1, 2, 4], ["0.25", "0.5", "1", "2", "4"])
    ax.set_yticks(yy, effects.label, fontsize=5.9)
    ax.set_xlabel("Risk ratio (95% CI; log scale)")
    panel(ax, "A", "Day-7 risk ratios")
    style_axes(ax)
    ax = fig.add_subplot(gs[0, 1])
    ax.errorbar(effects.risk_difference_pp, yy, xerr=[effects.risk_difference_pp - effects.risk_difference_ci_low_pp, effects.risk_difference_ci_high_pp - effects.risk_difference_pp], fmt="o", markersize=3.4, capsize=2.0, color=COLORS["piperacillin_tazobactam"], ecolor=COLORS["muted"], linewidth=0.9)
    ax.axvline(0, color=COLORS["ink"], linestyle="--", linewidth=0.85)
    ax.set_yticks(yy, [""] * len(yy))
    ax.set_xlabel("Risk difference (percentage points; 95% CI)")
    panel(ax, "B", "Day-7 risk differences")
    style_axes(ax)

    curve = numeric(read("figure3_aj_curve_hourly_aggregate.csv"), ["time_hours", "cif"])
    curve["treatment"] = curve["treatment"].replace({"piptazo": "piperacillin_tazobactam"})
    ci = numeric(read("figure3_landmark_pointwise_ci.csv"), ["day", "risk_pct", "ci_low_pct", "ci_high_pct"])
    colors = {"cefepime": COLORS["cefepime"], "piperacillin_tazobactam": COLORS["piperacillin_tazobactam"]}
    for row_i, database in enumerate(["MIMIC-IV", "eICU-CRD"]):
        ax = fig.add_subplot(gs[1, row_i])
        data = curve.loc[curve.database.eq(database)]
        for treatment, part in data.groupby("treatment", sort=False):
            col = colors[treatment]
            label = "Cefepime" if treatment == "cefepime" else "Piperacillin/tazobactam"
            ax.step(part.time_hours, part.cif * 100, where="post", color=col, linewidth=1.35, label=label)
            err = ci.loc[ci.database.eq(database) & ci.treatment.eq(treatment)].sort_values("day")
            ax.errorbar(err.day * 24, err.risk_pct, yerr=[err.risk_pct - err.ci_low_pct, err.ci_high_pct - err.risk_pct], fmt="o", color=col, ecolor=col, capsize=2.2, markersize=3.0, linewidth=0.85, zorder=4)
        ax.set_xlim(0, 168)
        ax.set_ylim(bottom=0)
        ax.set_xticks([0, 24, 48, 72, 96, 120, 144, 168], ["0", "1", "2", "3", "4", "5", "6", "7"])
        ax.set_xlabel("Days from first dose")
        ax.set_ylabel("Cumulative incidence (%)")
        ax.legend(frameon=False, fontsize=6.1, loc="upper left")
        letter = "C" if row_i == 0 else "D"
        panel(ax, letter, f"{database} strict phenotype")
        ax.text(0.02, 0.02, "Points and whiskers: bootstrap 95% CIs at Days 3, 5, and 7.", transform=ax.transAxes, fontsize=5.4, color=COLORS["muted"], va="bottom")
        style_axes(ax)
    save_figure(fig, "Figure_3")


def fig_s1() -> None:
    forest = read("figure_s1_forest.csv")
    forest = numeric(forest, ["or", "ci_lower", "ci_upper", "p_value", "p_nonlinearity"])
    rcs = read("figure_s1_rcs.csv")
    rcs = numeric(rcs, ["x", "reference_x", "adjusted_or", "ci_lower", "ci_upper"])
    linear = forest.loc[forest["or"].notna()].copy().iloc[::-1].reset_index(drop=True)
    fig = plt.figure(figsize=(7.2, 10.3), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.55, 1.0])
    ax = fig.add_subplot(gs[0, :])
    yy = np.arange(len(linear))
    ax.errorbar(linear["or"], yy, xerr=[linear["or"] - linear.ci_lower, linear.ci_upper - linear["or"]], fmt="o", color=COLORS["cefepime"], ecolor=COLORS["muted"], capsize=2.1, markersize=3.5, linewidth=0.9)
    ax.axvline(1, color=COLORS["ink"], linestyle="--", linewidth=0.85)
    ax.set_xscale("log")
    log_ticks(ax, [0.5, 1, 2, 4, 6], ["0.5", "1", "2", "4", "6"])
    ax.set_xlim(max(0.15, linear.ci_lower.min() * 0.75), linear.ci_upper.max() * 1.28)
    ax.set_yticks(yy, linear.display_name)
    ax.set_xlabel("Adjusted odds ratio (95% CI; log scale)")
    panel(ax, "A", "Adjusted risk-factor model")
    style_axes(ax)
    variables = [("age_per10", "Age (years)"), ("log2_creatinine", "Creatinine"), ("wbc_per5", "White blood cell count")]
    for idx, (var, label) in enumerate(variables):
        ax = fig.add_subplot(gs[1, idx])
        part = rcs.loc[rcs.variable.eq(var)].sort_values("x")
        color = [COLORS["cefepime"], COLORS["piperacillin_tazobactam"], COLORS["ceftazidime"]][idx]
        light = ["#D9EBF5", "#FBE3D3", "#D7F0E6"][idx]
        ax.fill_between(part.x, part.ci_lower, part.ci_upper, color=light, linewidth=0)
        ax.plot(part.x, part.adjusted_or, color=color, linewidth=1.45)
        ref = float(part.reference_x.iloc[0])
        ax.axhline(1, color=COLORS["ink"], linestyle="--", linewidth=0.7)
        ax.axvline(ref, color="#8A8F95", linestyle=":", linewidth=0.75)
        yrow = forest.loc[forest.variable.eq(var)].iloc[0]
        p_nonlin = float(yrow.p_nonlinearity)
        ax.set_title(f"{label}\nNonlinearity P = {p_nonlin:.3g}; reference = {ref:g}", loc="left", fontsize=6.6, pad=5)
        ax.set_xlabel(label)
        ax.set_ylabel("Adjusted OR")
        ax.set_ylim(bottom=0)
        panel(ax, chr(ord("B") + idx))
        style_axes(ax)
    save_figure(fig, "Figure_S1")


def fig_s2() -> None:
    data = read("figure_s2_balance.csv")
    data = numeric(data, ["absolute_smd_before", "absolute_smd_after"])
    comparison_order = [
        "MIMIC: cefepime vs piperacillin/tazobactam",
        "MIMIC: cefepime vs ceftazidime",
        "eICU: cefepime vs piperacillin/tazobactam",
    ]
    titles = ["MIMIC-IV: cefepime vs PTZ", "MIMIC-IV: cefepime vs CAZ", "eICU-CRD: cefepime vs PTZ"]
    fig, axs = plt.subplots(3, 1, figsize=(7.2, 16.0), constrained_layout=True, sharex=True)
    for i, (ax, comp, title) in enumerate(zip(axs, comparison_order, titles)):
        part = data.loc[data.comparison.eq(comp)].copy().sort_values("absolute_smd_before", ascending=True)
        y = np.arange(len(part))
        ax.scatter(part.absolute_smd_before, y, s=12, marker="o", color=COLORS["before"], label="Before weighting", zorder=3)
        after_color = COLORS["cefepime"] if i == 0 else (COLORS["ceftazidime"] if i == 1 else COLORS["eICU-CRD"])
        ax.scatter(part.absolute_smd_after, y, s=13, marker="D", color=after_color, label="After overlap weighting", zorder=4)
        ax.axvline(0.10, color=COLORS["ink"], linestyle="--", linewidth=0.8)
        ax.set_yticks(y, part.display_name, fontsize=5.8)
        ax.set_title(title, loc="left", fontsize=7.4, fontweight="bold", pad=5)
        ax.invert_yaxis()
        if i == 0:
            panel(ax, "A")
            ax.legend(frameon=False, fontsize=6.0, loc="lower right", ncols=2)
        else:
            panel(ax, "B" if i == 1 else "C")
        style_axes(ax)
    axs[-1].set_xlabel("Absolute standardized mean difference")
    axs[-1].set_xlim(left=0, right=max(0.22, data.absolute_smd_before.max() * 1.06))
    fig.suptitle("All covariates; categorical values show the maximum across modeled levels", fontsize=7.2, y=1.002, color=COLORS["muted"])
    save_figure(fig, "Figure_S2")


def fig_s3() -> None:
    data = read("figure_s3_sensitivity.csv")
    data = numeric(data, ["day", "risk_ratio", "rr_ci_low", "rr_ci_high", "risk_difference_pp", "rd_ci_low_pp", "rd_ci_high_pp"])
    group_order = [
        "MIMIC-IV: cefepime vs piperacillin/tazobactam",
        "MIMIC-IV: cefepime vs ceftazidime",
        "eICU: cefepime vs piperacillin/tazobactam",
    ]
    color_for = {g: c for g, c in zip(group_order, [COLORS["cefepime"], COLORS["ceftazidime"], COLORS["eICU-CRD"]])}
    labels = []
    for row in data.itertuples(index=False):
        group = "MIMIC CEF/PTZ" if "cefepime vs piperacillin" in row.group.lower() and row.group.startswith("MIMIC") else ("MIMIC CEF/CAZ" if row.group.startswith("MIMIC") else "eICU CEF/PTZ")
        analysis = row.analysis.replace("Harmonized strict-phenotype analysis (>24 h–Day 7)", "Strict >24 h–Day 7").replace("Including events during the first 24 h", "Includes first 24 h")
        labels.append(f"{group}  |  {analysis}")
    data["label"] = labels
    data = data.iloc[::-1].reset_index(drop=True)
    fig, axs = plt.subplots(2, 1, figsize=(7.2, 8.5), constrained_layout=True, sharey=True)
    yy = np.arange(len(data))
    ax = axs[0]
    for y, row in zip(yy, data.itertuples(index=False)):
        ax.errorbar(row.risk_ratio, y, xerr=[[row.risk_ratio - row.rr_ci_low], [row.rr_ci_high - row.risk_ratio]], fmt="o", color=color_for[row.group], ecolor=color_for[row.group], markersize=3.4, capsize=2.0, linewidth=0.85)
    ax.axvline(1, color=COLORS["ink"], linestyle="--", linewidth=0.8)
    ax.set_xscale("log")
    ax.set_xlim(0.15, max(4.5, data.rr_ci_high.max() * 1.06))
    log_ticks(ax, [0.2, 0.5, 1, 2, 3, 4], ["0.2", "0.5", "1", "2", "3", "4"])
    ax.set_yticks(yy, data.label, fontsize=5.8)
    ax.set_xlabel("Risk ratio (95% CI; log scale)")
    panel(ax, "A", "Relative effects")
    style_axes(ax)
    ax = axs[1]
    for y, row in zip(yy, data.itertuples(index=False)):
        ax.errorbar(row.risk_difference_pp, y, xerr=[[row.risk_difference_pp - row.rd_ci_low_pp], [row.rd_ci_high_pp - row.risk_difference_pp]], fmt="o", color=color_for[row.group], ecolor=color_for[row.group], markersize=3.4, capsize=2.0, linewidth=0.85)
    ax.axvline(0, color=COLORS["ink"], linestyle="--", linewidth=0.8)
    ax.set_xlabel("Risk difference (percentage points; 95% CI)")
    panel(ax, "B", "Absolute effects")
    style_axes(ax)
    save_figure(fig, "Figure_S3")


def fig_s4() -> None:
    data = read("figure_s4_ps_bootstrap_effects.csv")
    data = numeric(data, ["day", "RR", "RR_ci_low", "RR_ci_high"])
    fig, axs = plt.subplots(3, 1, figsize=(7.2, 17.2), constrained_layout=True, sharex=True)
    day_colors = {3: COLORS["cefepime"], 5: COLORS["piperacillin_tazobactam"], 7: COLORS["ceftazidime"]}
    for i, (ax, (plan, imputation, title)) in enumerate(zip(axs, METHODS)):
        part = data.loc[data.bootstrap_plan.eq(plan) & data.imputation_mode.eq(imputation)].copy()
        part["phenotype_label"] = part.phenotype.map(PHENOTYPES)
        part["label"] = part.phenotype_label + "  |  Day " + part.day.astype(int).astype(str)
        part = part.sort_values(["phenotype", "day"], key=lambda col: col.map({"primary": 0, "broad": 1, "strict_late": 2, "strict_any": 3, "severe": 4}) if col.name == "phenotype" else col)
        yy = np.arange(len(part))
        for y, row in zip(yy, part.itertuples(index=False)):
            ax.errorbar(row.RR, y, xerr=[[row.RR - row.RR_ci_low], [row.RR_ci_high - row.RR]], fmt="o", color=day_colors[int(row.day)], ecolor=day_colors[int(row.day)], markersize=3.0, capsize=1.8, linewidth=0.75)
        ax.axvline(1, color=COLORS["ink"], linestyle="--", linewidth=0.8)
        ax.set_xscale("log")
        ax.set_xlim(0.15, 8)
        log_ticks(ax, [0.2, 0.5, 1, 2, 4, 6], ["0.2", "0.5", "1", "2", "4", "6"])
        ax.set_yticks(yy, part.label, fontsize=5.6)
        ax.set_title(title, loc="left", fontsize=7.4, fontweight="bold", pad=5)
        panel(ax, "ABC"[i])
        style_axes(ax)
    axs[-1].set_xlabel("Risk ratio (bootstrap 95% CI; log scale)")
    handles = [plt.Line2D([0], [0], marker="o", linestyle="", color=day_colors[d], label=f"Day {d}", markersize=3.5) for d in [3, 5, 7]]
    axs[0].legend(handles=handles, frameon=False, ncols=3, fontsize=6.0, loc="lower right")
    save_figure(fig, "Figure_S4")


def fig_s5() -> None:
    daily = read("figure_s5_daily_monitoring.csv")
    daily = numeric(daily, ["day", "tests_per_24_observed_hours", "mean_model_predicted_probability_test_24h"])
    cov = read("figure_s5_observation_coverage_pct.csv")
    cov["dataset"] = cov["dataset"].replace({"eICU": "eICU-CRD", "MIMIC": "MIMIC-IV"})
    cov["group"] = cov["group"].replace({"piptazo": "piperacillin_tazobactam"})
    cov = numeric(cov, ["horizon_hours", "percent"])
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 7.0), constrained_layout=True)
    groups = [("MIMIC", "cefepime", "CEF · MIMIC-IV", COLORS["cefepime"], "-"), ("MIMIC", "piperacillin_tazobactam", "PTZ · MIMIC-IV", COLORS["piperacillin_tazobactam"], "-"), ("eICU", "cefepime", "CEF · eICU-CRD", COLORS["cefepime"], "--"), ("eICU", "piptazo", "PTZ · eICU-CRD", COLORS["piperacillin_tazobactam"], "--")]
    for ax, field, letter, title, ylab in [
        (axs[0, 0], "tests_per_24_observed_hours", "A", "Observed testing rate", "Tests per 24 observed hours"),
        (axs[0, 1], "mean_model_predicted_probability_test_24h", "B", "Model-predicted monitoring probability", "Probability of any test within 24 h"),
    ]:
        for dataset, group, label, color, ls in groups:
            part = daily.loc[daily.dataset.eq(dataset) & daily.group.eq(group)].sort_values("day")
            if part.empty:
                continue
            values = part[field] * 100 if field == "mean_model_predicted_probability_test_24h" else part[field]
            ax.plot(part.day, values, marker="o", markersize=2.8, linewidth=1.15, linestyle=ls, color=color, label=label)
        ax.set_xticks(range(1, 8))
        ax.set_xlabel("Day after first dose")
        ax.set_ylabel(ylab + (" (%)" if field == "mean_model_predicted_probability_test_24h" else ""))
        if field == "mean_model_predicted_probability_test_24h":
            ax.set_ylim(0, 100)
        ax.legend(frameon=False, fontsize=5.6, ncols=2, loc="best")
        panel(ax, letter, title)
        style_axes(ax)
    for ax, dataset, letter, title in [
        (axs[1, 0], "MIMIC-IV", "C", "MIMIC-IV observation coverage"),
        (axs[1, 1], "eICU-CRD", "D", "eICU-CRD observation coverage"),
    ]:
        part = cov.loc[cov.dataset.eq(dataset)]
        for group, color, label in [("cefepime", COLORS["cefepime"], "Cefepime"), ("piperacillin_tazobactam", COLORS["piperacillin_tazobactam"], "Piperacillin/tazobactam")]:
            g = part.loc[part.group.eq(group)]
            for metric, ls, suffix in [("continuous_inpatient_coverage_pct", "-", "Continuous inpatient coverage"), ("continuous_ICU_coverage_pct", "-.", "Continuous ICU coverage"), ("any_platelet_test_before_horizon_pct", "--", "≥1 platelet test")]:
                x = g.loc[g.metric.eq(metric)].sort_values("horizon_hours")
                if x.empty:
                    continue
                ax.plot(x.horizon_hours / 24, x.percent, marker="o", markersize=2.7, linewidth=1.1, color=color, linestyle=ls, label=f"{label}: {suffix}")
        ax.set_xticks([3, 5, 7])
        ax.set_xlabel("Horizon (days)")
        ax.set_ylabel("Patients (%)")
        ax.set_ylim(0, 105)
        ax.legend(frameon=False, fontsize=5.4, loc="best")
        panel(ax, letter, title)
        style_axes(ax)
    save_figure(fig, "Figure_S5")


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 7.0,
        "axes.labelsize": 7.0,
        "axes.titlesize": 8.0,
        "axes.linewidth": 0.65,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
        "legend.frameon": False,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
    })
    for fn in (fig1, fig2, fig3, fig_s1, fig_s2, fig_s3, fig_s4, fig_s5):
        fn()
        print(f"Rendered {fn.__name__}")
    print("Rendered all eight figures as PDF, EPS, 600-dpi TIFF, and PNG preview.")


if __name__ == "__main__":
    main()
