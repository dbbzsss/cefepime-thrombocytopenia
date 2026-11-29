from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_figure2_clinical_phenotype.py; SHA256: 2466823B937792E7A5B406BD02B2ABCF4D035360D895F8A99251CEE3D8CFB1A9.
# Manuscript scope: Final Figure 2 clinical phenotype.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
import math
import shutil
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.font_manager import FontProperties, findfont
from PIL import Image


ROOT = Path("/path/to/derived-data/MIMIC-IV")
COHORT_PATH = ROOT / "MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_20260808_2240" / "formal_analysis_dataset_V3.csv"
LAB_PATH = ROOT / "mimic_cefepime_strict_whitelist_final_candidate_cohort_20260808_1744" / "audit" / "platelet_followup_events.csv"
OUTPUT = Path("/path/to/output/manuscript/Figure_2")

BLACK = "#1A1A1A"
DARK = "#3D3D3D"
MID = "#727272"
LIGHT = "#D5D5D5"
PALE = "#EEEEEE"
GRID = "#D9D9D9"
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
            "font.size": 7.0,
            "axes.labelsize": 7.2,
            "axes.titlesize": 8.0,
            "axes.linewidth": 0.7,
            "xtick.labelsize": 6.6,
            "ytick.labelsize": 6.6,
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


def wilson_interval(events: int, total: int, z: float = 1.959963984540054) -> tuple[float, float]:
    proportion = events / total
    denominator = 1 + z * z / total
    center = (proportion + z * z / (2 * total)) / denominator
    half_width = z * math.sqrt(proportion * (1 - proportion) / total + z * z / (4 * total * total)) / denominator
    return 100 * (center - half_width), 100 * (center + half_width)


def load_sources() -> tuple[pd.DataFrame, pd.DataFrame]:
    cohort_columns = [
        "index_course_id",
        "baseline_platelet",
        "lt100_eligible_after24h",
        "lt100_event_after24h",
        "lt100_event_time_after24h",
        "strict_eligible_after24h",
        "strict_event_after24h",
        "strict_event_time_after24h",
        "severe_eligible_after24h",
        "severe_event_after24h",
        "severe_event_time_after24h",
    ]
    cohort = pd.read_csv(require(COHORT_PATH), usecols=cohort_columns)
    labs = pd.read_csv(require(LAB_PATH), usecols=["course_id", "hours_from_first_dose", "platelet_value"])
    if len(cohort) != 6125 or cohort.index_course_id.nunique() != 6125:
        raise ValueError("Unexpected fixed cohort size or duplicate course identifiers")
    return cohort, labs


def make_panel_a_data(cohort: pd.DataFrame) -> pd.DataFrame:
    definitions = [
        ("Platelet <100 ×10⁹/L", "lt100"),
        ("Platelet <100 ×10⁹/L and ≥50% decline", "strict"),
        ("Platelet <50 ×10⁹/L", "severe"),
    ]
    rows = []
    for label, prefix in definitions:
        eligible = cohort[f"{prefix}_eligible_after24h"].eq(1)
        event_time = pd.to_numeric(cohort[f"{prefix}_event_time_after24h"], errors="coerce")
        event = cohort[f"{prefix}_event_after24h"].eq(1) & eligible & event_time.gt(24) & event_time.le(168)
        total = int(eligible.sum())
        events = int(event.sum())
        lower, upper = wilson_interval(events, total)
        rows.append(
            {
                "outcome": label,
                "events": events,
                "eligible": total,
                "risk_pct": 100 * events / total,
                "ci_lower_pct": lower,
                "ci_upper_pct": upper,
            }
        )
    result = pd.DataFrame(rows)
    if int(result.loc[result.outcome.str.contains("50% decline"), "events"].iloc[0]) != 193:
        raise ValueError("Unexpected Day-7 strict-phenotype count")
    return result


def make_panel_b_data(cohort: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, float]]:
    event_mask = cohort.strict_eligible_after24h.eq(1) & cohort.strict_event_after24h.eq(1)
    times = pd.to_numeric(cohort.loc[event_mask, "strict_event_time_after24h"], errors="coerce").dropna()
    if len(times) != 219:
        raise ValueError(f"Expected 219 strict-event times before Day-7 restriction, found {len(times)}")
    bin_edges = np.array([24, 48, 72, 96, 120, 144, 168], dtype=float)
    labels = ["24–48", "48–72", "72–96", "96–120", "120–144", "144–168"]
    within = times[(times > 24) & (times <= 168)]
    counts, _ = np.histogram(within, bins=bin_edges)
    histogram = pd.DataFrame(
        {
            "time_bin_hours": labels,
            "bin_start_hours": bin_edges[:-1],
            "bin_end_hours": bin_edges[1:],
            "first_strict_event_n": counts.astype(int),
        }
    )
    rug = pd.DataFrame({"first_strict_event_time_hours": np.sort(within.to_numpy())})
    summary = {
        "strict_event_total_n": int(len(within)),
        "strict_event_within_168h_n": int(len(within)),
        "strict_event_after_168h_n": 0,
        "excluded_later_event_n": int((times > 168).sum()),
        "median_hours": float(within.median()),
        "iqr_q1_hours": float(within.quantile(0.25)),
        "iqr_q3_hours": float(within.quantile(0.75)),
    }
    return histogram, rug, summary


def make_panel_c_data(cohort: pd.DataFrame, labs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    eligible = cohort.loc[cohort.strict_eligible_after24h.eq(1), ["index_course_id", "baseline_platelet", "strict_event_after24h", "strict_event_time_after24h"]].copy()
    strict_time = pd.to_numeric(eligible.strict_event_time_after24h, errors="coerce")
    eligible["strict_event_by_168h"] = eligible.strict_event_after24h.eq(1) & strict_time.gt(24) & strict_time.le(168)
    eligible["trajectory_group"] = np.where(eligible.strict_event_by_168h, "Strict phenotype by Day 7", "No observed strict phenotype through Day 7")
    linked = labs.merge(eligible, left_on="course_id", right_on="index_course_id", how="inner", validate="many_to_one")
    linked = linked.loc[
        linked.hours_from_first_dose.gt(0)
        & linked.hours_from_first_dose.le(168)
        & linked.platelet_value.gt(0)
        & linked.baseline_platelet.gt(0)
    ].copy()
    linked["platelet_pct_baseline"] = 100 * linked.platelet_value / linked.baseline_platelet

    bins = [-np.inf, 24, 48, 72, 120, 168]
    labels = ["0–24", "24–48", "48–72", "72–120", "120–168"]
    linked["time_window"] = pd.cut(linked.hours_from_first_dose, bins=bins, labels=labels, right=True)
    patient_window = (
        linked.groupby(["index_course_id", "trajectory_group", "time_window"], observed=True)
        .platelet_pct_baseline.median()
        .reset_index(name="patient_median_pct_baseline")
    )
    summary = (
        patient_window.groupby(["trajectory_group", "time_window"], observed=True)
        .patient_median_pct_baseline.agg(
            n_measured="count",
            median_pct_baseline="median",
            iqr_q1_pct_baseline=lambda values: values.quantile(0.25),
            iqr_q3_pct_baseline=lambda values: values.quantile(0.75),
        )
        .reset_index()
    )

    baseline_rows = (
        eligible.groupby("trajectory_group").size().rename("n_measured").reset_index().assign(
            time_window="Baseline",
            median_pct_baseline=100.0,
            iqr_q1_pct_baseline=100.0,
            iqr_q3_pct_baseline=100.0,
        )
    )
    summary = pd.concat([baseline_rows, summary], ignore_index=True)
    order = ["Baseline", *labels]
    summary["time_window"] = pd.Categorical(summary.time_window, categories=order, ordered=True)
    summary = summary.sort_values(["trajectory_group", "time_window"]).reset_index(drop=True)
    group_sizes = eligible.groupby("trajectory_group").size().rename("group_n").reset_index()
    if group_sizes.set_index("trajectory_group").group_n.to_dict() != {
        "No observed strict phenotype through Day 7": 5790,
        "Strict phenotype by Day 7": 193,
    }:
        raise ValueError("Unexpected strict-phenotype group sizes")
    return summary, group_sizes


def panel_label(ax, label: str) -> None:
    ax.text(-0.06, 1.08, label, transform=ax.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")


def style_axes(ax, *, grid_axis: str = "y") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.55, zorder=0)
    ax.tick_params(length=3, width=0.65)


def build_figure(panel_a: pd.DataFrame, panel_b: pd.DataFrame, rug: pd.DataFrame, timing: dict[str, float], panel_c: pd.DataFrame) -> plt.Figure:
    fig = plt.figure(figsize=(183 / 25.4, 171 / 25.4))
    grid = fig.add_gridspec(2, 2, width_ratios=[0.40, 0.60], height_ratios=[0.43, 0.57], hspace=0.48, wspace=0.43)
    panel_a_grid = grid[0, 0].subgridspec(1, 2, width_ratios=[0.48, 0.52], wspace=0.02)
    ax_a_labels = fig.add_subplot(panel_a_grid[0, 0])
    ax_a = fig.add_subplot(panel_a_grid[0, 1], sharey=ax_a_labels)
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[1, :])

    # Panel A: outcome spectrum
    y = np.arange(len(panel_a))[::-1]
    x = panel_a.risk_pct.to_numpy()
    lower = x - panel_a.ci_lower_pct.to_numpy()
    upper = panel_a.ci_upper_pct.to_numpy() - x
    ax_a.errorbar(x, y, xerr=np.vstack([lower, upper]), fmt="o", color=BLACK, ecolor=BLACK, elinewidth=1.0, capsize=2.5, markersize=4.2, zorder=3)
    labels = ["Platelet <100 ×10⁹/L", "Platelet <100 ×10⁹/L\nand ≥50% decline", "Platelet <50 ×10⁹/L"]
    ax_a.set_yticks(y, ["", "", ""])
    ax_a.set_xlim(0, 5.35)
    ax_a.set_ylim(-0.7, 2.7)
    ax_a.set_xlabel("Observed proportion, % (95% CI)")
    for row_y, label, row in zip(y, labels, panel_a.itertuples()):
        ax_a_labels.text(0.0, row_y + 0.08, label, ha="left", va="center", fontsize=6.25, color=BLACK, linespacing=1.05)
        ax_a_labels.text(0.0, row_y - 0.23, f"{row.events}/{row.eligible}", ha="left", va="center", fontsize=6.1, color=MID)
    ax_a_labels.set_xlim(0, 1)
    ax_a_labels.set_ylim(-0.7, 2.7)
    ax_a_labels.axis("off")
    ax_a_labels.text(0.0, 1.10, "A", transform=ax_a_labels.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")
    ax_a_labels.text(0.15, 1.10, "Outcome spectrum", transform=ax_a_labels.transAxes, fontsize=8.0, fontweight="bold", va="top", ha="left")
    ax_a_labels.text(0.15, 1.045, ">24–168 h after initiation", transform=ax_a_labels.transAxes, fontsize=6.4, color=MID, va="top", ha="left")
    style_axes(ax_a, grid_axis="x")

    # Panel B: first strict event timing
    starts = panel_b.bin_start_hours.to_numpy()
    ends = panel_b.bin_end_hours.to_numpy()
    centers = (starts + ends) / 2
    widths = ends - starts
    counts = panel_b.first_strict_event_n.to_numpy()
    ax_b.bar(centers, counts, width=widths * 0.86, color=LIGHT, edgecolor=BLACK, linewidth=0.75, zorder=2)
    ymax = max(counts) * 1.28
    rug_y = max(counts) * 1.08
    ax_b.vlines(rug.first_strict_event_time_hours, rug_y, rug_y + max(counts) * 0.045, color=BLACK, linewidth=0.35, alpha=0.55, zorder=3)
    ax_b.set_xlim(24, 168)
    ax_b.set_ylim(0, ymax)
    ax_b.set_xticks([24, 48, 72, 96, 120, 144, 168])
    ax_b.set_xlabel("Hours after first cefepime dose")
    ax_b.set_ylabel("First strict events, n")
    ax_b.set_title("Timing of the first strict phenotype", loc="left", fontweight="bold", pad=8)
    ax_b.text(
        0.02,
        0.98,
        f"{timing['strict_event_total_n']} first events during >24–168 h\n"
        f"Median {timing['median_hours']:.1f} h (IQR {timing['iqr_q1_hours']:.1f}–{timing['iqr_q3_hours']:.1f})",
        transform=ax_b.transAxes,
        va="top",
        ha="left",
        fontsize=6.5,
        color=DARK,
    )
    style_axes(ax_b, grid_axis="y")
    panel_label(ax_b, "B")

    # Panel C: descriptive trajectories
    time_order = ["Baseline", "0–24", "24–48", "48–72", "72–120", "120–168"]
    x_positions = np.array([0, 12, 36, 60, 96, 144], dtype=float)
    styles = {
        "Strict phenotype by Day 7": {"color": BLACK, "linestyle": "-", "marker": "o", "fill": "#C7C7C7"},
        "No observed strict phenotype through Day 7": {"color": MID, "linestyle": "--", "marker": "s", "fill": "#E8E8E8"},
    }
    for group in ["No observed strict phenotype through Day 7", "Strict phenotype by Day 7"]:
        subset = panel_c.loc[panel_c.trajectory_group.eq(group)].copy()
        subset = subset.set_index("time_window").reindex(time_order)
        median = subset.median_pct_baseline.to_numpy(dtype=float)
        q1 = subset.iqr_q1_pct_baseline.to_numpy(dtype=float)
        q3 = subset.iqr_q3_pct_baseline.to_numpy(dtype=float)
        style = styles[group]
        ax_c.fill_between(x_positions, q1, q3, color=style["fill"], alpha=0.72, linewidth=0, zorder=1)
        display_label = {
            "Strict phenotype by Day 7": "Strict phenotype observed by Day 7",
            "No observed strict phenotype through Day 7": "No strict phenotype observed",
        }[group]
        ax_c.plot(x_positions, median, color=style["color"], linestyle=style["linestyle"], marker=style["marker"], markersize=4.0, linewidth=1.35, label=display_label, zorder=3)

    ax_c.axhline(100, color="#A0A0A0", linewidth=0.7, linestyle=":", zorder=0)
    ax_c.set_xticks(x_positions, time_order)
    ax_c.set_xlim(-8, 152)
    trajectory_min = float(panel_c.iqr_q1_pct_baseline.min())
    lower_limit = min(45, math.floor((trajectory_min - 8) / 5) * 5)
    ax_c.set_ylim(lower_limit, 122)
    ax_c.set_ylabel("Platelet count, % of baseline")
    ax_c.set_xlabel("Hours after first cefepime dose")
    ax_c.set_title("Descriptive platelet trajectories by Day-7 strict phenotype status", loc="left", fontweight="bold", pad=9)
    ax_c.legend(frameon=False, loc="upper right", bbox_to_anchor=(0.995, 1.01), fontsize=5.8, handlelength=2.7, ncol=1)
    style_axes(ax_c, grid_axis="y")
    panel_label(ax_c, "C")

    table_y_top = lower_limit + 5.0
    ax_c.text(-10, table_y_top + 3.7, "n measured", ha="right", va="center", fontsize=5.8, color=DARK, clip_on=False)
    row_positions = {
        "Strict phenotype by Day 7": table_y_top + 1.2,
        "No observed strict phenotype through Day 7": table_y_top - 1.3,
    }
    row_labels = {
        "Strict phenotype by Day 7": "Strict",
        "No observed strict phenotype through Day 7": "No strict",
    }
    for group in ["Strict phenotype by Day 7", "No observed strict phenotype through Day 7"]:
        subset = panel_c.loc[panel_c.trajectory_group.eq(group)].set_index("time_window").reindex(time_order)
        row_y = row_positions[group]
        ax_c.text(-10, row_y, row_labels[group], ha="right", va="center", fontsize=5.5, color=styles[group]["color"], clip_on=False)
        for x_position, value in zip(x_positions, subset.n_measured):
            ax_c.text(x_position, row_y, f"{int(value):,}", ha="center", va="center", fontsize=5.8, color=styles[group]["color"])

    fig.subplots_adjust(left=0.09, right=0.985, top=0.955, bottom=0.105)
    return fig


def write_supporting_files(
    panel_a: pd.DataFrame,
    panel_b: pd.DataFrame,
    rug: pd.DataFrame,
    timing: dict[str, float],
    panel_c: pd.DataFrame,
    group_sizes: pd.DataFrame,
    font_path: str,
) -> None:
    panel_a.to_csv(OUTPUT / "Figure_2A_outcome_spectrum.csv", index=False, encoding="utf-8-sig")
    panel_b.to_csv(OUTPUT / "Figure_2B_event_time_histogram.csv", index=False, encoding="utf-8-sig")
    rug.to_csv(OUTPUT / "Figure_2B_event_time_rug.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame([timing]).to_csv(OUTPUT / "Figure_2B_event_time_summary.csv", index=False, encoding="utf-8-sig")
    panel_c.to_csv(OUTPUT / "Figure_2C_platelet_trajectory.csv", index=False, encoding="utf-8-sig")
    group_sizes.to_csv(OUTPUT / "Figure_2C_group_sizes.csv", index=False, encoding="utf-8-sig")

    contract = f"""# Figure 2 contract

- Core question: What is the observed clinical phenotype and temporal pattern of platelet decline during cefepime treatment?
- Panel A: outcome-specific 24-hour risk sets, with first events restricted to >24–168 hours, risks, and Wilson 95% confidence intervals.
- Panel B: first strict-phenotype times restricted to >24–168 hours; all summary statistics use the same displayed events.
- Panel C: each patient's median standardized platelet value within each time window, followed by group-level median and IQR.
- Interpretation boundary: descriptive only; groups are defined by observed strict-phenotype status through Day 7 and are not causal or mechanistic evidence.
- Visual style: black, white, and neutral gray; no treatment color coding.
- Backend: Python/Matplotlib only.
- Font resolved to: `{font_path}`.
- Generated: `{datetime.now().astimezone().isoformat()}`.
"""
    (OUTPUT / "Figure_2_contract.md").write_text(contract, encoding="utf-8")

    caption = """# Figure 2 caption draft

**Figure 2. Clinical phenotype and temporal characteristics of treatment-emergent platelet decline during cefepime therapy.** **A**, Observed risks and Wilson 95% confidence intervals for three nested platelet outcomes first occurring more than 24 hours and through 168 hours after the first cefepime dose. **B**, Distribution of the first strict phenotype during the same >24–168-hour window, defined as a platelet count below 100 ×10⁹/L together with a decline of at least 50% from baseline. Histogram, rug marks, median, and interquartile range all use the same Day-7 event set. **C**, Descriptive platelet trajectories according to strict-phenotype status observed through Day 7. Platelet measurements were standardized to each patient's baseline value. Within each time window, measurements were first summarized per patient; lines and shaded areas show the group median and interquartile range. Window midpoints are positioned in proportion to elapsed time, and numbers below the plot are patients with a measurement in each window. Patients without an observed strict phenotype during available follow-up through 168 hours form the comparison group. Trajectories are descriptive and are not interpreted as causal or mechanistic evidence.
"""
    (OUTPUT / "Figure_2_caption_draft.md").write_text(caption, encoding="utf-8")

    reference_audit = """# Figure 2 reference-design audit

- JAMA Network Open separates dot-and-interval displays of absolute risk from cumulative-incidence figures, supporting the use of a compact point-interval panel rather than bars: https://jamanetwork.com/journals/jamanetworkopen/fullarticle/2851609
- Clinical Infectious Diseases target-trial reports use dedicated time-to-event panels with explicit time axes and numbers at risk, supporting separation of timing from effect estimation: https://academic.oup.com/cid/article/82/4/648/8182678
- TARGET guidance emphasizes transparent outcome definitions, denominators, effect precision, and alignment between the displayed estimand and the study protocol: https://www.bmj.com/content/390/bmj-2025-087179
- Applied here: three distinct visual languages answer frequency, timing, and trajectory without mixing causal treatment comparisons into the phenotype figure.
"""
    (OUTPUT / "Figure_2_reference_design_audit.md").write_text(reference_audit, encoding="utf-8")

    metadata = {
        "backend": "Python/Matplotlib",
        "size_mm": [183, 171],
        "exports": ["SVG", "PDF", "TIFF 600 dpi", "PNG 300 dpi"],
        "font_path": font_path,
        "input_cohort": str(COHORT_PATH),
        "input_labs": str(LAB_PATH),
        "generated_at": datetime.now().astimezone().isoformat(),
    }
    (OUTPUT / "Figure_2_metadata.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_qa() -> None:
    exports = {
        "SVG": OUTPUT / "Figure_2_clinical_phenotype.svg",
        "PDF": OUTPUT / "Figure_2_clinical_phenotype.pdf",
        "TIFF": OUTPUT / "Figure_2_clinical_phenotype.tiff",
        "PNG": OUTPUT / "Figure_2_clinical_phenotype.png",
    }
    rows: list[dict[str, str]] = []

    def record(check: str, passed: bool, evidence: str) -> None:
        rows.append({"check": check, "status": "PASS" if passed else "FAIL", "evidence": evidence})

    for label, path in exports.items():
        record(f"{label} export exists", path.exists() and path.stat().st_size > 1000, f"{path.name}; {path.stat().st_size if path.exists() else 0} bytes")
    png = Image.open(exports["PNG"])
    tiff = Image.open(exports["TIFF"])
    record("PNG aspect ratio", abs((png.width / png.height) - (183 / 171)) < 0.04, f"{png.width}x{png.height}")
    record("TIFF resolution", min(tiff.info.get("dpi", (0, 0))) >= 599, f"dpi={tiff.info.get('dpi', (0, 0))}")
    pixels = png.convert("RGB").resize((256, 256)).getdata()
    channel_difference = max(max(pixel) - min(pixel) for pixel in pixels)
    record("Grayscale palette", channel_difference <= 1, f"maximum_RGB_channel_difference={channel_difference}")

    svg_root = ET.parse(exports["SVG"]).getroot()
    text_nodes = [node for node in svg_root.iter() if node.tag.endswith("text")]
    visible_text = " ".join("".join(node.itertext()) for node in text_nodes)
    record("SVG editable text", len(text_nodes) >= 35, f"text_nodes={len(text_nodes)}")
    record("All panel labels present", all(label in visible_text for label in ["A", "B", "C"]), "A, B, and C found")
    record("Descriptive proportion terminology", "Observed proportion" in visible_text and "Observed risk" not in visible_text, "Panel A axis terminology verified")
    record("Observation-aware trajectory legend", "Strict phenotype observed by Day 7" in visible_text and "No strict phenotype observed" in visible_text, "Panel C legend terminology verified")
    forbidden = ["E1", "E2", "Step ", "propensity", "weighting", "model", "risk-factor"]
    hits = [term for term in forbidden if term.lower() in visible_text.lower()]
    record("No internal terminology", not hits, f"forbidden_hits={hits}")

    panel_a = pd.read_csv(OUTPUT / "Figure_2A_outcome_spectrum.csv")
    record("Day-7 event windows", list(zip(panel_a.events, panel_a.eligible)) == [(226, 5970), (193, 5983), (43, 6005)], str(list(zip(panel_a.events, panel_a.eligible))))
    timing = pd.read_csv(OUTPUT / "Figure_2B_event_time_summary.csv").iloc[0]
    record("Strict timing window aligned", int(timing.strict_event_within_168h_n) == int(timing.strict_event_total_n) == 193 and int(timing.strict_event_after_168h_n) == 0 and int(timing.excluded_later_event_n) == 26, f"displayed={int(timing.strict_event_total_n)}; excluded_later={int(timing.excluded_later_event_n)}")
    rug = pd.read_csv(OUTPUT / "Figure_2B_event_time_rug.csv")
    record("Histogram and timing summaries use identical events", len(rug) == 193 and rug.first_strict_event_time_hours.gt(24).all() and rug.first_strict_event_time_hours.le(168).all(), f"rug_rows={len(rug)}; range={rug.first_strict_event_time_hours.min():.2f}-{rug.first_strict_event_time_hours.max():.2f}")
    trajectory = pd.read_csv(OUTPUT / "Figure_2C_platelet_trajectory.csv")
    record("Trajectory windows complete", trajectory.groupby("trajectory_group").time_window.nunique().eq(6).all(), f"rows={len(trajectory)}")
    groups = pd.read_csv(OUTPUT / "Figure_2C_group_sizes.csv").set_index("trajectory_group").group_n.astype(int).to_dict()
    record("Trajectory groups use Day-7 status", groups == {"No observed strict phenotype through Day 7": 5790, "Strict phenotype by Day 7": 193}, str(groups))
    record("No patient identifiers exported", not any(column in trajectory.columns for column in ["subject_id", "hadm_id", "index_course_id"]), "Aggregate source data only")
    record("PDF signature", exports["PDF"].read_bytes()[:5] == b"%PDF-", "Valid PDF header")

    qa = pd.DataFrame(rows)
    qa.to_csv(OUTPUT / "Figure_2_QA.csv", index=False, encoding="utf-8-sig")
    lines = [
        "# Figure 2 technical QA",
        "",
        f"- Generated: `{datetime.now().astimezone().isoformat()}`",
        f"- Checks passed: `{int(qa.status.eq('PASS').sum())}/{len(qa)}`",
        "- Backend exclusivity: Python/Matplotlib/Pillow only.",
        "",
        "| Check | Status | Evidence |",
        "|---|---|---|",
    ]
    lines.extend(f"| {row.check} | {row.status} | {row.evidence} |" for row in qa.itertuples())
    (OUTPUT / "Figure_2_QA.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    if not qa.status.eq("PASS").all():
        raise RuntimeError(qa.loc[qa.status.ne("PASS")].to_dict("records"))

    manifest = []
    for path in sorted(item for item in OUTPUT.iterdir() if item.is_file() and item.name != "Figure_2_manifest.csv"):
        manifest.append({"file": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(manifest).to_csv(OUTPUT / "Figure_2_manifest.csv", index=False, encoding="utf-8-sig")


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    font_path = setup_style()
    cohort, labs = load_sources()
    panel_a = make_panel_a_data(cohort)
    panel_b, rug, timing = make_panel_b_data(cohort)
    panel_c, group_sizes = make_panel_c_data(cohort, labs)
    figure = build_figure(panel_a, panel_b, rug, timing, panel_c)
    figure.savefig(OUTPUT / "Figure_2_clinical_phenotype.svg")
    figure.savefig(OUTPUT / "Figure_2_clinical_phenotype.pdf")
    figure.savefig(OUTPUT / "Figure_2_clinical_phenotype.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    figure.savefig(OUTPUT / "Figure_2_clinical_phenotype.png", dpi=300)
    plt.close(figure)
    write_supporting_files(panel_a, panel_b, rug, timing, panel_c, group_sizes, font_path)
    shutil.copy2(Path(__file__), OUTPUT / "build_figure2_clinical_phenotype.py")
    write_qa()
    print(json.dumps({"output": str(OUTPUT), "panel_a": panel_a.to_dict("records"), "timing": timing, "trajectory": panel_c.to_dict("records")}, ensure_ascii=True, indent=2))


if __name__ == "__main__":
    main()
