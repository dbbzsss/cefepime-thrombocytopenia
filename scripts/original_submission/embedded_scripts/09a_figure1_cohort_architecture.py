from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_figure1_unified_flow.py; SHA256: 9ECCAE90F7A4A389A976328C0A158CAE5889EFB6A2AABE9396949A3270D4F523.
# Manuscript scope: Final Figure 1 cohort architecture.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
import shutil
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from PIL import Image


MIMIC_ROOT = Path("/path/to/derived-data/MIMIC-IV")
EICU_ROOT = Path("/path/to/derived-data/eICU")
OUTPUT = Path("/path/to/output/manuscript/Figure_1")

V3 = MIMIC_ROOT / "MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_20260808_2240"
STEP2 = MIMIC_ROOT / "MIMIC_FOUR_DRUG_TTE_STEP2_CLINICAL_COMPARABILITY"
STEP4B = MIMIC_ROOT / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
STEP4C = MIMIC_ROOT / "MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR"
E1 = EICU_ROOT / "EICU_CEFEPIME_EXTERNAL_FEASIBILITY_STEP_E1"
E2 = EICU_ROOT / "EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2"

COLORS = {
    "navy": "#202020",
    "navy_light": "#F2F2F2",
    "cef": "#383838",
    "cef_light": "#FFFFFF",
    "ptz": "#484848",
    "ptz_light": "#FFFFFF",
    "caz": "#585858",
    "caz_light": "#FFFFFF",
    "eicu": "#5C5C5C",
    "eicu_light": "#F3F3F3",
    "ink": "#171717",
    "muted": "#666666",
    "line": "#888888",
    "panel": "#FFFFFF",
    "white": "#FFFFFF",
}


def require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path


def extract_counts() -> tuple[dict[str, int], pd.DataFrame]:
    summary = require(V3 / "FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_SUMMARY.md").read_text(encoding="utf-8")
    import re

    match = re.search(
        r"Fixed cohort:\s*([\d,]+); primary risk set:\s*([\d,]+); events:\s*([\d,]+)\. Complete-case model:\s*([\d,]+)/([\d,]+)",
        summary,
    )
    if not match:
        raise ValueError("Could not parse MIMIC-IV cefepime cohort counts")
    v3_values = [int(value.replace(",", "")) for value in match.groups()]

    step2 = pd.read_csv(require(STEP2 / "_STEP2_BASELINE_ELIGIBILITY_FLOW.csv"))
    final = step2.loc[step2.stage.eq("final baseline eligible")].iloc[0]

    step4b = pd.read_csv(require(STEP4B / "_STEP4B_UNWEIGHTED_EVENT_COUNTS.csv"))
    step4b_counts = step4b.groupby("index_drug").raw_cohort_n.first().astype(int).to_dict()

    step4c = pd.read_csv(require(STEP4C / "_STEP4C_ANALYTIC_COHORT_FLOW.csv"))
    step4c_counts = step4c.set_index("index_drug").final_analytic_n.astype(int).to_dict()

    e2 = pd.read_csv(require(E2 / "audit_data" / "analytic_cohort_flow.csv"))
    e2_wide = e2.pivot(index="stage", columns="treatment", values="n")
    common_hospitals = pd.read_csv(require(E2 / "audit_data" / "common_treatment_hospitals.csv")).hospitalid.nunique()

    active = {
        "cefepime": int(final.cefepime),
        "piptazo": int(final.piperacillin_tazobactam),
        "meropenem": int(final.meropenem),
        "ceftazidime": int(final.ceftazidime),
    }
    counts = {
        "mimic_cefepime_eligible": v3_values[0],
        "active_cefepime": active["cefepime"],
        "active_piptazo": active["piptazo"],
        "active_meropenem": active["meropenem"],
        "active_ceftazidime": active["ceftazidime"],
        "active_total": sum(active.values()),
        "mimic_pair_cef_ptz_cef": int(step4b_counts["cefepime"]),
        "mimic_pair_cef_ptz_ptz": int(step4b_counts["piperacillin_tazobactam"]),
        "mimic_pair_cef_caz_cef": int(step4c_counts["cefepime"]),
        "mimic_pair_cef_caz_caz": int(step4c_counts["ceftazidime"]),
        "eicu_start_cef": int(e2_wide.loc["E1 hospital-stay initiators after coinitiation exclusion", "cefepime"]),
        "eicu_start_ptz": int(e2_wide.loc["E1 hospital-stay initiators after coinitiation exclusion", "piptazo"]),
        "eicu_observed_cef": int(e2_wide.loc["E2 ICU-observed eligible starts", "cefepime"]),
        "eicu_observed_ptz": int(e2_wide.loc["E2 ICU-observed eligible starts", "piptazo"]),
        "eicu_common_cef": int(e2_wide.loc["Common-treatment hospitals", "cefepime"]),
        "eicu_common_ptz": int(e2_wide.loc["Common-treatment hospitals", "piptazo"]),
        "eicu_baseline_available_cef": int(e2_wide.loc["Baseline platelet available", "cefepime"]),
        "eicu_baseline_available_ptz": int(e2_wide.loc["Baseline platelet available", "piptazo"]),
        "eicu_baseline_cef": int(e2_wide.loc["Baseline platelet >=150", "cefepime"]),
        "eicu_baseline_ptz": int(e2_wide.loc["Baseline platelet >=150", "piptazo"]),
        "eicu_final_cef": int(e2_wide.loc["Hard exclusions applied / final analytic cohort", "cefepime"]),
        "eicu_final_ptz": int(e2_wide.loc["Hard exclusions applied / final analytic cohort", "piptazo"]),
        "eicu_common_hospitals": int(common_hospitals),
    }
    return counts, pd.DataFrame([{"metric": key, "value": value} for key, value in counts.items()])


def fmt(value: int) -> str:
    return f"{value:,}"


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
            "font.size": 6.5,
            "text.color": COLORS["ink"],
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "savefig.facecolor": "white",
        }
    )
    return font_path


def box(
    ax,
    x: float,
    y: float,
    width: float,
    height: float,
    title: str,
    lines: list[str],
    *,
    edge: str,
    fill: str,
    accent: str,
    title_size: float = 6.8,
    body_size: float = 5.8,
) -> None:
    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0.006,rounding_size=0.010",
            linewidth=0.75,
            edgecolor=edge,
            facecolor=fill,
            zorder=3,
        )
    )
    ax.add_patch(Rectangle((x, y + height - 0.010), width, 0.010, facecolor=accent, edgecolor="none", zorder=4))
    title_y = y + height - 0.025
    ax.text(x + 0.014, title_y, title, ha="left", va="top", fontsize=title_size, fontweight="bold", color=edge, zorder=5)
    available = max(height - 0.050, 0.020)
    spacing = available / max(len(lines), 1)
    start_y = title_y - 0.029
    for index, line in enumerate(lines):
        ax.text(x + 0.014, start_y - index * spacing, line, ha="left", va="top", fontsize=body_size, color=COLORS["ink"], linespacing=1.15, zorder=5)


def connector(ax, start: tuple[float, float], end: tuple[float, float], color: str = COLORS["line"]) -> None:
    ax.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            mutation_scale=7,
            linewidth=0.9,
            color=color,
            shrinkA=1,
            shrinkB=2,
            zorder=1,
        )
    )


def elbow(ax, points: list[tuple[float, float]], color: str) -> None:
    for start, end in zip(points[:-2], points[1:-1]):
        ax.plot([start[0], end[0]], [start[1], end[1]], color=color, linewidth=0.9, zorder=1)
    connector(ax, points[-2], points[-1], color)


def lane_header(ax, x: float, y: float, width: float, title: str, color: str) -> None:
    ax.add_patch(Rectangle((x, y), width, 0.034, facecolor=color, edgecolor="none", zorder=2))
    ax.text(x + 0.012, y + 0.017, title, va="center", ha="left", color="white", fontsize=7.7, fontweight="bold", zorder=3)


def build_figure(counts: dict[str, int]) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(183 / 25.4, 172 / 25.4))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.add_patch(FancyBboxPatch((0.025, 0.075), 0.605, 0.885, boxstyle="round,pad=0.008,rounding_size=0.010", facecolor="#FCFCFC", edgecolor="#D9D9D9", linewidth=0.65, zorder=0))
    ax.add_patch(FancyBboxPatch((0.650, 0.075), 0.325, 0.885, boxstyle="round,pad=0.008,rounding_size=0.010", facecolor="#FCFCFC", edgecolor="#D9D9D9", linewidth=0.65, zorder=0))
    lane_header(ax, 0.025, 0.927, 0.605, "MIMIC-IV", COLORS["navy"])
    lane_header(ax, 0.650, 0.927, 0.325, "eICU-CRD", COLORS["eicu"])

    box(ax, 0.050, 0.820, 0.550, 0.078, "MIMIC-IV antibiotic-exposed source populations", ["Analysis-specific eligibility criteria were applied separately"], edge=COLORS["navy"], fill=COLORS["white"], accent=COLORS["navy"], title_size=6.7, body_size=5.9)
    box(ax, 0.045, 0.670, 0.245, 0.104, "Cefepime cohort", [f"Eligible patients  n = {fmt(counts['mimic_cefepime_eligible'])}", "Separate study population"], edge=COLORS["cef"], fill=COLORS["cef_light"], accent=COLORS["cef"], title_size=6.9, body_size=5.7)
    box(ax, 0.320, 0.670, 0.290, 0.104, "Eligible treatment initiators", [f"Total  n = {fmt(counts['active_total'])}", f"CEF {fmt(counts['active_cefepime'])}  |  PTZ {fmt(counts['active_piptazo'])}", f"MEM {fmt(counts['active_meropenem'])}  |  CAZ {fmt(counts['active_ceftazidime'])}"], edge=COLORS["navy"], fill=COLORS["navy_light"], accent=COLORS["navy"], body_size=5.9)
    box(ax, 0.320, 0.515, 0.290, 0.098, "Treatment pairs retained", ["Cefepime with piperacillin/tazobactam", "Cefepime with ceftazidime", "Meropenem was not retained"], edge=COLORS["navy"], fill=COLORS["white"], accent=COLORS["navy"], title_size=6.7, body_size=5.4)
    box(ax, 0.305, 0.340, 0.145, 0.122, "CEF and PTZ", [f"CEF  n = {fmt(counts['mimic_pair_cef_ptz_cef'])}", f"PTZ  n = {fmt(counts['mimic_pair_cef_ptz_ptz'])}"], edge=COLORS["ptz"], fill=COLORS["ptz_light"], accent=COLORS["ptz"], title_size=6.2, body_size=5.8)
    box(ax, 0.465, 0.340, 0.145, 0.122, "CEF and CAZ", [f"CEF  n = {fmt(counts['mimic_pair_cef_caz_cef'])}", f"CAZ  n = {fmt(counts['mimic_pair_cef_caz_caz'])}"], edge=COLORS["caz"], fill=COLORS["caz_light"], accent=COLORS["caz"], title_size=6.2, body_size=5.8)

    box(ax, 0.675, 0.820, 0.275, 0.076, "Documented in-unit starts", [f"CEF  {fmt(counts['eicu_start_cef'])}  |  PTZ  {fmt(counts['eicu_start_ptz'])}"], edge=COLORS["eicu"], fill=COLORS["white"], accent=COLORS["eicu"], title_size=6.15, body_size=5.25)
    box(ax, 0.675, 0.720, 0.275, 0.076, "ICU-observed eligible starts", [f"CEF  {fmt(counts['eicu_observed_cef'])}  |  PTZ  {fmt(counts['eicu_observed_ptz'])}"], edge=COLORS["eicu"], fill=COLORS["eicu_light"], accent=COLORS["eicu"], title_size=6.05, body_size=5.25)
    box(ax, 0.675, 0.610, 0.275, 0.086, "Hospitals recording both treatments", [f"{counts['eicu_common_hospitals']} hospitals", f"CEF  {fmt(counts['eicu_common_cef'])}  |  PTZ  {fmt(counts['eicu_common_ptz'])}"], edge=COLORS["eicu"], fill=COLORS["white"], accent=COLORS["eicu"], title_size=5.85, body_size=5.10)
    box(ax, 0.675, 0.510, 0.275, 0.076, "Baseline platelet available", [f"CEF  {fmt(counts['eicu_baseline_available_cef'])}  |  PTZ  {fmt(counts['eicu_baseline_available_ptz'])}"], edge=COLORS["eicu"], fill=COLORS["eicu_light"], accent=COLORS["eicu"], title_size=6.05, body_size=5.25)
    box(ax, 0.675, 0.410, 0.275, 0.076, "Baseline platelet ≥150 ×10⁹/L", [f"CEF  {fmt(counts['eicu_baseline_cef'])}  |  PTZ  {fmt(counts['eicu_baseline_ptz'])}"], edge=COLORS["eicu"], fill=COLORS["white"], accent=COLORS["eicu"], title_size=5.95, body_size=5.25)
    box(ax, 0.675, 0.300, 0.275, 0.086, "Final multicentre cohort", [f"CEF  {fmt(counts['eicu_final_cef'])}  |  PTZ  {fmt(counts['eicu_final_ptz'])}", "No eligible ceftazidime records were identified"], edge=COLORS["eicu"], fill=COLORS["eicu_light"], accent=COLORS["eicu"], title_size=6.15, body_size=4.85)

    box(ax, 0.085, 0.115, 0.830, 0.120, "Final study populations", ["MIMIC-IV cefepime cohort  |  MIMIC-IV cefepime–PTZ cohort  |  MIMIC-IV cefepime–CAZ cohort", "eICU-CRD cefepime–PTZ multicentre cohort"], edge=COLORS["navy"], fill=COLORS["panel"], accent=COLORS["navy"], title_size=7.2, body_size=5.9)

    connector(ax, (0.325, 0.820), (0.1675, 0.776))
    connector(ax, (0.325, 0.820), (0.4650, 0.776))
    connector(ax, (0.4650, 0.670), (0.4650, 0.615), COLORS["navy"])
    elbow(ax, [(0.465, 0.515), (0.465, 0.490), (0.3775, 0.490), (0.3775, 0.464)], COLORS["ptz"])
    elbow(ax, [(0.465, 0.515), (0.465, 0.490), (0.5375, 0.490), (0.5375, 0.464)], COLORS["caz"])
    connector(ax, (0.8125, 0.820), (0.8125, 0.798), COLORS["eicu"])
    connector(ax, (0.8125, 0.720), (0.8125, 0.698), COLORS["eicu"])
    connector(ax, (0.8125, 0.610), (0.8125, 0.588), COLORS["eicu"])
    connector(ax, (0.8125, 0.510), (0.8125, 0.488), COLORS["eicu"])
    connector(ax, (0.8125, 0.410), (0.8125, 0.388), COLORS["eicu"])
    elbow(ax, [(0.1675, 0.670), (0.1675, 0.285), (0.250, 0.285), (0.250, 0.237)], COLORS["cef"])
    elbow(ax, [(0.3775, 0.340), (0.3775, 0.285), (0.430, 0.285), (0.430, 0.237)], COLORS["ptz"])
    elbow(ax, [(0.5375, 0.340), (0.5375, 0.285), (0.590, 0.285), (0.590, 0.237)], COLORS["caz"])
    elbow(ax, [(0.8125, 0.300), (0.8125, 0.270), (0.755, 0.270), (0.755, 0.237)], COLORS["eicu"])

    ax.text(0.5, 0.088, "The MIMIC-IV populations were constructed separately and may overlap; counts are not additive.", ha="center", va="center", fontsize=5.7, color=COLORS["muted"])
    return fig


def write_supporting_files(counts: dict[str, int], source_data: pd.DataFrame, font_path: str) -> None:
    source_data.to_csv(OUTPUT / "Figure_1_source_data.csv", index=False, encoding="utf-8-sig")
    contract = f"""# Figure 1 contract

- Purpose: show participant selection and final study populations only.
- Design precedent: TARGET participant-flow guidance and cohort-selection figures in high-impact clinical journals.
- Excluded from the figure: internal step names, statistical models, weighting methods, effect estimates, and software terminology.
- Structure: parallel MIMIC-IV and eICU-CRD columns; MIMIC-IV populations are explicitly nonadditive.
- Visual style: publication-safe black, white, and neutral gray only; no treatment color coding.
- Target/output: 183 × 172 mm; editable SVG/PDF plus 600-dpi TIFF.
- Backend: Python/Matplotlib only.
- Font resolved to: `{font_path}`.
- Generated: `{datetime.now().astimezone().isoformat()}`.
"""
    (OUTPUT / "Figure_1_contract.md").write_text(contract, encoding="utf-8")
    caption = """# Figure 1 caption draft

**Figure 1. Selection of the MIMIC-IV and eICU-CRD study populations.** The MIMIC-IV source data supported a cefepime cohort and two separately constructed treatment-comparison populations. The eICU-CRD source data supported a multicentre cefepime and piperacillin/tazobactam cohort restricted to hospitals recording both treatments. MIMIC-IV populations may overlap and should not be summed. CEF indicates cefepime; PTZ, piperacillin/tazobactam; CAZ, ceftazidime; and MEM, meropenem.
"""
    (OUTPUT / "Figure_1_caption_draft.md").write_text(caption, encoding="utf-8")
    reference_audit = """# Figure 1 reference-design audit

- TARGET reporting guidance recommends a participant-flow diagram showing numbers assessed, eligible, excluded, and classified by treatment strategy: https://www.bmj.com/content/390/bmj-2025-087179
- A recent JAMA Network Open target-trial report reserves Figure 1 for eligible episodes and places estimated risks in later figures: https://jamanetwork.com/journals/jamanetworkopen/fullarticle/2851609
- A Clinical Infectious Diseases antibiotic study uses a simple “cohort selection” Figure 1 with the principal exclusions and final population: https://academic.oup.com/cid/article/73/7/e1579/6056483
- Applied here: reader-facing clinical labels, database-specific parallel columns, final population counts, a neutral grayscale palette, and no internal implementation or statistical-method terminology.
"""
    (OUTPUT / "Figure_1_reference_design_audit.md").write_text(reference_audit, encoding="utf-8")
    metadata = {
        "backend": "Python/Matplotlib",
        "size_mm": [183, 172],
        "exports": ["SVG", "PDF", "TIFF 600 dpi", "PNG 300 dpi"],
        "font_path": font_path,
        "counts": counts,
        "generated_at": datetime.now().astimezone().isoformat(),
    }
    (OUTPUT / "Figure_1_metadata.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_qa() -> None:
    exports = {
        "SVG": OUTPUT / "Figure_1_cohort_architecture.svg",
        "PDF": OUTPUT / "Figure_1_cohort_architecture.pdf",
        "TIFF": OUTPUT / "Figure_1_cohort_architecture.tiff",
        "PNG": OUTPUT / "Figure_1_cohort_architecture.png",
    }
    rows: list[dict[str, str]] = []

    def record(check: str, passed: bool, evidence: str) -> None:
        rows.append({"check": check, "status": "PASS" if passed else "FAIL", "evidence": evidence})

    for label, path in exports.items():
        record(f"{label} export exists", path.exists() and path.stat().st_size > 1000, f"{path.name}; {path.stat().st_size if path.exists() else 0} bytes")

    png = Image.open(exports["PNG"])
    tiff = Image.open(exports["TIFF"])
    record("PNG aspect ratio", abs((png.width / png.height) - (183 / 172)) < 0.04, f"{png.width}x{png.height}")
    preview_pixels = png.convert("RGB").resize((256, 256)).getdata()
    maximum_channel_difference = max(max(pixel) - min(pixel) for pixel in preview_pixels)
    record("Grayscale palette", maximum_channel_difference <= 1, f"maximum_RGB_channel_difference={maximum_channel_difference}")
    record("TIFF resolution", min(tiff.info.get("dpi", (0, 0))) >= 599, f"dpi={tiff.info.get('dpi', (0, 0))}")

    svg_root = ET.parse(exports["SVG"]).getroot()
    text_nodes = [node for node in svg_root.iter() if node.tag.endswith("text")]
    svg_text = exports["SVG"].read_text(encoding="utf-8")
    visible_text = " ".join("".join(node.itertext()) for node in text_nodes)
    forbidden = ["E1", "E2", "Step ", "propensity", "weighting", "model", "outcome-blind", "risk-factor"]
    hits = [term for term in forbidden if term.lower() in visible_text.lower()]
    record("SVG editable text", len(text_nodes) >= 30, f"text_nodes={len(text_nodes)}")
    record("No internal terminology", not hits, f"forbidden_hits={hits}")
    record("Parallel database columns", "MIMIC-IV" in svg_text and "eICU-CRD" in svg_text, "Both database headers present")
    record("No endpoint-specific denominator in cohort flow", "5,970" not in visible_text and "At risk after 24 hours" not in visible_text, "Endpoint-specific denominators omitted")

    source = pd.read_csv(OUTPUT / "Figure_1_source_data.csv")
    record("Source data complete", source.metric.notna().all() and source.value.notna().all() and source.metric.is_unique, f"rows={len(source)}")
    record("No negative counts", source.value.ge(0).all(), f"min={source.value.min()}")
    count_map = source.set_index("metric").value.astype(int).to_dict()
    eicu_cef_flow = [count_map[key] for key in ["eicu_start_cef", "eicu_observed_cef", "eicu_common_cef", "eicu_baseline_available_cef", "eicu_baseline_cef", "eicu_final_cef"]]
    eicu_ptz_flow = [count_map[key] for key in ["eicu_start_ptz", "eicu_observed_ptz", "eicu_common_ptz", "eicu_baseline_available_ptz", "eicu_baseline_ptz", "eicu_final_ptz"]]
    record("eICU child counts do not exceed parents", all(child <= parent for flow in [eicu_cef_flow, eicu_ptz_flow] for parent, child in zip(flow, flow[1:])), f"CEF={eicu_cef_flow}; PTZ={eicu_ptz_flow}")
    record("eICU frozen nested flow", eicu_cef_flow == [2180, 1880, 1812, 1280, 857, 836] and eicu_ptz_flow == [13512, 11178, 3867, 3056, 2125, 2093], f"CEF={eicu_cef_flow}; PTZ={eicu_ptz_flow}")
    record("PDF signature", exports["PDF"].read_bytes()[:5] == b"%PDF-", "Valid PDF header")

    qa = pd.DataFrame(rows)
    qa.to_csv(OUTPUT / "Figure_1_QA.csv", index=False, encoding="utf-8-sig")
    lines = [
        "# Figure 1 technical QA",
        "",
        f"- Generated: `{datetime.now().astimezone().isoformat()}`",
        f"- Checks passed: `{int(qa.status.eq('PASS').sum())}/{len(qa)}`",
        "- Backend exclusivity: Python/Matplotlib/Pillow only.",
        "",
        "| Check | Status | Evidence |",
        "|---|---|---|",
    ]
    lines.extend(f"| {row.check} | {row.status} | {row.evidence} |" for row in qa.itertuples())
    (OUTPUT / "Figure_1_QA.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    if not qa.status.eq("PASS").all():
        raise RuntimeError(qa.loc[qa.status.ne("PASS")].to_dict("records"))

    manifest = []
    for path in sorted(item for item in OUTPUT.iterdir() if item.is_file() and item.name != "Figure_1_manifest.csv"):
        manifest.append({"file": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(manifest).to_csv(OUTPUT / "Figure_1_manifest.csv", index=False, encoding="utf-8-sig")


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    counts, source_data = extract_counts()
    font_path = setup_style()
    figure = build_figure(counts)
    figure.savefig(OUTPUT / "Figure_1_cohort_architecture.svg", bbox_inches="tight", pad_inches=0.03)
    figure.savefig(OUTPUT / "Figure_1_cohort_architecture.pdf", bbox_inches="tight", pad_inches=0.03)
    figure.savefig(OUTPUT / "Figure_1_cohort_architecture.tiff", dpi=600, bbox_inches="tight", pad_inches=0.03, pil_kwargs={"compression": "tiff_lzw"})
    figure.savefig(OUTPUT / "Figure_1_cohort_architecture.png", dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(figure)
    write_supporting_files(counts, source_data, font_path)
    shutil.copy2(Path(__file__), OUTPUT / "build_figure1_unified_flow.py")
    write_qa()
    print(json.dumps({"output": str(OUTPUT), "counts": counts, "font": font_path}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
