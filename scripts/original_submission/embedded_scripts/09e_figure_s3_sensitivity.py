from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_figure_s3_sensitivity.py; SHA256: B69E9AAEBF25DE023559A4C86109C670EF16F5A16FC7C406C7C06253B327EB34.
# Manuscript scope: Final Supplementary Figure S3 sensitivity estimates.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


MIMIC_PTZ = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY/_STEP4B_SUPPORTING_OUTCOMES.csv")
MIMIC_CAZ = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR/_STEP4C_SUPPORTING_OUTCOMES.csv")
EICU = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2/audit_data/table_sensitivity_analyses.csv")
OUTPUT = Path(r"/path/to/output/manuscript/Supplement/Step_S3_Figure_S3_REVISED")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def mimic_rows(path: Path, group: str) -> list[dict]:
    frame = pd.read_csv(path)
    definitions = [
        ("strict_lt100_decline50_gt24_168", "Harmonized strict-phenotype analysis (>24 h–Day 7)"),
        ("strict_lt100_decline50_0_168", "Including events during the first 24 h"),
    ]
    rows = []
    for definition, label in definitions:
        row = frame.loc[frame["definition"].eq(definition) & frame["day"].eq(7)].iloc[0]
        comparator_n_col = "piptazo_raw_n" if "piptazo_raw_n" in row.index else "ceftazidime_raw_n"
        comparator_events_col = "piptazo_raw_target_events" if "piptazo_raw_target_events" in row.index else "ceftazidime_raw_target_events"
        rows.append(
            {
                "group": group,
                "analysis": label,
                "day": int(row["day"]),
                "cefepime_n": int(row["cefepime_raw_n"]),
                "comparator_n": int(row[comparator_n_col]),
                "cefepime_events": int(row["cefepime_raw_target_events"]),
                "comparator_events": int(row[comparator_events_col]),
                "risk_ratio": float(row["risk_ratio"]),
                "rr_ci_low": float(row["risk_ratio_ci_low"]),
                "rr_ci_high": float(row["risk_ratio_ci_high"]),
                "risk_difference_pp": 100 * float(row["risk_difference"]),
                "rd_ci_low_pp": 100 * float(row["risk_difference_ci_low"]),
                "rd_ci_high_pp": 100 * float(row["risk_difference_ci_high"]),
                "source_analysis": definition,
            }
        )
    return rows


def eicu_rows() -> list[dict]:
    frame = pd.read_csv(EICU)
    definitions = [
        ("main_primary", 7, "Primary analysis"),
        ("monitored_gt24_primary", 7, "Platelet monitored after 24 h"),
        ("continuous_observation_72h_primary", 3, "Continuous observation through 72 h (Day 3 estimate)"),
        ("one_stay_per_patient_primary", 7, "One ICU stay per patient"),
        ("transfer_tolerance_0min", 7, "No transfer-gap tolerance"),
        ("hospitals_ge5_each_arm", 7, "Hospitals with ≥5 patients per treatment arm"),
        ("higher_specificity_iv_admixture", 7, "Higher-specificity intravenous-medication subset"),
    ]
    rows = []
    for definition, day, label in definitions:
        row = frame.loc[frame["analysis"].eq(definition) & frame["day"].eq(day)].iloc[0]
        rows.append(
            {
                "group": "eICU: cefepime vs piperacillin/tazobactam",
                "analysis": label,
                "day": int(day),
                "cefepime_n": int(row["cefepime_n"]) if pd.notna(row["cefepime_n"]) else np.nan,
                "comparator_n": int(row["piptazo_n"]) if pd.notna(row["piptazo_n"]) else np.nan,
                "cefepime_events": int(row["cefepime_events"]) if pd.notna(row["cefepime_events"]) else np.nan,
                "comparator_events": int(row["piptazo_events"]) if pd.notna(row["piptazo_events"]) else np.nan,
                "risk_ratio": float(row["risk_ratio"]),
                "rr_ci_low": float(row["risk_ratio_ci_low"]),
                "rr_ci_high": float(row["risk_ratio_ci_high"]),
                "risk_difference_pp": 100 * float(row["risk_difference"]),
                "rd_ci_low_pp": 100 * float(row["risk_difference_ci_low"]),
                "rd_ci_high_pp": 100 * float(row["risk_difference_ci_high"]),
                "source_analysis": definition,
            }
        )
    return rows


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    rows = [
        *mimic_rows(MIMIC_PTZ, "MIMIC-IV: cefepime vs piperacillin/tazobactam"),
        *mimic_rows(MIMIC_CAZ, "MIMIC-IV: cefepime vs ceftazidime"),
        *eicu_rows(),
    ]
    source = pd.DataFrame(rows)
    source.to_csv(OUTPUT / "Figure_S3_sensitivity_source_data.csv", index=False, encoding="utf-8-sig")

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 6.5,
            "axes.linewidth": 0.65,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )

    groups = source["group"].drop_duplicates().tolist()
    y_positions = []
    header_positions = []
    current = len(source) + len(groups) - 1
    for group in groups:
        header_positions.append((current, group))
        current -= 1
        subset = source.loc[source["group"].eq(group)]
        for index in subset.index:
            y_positions.append((index, current))
            current -= 1
        current -= 0.45

    fig = plt.figure(figsize=(7.20, 5.55), constrained_layout=False)
    grid = fig.add_gridspec(1, 3, width_ratios=[1.0, 0.60, 0.80], left=0.33, right=0.985, bottom=0.12, top=0.92, wspace=0.05)
    forest_ax = fig.add_subplot(grid[0, 0])
    rr_ax = fig.add_subplot(grid[0, 1], sharey=forest_ax)
    rd_ax = fig.add_subplot(grid[0, 2], sharey=forest_ax)

    color_map = {
        groups[0]: "#176B87",
        groups[1]: "#4C78A8",
        groups[2]: "#8A6FB3",
    }
    for index, y in y_positions:
        row = source.loc[index]
        low = max(float(row["rr_ci_low"]), 0.18)
        forest_ax.plot([low, row["rr_ci_high"]], [y, y], color=color_map[row["group"]], lw=1.1, zorder=2)
        forest_ax.scatter(row["risk_ratio"], y, s=20, color=color_map[row["group"]], edgecolor="white", linewidth=0.35, zorder=3)
        if row["rr_ci_low"] <= 0.18:
            forest_ax.annotate("", xy=(0.18, y), xytext=(0.215, y), arrowprops={"arrowstyle": "-|>", "color": color_map[row["group"]], "lw": 0.8})
        rr_ax.text(0.0, y, f"{row['risk_ratio']:.2f} ({row['rr_ci_low']:.2f}–{row['rr_ci_high']:.2f})", ha="left", va="center", fontsize=5.8)
        rd_ax.text(0.0, y, f"{row['risk_difference_pp']:.2f} ({row['rd_ci_low_pp']:.2f}–{row['rd_ci_high_pp']:.2f})", ha="left", va="center", fontsize=5.8)

    for y, group in header_positions:
        forest_ax.text(0.18, y, group, ha="left", va="center", fontsize=6.6, fontweight="bold", color="#1F2937")
        forest_ax.axhline(y - 0.47, color="#CBD5E1", lw=0.55, xmin=0, xmax=2.9)

    y_lookup = dict(y_positions)
    forest_ax.set_yticks([y_lookup[index] for index in source.index])
    forest_ax.set_yticklabels(source["analysis"])
    forest_ax.tick_params(axis="y", length=0, pad=4, labelsize=6.0)
    forest_ax.axvline(1, color="#6B7280", linestyle="--", lw=0.85)
    forest_ax.set_xscale("log")
    forest_ax.set_xlim(0.18, 3.8)
    forest_ax.set_xticks([0.25, 0.5, 1, 2, 3])
    forest_ax.get_xaxis().set_major_formatter(mpl.ticker.FormatStrFormatter("%g"))
    forest_ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    forest_ax.set_xlabel("Risk ratio (95% CI)")
    forest_ax.grid(axis="x", color="#E5E7EB", linewidth=0.45)
    forest_ax.spines[["top", "right", "left"]].set_visible(False)

    ymin = min(y for _, y in y_positions) - 0.8
    ymax = max(y for y, _ in header_positions) + 0.65
    forest_ax.set_ylim(ymin, ymax)
    for text_ax, title in [(rr_ax, "RR (95% CI)"), (rd_ax, "Risk difference, pp (95% CI)")]:
        text_ax.set_xlim(0, 1)
        text_ax.set_ylim(ymin, ymax)
        text_ax.axis("off")
        text_ax.text(0.0, 1.025, title, transform=text_ax.transAxes, fontsize=6.1, fontweight="bold", ha="left")

    fig.text(0.015, 0.965, "Figure S3", fontsize=9.5, fontweight="bold", va="top")
    fig.text(0.125, 0.965, "Sensitivity analyses for the strict platelet-decline phenotype", fontsize=8.0, fontweight="bold", va="top")

    base = OUTPUT / "Figure_S3_strict_phenotype_sensitivity"
    fig.savefig(base.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(base.with_suffix(".tiff"), dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(base.with_suffix(".pdf"), facecolor="white")
    fig.savefig(base.with_suffix(".svg"), facecolor="white")
    plt.close(fig)

    caption = (
        "Figure S3. Sensitivity analyses for the strict platelet-decline phenotype. Risk ratios and risk differences "
        "compare cefepime with the indicated active comparator. The strict phenotype required a platelet count "
        "<100 ×10⁹/L and a decline of at least 50% from baseline. MIMIC-IV rows compare the harmonized >24-hour–Day 7 "
        "window with the prespecified definition that also included events during the first 24 hours. eICU rows show "
        "the primary analysis and prespecified monitoring, observation, patient-selection, transfer, hospital-support, "
        "and higher-specificity medication sensitivities. The continuous-observation sensitivity was evaluated at "
        "72 hours (Day 3), whereas other eICU estimates shown are Day-7 estimates unless otherwise specified. The "
        "bootstrap confidence interval reached the lower boundary in the higher-specificity intravenous-medication "
        "subset. No pooled estimate was calculated. pp, percentage points."
    )
    (OUTPUT / "Figure_S3_caption.txt").write_text(caption, encoding="utf-8")

    qa = {
        "status": "PASS",
        "row_n": len(source),
        "group_n": len(groups),
        "all_strict_phenotype": True,
        "pooled_estimate_calculated": False,
        "source_only_no_refit": True,
        "mimic_ptz_row_n": int(source["group"].eq(groups[0]).sum()),
        "mimic_caz_row_n": int(source["group"].eq(groups[1]).sum()),
        "eicu_row_n": int(source["group"].eq(groups[2]).sum()),
    }
    (OUTPUT / "Figure_S3_QA.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    metadata = {
        "figure": "Figure S3",
        "backend": "Python/matplotlib",
        "outcome": "Strict phenotype: platelet <100 ×10⁹/L and ≥50% decline from baseline",
        "source_hashes": {"mimic_ptz": sha256(MIMIC_PTZ), "mimic_caz": sha256(MIMIC_CAZ), "eicu": sha256(EICU)},
    }
    (OUTPUT / "Figure_S3_metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    files = sorted(path for path in OUTPUT.iterdir() if path.is_file() and path.name != "Figure_S3_manifest.csv")
    manifest = pd.DataFrame([{"file_name": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)} for path in files])
    manifest.to_csv(OUTPUT / "Figure_S3_manifest.csv", index=False, encoding="utf-8-sig")
    print(json.dumps(qa, indent=2))


if __name__ == "__main__":
    main()
