from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_figure_s2_love_plots.py; SHA256: 643578EB3ED36B2090032EB4224B5992CAC732C63C30D47D6D54B7B0260D5E95.
# Manuscript scope: Final Supplementary Figure S2 covariate-balance plots.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import importlib.util
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


MIMIC_PTZ_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY")
MIMIC_CAZ_DIR = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR")
EICU_DIR = Path(r"/path/to/derived-data/eICU/EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2")
STEP4B_CODE = Path(r"/path/to/project/build_cefepime_piptazo_step4b_primary.py")
OUTPUT = Path(r"/path/to/output/manuscript/Supplement/Step_S2_Figure_S2")


LABELS = {
    "age_imp": "Age",
    "age_missing": "Age missing",
    "age_numeric": "Age",
    "sex_ps": "Sex",
    "gender": "Sex",
    "race_group_ps": "Race",
    "ethnicity": "Race/ethnicity",
    "baseline_platelet_imp": "Baseline platelet count",
    "baseline_platelet": "Baseline platelet count",
    "baseline_platelet_missing": "Baseline platelet missing",
    "WBC_imp": "White blood cell count",
    "WBC_missing": "White blood cell count missing",
    "wbc": "White blood cell count",
    "hemoglobin_imp": "Hemoglobin",
    "hemoglobin": "Hemoglobin",
    "hemoglobin_missing": "Hemoglobin missing",
    "creatinine_imp": "Creatinine",
    "creatinine": "Creatinine",
    "creatinine_missing": "Creatinine missing",
    "BUN_imp": "Blood urea nitrogen",
    "BUN_missing": "Blood urea nitrogen missing",
    "bun": "Blood urea nitrogen",
    "bicarbonate": "Bicarbonate",
    "bilirubin": "Bilirubin",
    "lactate": "Lactate",
    "ANC_status": "Absolute neutrophil count category",
    "anc_category": "Absolute neutrophil count category",
    "prior_CKD": "Chronic kidney disease",
    "chronic_kidney_disease": "Chronic kidney disease",
    "prior_diabetes": "Diabetes",
    "diabetes": "Diabetes",
    "prior_heart_failure": "Heart failure",
    "heart_failure": "Heart failure",
    "prior_chronic_liver_disease": "Chronic liver disease",
    "chronic_liver_disease": "Chronic liver disease",
    "prior_chronic_pulmonary_disease": "Chronic pulmonary disease",
    "copd": "Chronic pulmonary disease",
    "prior_solid_malignancy": "Solid malignancy",
    "solid_malignancy": "Solid malignancy",
    "prior_hematologic_malignancy": "Hematologic malignancy",
    "hematologic_malignancy": "Hematologic malignancy",
    "prior_solid_organ_transplant": "Solid-organ transplant",
    "transplant": "Transplant",
    "prior_stem_cell_transplant_or_BMT": "Stem-cell transplant",
    "prior_pseudomonas": "Prior Pseudomonas isolation",
    "prior_positive_culture": "Prior positive culture",
    "history_not_available": "Medical history unavailable",
    "ICU_status_at_index": "ICU at treatment initiation",
    "careunit_ps": "ICU location",
    "unittype": "ICU type",
    "unitstaytype": "ICU stay type",
    "hospital_service_ps": "Hospital service",
    "unitadmitsource": "Admission source",
    "admission_diagnosis_category": "Admission diagnosis category",
    "hospitalid": "Hospital",
    "hospital_day_at_index_imp": "Hospital day at treatment initiation",
    "hospital_day_at_index": "Hospital day at treatment initiation",
    "hospital_day_at_index_missing": "Hospital day missing",
    "index_year_imp": "Calendar year",
    "index_year_missing": "Calendar year missing",
    "hospitaldischargeyear": "Discharge year",
    "RRT_prior24h": "Renal replacement therapy",
    "rrt_pre6h": "Renal replacement therapy",
    "vasopressor_prior24h": "Vasopressor use",
    "vasopressor_pre6h": "Vasopressor use",
    "invasive_mechanical_ventilation_prior24h": "Mechanical ventilation",
    "mechanical_ventilation_pre6h": "Mechanical ventilation",
    "RBC_transfusion_prior24h": "Red blood cell transfusion",
    "plasma_transfusion_prior24h": "Plasma transfusion",
    "cryo_prior24h": "Cryoprecipitate transfusion",
    "vancomycin_prior24h": "Vancomycin",
    "vancomycin_pre24h": "Vancomycin",
    "heparin_or_LMWH_prior24h": "Heparin or LMWH",
    "heparin_lmwh_pre24h": "Heparin or LMWH",
    "linezolid_prior24h": "Linezolid",
    "aztreonam_prior24h": "Aztreonam",
    "aminoglycoside_prior24h": "Aminoglycoside",
    "fluoroquinolone_prior24h": "Fluoroquinolone",
    "metronidazole_prior24h": "Metronidazole",
    "other_systemic_antibiotic_count_prior24h_imp": "Number of other systemic antibiotics",
    "other_systemic_antibiotic_count_prior24h_missing": "Other-antibiotic count missing",
    "number_other_antibiotics_pre24h": "Number of other systemic antibiotics",
    "other_systemic_antibiotic_pre24h": "Other systemic antibiotic use",
    "baseline_no_culture": "No baseline culture",
    "baseline_culture_blood": "Baseline blood culture",
    "baseline_culture_urine": "Baseline urine culture",
    "baseline_culture_respiratory": "Baseline respiratory culture",
    "baseline_culture_abdominal_or_biliary": "Baseline abdominal/biliary culture",
    "baseline_culture_skin_wound": "Baseline skin/wound culture",
    "baseline_culture_CSF": "Baseline cerebrospinal-fluid culture",
    "baseline_culture_other": "Other baseline culture",
    "specimen_category": "Culture specimen category",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def load_step4b_module():
    spec = importlib.util.spec_from_file_location("step4b_frozen", STEP4B_CODE)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def term_level_sources() -> dict[str, pd.DataFrame]:
    module = load_step4b_module()
    step4b_data = pd.read_parquet(MIMIC_PTZ_DIR / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet")
    unweighted_data = step4b_data.copy()
    unweighted_data["overlap_weight"] = 1.0
    before = module.balance_table(unweighted_data).rename(columns={"weighted_absolute_SMD": "absolute_smd_before"})
    after = pd.read_csv(MIMIC_PTZ_DIR / "_STEP4B_WEIGHTED_BALANCE.csv").rename(columns={"weighted_absolute_SMD": "absolute_smd_after"})
    mimic_ptz = before.merge(after, on=["variable", "level"], how="inner", validate="one_to_one")

    mimic_caz = pd.read_csv(MIMIC_CAZ_DIR / "_STEP4C_BALANCE.csv").rename(
        columns={"absolute_SMD_before": "absolute_smd_before", "absolute_SMD_after_overlap_weighting": "absolute_smd_after"}
    )
    eicu = pd.read_csv(EICU_DIR / "audit_data" / "baseline_balance.csv").rename(
        columns={"abs_unweighted_smd": "absolute_smd_before", "abs_weighted_smd": "absolute_smd_after"}
    )
    return {
        "MIMIC: cefepime vs piperacillin/tazobactam": mimic_ptz,
        "MIMIC: cefepime vs ceftazidime": mimic_caz,
        "eICU: cefepime vs piperacillin/tazobactam": eicu,
    }


def aggregate_variables(comparison: str, frame: pd.DataFrame) -> pd.DataFrame:
    aggregated = (
        frame.groupby("variable", as_index=False)
        .agg(absolute_smd_before=("absolute_smd_before", "max"), absolute_smd_after=("absolute_smd_after", "max"), level_n=("level", "nunique"))
    )
    aggregated.insert(0, "comparison", comparison)
    aggregated["display_name"] = aggregated["variable"].map(LABELS).fillna(
        aggregated["variable"].str.replace("_", " ", regex=False).str.capitalize()
    )
    return aggregated


def draw_panel(ax, frame: pd.DataFrame, order: list[str], panel: str, title: str, show_ylabels: bool = True) -> None:
    ordered = frame.set_index("variable").reindex(order).reset_index()
    y = np.arange(len(ordered))[::-1]
    ax.axvline(0.10, color="#B36A5E", linestyle="--", linewidth=0.9, zorder=0)
    ax.scatter(ordered["absolute_smd_before"], y, s=15, facecolor="white", edgecolor="#64748B", linewidth=0.75, label="Before weighting", zorder=3)
    ax.scatter(ordered["absolute_smd_after"], y, s=15, facecolor="#176B87", edgecolor="#176B87", linewidth=0.5, label="After weighting", zorder=4)
    ax.set_ylim(-0.8, len(ordered) - 0.2)
    ax.set_xlim(-0.008, 0.62)
    ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
    ax.set_xlabel("Absolute standardized mean difference")
    ax.set_yticks(y)
    ax.set_yticklabels(ordered["display_name"] if show_ylabels else [])
    ax.tick_params(axis="y", length=0, pad=2, labelsize=4.5)
    ax.grid(axis="x", color="#E5E7EB", linewidth=0.45)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.text(0.0, 1.012, panel, transform=ax.transAxes, fontsize=9.3, fontweight="bold", va="bottom")
    ax.text(0.055, 1.012, title, transform=ax.transAxes, fontsize=6.2, fontweight="bold", va="bottom")
    max_after = ordered["absolute_smd_after"].max()
    ax.text(0.985, 0.988, f"Maximum after weighting: {max_after:.3f}", transform=ax.transAxes, fontsize=5.2, color="#475569", ha="right", va="top")


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    sources = term_level_sources()
    term_level = []
    aggregated = []
    for comparison, frame in sources.items():
        clean = frame[["variable", "level", "absolute_smd_before", "absolute_smd_after"]].copy()
        clean.insert(0, "comparison", comparison)
        term_level.append(clean)
        aggregated.append(aggregate_variables(comparison, clean))
    term_level_frame = pd.concat(term_level, ignore_index=True)
    variable_frame = pd.concat(aggregated, ignore_index=True)

    term_level_frame.to_csv(OUTPUT / "Figure_S2_term_level_balance_source_data.csv", index=False, encoding="utf-8-sig")
    variable_frame.to_csv(OUTPUT / "Figure_S2_variable_level_max_balance_source_data.csv", index=False, encoding="utf-8-sig")

    a_name = "MIMIC: cefepime vs piperacillin/tazobactam"
    b_name = "MIMIC: cefepime vs ceftazidime"
    c_name = "eICU: cefepime vs piperacillin/tazobactam"
    a = variable_frame.loc[variable_frame["comparison"].eq(a_name)].copy()
    b = variable_frame.loc[variable_frame["comparison"].eq(b_name)].copy()
    c = variable_frame.loc[variable_frame["comparison"].eq(c_name)].copy()
    if set(a["variable"]) != set(b["variable"]):
        raise RuntimeError("MIMIC balance specifications do not contain the same covariates.")
    mimic_order = (
        a[["variable", "absolute_smd_before"]]
        .merge(b[["variable", "absolute_smd_before"]], on="variable", suffixes=("_a", "_b"))
        .assign(max_before=lambda x: x[["absolute_smd_before_a", "absolute_smd_before_b"]].max(axis=1))
        .sort_values("max_before", ascending=False)["variable"].tolist()
    )
    eicu_order = c.sort_values("absolute_smd_before", ascending=False)["variable"].tolist()

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 6.2,
            "axes.linewidth": 0.65,
            "xtick.major.width": 0.55,
            "ytick.major.width": 0.55,
            "xtick.major.size": 2.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    fig = plt.figure(figsize=(7.20, 10.15), constrained_layout=False)
    grid = fig.add_gridspec(2, 2, height_ratios=[1.45, 1.0], left=0.25, right=0.985, bottom=0.065, top=0.965, wspace=0.19, hspace=0.20)
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[1, :])
    draw_panel(ax_a, a, mimic_order, "A", "MIMIC-IV: cefepime vs piperacillin/tazobactam", True)
    draw_panel(ax_b, b, mimic_order, "B", "MIMIC-IV: cefepime vs ceftazidime", False)
    draw_panel(ax_c, c, eicu_order, "C", "eICU: cefepime vs piperacillin/tazobactam", True)
    handles, labels = ax_a.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.63, 0.998), ncol=2, frameon=False, fontsize=6.2, handletextpad=0.5, columnspacing=1.2)
    fig.text(0.985, 0.995, "Dashed line: 0.10", ha="right", va="top", fontsize=5.6, color="#6B7280")

    base = OUTPUT / "Figure_S2_covariate_balance_love_plots"
    fig.savefig(base.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(base.with_suffix(".tiff"), dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(base.with_suffix(".pdf"), facecolor="white")
    fig.savefig(base.with_suffix(".svg"), facecolor="white")
    plt.close(fig)

    caption = (
        "Figure S2. Covariate balance before and after overlap weighting in the three active-comparator analyses. "
        "Absolute standardized mean differences are shown for MIMIC-IV cefepime versus piperacillin/tazobactam (A), "
        "MIMIC-IV cefepime versus ceftazidime (B), and eICU cefepime versus piperacillin/tazobactam (C). For categorical "
        "covariates, each plotted value is the maximum absolute standardized mean difference across modeled levels; "
        "all term-level values are retained in the accompanying source data. The dashed vertical line denotes the "
        "prespecified 0.10 balance threshold. Propensity-score models and weights were not re-estimated for this figure."
    )
    (OUTPUT / "Figure_S2_caption.txt").write_text(caption, encoding="utf-8")

    diagnostics = []
    for comparison, frame in variable_frame.groupby("comparison"):
        diagnostics.append(
            {
                "comparison": comparison,
                "covariate_n": len(frame),
                "max_absolute_smd_before": float(frame["absolute_smd_before"].max()),
                "max_absolute_smd_after": float(frame["absolute_smd_after"].max()),
                "after_smd_gt_0_10_n": int(frame["absolute_smd_after"].gt(0.10).sum()),
            }
        )
    diagnostics_frame = pd.DataFrame(diagnostics)
    diagnostics_frame.to_csv(OUTPUT / "Figure_S2_balance_QA.csv", index=False, encoding="utf-8-sig")
    qa = {
        "status": "PASS" if diagnostics_frame["after_smd_gt_0_10_n"].sum() == 0 else "FAIL",
        "propensity_scores_reestimated": False,
        "term_level_row_n": len(term_level_frame),
        "variable_level_row_n": len(variable_frame),
        "comparison_n": 3,
        "all_after_weighting_below_0_10": bool(diagnostics_frame["after_smd_gt_0_10_n"].sum() == 0),
        "diagnostics": diagnostics,
    }
    (OUTPUT / "Figure_S2_QA.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    metadata = {
        "figure": "Figure S2",
        "title": "Covariate balance in three active-comparator analyses",
        "backend": "Python/matplotlib",
        "display_rule": "Maximum absolute SMD across levels for categorical variables",
        "threshold": 0.10,
        "source_hashes": {
            "mimic_ptz_weighted_balance": sha256(MIMIC_PTZ_DIR / "_STEP4B_WEIGHTED_BALANCE.csv"),
            "mimic_ptz_final_analytic_data": sha256(MIMIC_PTZ_DIR / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"),
            "mimic_caz_balance": sha256(MIMIC_CAZ_DIR / "_STEP4C_BALANCE.csv"),
            "eicu_balance": sha256(EICU_DIR / "audit_data" / "baseline_balance.csv"),
        },
    }
    (OUTPUT / "Figure_S2_metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    files = sorted(path for path in OUTPUT.iterdir() if path.is_file() and path.name != "Figure_S2_manifest.csv")
    manifest = pd.DataFrame([{"file_name": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)} for path in files])
    manifest.to_csv(OUTPUT / "Figure_S2_manifest.csv", index=False, encoding="utf-8-sig")
    print(json.dumps(qa, indent=2))
    if qa["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
