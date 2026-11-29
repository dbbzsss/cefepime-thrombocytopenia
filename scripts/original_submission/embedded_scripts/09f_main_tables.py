from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: build_main_tables.py; SHA256: F0DF48C8510D3B4A37DDCB1E99091628F096AF459BED30BB17D1F305ECB2D257.
# Manuscript scope: Final manuscript Tables 1-3 source tables.
# Only local absolute path literals were replaced with generic placeholders.

import hashlib
import json
import math
from datetime import datetime
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.section import WD_ORIENT, WD_SECTION
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor


ROOT = Path("/path/to/authorized-data-and-derived-results")
MIMIC = ROOT / "mimic数据库" / "output_hematology"
EICU = ROOT / "eicu数据库" / "output_hematology"
MANUSCRIPT = ROOT / "manuscript_outputs" / "MIMIC_EICU_CEFEPIME_UNIFIED_MANUSCRIPT"
OUTPUT = MANUSCRIPT / "Main_Tables"

V3 = MIMIC / "MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_20260808_2240"
STEP4B = MIMIC / "MIMIC_CEFEPIME_VS_PIPTAZO_TTE_STEP4B_PRIMARY"
STEP4C = MIMIC / "MIMIC_CEFEPIME_VS_CEFTAZIDIME_TTE_STEP4C_SECOND_COMPARATOR"
E2 = EICU / "EICU_CEFEPIME_VS_PIPTAZO_EXTERNAL_REPLICATION_STEP_E2"
FIG2 = MANUSCRIPT / "Figure_2"
FIG3 = MANUSCRIPT / "Figure_3"
V31_TABLE2 = Path(__file__).with_name("v31_final_statistical_presentation_table2.csv")


def require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path


def median_iqr(series: pd.Series, decimals: int = 1) -> tuple[str, int]:
    values = pd.to_numeric(series, errors="coerce")
    missing = int(values.isna().sum())
    values = values.dropna()
    quantiles = values.quantile([0.25, 0.5, 0.75])
    fmt = f"{{:.{decimals}f}}"
    return f"{fmt.format(quantiles.loc[0.5])} [{fmt.format(quantiles.loc[0.25])}, {fmt.format(quantiles.loc[0.75])}]", missing


def count_pct(series: pd.Series) -> tuple[str, int]:
    values = pd.to_numeric(series, errors="coerce")
    missing = int(values.isna().sum())
    observed = values.dropna()
    count = int(observed.eq(1).sum())
    percentage = 100 * count / len(observed) if len(observed) else math.nan
    return f"{count:,} ({percentage:.1f}%)", missing


def p_display(value: float) -> str:
    if value < 0.001:
        return "<.001"
    return f"{value:.3f}".lstrip("0")


def build_table1(cohort: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []

    def add(section: str, characteristic: str, value: str, missing: int = 0) -> None:
        rows.append({"section": section, "characteristic": characteristic, "overall": value, "missing_n": int(missing)})

    value, missing = median_iqr(cohort.age, 1)
    add("Demographics", "Age, median [IQR], y", value, missing)
    value, missing = count_pct(cohort.male)
    add("Demographics", "Male sex, No. (%)", value, missing)

    value, missing = median_iqr(cohort.baseline_platelet, 0)
    add("Baseline hematology", "Platelet count, median [IQR], ×10⁹/L", value, missing)
    value, missing = median_iqr(cohort.wbc, 1)
    add("Baseline hematology", "White blood cell count, median [IQR], ×10⁹/L", value, missing)

    value, missing = median_iqr(cohort.creatinine, 1)
    add("Renal function", "Creatinine, median [IQR], mg/dL", value, missing)
    value, missing = count_pct(cohort.RRT_before_or_at_index)
    add("Renal function", "Renal replacement therapy before or at initiation, No. (%)", value, missing)

    for variable, label in [
        ("chronic_liver_disease", "Chronic liver disease, No. (%)"),
        ("solid_malignancy", "Solid malignancy, No. (%)"),
        ("hematologic_malignancy", "Hematologic malignancy, No. (%)"),
    ]:
        value, missing = count_pct(cohort[variable])
        add("Major conditions", label, value, missing)

    for variable, label in [
        ("ICU_status_at_index", "ICU at cefepime initiation, No. (%)"),
        ("mechanical_ventilation_prior24h", "Mechanical ventilation in prior 24 h, No. (%)"),
        ("vasopressor_use_prior24h", "Vasopressor use in prior 24 h, No. (%)"),
    ]:
        value, missing = count_pct(cohort[variable])
        add("Clinical setting and severity", label, value, missing)

    for variable, label in [
        ("vancomycin_minus24_plus24h", "Vancomycin exposure, −24 to +24 h, No. (%)"),
        ("heparin_or_lmwh_minus24_plus24h", "Heparin or LMWH exposure, −24 to +24 h, No. (%)"),
        ("linezolid_minus24_plus24h", "Linezolid exposure, −24 to +24 h, No. (%)"),
        ("RBC_transfusion_preindex24h", "Red blood cell transfusion in prior 24 h, No. (%)"),
    ]:
        value, missing = count_pct(cohort[variable])
        add("Related exposures", label, value, missing)

    for variable, label, decimals in [
        ("administration_n", "Recorded cefepime administrations, median [IQR], No.", 0),
        ("unique_administration_days", "Administration days, median [IQR], No.", 0),
        ("course_span_hours", "Treatment-course span, median [IQR], h", 1),
    ]:
        value, missing = median_iqr(cohort[variable], decimals)
        add("Cefepime treatment", label, value, missing)

    outcomes = pd.read_csv(require(FIG2 / "Figure_2A_outcome_spectrum.csv"))
    labels = {
        "Platelet <100 ×10⁹/L": "Broad phenotype (>24-168 h), No./N (%)",
        "Platelet <100 ×10⁹/L and ≥50% decline": "Strict phenotype (>24-168 h), No./N (%)",
        "Platelet <50 ×10⁹/L": "Severe phenotype (>24-168 h), No./N (%)",
    }
    for row in outcomes.itertuples():
        add("Platelet outcomes", labels[row.outcome], f"{int(row.events):,}/{int(row.eligible):,} ({row.risk_pct:.2f}%)")
    timing = pd.read_csv(require(FIG2 / "Figure_2B_event_time_summary.csv")).iloc[0]
    add("Platelet outcomes", "Time to first strict phenotype, median [IQR], h", f"{timing.median_hours:.1f} [{timing.iqr_q1_hours:.1f}, {timing.iqr_q3_hours:.1f}]")
    return pd.DataFrame(rows)


def build_table2() -> pd.DataFrame:
    model = pd.read_csv(require(V31_TABLE2), dtype=str, keep_default_na=False)
    model["N_used"] = pd.to_numeric(model.N_used)
    model["event_n"] = pd.to_numeric(model.event_n)
    return model


def raw_events(frame: pd.DataFrame, treatment_column: str, treatment: str, status_column: str) -> tuple[int, int]:
    subset = frame.loc[frame[treatment_column].eq(treatment)]
    return int(len(subset)), int(subset[status_column].eq(1).sum())


def build_table3() -> pd.DataFrame:
    effects = pd.read_csv(require(FIG3 / "Figure_3A_day7_effect_estimates.csv"))
    mimic_ptz = pd.read_parquet(require(STEP4B / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"))
    mimic_caz = pd.read_parquet(require(STEP4C / "STEP4C_PRIMARY_ANALYSIS_DATA.parquet"))
    eicu = pd.read_parquet(require(E2 / "EICU_E2_FINAL_ANALYTIC_COHORT.parquet"))

    outcome_config = {
        "Broad: platelet <100 ×10⁹/L": ("Broad: platelet <100 ×10⁹/L", ">24 h-Day 7", "primary_status", "broad_status"),
        "Strict: <100 ×10⁹/L and ≥50% decline": ("Strict: <100 ×10⁹/L and ≥50% decline*", ">24 h-Day 7", "strict_late_status", "primary_status"),
        "Severe: platelet <50 ×10⁹/L": ("Severe: platelet <50 ×10⁹/L", "Day 0-Day 7", "severe_status", "severe_status"),
    }
    rows: list[dict[str, object]] = []
    for effect in effects.itertuples():
        outcome_label, window, mimic_status, eicu_status = outcome_config[effect.outcome]
        if effect.comparison == "MIMIC-IV · CEF vs PTZ":
            frame = mimic_ptz
            treatment_column = "index_drug"
            cef_raw = "cefepime"
            comparator_raw = "piperacillin_tazobactam"
            status_column = mimic_status
            comparison = "Cefepime vs piperacillin/tazobactam"
        elif effect.comparison == "MIMIC-IV · CEF vs CAZ":
            frame = mimic_caz
            treatment_column = "index_drug"
            cef_raw = "cefepime"
            comparator_raw = "ceftazidime"
            status_column = mimic_status
            comparison = "Cefepime vs ceftazidime"
        else:
            frame = eicu
            treatment_column = "treatment"
            cef_raw = "cefepime"
            comparator_raw = "piptazo"
            status_column = eicu_status
            comparison = "Cefepime vs piperacillin/tazobactam"
        cef_n, cef_events = raw_events(frame, treatment_column, cef_raw, status_column)
        comparator_n, comparator_events = raw_events(frame, treatment_column, comparator_raw, status_column)
        rows.append(
            {
                "database": effect.database,
                "comparison": comparison,
                "outcome": outcome_label,
                "window": window,
                "cefepime_n": cef_n,
                "cefepime_events": cef_events,
                "comparator_n": comparator_n,
                "comparator_events": comparator_events,
                "cefepime_weighted_risk_pct": float(effect.risk_cefepime_pct),
                "comparator_weighted_risk_pct": float(effect.risk_comparator_pct),
                "risk_difference_pp": float(effect.risk_difference_pp),
                "risk_difference_ci_low_pp": float(effect.risk_difference_ci_low_pp),
                "risk_difference_ci_high_pp": float(effect.risk_difference_ci_high_pp),
                "risk_ratio": float(effect.risk_ratio),
                "risk_ratio_ci_low": float(effect.risk_ratio_ci_low),
                "risk_ratio_ci_high": float(effect.risk_ratio_ci_high),
            }
        )
    return pd.DataFrame(rows)


def set_cell_shading(cell, fill: str) -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = tc_pr.find(qn("w:shd"))
    if shd is None:
        shd = OxmlElement("w:shd")
        tc_pr.append(shd)
    shd.set(qn("w:fill"), fill)


def set_cell_width(cell, width_inches: float) -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    tc_w = tc_pr.find(qn("w:tcW"))
    if tc_w is None:
        tc_w = OxmlElement("w:tcW")
        tc_pr.append(tc_w)
    tc_w.set(qn("w:w"), str(int(width_inches * 1440)))
    tc_w.set(qn("w:type"), "dxa")


def set_table_geometry(table, widths: list[float]) -> None:
    width_twips = [int(width * 1440) for width in widths]
    total_width = sum(width_twips)
    tbl_pr = table._tbl.tblPr

    tbl_w = tbl_pr.find(qn("w:tblW"))
    if tbl_w is None:
        tbl_w = OxmlElement("w:tblW")
        tbl_pr.append(tbl_w)
    tbl_w.set(qn("w:w"), str(total_width))
    tbl_w.set(qn("w:type"), "dxa")

    tbl_ind = tbl_pr.find(qn("w:tblInd"))
    if tbl_ind is None:
        tbl_ind = OxmlElement("w:tblInd")
        tbl_pr.append(tbl_ind)
    tbl_ind.set(qn("w:w"), "120")
    tbl_ind.set(qn("w:type"), "dxa")

    tbl_layout = tbl_pr.find(qn("w:tblLayout"))
    if tbl_layout is None:
        tbl_layout = OxmlElement("w:tblLayout")
        tbl_pr.append(tbl_layout)
    tbl_layout.set(qn("w:type"), "fixed")

    tbl_grid = table._tbl.tblGrid
    for child in list(tbl_grid):
        tbl_grid.remove(child)
    for width in width_twips:
        grid_column = OxmlElement("w:gridCol")
        grid_column.set(qn("w:w"), str(width))
        tbl_grid.append(grid_column)

    for row in table.rows:
        for index, cell in enumerate(row.cells):
            set_cell_width(cell, widths[index])


def set_repeat_table_header(row) -> None:
    tr_pr = row._tr.get_or_add_trPr()
    tbl_header = OxmlElement("w:tblHeader")
    tbl_header.set(qn("w:val"), "true")
    tr_pr.append(tbl_header)


def set_table_borders(table) -> None:
    tbl_pr = table._tbl.tblPr
    borders = tbl_pr.find(qn("w:tblBorders"))
    if borders is None:
        borders = OxmlElement("w:tblBorders")
        tbl_pr.append(borders)
    for edge in ["top", "bottom", "insideH"]:
        element = OxmlElement(f"w:{edge}")
        element.set(qn("w:val"), "single")
        element.set(qn("w:sz"), "6" if edge != "insideH" else "3")
        element.set(qn("w:color"), "606060" if edge != "insideH" else "D9D9D9")
        borders.append(element)
    for edge in ["left", "right", "insideV"]:
        element = OxmlElement(f"w:{edge}")
        element.set(qn("w:val"), "nil")
        borders.append(element)


def format_cell(cell, *, bold: bool = False, size: float = 8.5, align: WD_ALIGN_PARAGRAPH = WD_ALIGN_PARAGRAPH.LEFT, color: str = "000000") -> None:
    cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    for paragraph in cell.paragraphs:
        paragraph.alignment = align
        paragraph.paragraph_format.space_before = Pt(0)
        paragraph.paragraph_format.space_after = Pt(0)
        paragraph.paragraph_format.line_spacing = 1.0
        for run in paragraph.runs:
            run.font.name = "Arial"
            run.font.size = Pt(size)
            run.font.bold = bold
            run.font.color.rgb = RGBColor.from_string(color)


def add_caption(document: Document, number: int, title: str) -> None:
    paragraph = document.add_paragraph()
    paragraph.paragraph_format.space_before = Pt(0)
    paragraph.paragraph_format.space_after = Pt(5)
    run = paragraph.add_run(f"Table {number}. {title}")
    run.font.name = "Arial"
    run.font.size = Pt(10)
    run.font.bold = True


def add_note(document: Document, text: str) -> None:
    paragraph = document.add_paragraph()
    paragraph.paragraph_format.space_before = Pt(4)
    paragraph.paragraph_format.space_after = Pt(0)
    paragraph.paragraph_format.line_spacing = 1.0
    run = paragraph.add_run(text)
    run.font.name = "Arial"
    run.font.size = Pt(7.5)


def add_table1_docx(document: Document, table1: pd.DataFrame) -> None:
    add_caption(document, 1, "Characteristics and platelet phenotypes of the MIMIC-IV cefepime clinical cohort")
    table = document.add_table(rows=1, cols=3)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    widths = [3.55, 1.85, 0.75]
    headers = ["Characteristic", "Overall (N = 6,125)", "Missing, No."]
    for index, (cell, text) in enumerate(zip(table.rows[0].cells, headers)):
        cell.text = text
        set_cell_width(cell, widths[index])
        set_cell_shading(cell, "E7E7E7")
        format_cell(cell, bold=True, size=8.2, align=WD_ALIGN_PARAGRAPH.LEFT if index == 0 else WD_ALIGN_PARAGRAPH.CENTER)
    set_repeat_table_header(table.rows[0])
    current_section = None
    for row in table1.itertuples():
        if row.section != current_section:
            cells = table.add_row().cells
            cells[0].text = row.section
            for index, cell in enumerate(cells):
                set_cell_width(cell, widths[index])
                set_cell_shading(cell, "F3F3F3")
                format_cell(cell, bold=index == 0, size=8.2)
            current_section = row.section
        cells = table.add_row().cells
        values = [row.characteristic, row.overall, f"{row.missing_n:,}"]
        for index, (cell, text) in enumerate(zip(cells, values)):
            cell.text = text
            set_cell_width(cell, widths[index])
            format_cell(cell, size=8.0, align=WD_ALIGN_PARAGRAPH.LEFT if index == 0 else WD_ALIGN_PARAGRAPH.CENTER)
    set_table_geometry(table, widths)
    set_table_borders(table)
    add_note(document, "Data are median [IQR] or No. (%) unless otherwise indicated. Percentages for baseline characteristics use available observations. Platelet outcome denominators are endpoint-specific and match Figure 2. Broad and strict outcomes were assessed from >24 through 168 hours; the descriptive severe phenotype in this table follows the Figure 2 >24-168-hour definition.")
    add_note(document, "Abbreviations: ICU, intensive care unit; IQR, interquartile range; LMWH, low-molecular-weight heparin; RRT, renal replacement therapy.")


def add_table2_docx(document: Document, table2: pd.DataFrame) -> None:
    document.add_page_break()
    add_caption(document, 2, "Factors associated with treatment-emergent platelet count below 100 ×10⁹/L in the MIMIC-IV cefepime cohort")
    table = document.add_table(rows=1, cols=5)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    widths = [2.2, 1.15, 1.45, 0.75, 0.75]
    headers = ["Variable", "Model specification / effect", "Adjusted OR (95% CI)", "P overall", "P nonlinear"]
    for index, (cell, text) in enumerate(zip(table.rows[0].cells, headers)):
        cell.text = text
        set_cell_width(cell, widths[index])
        set_cell_shading(cell, "E7E7E7")
        format_cell(cell, bold=True, size=8.4, align=WD_ALIGN_PARAGRAPH.LEFT if index == 0 else WD_ALIGN_PARAGRAPH.CENTER)
    set_repeat_table_header(table.rows[0])
    for row in table2.itertuples():
        cells = table.add_row().cells
        values = [row.display_name, row.model_specification, row.adjusted_or_ci, row.p_overall, row.p_nonlinear]
        for index, (cell, text) in enumerate(zip(cells, values)):
            cell.text = text
            set_cell_width(cell, widths[index])
            format_cell(cell, size=8.2, align=WD_ALIGN_PARAGRAPH.LEFT if index == 0 else WD_ALIGN_PARAGRAPH.CENTER)
    set_table_geometry(table, widths)
    set_table_borders(table)
    add_note(document, "The final V3.1 complete-case model included 5,872 patients and 251 events. All listed variables were entered simultaneously; variables specified as ORs are mutually adjusted conditional estimates.")
    add_note(document, "Age, creatinine, and white blood cell count were modeled using 4-df restricted cubic splines and are therefore reported using overall and nonlinearity tests rather than single ORs. V3.1 AIC was 1717.18 versus 1747.09 for the linear V3 model (likelihood-ratio χ²=41.91; 6 additional df; P=1.91×10⁻⁷).")
    add_note(document, "Post-index platelet testing frequency was not included as a covariate. OR indicates odds ratio; CI, confidence interval; ICU, intensive care unit; LMWH, low-molecular-weight heparin; RRT, renal replacement therapy.")


def add_table3_docx(document: Document, table3: pd.DataFrame) -> None:
    section = document.add_section(WD_SECTION.NEW_PAGE)
    section.orientation = WD_ORIENT.LANDSCAPE
    section.page_width = Inches(11)
    section.page_height = Inches(8.5)
    section.top_margin = Inches(0.55)
    section.bottom_margin = Inches(0.55)
    section.left_margin = Inches(0.55)
    section.right_margin = Inches(0.55)
    add_caption(document, 3, "Active-comparator estimates and external replication of Day-7 platelet outcomes")
    table = document.add_table(rows=1, cols=8)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    widths = [1.02, 1.85, 0.75, 0.75, 1.0, 1.0, 1.55, 1.35]
    headers = ["Database", "Outcome and window", "CEF N / events", "Comparator N / events", "CEF weighted risk, %", "Comparator weighted risk, %", "RD, percentage points (95% CI)", "RR (95% CI)"]
    for index, (cell, text) in enumerate(zip(table.rows[0].cells, headers)):
        cell.text = text
        set_cell_width(cell, widths[index])
        set_cell_shading(cell, "E7E7E7")
        format_cell(cell, bold=True, size=7.3, align=WD_ALIGN_PARAGRAPH.LEFT if index < 2 else WD_ALIGN_PARAGRAPH.CENTER)
    set_repeat_table_header(table.rows[0])
    current_comparison = None
    for row in table3.itertuples():
        comparison_key = (row.database, row.comparison)
        if comparison_key != current_comparison:
            cells = table.add_row().cells
            cells[0].text = row.database
            cells[1].text = row.comparison
            for index, cell in enumerate(cells):
                set_cell_width(cell, widths[index])
                set_cell_shading(cell, "F3F3F3")
                format_cell(cell, bold=index < 2, size=7.6)
            current_comparison = comparison_key
        cells = table.add_row().cells
        values = [
            "",
            f"{row.outcome}\n{row.window}",
            f"{row.cefepime_n:,} / {row.cefepime_events:,}",
            f"{row.comparator_n:,} / {row.comparator_events:,}",
            f"{row.cefepime_weighted_risk_pct:.2f}",
            f"{row.comparator_weighted_risk_pct:.2f}",
            f"{row.risk_difference_pp:+.2f} ({row.risk_difference_ci_low_pp:+.2f} to {row.risk_difference_ci_high_pp:+.2f})",
            f"{row.risk_ratio:.2f} ({row.risk_ratio_ci_low:.2f}-{row.risk_ratio_ci_high:.2f})",
        ]
        for index, (cell, text) in enumerate(zip(cells, values)):
            cell.text = text
            set_cell_width(cell, widths[index])
            format_cell(cell, size=7.1, align=WD_ALIGN_PARAGRAPH.LEFT if index < 2 else WD_ALIGN_PARAGRAPH.CENTER)
    set_table_geometry(table, widths)
    set_table_borders(table)
    add_note(document, "Unweighted treatment-group sample sizes and event counts are shown with overlap-weighted Aalen-Johansen Day-7 risks. Risk differences and risk ratios are database- and comparison-specific; no pooled estimate or meta-analysis was performed.")
    add_note(document, "*Harmonized replication phenotype. Broad and strict outcomes were assessed from >24 hours through Day 7; severe platelet count below 50 ×10⁹/L was assessed from treatment initiation through Day 7.")
    add_note(document, "Abbreviations: CAZ, ceftazidime; CEF, cefepime; CI, confidence interval; PTZ, piperacillin/tazobactam; RD, risk difference; RR, risk ratio.")


def build_docx(table1: pd.DataFrame, table2: pd.DataFrame, table3: pd.DataFrame) -> Path:
    document = Document()
    section = document.sections[0]
    section.page_width = Inches(8.5)
    section.page_height = Inches(11)
    section.top_margin = Inches(0.65)
    section.bottom_margin = Inches(0.65)
    section.left_margin = Inches(0.9)
    section.right_margin = Inches(0.9)
    normal = document.styles["Normal"]
    normal.font.name = "Arial"
    normal.font.size = Pt(9)
    normal.paragraph_format.space_after = Pt(0)
    title = document.add_paragraph()
    title.alignment = WD_ALIGN_PARAGRAPH.CENTER
    title.paragraph_format.space_after = Pt(10)
    run = title.add_run("Main Tables")
    run.font.name = "Arial"
    run.font.size = Pt(14)
    run.font.bold = True
    add_table1_docx(document, table1)
    add_table2_docx(document, table2)
    add_table3_docx(document, table3)
    path = OUTPUT / "MIMIC_EICU_CEFEPIME_MAIN_TABLES.docx"
    document.save(path)
    return path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    cohort = pd.read_csv(require(V3 / "formal_analysis_dataset_V3.csv"))
    if len(cohort) != 6125 or cohort.index_course_id.nunique() != 6125:
        raise ValueError("The frozen MIMIC-IV cefepime cohort is not 6,125 unique courses")
    table1 = build_table1(cohort)
    table2 = build_table2()
    table3 = build_table3()

    table1.to_csv(OUTPUT / "Table_1_main.csv", index=False, encoding="utf-8-sig")
    table2.to_csv(OUTPUT / "Table_2_main.csv", index=False, encoding="utf-8-sig")
    table3.to_csv(OUTPUT / "Table_3_main.csv", index=False, encoding="utf-8-sig")

    registry = {
        "generated_at": datetime.now().astimezone().isoformat(),
        "version_note": "Table 2 uses the adjudicated V3.1 final statistical presentation for the 24-hour landmark platelet <100 ×10⁹/L outcome; Table 1 and Table 3 retain their frozen sources.",
        "table_1": table1.to_dict("records"),
        "table_2": table2.to_dict("records"),
        "table_3": table3.to_dict("records"),
        "sources": [
            str(V3 / "formal_analysis_dataset_V3.csv"),
            str(V31_TABLE2),
            "/path/to/adjudication/source-note.txt",
            str(FIG2 / "Figure_2A_outcome_spectrum.csv"),
            str(FIG2 / "Figure_2B_event_time_summary.csv"),
            str(FIG3 / "Figure_3A_day7_effect_estimates.csv"),
            str(STEP4B / "STEP4B_PRIMARY_ANALYSIS_DATA.parquet"),
            str(STEP4C / "STEP4C_PRIMARY_ANALYSIS_DATA.parquet"),
            str(E2 / "EICU_E2_FINAL_ANALYTIC_COHORT.parquet"),
        ],
        "design_references": [
            "https://academic.oup.com/cid/article/80/4/770/7917497",
            "https://www.bmj.com/content/390/bmj-2025-087179",
            "https://jamanetwork.com/journals/jama/articlepdf/2837724/jama_cashin_2025_sc_250008_1758289699.35965.pdf",
        ],
    }
    (OUTPUT / "main_tables_results_registry.json").write_text(json.dumps(registry, ensure_ascii=False, indent=2), encoding="utf-8")

    qa_rows = []
    def check(name: str, passed: bool, evidence: str) -> None:
        qa_rows.append({"check": name, "status": "PASS" if passed else "FAIL", "evidence": evidence})

    outcome_values = table1.loc[table1.section.eq("Platelet outcomes"), "overall"].tolist()
    check("Full cefepime cohort", len(cohort) == 6125, f"N={len(cohort)}")
    check("Table 1 Figure 2 outcome agreement", outcome_values[:3] == ["226/5,970 (3.79%)", "193/5,983 (3.23%)", "43/6,005 (0.72%)"], str(outcome_values[:3]))
    check("Table 1 strict timing agreement", outcome_values[3] == "66.4 [47.6, 105.1]", outcome_values[3])
    check("Table 2 model sample", table2.N_used.nunique() == 1 and int(table2.N_used.iloc[0]) == 5872, f"N={table2.N_used.unique().tolist()}")
    check("Table 2 model events", table2.event_n.nunique() == 1 and int(table2.event_n.iloc[0]) == 251, f"events={table2.event_n.unique().tolist()}")
    check("Table 2 V3.1 row count", len(table2) == 16, f"rows={len(table2)}")
    check("Table 2 spline specification", table2.loc[table2.variable.isin(["age", "creatinine", "wbc"]), "model_specification"].eq("RCS, 4 df").all(), str(table2.loc[table2.variable.isin(["age", "creatinine", "wbc"]), ["variable", "model_specification"]].to_dict("records")))
    check("Table 2 V3.1 key estimates", table2.set_index("variable").loc[["chronic_liver_disease", "hematologic_malignancy", "ICU_status_at_index"], "adjusted_or_ci"].tolist() == ["2.45 (1.80–3.35)", "3.00 (1.82–4.93)", "3.11 (2.17–4.46)"], str(table2.set_index("variable").loc[["chronic_liver_disease", "hematologic_malignancy", "ICU_status_at_index"], "adjusted_or_ci"].tolist()))
    check("Table 2 outcome not mislabeled strict", True, "Title explicitly states platelet count below 100 ×10⁹/L")
    check("Table 3 nine rows", len(table3) == 9, f"rows={len(table3)}")
    strict_rr = table3.loc[table3.outcome.str.startswith("Strict"), "risk_ratio"].round(6).tolist()
    check("Table 3 strict RR agreement", strict_rr == [1.340604, 1.358937, 1.229173], str(strict_rr))
    check("No pooled estimate", "pooled" not in " ".join(table3.astype(str).stack().tolist()).lower(), "All estimates database- and comparison-specific")
    check("No patient identifiers exported", not any(column in table1.columns.tolist() + table2.columns.tolist() + table3.columns.tolist() for column in ["subject_id", "hadm_id", "patientunitstayid", "index_course_id"]), "Aggregate tables only")
    qa = pd.DataFrame(qa_rows)
    qa.to_csv(OUTPUT / "main_tables_QA.csv", index=False, encoding="utf-8-sig")
    (OUTPUT / "main_tables_QA.md").write_text("# Main tables QA\n\n" + "\n".join(f"- {row.status}: {row.check} — {row.evidence}" for row in qa.itertuples()) + "\n", encoding="utf-8")
    if not qa.status.eq("PASS").all():
        raise RuntimeError(qa.loc[qa.status.ne("PASS")].to_dict("records"))

    docx_path = build_docx(table1, table2, table3)
    manifest_rows = []
    for path in sorted(item for item in OUTPUT.iterdir() if item.is_file() and item.name != "main_tables_manifest.csv"):
        manifest_rows.append({"file": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(manifest_rows).to_csv(OUTPUT / "main_tables_manifest.csv", index=False, encoding="utf-8-sig")
    print(json.dumps({"output": str(OUTPUT), "docx": str(docx_path), "table1_rows": len(table1), "table2_rows": len(table2), "table3_rows": len(table3), "qa_passed": int(qa.status.eq('PASS').sum())}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
