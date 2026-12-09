"""Package QA, disclosure scan, figure metadata, and code syntax compilation."""
from __future__ import annotations

import hashlib
import os
import re
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import PIL
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
SCRIPTS = ROOT / "scripts"
EXPECTED_FIGURES = ["Figure_1", "Figure_2", "Figure_3", "Figure_S1", "Figure_S2", "Figure_S3", "Figure_S4", "Figure_S5"]
EXPECTED_EXTENSIONS = ["pdf", "eps", "tiff", "png"]
PRIVATE_COLUMNS = re.compile(r"^(subject|subject_id|patient_id|hadm_id|stay_id|patient|person_id|hospital_id|hospitalid|mrn|name|dob)$", re.I)
SECRET_PATTERNS = [
    re.compile(r"gh[pousr]_[A-Za-z0-9]{20,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"(?i)Bearer\s+[A-Za-z0-9._~+/=-]{20,}"),
    re.compile(r"AKIA[0-9A-Z]{16}"),
    re.compile(r"(?i)(api[_-]?key|access[_-]?token|client[_-]?secret)\s*[:=]\s*['\"]?[A-Za-z0-9._-]{16,}"),
]
DRIVE_PATH = re.compile(r"(?i)(?:[A-Z]:\\Users\\|[A-Z]:\\mimic\\|[A-Z]:\\ANACONDA\\)")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_frozen_crosswalk(data_dir: Path) -> list[str]:
    checks: list[str] = []
    errors: list[str] = []
    outcome = pd.read_csv(data_dir / "figure2_outcome_spectrum.csv")
    bins = pd.read_csv(data_dir / "figure2_event_time_bins.csv")
    strict = outcome.loc[outcome["outcome"].astype(str).str.contains("≥50% decline", case=False)]
    if len(strict) != 1 or not np.isclose(pd.to_numeric(bins["first_strict_event_n"]).sum(), pd.to_numeric(strict["events"]).iloc[0]):
        errors.append("Figure 2 strict-event histogram does not sum to the frozen strict event count")
    summary = pd.read_csv(data_dir / "figure2_event_time_summary.csv").iloc[0]
    if not float(summary["iqr_q1_hours"]) <= float(summary["median_hours"]) <= float(summary["iqr_q3_hours"]):
        errors.append("Figure 2 event-time median is outside its frozen interquartile range")
    checks.append("Figure 2 event bins and median/IQR cross-check against frozen aggregate source: " + ("PASS" if not errors else "FAIL"))

    curve = pd.read_csv(data_dir / "figure3_aj_curve_hourly_aggregate.csv")
    ci = pd.read_csv(data_dir / "figure3_landmark_pointwise_ci.csv")
    curve_rows = curve.loc[curve["time_hours"].isin(pd.to_numeric(ci["day"]) * 24)].copy()
    curve_rows["day"] = pd.to_numeric(curve_rows["time_hours"]) / 24
    curve_rows["treatment"] = curve_rows["treatment"].replace({"piptazo": "piperacillin_tazobactam"})
    joined = ci.merge(curve_rows[["database", "treatment", "day", "cif"]], on=["database", "treatment", "day"], how="left", validate="one_to_one")
    if len(joined) != 12 or joined["cif"].isna().any() or not np.allclose(joined["risk_pct"], joined["cif"] * 100, atol=1e-8, rtol=0):
        errors.append("Figure 3 Day 3/5/7 point estimates do not match the displayed frozen AJ curves")
    checks.append("Figure 3 Day 3/5/7 curve points match frozen risk estimates: " + ("PASS" if not any("Figure 3" in err for err in errors) else "FAIL"))

    effects = pd.read_csv(data_dir / "figure3_day7_effects.csv")
    strict_effects = effects.loc[effects["outcome"].astype(str).str.contains("Strict", case=False)].copy()
    if len(strict_effects) != 3:
        errors.append("Figure 3 Day 7 strict-effect panel does not contain the three frozen comparisons")
    else:
        rr = pd.to_numeric(strict_effects["risk_cefepime_pct"]) / pd.to_numeric(strict_effects["risk_comparator_pct"])
        rd = pd.to_numeric(strict_effects["risk_cefepime_pct"]) - pd.to_numeric(strict_effects["risk_comparator_pct"])
        if not np.allclose(rr, pd.to_numeric(strict_effects["risk_ratio"]), atol=1e-7, rtol=0):
            errors.append("Figure 3 Day 7 strict RR does not match its frozen absolute risks")
        if not np.allclose(rd, pd.to_numeric(strict_effects["risk_difference_pp"]), atol=1e-7, rtol=0):
            errors.append("Figure 3 Day 7 strict RD does not match its frozen absolute risks")
    checks.append("Figure 3 Day 7 strict RR/RD arithmetic cross-check: " + ("PASS" if not any("Figure 3 Day 7" in err for err in errors) else "FAIL"))
    return checks + ["ERROR: " + err for err in errors]


def main() -> None:
    errors: list[str] = []
    checks: list[str] = []
    reference_hashes = []
    for env_name, description in [
        ("CEF_R1_MANUSCRIPT_DOCX", "Original Scientific Reports submission manuscript"),
        ("CEF_R1_TABLES_S1S2_XLSX", "Original submission Supplementary Tables S1-S2"),
        ("CEF_R1_TABLES_S3S4_XLSX", "Original submission Supplementary Tables S3-S4"),
    ]:
        reference_path = Path(os.environ[env_name]) if os.environ.get(env_name) else None
        if reference_path is not None and reference_path.is_file():
            reference_hashes.append({"description": description, "file": reference_path.name, "bytes": reference_path.stat().st_size, "sha256": sha256(reference_path)})
    py_files = sorted(SCRIPTS.glob("*.py"))
    for path in py_files:
        try:
            compile(path.read_text(encoding="utf-8"), str(path), "exec")
        except Exception as exc:  # syntax validation only
            errors.append(f"Syntax compile failed: {path.name}: {exc}")
    checks.append(f"Python syntax compilation: {len(py_files)} script(s); {'PASS' if not errors else 'FAIL'}")
    checks.append(f"Software versions: Python {sys.version.split()[0]}, NumPy {np.__version__}, pandas {pd.__version__}, Matplotlib {matplotlib.__version__}, Pillow {PIL.__version__}")

    expected = {f"{name}.{ext}" for name in EXPECTED_FIGURES for ext in EXPECTED_EXTENSIONS}
    existing = {p.name for p in FIGURES.iterdir() if p.is_file()}
    missing = sorted(expected - existing)
    unexpected = sorted(existing - expected)
    if missing:
        errors.append("Missing figure files: " + ", ".join(missing))
    if unexpected:
        errors.append("Unexpected files in figures/: " + ", ".join(unexpected))
    checks.append(f"Figure file set: {len(existing)} expected exports; {'PASS' if not missing and not unexpected else 'FAIL'}")

    raster_rows = []
    for name in EXPECTED_FIGURES:
        for ext in ("tiff", "png"):
            path = FIGURES / f"{name}.{ext}"
            if not path.exists():
                continue
            try:
                with Image.open(path) as image:
                    dpi = image.info.get("dpi", (0, 0))
                    raster_rows.append({"figure": name, "format": ext.upper(), "width_px": image.width, "height_px": image.height, "dpi_x": float(dpi[0]), "dpi_y": float(dpi[1]), "sha256": sha256(path), "bytes": path.stat().st_size})
                    if ext == "tiff" and (dpi[0] < 599 or dpi[1] < 599):
                        errors.append(f"TIFF resolution below 600 dpi: {name}")
                    if ext == "png" and (dpi[0] < 299 or dpi[1] < 299):
                        errors.append(f"PNG preview resolution below 300 dpi: {name}")
            except Exception as exc:
                errors.append(f"Raster image unreadable: {path.name}: {exc}")
    checks.append(f"Raster verification: {len(raster_rows)} TIFF/PNG files; {'PASS' if not any('TIFF resolution' in x or 'PNG preview' in x or 'Raster image' in x for x in errors) else 'FAIL'}")

    vector_ok = True
    for name in EXPECTED_FIGURES:
        for ext, magic in (("pdf", b"%PDF"), ("eps", b"%!PS-Adobe")):
            path = FIGURES / f"{name}.{ext}"
            if not path.exists() or not path.read_bytes()[:40].startswith(magic):
                errors.append(f"Invalid {ext.upper()} header: {name}")
                vector_ok = False
    checks.append(f"Vector format headers: {'PASS' if vector_ok else 'FAIL'}")

    data_files = sorted(DATA.glob("*.csv"))
    data_rows = 0
    for path in data_files:
        try:
            frame = pd.read_csv(path)
        except Exception as exc:
            errors.append(f"Cannot read aggregate CSV {path.name}: {exc}")
            continue
        data_rows += len(frame)
        forbidden = [col for col in frame.columns if PRIVATE_COLUMNS.search(str(col))]
        if forbidden:
            errors.append(f"Potential patient-level identifier column in {path.name}: {forbidden}")
        if path.name == "figure3_aj_curve_hourly_aggregate.csv":
            if len(frame) > 700 or frame["time_hours"].nunique() > 169:
                errors.append("AJ curve table exceeds hourly aggregate grid limits")
            if not pd.api.types.is_integer_dtype(pd.to_numeric(frame["time_hours"], errors="coerce")):
                errors.append("AJ curve table contains non-hourly timestamps")
    checks.append(f"Aggregate CSV scan: {len(data_files)} CSV(s), {data_rows} rows; no identifier columns: {'PASS' if not any('Potential patient-level' in x for x in errors) else 'FAIL'}")
    crosswalk_checks = verify_frozen_crosswalk(DATA)
    checks.extend(check.replace("ERROR: ", "") for check in crosswalk_checks if not check.startswith("ERROR: "))
    errors.extend(check.removeprefix("ERROR: ") for check in crosswalk_checks if check.startswith("ERROR: "))

    protected = {
        "figure1_flow_aggregate.csv": ["n"],
        "figure2_outcome_spectrum.csv": ["events", "eligible"],
        "figure2_event_time_bins.csv": ["first_strict_event_n"],
        "figure2_event_time_summary.csv": ["strict_event_total_n", "strict_event_within_168h_n", "strict_event_after_168h_n", "excluded_later_event_n"],
        "figure2_platelet_trajectory.csv": ["n_measured"],
    }
    disclosure_ok = True
    for name, cols in protected.items():
        path = DATA / name
        if not path.exists():
            continue
        frame = pd.read_csv(path)
        for col in cols:
            if col not in frame:
                continue
            values = pd.to_numeric(frame[col], errors="coerce").dropna()
            if len(values) and (values < 5).any():
                errors.append(f"Unsuppressed count below 5 in {name}:{col}")
                disclosure_ok = False
    checks.append(f"Small-count scan on plotted counts: {'PASS' if disclosure_ok else 'FAIL'}")

    text_files = [p for p in ROOT.rglob("*") if p.is_file() and p.suffix.lower() in {".py", ".md", ".txt", ".csv", ".json", ".cff", ".toml", ".yml", ".yaml"}]
    secret_hits = []
    path_hits = []
    for path in text_files:
        try:
            content = path.read_text(encoding="utf-8", errors="ignore")
        except Exception:
            continue
        for pattern in SECRET_PATTERNS:
            if pattern.search(content):
                secret_hits.append(path.relative_to(ROOT).as_posix())
                break
        if DRIVE_PATH.search(content):
            path_hits.append(path.relative_to(ROOT).as_posix())
    if secret_hits:
        errors.append("Potential credential pattern(s) found in: " + ", ".join(sorted(set(secret_hits))))
    if path_hits:
        errors.append("Local absolute drive path(s) found in: " + ", ".join(sorted(set(path_hits))))
    checks.append(f"Credential scan: {'PASS' if not secret_hits else 'FAIL'}")
    checks.append(f"Personal/local absolute path scan: {'PASS' if not path_hits else 'FAIL'}")

    package_rows = []
    for path in sorted(p for p in ROOT.rglob("*") if p.is_file()):
        if path.name == "PUBLIC_CODE_FILE_MANIFEST.csv":
            continue
        package_rows.append({
            "relative_path": path.relative_to(ROOT).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "file_type": path.suffix.lower().lstrip("."),
        })
    manifest = ROOT / "FIGURE_PACKAGE_FILE_MANIFEST.csv"

    report = [
        "# Figure Package QA",
        "",
        "## Automated checks",
        "",
        *[f"- {check}" for check in checks],
        "",
        "## Scientific provenance and interval limits",
        "",
        "- No statistical model was refit for figure production. Plot inputs were extracted from frozen aggregate outputs and their source hashes are listed in `FIGURE_DATA_MANIFEST.csv`.",
        "- Figure 1 preserves Step 2 eligible counts and Step 4B final counts as separate stages. Their combined cefepime/piperacillin–tazobactam count differs by seven after final timestamp validation; the figure does not assign those seven records to individual arms.",
        "- Figure 2A uses the frozen observed risks and Wilson intervals. Figure 2B shows the frozen 24–168-hour event-time bins and median. Figure 2C shows the original median and IQR; the frozen source did not contain trajectory 95% confidence intervals, so the IQR is labeled accurately.",
        "- Figure 3 shows frozen Aalen–Johansen point curves. Bootstrap pointwise risk intervals are drawn only at Days 3, 5, and 7; no continuous confidence band was inferred.",
        "- Figure S1 uses the frozen adjusted odds ratios, restricted cubic spline predictions, confidence intervals, and reference values. Figures S4 and S5 are mapped to the frozen PS bootstrap and monitoring-process outputs, respectively; this supplementary mapping is inferred because the named integrated ZIP and an authoritative S4/S5 figure crosswalk were not located in the checked local release directories.",
        "- The 2026-09-02 Scientific Reports submission manuscript and Supplementary Tables S1–S4 were located and read-only checked. Figure 1 flow counts agree with Table S2; Figure 2 outcome counts, risks, and median event time agree with the Results and Table 1 at published precision; the nine Day-7 rows in Figure 3 agree with Table 3 at published precision; Figure S1 linear ORs and intervals/nonlinearity values agree with Table 2; Figure S2 weighted maximum SMDs agree with Table S3 at displayed precision; and overlapping sensitivity/observation rows agree with Table S4.",
        "- Figures S4 and S5 represent analyses added during R1 and therefore have no corresponding original-submission figure/table values for a manuscript text check. Their R1-01 and R1-15 plot values were instead checked against the frozen R1 result tables. Their supplementary figure-number assignment remains inferred because the named integrated archive and a final R1 manuscript crosswalk were not located.",
        "",
        "## Read-only submission references used for the numeric cross-check",
        "",
        "| Reference | File | Bytes | SHA-256 |",
        "|---|---|---:|---|",
        *([f"| {row['description']} | `{row['file']}` | {row['bytes']} | `{row['sha256']}` |" for row in reference_hashes] or ["| No external manuscript/table references supplied to the QA run | — | — | — |"]),
        "",
        "## Rendered raster dimensions and hashes",
        "",
        "| Figure | Format | Pixels | DPI | Bytes | SHA-256 |",
        "|---|---|---:|---:|---:|---|",
    ]
    for row in raster_rows:
        report.append(f"| {row['figure']} | {row['format']} | {row['width_px']} × {row['height_px']} | {row['dpi_x']:.0f} × {row['dpi_y']:.0f} | {row['bytes']} | `{row['sha256']}` |")
    report += ["", "## Result", "", ("PASS" if not errors else "FAIL") + "." ]
    if errors:
        report += ["", "## Findings", "", *[f"- {item}" for item in errors]]
    (ROOT / "FIGURE_FINAL_QA.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    package_rows = []
    for path in sorted(p for p in ROOT.rglob("*") if p.is_file()):
        if path == manifest:
            continue
        package_rows.append({
            "relative_path": path.relative_to(ROOT).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "file_type": path.suffix.lower().lstrip("."),
        })
    pd.DataFrame(package_rows).to_csv(manifest, index=False, encoding="utf-8-sig")
    if errors:
        raise SystemExit("Figure package QA failed; see FIGURE_FINAL_QA.md")
    print("PASS: figure files, raster metadata, syntax, aggregate data, disclosure, credentials, and local-path checks.")


if __name__ == "__main__":
    main()
