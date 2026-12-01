#!/usr/bin/env python3
"""
Reproducible metadata summary script for METADATA.xlsx / METADATA.csv.

Python 3.10+, standard library only (no pandas/openpyxl required).

Automatically generates summary tables directly from the published METADATA file:
  1. summary_overview.csv             - Cohort size, age descriptive statistics, missing-value totals
  2. summary_age_groups.csv           - 12-month, 6-month, and 1-month age distributions
  3. summary_diagnoses_full.csv       - Complete diagnosis frequency table (EN / ZH / ICD)
  4. summary_diagnoses_grouped.csv    - Diagnosis summary with explicit "Others" pooling rule
  5. summary_acquisition_params.csv   - CT scanner, kVp, slice thickness, kernel, protocol, pixel spacing
  6. summary_localization_methods.csv - Thalamic target localization method distribution
  7. summary_missing_values.csv       - Per-column missing-value count under explicit missing-value rules
  8. metadata_summary_report.md       - Consolidated Markdown summary report

Usage:
  python3 summarize_metadata.py /path/to/METADATA.xlsx --out ./metadata_summary
  python3 summarize_metadata.py /path/to/METADATA.xlsx --out ./metadata_summary --others-threshold 10
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
import math
from pathlib import Path
import re
import statistics
import xml.etree.ElementTree as ET
import zipfile


NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
MISSING_TOKENS = {"", "na", "n/a", "nan", "null", "none", "-", "--", "未记录", "无", "unknown"}


def read_xlsx_sheet(path: Path, sheet_name: str | None = None) -> tuple[list[str], list[dict]]:
    """Read cached cell values from an XLSX workbook using only Python stdlib."""
    with zipfile.ZipFile(path) as zf:
        shared_strings: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            shared_strings = ["".join(si.itertext()) for si in root.findall("m:si", NS)]

        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rel_map = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        wb = ET.fromstring(zf.read("xl/workbook.xml"))

        sheets = list(wb.find("m:sheets", NS))
        if not sheets:
            raise ValueError(f"{path.name} does not contain any worksheets.")

        chosen = None
        if sheet_name:
            for sh in sheets:
                if sh.attrib["name"] == sheet_name:
                    chosen = sh
                    break
            if chosen is None:
                avail = [sh.attrib["name"] for sh in sheets]
                raise ValueError(f"Worksheet '{sheet_name}' not found. Available: {avail}")
        else:
            chosen = sheets[0]

        rel_id = chosen.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
        target = rel_map[rel_id]
        target = target.lstrip("/") if target.startswith("/") else "xl/" + target

        rows: list[list] = []
        ws_root = ET.fromstring(zf.read(target))
        for row_el in ws_root.findall(".//m:sheetData/m:row", NS):
            row_cells: dict[int, object] = {}
            for cell in row_el:
                col_letters = re.match(r"[A-Z]+", cell.attrib["r"]).group(0)
                col_idx = 0
                for ch in col_letters:
                    col_idx = col_idx * 26 + (ord(ch) - 64)
                val_el = cell.find("m:v", NS)
                val: object = val_el.text if val_el is not None else None
                cell_type = cell.attrib.get("t")
                if cell_type == "s" and val is not None:
                    val = shared_strings[int(val)]
                elif cell_type == "inlineStr":
                    val = "".join(cell.find("m:is", NS).itertext())
                elif val is not None and cell_type not in ("str", "e"):
                    fval = float(val)
                    val = int(fval) if fval.is_integer() else fval
                if cell.find("m:f", NS) is not None and val is None:
                    raise ValueError(
                        f"{path.name}: formula cell {cell.attrib['r']} has no cached value; "
                        "re-save the workbook in Excel."
                    )
                row_cells[col_idx - 1] = val
            if row_cells:
                max_col = max(row_cells)
                rows.append([row_cells.get(i) for i in range(max_col + 1)])

    if not rows:
        raise ValueError(f"{path.name} worksheet is empty.")

    headers = [str(h) if h is not None else "" for h in rows[0]]
    records: list[dict] = []
    for raw in rows[1:]:
        if not any(v is not None and str(v).strip() != "" for v in raw):
            continue
        padded = raw + [None] * (len(headers) - len(raw))
        records.append(dict(zip(headers, padded)))
    return headers, records


def read_csv_table(path: Path) -> tuple[list[str], list[dict]]:
    """Read UTF-8 (with or without BOM) CSV metadata file."""
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames:
            raise ValueError(f"{path.name} has no header row.")
        headers = list(reader.fieldnames)
        records = [dict(row) for row in reader if any(str(v or "").strip() for v in row.values())]
    return headers, records


def load_metadata(path: Path, sheet_name: str | None = None) -> tuple[list[str], list[dict]]:
    suffix = path.suffix.lower()
    if suffix == ".xlsx":
        return read_xlsx_sheet(path, sheet_name)
    if suffix == ".csv":
        return read_csv_table(path)
    raise ValueError(f"Unsupported file type: {path.suffix}. Expected .xlsx or .csv.")


def is_missing(value: object) -> bool:
    """Return True if value is blank or matches an explicit missing-value token."""
    if value is None:
        return True
    text = str(value).strip()
    return text == "" or text.lower() in MISSING_TOKENS


def percentile_linear(sorted_vals: list[float], q: float) -> float:
    """Linear-interpolated percentile (type 7, matching R/NumPy/Excel PERCENTILE.INC)."""
    n = len(sorted_vals)
    if n == 0:
        return float("nan")
    if n == 1:
        return sorted_vals[0]
    pos = (n - 1) * q
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return sorted_vals[lo]
    return sorted_vals[lo] + (pos - lo) * (sorted_vals[hi] - sorted_vals[lo])


def parse_pixel_spacing(value: object) -> tuple[float | None, float | None, bool]:
    text = str(value or "").strip()
    parts = re.split(r"[\\xX,;/ ]+", text)
    if len(parts) != 2:
        return None, None, False
    try:
        r, c = float(parts[0]), float(parts[1])
        return r, c, (math.isfinite(r) and math.isfinite(c) and r > 0 and c > 0)
    except ValueError:
        return None, None, False


def write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def run_summary(
    input_path: Path,
    out_dir: Path,
    sheet_name: str | None = None,
    others_threshold: int = 10,
) -> dict:
    headers, records = load_metadata(input_path, sheet_name)
    n_total = len(records)
    if n_total == 0:
        raise ValueError("No data rows found in metadata file.")

    required = [
        "CASE_ID",
        "Age (months)",
        "Clinical Groups",
        "Clinical Diagnosis Code",
        "Thalamic target localization method",
        "Manufacturer",
        "ManufacturerModelName",
        "KVP",
        "TubeCurrent_mA",
        "Exposure_mAs",
        "SliceThickness_mm",
        "PixelSpacing_mm",
        "ConvolutionKernel",
        "ExposureTime_ms",
        "SpacingBetweenSlices_mm",
        "ProtocolName",
    ]
    missing_cols = [c for c in required if c not in headers]
    if missing_cols:
        raise ValueError(f"Missing required columns: {missing_cols}")

    has_zh_col = "临床组" in headers

    # ------------------------------------------------------------------
    # 1. Missing-value summary (explicit blank & sentinel token check)
    # ------------------------------------------------------------------
    missing_rows: list[dict] = []
    total_missing_cells = 0
    for col in headers:
        miss_cnt = sum(is_missing(r.get(col)) for r in records)
        total_missing_cells += miss_cnt
        missing_rows.append(
            {
                "Column": col,
                "Non_Missing": n_total - miss_cnt,
                "Missing": miss_cnt,
                "Missing_Percent": f"{100.0 * miss_cnt / n_total:.2f}",
            }
        )

    # ------------------------------------------------------------------
    # 2. Age distribution summary
    # ------------------------------------------------------------------
    ages = [float(r["Age (months)"]) for r in records if not is_missing(r.get("Age (months)"))]
    ages_sorted = sorted(ages)
    age_mean = statistics.mean(ages)
    age_sd = statistics.stdev(ages) if len(ages) > 1 else 0.0
    age_med = percentile_linear(ages_sorted, 0.5)
    age_q1 = percentile_linear(ages_sorted, 0.25)
    age_q3 = percentile_linear(ages_sorted, 0.75)

    age_rows: list[dict] = []
    strata_12 = [
        ("0–<12 months", lambda a: a < 12.0),
        ("12–<24 months", lambda a: 12.0 <= a < 24.0),
        ("24–36 months", lambda a: 24.0 <= a <= 36.0),
    ]
    for label, pred in strata_12:
        cnt = sum(pred(a) for a in ages)
        age_rows.append(
            {
                "Grouping": "12-month_half_open",
                "Bin": label,
                "Count": cnt,
                "Percent": f"{100.0 * cnt / len(ages):.2f}",
            }
        )

    for start in range(0, 36, 6):
        end = start + 6
        if end < 36:
            cnt = sum(start <= a < end for a in ages)
            label = f"{start}–<{end} months"
        else:
            cnt = sum(start <= a <= end for a in ages)
            label = f"{start}–{end} months"
        age_rows.append(
            {
                "Grouping": "6-month_half_open",
                "Bin": label,
                "Count": cnt,
                "Percent": f"{100.0 * cnt / len(ages):.2f}",
            }
        )

    for m in range(1, 37):
        cnt = sum((m - 1) < a <= m for a in ages)
        age_rows.append(
            {
                "Grouping": "1-month_ceil_(m-1,m]",
                "Bin": f"Month {m}",
                "Count": cnt,
                "Percent": f"{100.0 * cnt / len(ages):.2f}",
            }
        )

    # ------------------------------------------------------------------
    # 3. Diagnosis summary (Full + explicit "Others" pooling rule)
    # ------------------------------------------------------------------
    en_to_zh: dict[str, set[str]] = defaultdict(set)
    en_to_code: dict[str, set[str]] = defaultdict(set)
    for r in records:
        en = str(r["Clinical Groups"]).strip()
        en_to_code[en].add(str(r["Clinical Diagnosis Code"]).strip())
        if has_zh_col:
            en_to_zh[en].add(str(r["临床组"]).strip())

    diag_en_cnt = Counter(str(r["Clinical Groups"]).strip() for r in records)
    diag_full_rows: list[dict] = []
    for en, cnt in sorted(diag_en_cnt.items(), key=lambda x: (-x[1], x[0])):
        zh_list = sorted(en_to_zh[en]) if has_zh_col else []
        code_list = sorted(en_to_code[en])
        diag_full_rows.append(
            {
                "Clinical_Groups_EN": en,
                "Clinical_Group_ZH": "; ".join(zh_list),
                "ICD_Code": "; ".join(code_list),
                "Count": cnt,
                "Percent": f"{100.0 * cnt / n_total:.2f}",
                "Pooled_Into_Others": "Yes" if cnt < others_threshold else "No",
            }
        )

    major_diags = [row for row in diag_full_rows if row["Pooled_Into_Others"] == "No"]
    minor_diags = [row for row in diag_full_rows if row["Pooled_Into_Others"] == "Yes"]
    others_count = sum(row["Count"] for row in minor_diags)

    diag_grouped_rows: list[dict] = []
    for row in major_diags:
        diag_grouped_rows.append(
            {
                "Display_Group": row["Clinical_Groups_EN"],
                "Clinical_Group_ZH": row["Clinical_Group_ZH"],
                "ICD_Code": row["ICD_Code"],
                "Subcategory_Count_EN": 1,
                "Count": row["Count"],
                "Percent": row["Percent"],
                "Rule": f"Individual category (n >= {others_threshold})",
            }
        )
    if minor_diags:
        diag_grouped_rows.append(
            {
                "Display_Group": "Others",
                "Clinical_Group_ZH": "其他",
                "ICD_Code": f"{sum(len(en_to_code[r['Clinical_Groups_EN']]) for r in minor_diags)} distinct codes",
                "Subcategory_Count_EN": len(minor_diags),
                "Count": others_count,
                "Percent": f"{100.0 * others_count / n_total:.2f}",
                "Rule": f"Pooled categories with n < {others_threshold} ({len(minor_diags)} EN categories)",
            }
        )

    # ------------------------------------------------------------------
    # 4. Acquisition parameters summary
    # ------------------------------------------------------------------
    acq_rows: list[dict] = []
    categorical_acq = [
        ("Scanner (Manufacturer / Model)", lambda r: f"{r['Manufacturer']} / {r['ManufacturerModelName']}"),
        ("Manufacturer", lambda r: str(r["Manufacturer"]).strip()),
        ("ManufacturerModelName", lambda r: str(r["ManufacturerModelName"]).strip()),
        ("KVP (kVp)", lambda r: str(r["KVP"]).strip()),
        ("SliceThickness_mm", lambda r: str(r["SliceThickness_mm"]).strip()),
        ("SpacingBetweenSlices_mm", lambda r: str(r["SpacingBetweenSlices_mm"]).strip()),
        ("ConvolutionKernel", lambda r: str(r["ConvolutionKernel"]).strip()),
        ("ProtocolName", lambda r: str(r["ProtocolName"]).strip()),
        (
            "Scanner + KVP + Slice + Kernel",
            lambda r: (
                f"{r['Manufacturer']} {r['ManufacturerModelName']} | "
                f"{r['KVP']} kVp | slice {r['SliceThickness_mm']} mm | {r['ConvolutionKernel']}"
            ),
        ),
    ]
    for param_name, extractor in categorical_acq:
        cnts = Counter(extractor(r) for r in records)
        for val, cnt in sorted(cnts.items(), key=lambda x: (-x[1], x[0])):
            acq_rows.append(
                {
                    "Parameter": param_name,
                    "Value_or_Stat": val,
                    "Count": cnt,
                    "Percent": f"{100.0 * cnt / n_total:.2f}",
                }
            )

    ps_row_vals = []
    for r in records:
        rv, _, ok = parse_pixel_spacing(r["PixelSpacing_mm"])
        if ok and rv is not None:
            ps_row_vals.append(rv)

    continuous_acq = [
        ("TubeCurrent_mA", [float(r["TubeCurrent_mA"]) for r in records if not is_missing(r.get("TubeCurrent_mA"))]),
        ("Exposure_mAs", [float(r["Exposure_mAs"]) for r in records if not is_missing(r.get("Exposure_mAs"))]),
        ("ExposureTime_ms", [float(r["ExposureTime_ms"]) for r in records if not is_missing(r.get("ExposureTime_ms"))]),
        ("PixelSpacing_mm (in-plane)", ps_row_vals),
    ]
    for param_name, vals in continuous_acq:
        svals = sorted(vals)
        stat_str = (
            f"n={len(vals)}; min={min(vals):.6g}; Q1={percentile_linear(svals, 0.25):.6g}; "
            f"median={percentile_linear(svals, 0.5):.6g}; Q3={percentile_linear(svals, 0.75):.6g}; "
            f"max={max(vals):.6g}; mean={statistics.mean(vals):.6g}; "
            f"SD={(statistics.stdev(vals) if len(vals) > 1 else 0.0):.6g}"
        )
        acq_rows.append(
            {
                "Parameter": param_name,
                "Value_or_Stat": stat_str,
                "Count": len(vals),
                "Percent": f"{100.0 * len(vals) / n_total:.2f}",
            }
        )

    # ------------------------------------------------------------------
    # 5. Thalamic target localization method summary
    # ------------------------------------------------------------------
    loc_cnt = Counter(str(r["Thalamic target localization method"]).strip() for r in records)
    loc_rows: list[dict] = []
    for method, cnt in sorted(loc_cnt.items(), key=lambda x: (-x[1], x[0])):
        loc_rows.append(
            {
                "Localization_Method": method,
                "Count": cnt,
                "Percent": f"{100.0 * cnt / n_total:.2f}",
            }
        )

    # ------------------------------------------------------------------
    # 6. Overview table
    # ------------------------------------------------------------------
    n_unique_zh = len({str(r["临床组"]).strip() for r in records}) if has_zh_col else 0
    n_unique_en = len(diag_en_cnt)
    n_unique_code = len({str(r["Clinical Diagnosis Code"]).strip() for r in records})

    overview_rows = [
        {"Metric": "Source file", "Value": str(input_path)},
        {"Metric": "Total cases (N)", "Value": str(n_total)},
        {"Metric": "Total columns", "Value": str(len(headers))},
        {"Metric": "Missing cells across all columns", "Value": str(total_missing_cells)},
        {"Metric": "Age min–max (months)", "Value": f"{min(ages):.1f}–{max(ages):.1f}"},
        {"Metric": "Age mean ± SD (months)", "Value": f"{age_mean:.2f} ± {age_sd:.2f}"},
        {"Metric": "Age median [Q1, Q3] (months)", "Value": f"{age_med:.2f} [{age_q1:.2f}, {age_q3:.2f}]"},
        {"Metric": "Distinct Clinical Groups (EN)", "Value": str(n_unique_en)},
        {"Metric": "Distinct Clinical Groups (ZH)", "Value": str(n_unique_zh) if has_zh_col else "N/A"},
        {"Metric": "Distinct Clinical Diagnosis Codes", "Value": str(n_unique_code)},
        {
            "Metric": f"Major diagnosis categories (n >= {others_threshold})",
            "Value": f"{len(major_diags)} categories ({sum(r['Count'] for r in major_diags)} cases)",
        },
        {
            "Metric": f"Pooled 'Others' diagnosis categories (n < {others_threshold})",
            "Value": f"{len(minor_diags)} EN categories ({others_count} cases, {100.0 * others_count / n_total:.2f}%)",
        },
    ]

    # ------------------------------------------------------------------
    # Write CSV outputs & Markdown report
    # ------------------------------------------------------------------
    out_dir.mkdir(parents=True, exist_ok=True)
    write_csv(out_dir / "summary_overview.csv", overview_rows, ["Metric", "Value"])
    write_csv(out_dir / "summary_age_groups.csv", age_rows, ["Grouping", "Bin", "Count", "Percent"])
    write_csv(
        out_dir / "summary_diagnoses_full.csv",
        diag_full_rows,
        ["Clinical_Groups_EN", "Clinical_Group_ZH", "ICD_Code", "Count", "Percent", "Pooled_Into_Others"],
    )
    write_csv(
        out_dir / "summary_diagnoses_grouped.csv",
        diag_grouped_rows,
        ["Display_Group", "Clinical_Group_ZH", "ICD_Code", "Subcategory_Count_EN", "Count", "Percent", "Rule"],
    )
    write_csv(
        out_dir / "summary_acquisition_params.csv",
        acq_rows,
        ["Parameter", "Value_or_Stat", "Count", "Percent"],
    )
    write_csv(
        out_dir / "summary_localization_methods.csv",
        loc_rows,
        ["Localization_Method", "Count", "Percent"],
    )
    write_csv(
        out_dir / "summary_missing_values.csv",
        missing_rows,
        ["Column", "Non_Missing", "Missing", "Missing_Percent"],
    )

    md_lines = [
        "# METADATA Automated Summary Report",
        "",
        f"- **Source**: `{input_path.name}` (N = {n_total} cases, {len(headers)} columns)",
        f"- **Others pooling rule**: English `Clinical Groups` categories with `n < {others_threshold}` are pooled into `Others`.",
        "- **Missing-value encoding rule**: Blank cells and sentinel strings (`NA`, `N/A`, `NaN`, `null`, `None`, `-`, `--`, `未记录`, `无`, `unknown`) are counted as missing.",
        "",
        "## 1. Age Distribution",
        f"- Range: **{min(ages):.1f}–{max(ages):.1f} months** | Mean ± SD: **{age_mean:.2f} ± {age_sd:.2f} months** | Median [IQR]: **{age_med:.2f} [{age_q1:.2f}, {age_q3:.2f}] months**",
        "",
        "| Grouping | Bin | Count | Percent (%) |",
        "| --- | --- | ---: | ---: |",
    ]
    for r in age_rows:
        if r["Grouping"] in ("12-month_half_open", "6-month_half_open"):
            md_lines.append(f"| {r['Grouping']} | {r['Bin']} | {r['Count']} | {r['Percent']} |")

    md_lines += [
        "",
        f"## 2. Clinical Diagnosis Distribution (`Others` rule: n < {others_threshold})",
        f"- Total distinct entries: **{n_unique_en}** English `Clinical Groups`, **{n_unique_zh}** Chinese `临床组`, **{n_unique_code}** `Clinical Diagnosis Code`.",
        "",
        "| Display Group | Chinese | Code | Subcategories (EN) | Count | Percent (%) |",
        "| --- | --- | --- | ---: | ---: | ---: |",
    ]
    for r in diag_grouped_rows:
        md_lines.append(
            f"| {r['Display_Group']} | {r['Clinical_Group_ZH']} | {r['ICD_Code']} | "
            f"{r['Subcategory_Count_EN']} | {r['Count']} | {r['Percent']} |"
        )

    md_lines += [
        "",
        "## 3. Thalamic Target Localization Method",
        "",
        "| Method | Count | Percent (%) |",
        "| --- | ---: | ---: |",
    ]
    for r in loc_rows:
        md_lines.append(f"| {r['Localization_Method']} | {r['Count']} | {r['Percent']} |")

    md_lines += [
        "",
        "## 4. CT Acquisition Parameters",
        "",
        "| Parameter | Value / Statistic | Count | Percent (%) |",
        "| --- | --- | ---: | ---: |",
    ]
    for r in acq_rows:
        if r["Parameter"] != "Scanner + KVP + Slice + Kernel":
            md_lines.append(f"| {r['Parameter']} | {r['Value_or_Stat']} | {r['Count']} | {r['Percent']} |")

    md_lines += [
        "",
        "## 5. Missing-Value Summary",
        f"- Total missing cells across all {len(headers)} columns: **{total_missing_cells}**.",
        "",
        "| Column | Non-Missing | Missing | Missing (%) |",
        "| --- | ---: | ---: | ---: |",
    ]
    for r in missing_rows:
        md_lines.append(f"| {r['Column']} | {r['Non_Missing']} | {r['Missing']} | {r['Missing_Percent']} |")

    (out_dir / "metadata_summary_report.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {
        "n_total": n_total,
        "missing_cells": total_missing_cells,
        "out_dir": str(out_dir),
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate reproducible cohort, diagnosis, acquisition, localization, and missing-value summaries from METADATA.xlsx/csv."
    )
    parser.add_argument("metadata", type=Path, help="Path to METADATA.xlsx or METADATA.csv")
    parser.add_argument("--sheet", default=None, help="Worksheet name for .xlsx (defaults to first sheet)")
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("metadata_summary"),
        help="Output directory for summary CSVs and Markdown report (default: ./metadata_summary)",
    )
    parser.add_argument(
        "--others-threshold",
        type=int,
        default=10,
        help="Pool Clinical Groups categories with count < threshold into 'Others' (default: 10)",
    )
    args = parser.parse_args()
    result = run_summary(
        input_path=args.metadata,
        out_dir=args.out,
        sheet_name=args.sheet,
        others_threshold=args.others_threshold,
    )
    print(
        f"Done. Summarized {result['n_total']} cases (missing cells: {result['missing_cells']}). "
        f"Outputs saved to: {result['out_dir']}"
    )


if __name__ == "__main__":
    main()
