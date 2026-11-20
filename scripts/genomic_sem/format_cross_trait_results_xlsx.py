#!/usr/bin/env python3
"""Write the formal supplementary-table XLSX for cross-trait GenomicSEM results."""

from __future__ import annotations

import argparse
import csv
import math
import os
from pathlib import Path
from typing import Dict, Iterable, List, Optional

from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter


NOTE = (
    "Note. Differences between genetic correlations estimated from direct genetic "
    "effects (DGEs) and population effects. Results are filtered to only include "
    "phenotype pairs where both phenotypes have direct effective N > 5000 in the "
    "v2 meta-analysis. P-values for differences between genetic correlations "
    "computed using DGEs and population effects were computed from a likelihood "
    "ratio test using GenomicSEM (Methods). Benjamini-Hochberg adjusted P-values "
    "are calculated based on this subset of phenotypes."
)

HEADERS = [
    "Phenotype 1",
    "Phenotype 2",
    "DGE-DGE corr.",
    "S.E.",
    "Pop-pop corr.",
    "S.E.",
    "p-value",
    "-log10(p)",
    "Adjusted p-value",
]

COLUMN_WIDTHS = {
    "A": 21.5,
    "B": 14.33203125,
    "C": 12.6640625,
    "D": 4.83203125,
    "E": 9.83203125,
    "F": 4.83203125,
    "G": 7.0,
    "H": 6.83203125,
    "I": 11.5,
}

PHENOTYPE_LABELS = {
    "adhd": "ADHD",
    "bmi": "BMI",
    "copd": "COPD",
    "ea": "EA",
    "hdl": "HDL",
    "nonhdl": "Non-HDL",
    "fev": "FEV1",
    "agemenarche": "Age-at-menarche",
    "bps": "BPS",
    "bpd": "BPD",
    "cognition": "Cognitive performance",
    "depsymp": "Depressive symptoms",
    "eversmoker": "Ever-smoker",
    "dpw": "Drinks-per-week",
    "hayfever": "Allergic rhinitis",
    "health": "Self-rated health",
    "hhincome": "Household income",
    "swb": "Subjective well-being",
    "nchildren": "Number of children",
    "nearsight": "Myopia",
    "aud": "Alcohol use disorder",
    "cpd": "Cigarettes per day",
    "aafb": "Age at first birth (women)",
    "morningperson": "Morning person",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="cross_trait_results_numeric.tsv")
    parser.add_argument("--output", required=True, type=Path, help="XLSX output path")
    parser.add_argument("--sheet-name", default="Supplementary Table 7", help="Worksheet title")
    return parser.parse_args()


def as_bool(value: object) -> bool:
    return str(value).strip().lower() in {"true", "t", "1", "yes", "y"}


def as_float(value: object) -> Optional[float]:
    if value is None:
        return None
    text = str(value).strip()
    if not text or text.upper() in {"NA", "NAN", "NULL"}:
        return None
    val = float(text)
    if math.isnan(val) or math.isinf(val):
        return None
    return val


def format_phenotype(value: str) -> str:
    if value in PHENOTYPE_LABELS:
        return PHENOTYPE_LABELS[value]
    return value.replace("_", " ").title()


def read_rows(path: Path) -> List[Dict[str, object]]:
    rows: List[Dict[str, object]] = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for raw in reader:
            if raw.get("status") != "success":
                continue
            if not as_bool(raw.get("included_in_p_adjustment")):
                continue
            row = {
                "pheno1": format_phenotype(raw["pheno1"]),
                "pheno2": format_phenotype(raw["pheno2"]),
                "direct_rg": as_float(raw.get("direct_rg")),
                "direct_rg_se": as_float(raw.get("direct_rg_se")),
                "pop_rg": as_float(raw.get("pop_rg")),
                "pop_rg_se": as_float(raw.get("pop_rg_se")),
                "p": as_float(raw.get("p")),
                "log_p": as_float(raw.get("log_p")),
                "p_adj": as_float(raw.get("p_adj")),
            }
            rows.append(row)
    rows.sort(key=lambda row: (math.inf if row["log_p"] is None else -float(row["log_p"])))
    return rows


def style_cells(ws, data_last_row: int) -> None:
    dotted = Side(style="dotted", color="808080")
    double = Side(style="double", color="808080")
    white_fill = PatternFill(fill_type="solid", fgColor="FFFFFF")
    note_font = Font(name="Times New Roman", size=9)
    header_font = Font(name="Times New Roman", size=9, italic=True)
    body_font = Font(name="Times New Roman", size=9)
    center = Alignment(horizontal="center", vertical="center")

    ws.row_dimensions[1].height = 47
    ws.row_dimensions[2].height = 17
    for row_idx in range(3, data_last_row + 1):
        ws.row_dimensions[row_idx].height = 17

    for col, width in COLUMN_WIDTHS.items():
        ws.column_dimensions[col].width = width

    for row in ws.iter_rows(min_row=1, max_row=data_last_row, min_col=1, max_col=9):
        for cell in row:
            cell.fill = white_fill
            cell.alignment = center
            cell.font = body_font

    for cell in ws[1]:
        cell.font = note_font
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = Border(top=dotted)

    for cell in ws[2]:
        cell.font = header_font
        cell.border = Border(bottom=double)

    for row_idx in range(3, data_last_row + 1):
        top = double if row_idx == 3 else dotted
        for col_idx in range(1, 10):
            ws.cell(row_idx, col_idx).border = Border(top=top, bottom=dotted)

    number_formats = {
        3: "0.000",
        4: "0.000",
        5: "0.000",
        6: "0.000",
        7: "0.00E+00",
        8: "0.000",
        9: "0.00E+00",
    }
    for col_idx, fmt in number_formats.items():
        for row_idx in range(3, data_last_row + 1):
            ws.cell(row_idx, col_idx).number_format = fmt


def write_workbook(rows: Iterable[Dict[str, object]], output: Path, sheet_name: str) -> None:
    wb = Workbook()
    ws = wb.active
    ws.title = sheet_name[:31]

    ws.merge_cells("A1:I1")
    ws["A1"] = NOTE
    for col_idx, header in enumerate(HEADERS, start=1):
        ws.cell(2, col_idx, header)

    for row_idx, row in enumerate(rows, start=3):
        values = [
            row["pheno1"],
            row["pheno2"],
            row["direct_rg"],
            row["direct_rg_se"],
            row["pop_rg"],
            row["pop_rg_se"],
            row["p"],
            row["log_p"],
            row["p_adj"],
        ]
        for col_idx, value in enumerate(values, start=1):
            ws.cell(row_idx, col_idx, value)

    data_last_row = max(ws.max_row, 3)
    style_cells(ws, data_last_row)
    ws.sheet_view.showGridLines = False

    output.parent.mkdir(parents=True, exist_ok=True)
    tmp_output = output.with_name(f".{output.name}.tmp")
    wb.save(tmp_output)
    os.replace(tmp_output, output)


def main() -> None:
    args = parse_args()
    rows = read_rows(args.input)
    write_workbook(rows, args.output, args.sheet_name)
    print(f"Wrote {args.output} with {len(rows)} formatted rows.")


if __name__ == "__main__":
    main()
