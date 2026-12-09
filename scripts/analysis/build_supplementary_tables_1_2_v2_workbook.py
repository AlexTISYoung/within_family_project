#!/usr/bin/env python3
"""Build a review workbook containing updated v2 Supplementary Tables 1 and 2."""

from __future__ import annotations

import argparse
import csv
from copy import copy
from datetime import date
from pathlib import Path
from typing import Dict, Iterable, Optional, Tuple

from extract_supplementary_table2_v2_stats import BINARY_PHENOTYPES, BINARY_N_METHOD

from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


PHENOTYPE_NAMES = {
    "height": "Height",
    "bmi": "BMI",
    "ea": "EA",
    "adhd": "ADHD",
    "nonhdl": "Non-HDL cholesterol",
    "nchildren": "Number of children",
    "hdl": "HDL cholesterol",
    "aafb": "Age at first birth (women)",
    "health": "Self-rated health",
    "bps": "Blood pressure (systolic)",
    "bpd": "Blood pressure (diastolic)",
    "neuroticism": "Neuroticism",
    "depsymp": "Depressive symptoms",
    "swb": "Subjective well-being",
    "migraine": "Migraine",
    "dpw": "Drinks per week",
    "hayfever": "Allergic rhinitis",
    "agemenarche": "Age-at-menarche",
    "fev": "FEV1",
    "cpd": "Cigarettes per day",
    "eversmoker": "Ever-smoker",
    "morningperson": "Morning person",
    "hhincome": "Household income",
    "cognition": "Cognitive performance",
    "depression": "Depression",
    "hypertension": "Hypertension",
    "asthma": "Asthma",
    "eczema": "Eczema",
    "nearsight": "Myopia",
    "income": "Individual income",
    "extraversion": "Extraversion",
    "aud": "Alcohol use disorder",
    "copd": "COPD",
    "cannabis": "Cannabis",
}

PHENOTYPE_ORDER = {name: i for i, name in enumerate(PHENOTYPE_NAMES)}

COHORT_NAMES = {
    "R12": "FinnGen R12",
    "R10": "FinnGen R10 (SNPs not in R12)",
    "eb": "Estonian Biobank",
    "ukb": "UK Biobank",
    "geisinger": "Geisinger",
    "ll": "Lifelines",
    "lifelines": "Lifelines",
    "mcs": "Millennium Cohort Study (MCS)",
    "gs": "Generation Scotland",
    "qimr": "QIMR Berghofer Medical Research Institute (QIMR)",
    "ft": "Finnish Twin Cohort",
    "botnia": "Botnia Family Study",
    "dt": "Netherlands Twin Register",
    "dutchtwin": "Netherlands Twin Register",
    "fhs": "Framingham Heart Study",
    "str": "Swedish Twin Registry",
    "mt": "Minnesota Twins",
    "ipsych": "iPSYCH",
    "hunt": "Trøndelag Health Study (HUNT)",
    "moba": "Norwegian Mother, Father and Child Cohort Study (MoBa)",
}

EXCLUDED_INPUT_KEYS = {"hunt", "moba"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-workbook", type=Path, required=True)
    parser.add_argument("--cohort-stats", type=Path, required=True)
    parser.add_argument("--reference-rg", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


def read_tsv(path: Path) -> list[Dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def clean_float(value: object) -> Optional[float]:
    if value is None or str(value).strip().lower() in {"", "na", "nan", "none"}:
        return None
    try:
        return float(str(value).strip())
    except ValueError:
        return None


def clean_int(value: object) -> Optional[int]:
    parsed = clean_float(value)
    return None if parsed is None else int(round(parsed))


def key(row: Dict[str, str]) -> Tuple[str, str, str]:
    return row["phenotype"], row["input_key"], row["source_file"]


def copy_row_style(ws, source_row: int, target_row: int, max_col: int) -> None:
    for col in range(1, max_col + 1):
        source = ws.cell(source_row, col)
        target = ws.cell(target_row, col)
        target._style = copy(source._style)
        if source.has_style:
            target.number_format = source.number_format
        target.alignment = copy(source.alignment)
    ws.row_dimensions[target_row].height = ws.row_dimensions[source_row].height


def original_table1_metadata(ws) -> Tuple[Dict[str, list[object]], Dict[str, object]]:
    metadata = {}
    old_n = {}
    for row in range(3, ws.max_row):
        cohort = ws.cell(row, 1).value
        if not cohort:
            continue
        metadata[str(cohort)] = [ws.cell(row, col).value for col in range(2, 7)]
        old_n[str(cohort)] = ws.cell(row, 7).value
    return metadata, old_n


def metadata_for(display: str, metadata: Dict[str, list[object]]) -> list[object]:
    if display in metadata:
        return metadata[display]
    if display.startswith("FinnGen"):
        return metadata["Finngen"]
    aliases = {
        "Millennium Cohort Study (MCS)": "Millenium Cohort Study (MCS)",
    }
    return metadata[aliases.get(display, display)]


def table1_effective_n(
    display: str,
    stats_by_pheno_input: Dict[Tuple[str, str], Dict[str, str]],
    old_n: Dict[str, object],
) -> object:
    display_inputs = {
        "FinnGen R12": ("height", "R12"),
        "FinnGen R10 (SNPs not in R12)": ("height", "R10"),
        "Estonian Biobank": ("height", "eb"),
        "UK Biobank": ("height", "ukb"),
        "Geisinger": ("height", "geisinger"),
        "Lifelines": ("height", "ll"),
        "Millennium Cohort Study (MCS)": ("height", "mcs"),
        "Generation Scotland": ("height", "gs"),
        "QIMR Berghofer Medical Research Institute (QIMR)": ("height", "qimr"),
        "Netherlands Twin Register": ("height", "dt"),
        "Framingham Heart Study": ("height", "fhs"),
        "Swedish Twin Registry": ("height", "str"),
        "Minnesota Twins": ("height", "mt"),
        "iPSYCH": ("ea", "ipsych"),
    }
    if display in display_inputs:
        row = stats_by_pheno_input.get(display_inputs[display])
        if row:
            value = clean_int(row["median_effective_n_direct_hm3"])
            if value is not None:
                return f"{value}*" if display == "iPSYCH" else value

    fallback_aliases = {
        "Finnish Twin Cohort": "Finnish Twin Cohort",
        "Botnia Family Study": "Botnia Family Study",
    }
    return old_n.get(fallback_aliases.get(display, display))


def build_table1(ws, stats: list[Dict[str, str]]) -> None:
    """Preserve the submitted cohort metadata and update only effective N.

    Cohort ancestry, PC count and estimator metadata are not derivable from the
    aggregate stats. CKB remains in Table 1 although Table 2 contains EUR inputs.
    """
    expected = ["Cohort", "Ancestry", "Principal Components", "Parents Genotyped",
                "Phased Imputation", "Unified Estimator", "Median Effective N for Height DGEs"]
    if [ws.cell(1,col).value for col in range(1,8)] != expected:
        raise ValueError("Expected submitted seven-column Supplementary Table 1 layout")
    metadata, old_n = original_table1_metadata(ws)
    included = [row for row in stats if row["input_key"].lower() not in EXCLUDED_INPUT_KEYS]
    stats_by_pheno_input = {(row["phenotype"],row["input_key"]):row for row in included}
    missing = {COHORT_NAMES[row["input_key"]] for row in included} - set(metadata)
    if missing:
        raise ValueError("Cohort metadata absent from submitted Table 1: " + ", ".join(sorted(missing)))
    for row in range(3,ws.max_row):
        display = ws.cell(row,1).value
        if display in metadata:
            ws.cell(row,7).value = table1_effective_n(display,stats_by_pheno_input,old_n)
    ws.freeze_panes = "A3"
    ws.auto_filter.ref = f"A2:G{ws.max_row-1}"
    ws.print_area = f"A1:G{ws.max_row}"


def build_table2(
    ws,
    stats: list[Dict[str, str]],
    rg_by_key: Dict[Tuple[str, str, str], Dict[str, str]],
) -> list[Dict[str, object]]:
    data_styles = [copy(ws.cell(3, col)._style) for col in range(1, 9)]
    ws.delete_rows(3, ws.max_row - 2)
    included = [row for row in stats if row["input_key"].lower() not in EXCLUDED_INPUT_KEYS]
    audit_rows = []

    cohort_order = {
        "FinnGen R12": 0,
        "FinnGen R10 (SNPs not in R12)": 1,
    }
    included.sort(
        key=lambda row: (
            cohort_order.get(COHORT_NAMES[row["input_key"]], 10),
            COHORT_NAMES[row["input_key"]],
            PHENOTYPE_ORDER[row["phenotype"]],
        )
    )

    for row_index, row in enumerate(included, start=3):
        rg = rg_by_key.get(key(row), {})
        # The submitted table retains binary effective-N precision; continuous
        # medians are reported as integer sample sizes.
        effective_n = clean_float if row["phenotype"] in BINARY_PHENOTYPES else clean_int
        values = [
            COHORT_NAMES[row["input_key"]],
            PHENOTYPE_NAMES[row["phenotype"]],
            effective_n(row["median_effective_n_direct_hm3"]),
            effective_n(row["median_effective_n_population_hm3"]),
            clean_int(row["n_snps_pre_qc"]),
            clean_int(
                row.get("n_source_rows")
                if row["input_key"] == "R10"
                else row["n_snps_post_qc"]
            ),
            clean_float(rg.get("reference_rg")),
            clean_float(rg.get("reference_rg_se")),
        ]
        for col, value in enumerate(values, start=1):
            cell = ws.cell(row_index, col, value)
            cell._style = copy(data_styles[col - 1])
            if col in {3, 4, 5, 6}:
                cell.number_format = "#,##0"
            elif col in {7, 8}:
                cell.number_format = "0.0000"
        ws.row_dimensions[row_index].height = 17
        audit_rows.append({**row, **{f"rg_{k}": v for k, v in rg.items()}})

    final_row = 2 + len(included)
    ws.auto_filter.ref = f"A2:H{final_row}"
    ws.freeze_panes = "A3"
    ws.sheet_view.showGridLines = False
    ws.print_title_rows = "1:2"
    ws.print_area = f"A1:H{final_row}"
    ws.page_setup.orientation = "landscape"
    ws.page_setup.fitToWidth = 1
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    return audit_rows


def set_widths(ws, widths: Iterable[float]) -> None:
    for index, width in enumerate(widths, start=1):
        ws.column_dimensions[get_column_letter(index)].width = width


def build_review_notes(wb, stats: list[Dict[str, str]], rg: list[Dict[str, str]]) -> None:
    ws = wb.create_sheet("Review notes")
    ws.sheet_view.showGridLines = False
    ws["A1"] = "Supplementary Tables 1 and 2 v2 update"
    ws["A1"].font = Font(bold=True, size=14, color="FFFFFF")
    ws["A1"].fill = PatternFill("solid", fgColor="1F4E78")
    ws.merge_cells("A1:B1")
    notes = [
        ("Generated", date.today().isoformat()),
        ("Source workbook", "Submitted November 20 2026 supplementary tables (source not modified)"),
        ("Input records", "Aggregate cohort-by-phenotype measurements for the 34 submitted European-ancestry phenotypes"),
        ("FinnGen", "R12 and R10 are separate rows; the R10 input contains only SNPs whose cptid is absent from R12."),
        ("Effective N", "HapMap3 median effective N. Binary phenotypes follow the v2 meta-analysis: N = 2/[f(1-f)SE^2] on the analysis scale; continuous traits retain N = 1/[2f(1-f)SE^2]."),
        ("Binary N precision", "Saved cohort medians were multiplied by four, retaining original per-SNP rounding precision. A fresh SNP-level calculation may differ by up to 2." if any(r.get("effective_n_method") == "v2_binary_scaled_saved_median" for r in stats) else "Binary effective N was recalculated from SNP-level standard errors before rounding."),
        ("SNP counts", "Pre/post-QC counts come from clean.rep, except FinnGen R10 post-QC counts use the actual manifest file rows after removal of R12-overlapping SNPs."),
        ("Reference correlation", "LDSC genetic correlation between cohort population effects and the phenotype reference GWAS."),
        ("LD scores", "European LD scores for all cohort/reference correlations, matching the logs used for the source table."),
        ("Table 2 scope", "The 204 submitted cohort-by-phenotype rows. Any excluded legacy input rows supplied to this builder appear only in Source audit."),
        ("Source identifiers", "The public aggregate inputs use opaque row identifiers in source_file; these are not paths to cohort GWAS files."),
        ("Blank correlations", "A blank indicates LDSC did not return a usable estimate; see Source audit for status and logs."),
        ("Rows", f"{len(stats)} aggregate input records audited; {sum(r['input_key'].lower() not in EXCLUDED_INPUT_KEYS for r in stats)} rows shown in Table 2."),
        ("Reference results", f"{sum(clean_float(r.get('reference_rg')) is not None for r in rg)} usable estimates across input records."),
    ]
    for row_index, (label, value) in enumerate(notes, start=3):
        ws.cell(row_index, 1, label).font = Font(bold=True)
        ws.cell(row_index, 2, value).alignment = Alignment(wrap_text=True, vertical="top")
    set_widths(ws, [24, 110])
    for row_index in range(3, 3 + len(notes)):
        ws.row_dimensions[row_index].height = 31
    ws.freeze_panes = "A3"


def build_source_audit(
    wb,
    stats: list[Dict[str, str]],
    rg_by_key: Dict[Tuple[str, str, str], Dict[str, str]],
) -> None:
    ws = wb.create_sheet("Source audit")
    ws.sheet_view.showGridLines = False
    headers = [
        "Included in Table 2",
        "Phenotype",
        "Input key",
        "Cohort",
        "Source file",
        "Median effective N direct (HM3)",
        "Median effective N population (HM3)",
        "HM3 rows",
        "Manifest source rows",
        "SNPs pre-QC",
        "SNPs post-QC",
        "Reference rg",
        "Reference rg SE",
        "rg source",
        "LD-score directory",
        "rg log",
        "Status",
        "Error",
    ]
    for col, header in enumerate(headers, start=1):
        cell = ws.cell(1, col, header)
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="1F4E78")
        cell.alignment = Alignment(wrap_text=True, vertical="center")

    sorted_stats = sorted(
        stats,
        key=lambda row: (
            row["input_key"].lower() in EXCLUDED_INPUT_KEYS,
            COHORT_NAMES[row["input_key"]],
            PHENOTYPE_ORDER[row["phenotype"]],
        ),
    )
    for row_index, row in enumerate(sorted_stats, start=2):
        rg = rg_by_key.get(key(row), {})
        included = row["input_key"].lower() not in EXCLUDED_INPUT_KEYS
        values = [
            "Yes" if included else "No - v2 exclusion",
            PHENOTYPE_NAMES[row["phenotype"]],
            row["input_key"],
            COHORT_NAMES[row["input_key"]],
            row["source_file"],
            clean_float(row["median_effective_n_direct_hm3"]),
            clean_float(row["median_effective_n_population_hm3"]),
            clean_int(row["n_hm3_rows"]),
            clean_int(row.get("n_source_rows")),
            clean_int(row["n_snps_pre_qc"]),
            clean_int(row["n_snps_post_qc"]),
            clean_float(rg.get("reference_rg")),
            clean_float(rg.get("reference_rg_se")),
            rg.get("result_source", ""),
            rg.get("ld_score_dir", ""),
            rg.get("result_log", ""),
            rg.get("status", "missing"),
            rg.get("error", ""),
        ]
        for col, value in enumerate(values, start=1):
            cell = ws.cell(row_index, col, value)
            cell.alignment = Alignment(vertical="top", wrap_text=col in {4, 5, 15, 16, 18})
            if col in {6, 7, 12, 13}:
                cell.number_format = "0.0000"
            elif col in {8, 9, 10, 11}:
                cell.number_format = "#,##0"
    ws.auto_filter.ref = f"A1:R{ws.max_row}"
    ws.freeze_panes = "A2"
    set_widths(ws, [20, 25, 12, 42, 90, 22, 25, 14, 18, 15, 15, 14, 14, 22, 55, 80, 16, 55])
    ws.row_dimensions[1].height = 34


def validate_inputs(stats: list[Dict[str, str]], rg: list[Dict[str, str]]) -> None:
    for row in stats:
        if row["phenotype"] in BINARY_PHENOTYPES and row.get("effective_n_method") not in {
            BINARY_N_METHOD, "v2_binary_scaled_saved_median"
        }:
            raise ValueError("Recalculate binary effective N before building Table 2")
    if len(stats) not in {204, 205}:
        raise ValueError(f"Expected 204 submitted aggregate rows or 205 legacy manifest rows, found {len(stats)}")
    included = [
        row for row in stats if row["input_key"].lower() not in EXCLUDED_INPUT_KEYS
    ]
    if len(included) != 204:
        raise ValueError(f"Expected 204 included Table 2 rows, found {len(included)}")
    displayed_cohorts = {COHORT_NAMES[row["input_key"]] for row in included}
    if len(displayed_cohorts) != 16:
        raise ValueError(
            f"Expected 16 displayed cohort labels, found {len(displayed_cohorts)}"
        )
    missing_r10_rows = [
        row for row in stats if row["input_key"] == "R10" and clean_int(row.get("n_source_rows")) is None
    ]
    if missing_r10_rows:
        raise ValueError(
            f"Expected actual source-row counts for every R10 input; missing {len(missing_r10_rows)}"
        )
    if any(row["status"] != "ok" for row in stats):
        bad = [row for row in stats if row["status"] != "ok"]
        raise ValueError(f"Cohort-stat extraction has {len(bad)} failed rows")
    stats_keys = {key(row) for row in stats}
    rg_keys = {key(row) for row in rg}
    if len(stats_keys) != len(stats) or len(rg_keys) != len(rg):
        raise ValueError("Duplicate cohort-statistic or reference-correlation keys")
    if stats_keys != rg_keys:
        raise ValueError(
            f"Reference-rg keys differ from cohort stats: "
            f"missing={len(stats_keys - rg_keys)}, extra={len(rg_keys - stats_keys)}"
        )
    if set(PHENOTYPE_NAMES) != {row["phenotype"] for row in stats}:
        raise ValueError("Phenotype mapping does not match v2 manifests")


def main() -> None:
    args = parse_args()
    stats = read_tsv(args.cohort_stats)
    rg = read_tsv(args.reference_rg)
    validate_inputs(stats, rg)
    rg_by_key = {key(row): row for row in rg}

    if args.source_workbook.resolve() == args.output.resolve():
        raise ValueError("Output must not overwrite the submitted source workbook")
    wb = load_workbook(args.source_workbook)
    for name in list(wb.sheetnames):
        if name not in {"Supplementary Table 1", "Supplementary Table 2"}:
            del wb[name]

    build_table1(wb["Supplementary Table 1"], stats)
    build_table2(wb["Supplementary Table 2"], stats, rg_by_key)
    build_review_notes(wb, stats, rg)
    build_source_audit(wb, stats, rg_by_key)
    wb.properties.title = "Updated v2 Supplementary Tables 1 and 2"
    wb.properties.subject = "Review workbook built from v2 meta-analysis inputs"
    wb.properties.creator = "Within-Family Project"
    wb.calculation.fullCalcOnLoad = True
    wb.calculation.forceFullCalc = True
    wb.calculation.calcMode = "auto"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    wb.save(args.output)
    print(args.output)


if __name__ == "__main__":
    main()
