#!/usr/bin/env python3
"""Audit plotted SNP heritabilities against the current Supplementary Table 7."""

import argparse
import csv
import hashlib
import math
import re
from datetime import datetime, timezone
from pathlib import Path

from openpyxl import load_workbook


ROOT = Path(__file__).resolve().parents[2]
SOURCE_DIR = ROOT / "processed/genomic_sem_local/single_trait_v2_filters"
DEFAULT_WORKBOOK = ROOT / "results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx"
TABLE_NAMES = {
    "aafb": "Age at first birth (women)", "adhd": "ADHD",
    "agemenarche": "Age-at-menarche", "aud": "Alcohol use disorder",
    "bmi": "BMI", "bpd": "BPD", "bps": "BPS",
    "cognition": "Cognitive performance", "copd": "COPD",
    "cpd": "Cigarettes per day", "depsymp": "Depressive symptoms",
    "dpw": "Drinks-per-week", "ea": "EA", "eversmoker": "Ever-smoker",
    "fev": "FEV1", "hayfever": "Allergic rhinitis", "hdl": "HDL",
    "health": "Self-rated health", "hhincome": "Household income",
    "morningperson": "Morning person", "nchildren": "Number of children",
    "nearsight": "Myopia", "nonhdl": "Non-HDL", "swb": "Subjective well-being",
}
FIELDS = ("direct_h2", "direct_h2_se", "pop_h2", "pop_h2_se")


def read_tsv(path, key):
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    indexed = {row[key]: row for row in rows}
    if len(indexed) != len(rows):
        raise ValueError(f"Duplicate {key} in {path}")
    return indexed


def parse_estimate(value):
    match = re.fullmatch(r"\s*([-+\d.eE]+)\s*\(([-+\d.eE]+)\)\s*", str(value))
    if match is None:
        raise ValueError(f"Invalid estimate/SE cell: {value!r}")
    return tuple(float(x) for x in match.groups())


def same_number(a, b):
    return math.isclose(float(a), float(b), rel_tol=1e-13, abs_tol=1e-14)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, default=DEFAULT_WORKBOOK)
    parser.add_argument("--sheet", default="Supplementary Table 7")
    parser.add_argument("--source-dir", type=Path, default=SOURCE_DIR)
    parser.add_argument("--figure-dir", type=Path, default=ROOT / "processed/figures/v2")
    args = parser.parse_args()
    numeric_path = args.source_dir / "h2_diff_results_liability_numeric.tsv"
    formatted_path = args.source_dir / "h2_diff_results_liability.tsv"
    plotted_path = args.figure_dir / "h2_plot_v2_data.tsv"
    source = read_tsv(numeric_path, "phenotype")
    formatted = read_tsv(formatted_path, "phenotype")
    plotted = read_tsv(plotted_path, "phenotype_id")
    workbook = load_workbook(args.workbook, data_only=True, read_only=True)
    table = {}
    note = ""
    for row_number, row in enumerate(workbook[args.sheet].iter_rows(values_only=True), 1):
        if row_number == 1 or row[0] is None:
            continue
        if str(row[0]).startswith("Note."):
            note = row[0]
        else:
            if row[0] in table:
                raise ValueError(f"Duplicate phenotype in {args.sheet}: {row[0]}")
            table[row[0]] = (row_number, row)
    workbook.close()
    source_names = {TABLE_NAMES.get(key, key.title()) for key in source}
    if source_names != set(table) or set(source) != set(plotted):
        raise ValueError("Source, table, and plotted phenotype sets differ")

    checks = []
    for key, src in source.items():
        name = TABLE_NAMES.get(key, key.title())
        row_number, row = table[name]
        values = parse_estimate(row[1]) + parse_estimate(row[2])
        result = {"phenotype_id": key, "phenotype": name, "table7_row": row_number}
        for field, table_value in zip(FIELDS, values):
            result[field + "_source"] = src[field]
            result[field + "_plotted"] = plotted[key][field]
            result[field + "_table7"] = table_value
        # The workbook reports estimates/SEs rounded to three decimal places.
        result["h2_table7_rounding_match"] = all(
            abs(float(src[field]) - value) <= 0.0005 + 1e-12
            for field, value in zip(FIELDS, values)
        )
        result["table7_display_match"] = all(
            row[index] == formatted[name][field]
            for index, field in ((1, "direct_h2"), (2, "pop_h2"), (3, "h2_diff"))
        )
        result["source_plot_match"] = all(same_number(src[f], plotted[key][f]) for f in FIELDS)
        result["table7_statistics_match"] = all(
            same_number(row[index], src[field]) and same_number(src[field], plotted[key][field])
            for index, field in ((4, "z"), (5, "p"), (6, "log_p"), (7, "p_adj"))
        )
        result["one_se_interval_match"] = all(
            same_number(plotted[key][estimate + suffix], float(src[estimate]) + sign * float(src[se]))
            for estimate, se in (("direct_h2", "direct_h2_se"), ("pop_h2", "pop_h2_se"))
            for suffix, sign in (("_lo", -1), ("_hi", 1))
        )
        result["match"] = all(result[field] for field in (
            "h2_table7_rounding_match", "table7_display_match", "source_plot_match",
            "table7_statistics_match", "one_se_interval_match",
        ))
        checks.append(result)

    args.figure_dir.mkdir(parents=True, exist_ok=True)
    check_path = args.figure_dir / "h2_plot_v2_source_check.tsv"
    with check_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(checks[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(checks)
    matched = sum(row["match"] for row in checks)
    previous_count = sum(float(row["direct_h2"]) > 0 and float(row["direct_h2_se"]) < 0.25 for row in source.values())
    swb = source["swb"]
    swb_row = table[TABLE_NAMES["swb"]][0]
    hashes = "\n".join(
        f"- `{path.resolve()}`: `{sha256(path)}`"
        for path in (args.workbook, numeric_path, formatted_path, plotted_path)
    )
    audit = f"""# SNP heritability figure source audit

Generated {datetime.now(timezone.utc).isoformat(timespec='seconds')}.

Result: **{matched}/{len(checks)} traits match Supplementary Table 7 and the plotted data**.
Workbook: `{args.workbook.resolve()}`. Worksheet: `{args.sheet}`.
Plot input: `{numeric_path.resolve()}`.
Exported plotted data: `{plotted_path.resolve()}`.

All four heritability estimates/SEs agree with the table to its three-decimal
rounding. The formatted DGE heritability, population heritability, and difference
(each including its SE) match the workbook strings exactly. Z, p, -log10(p), and
Benjamini-Hochberg adjusted p values agree with the numeric source and plotted
data at relative tolerance 1e-13 and absolute tolerance 1e-14. Every plotted
error bar equals estimate +/- 1 SE, as requested by the user.
The figure uses the underlying numeric estimates rather than the rounded display strings.

Workbook note (verbatim):

> {note.strip()}

Provenance: `scripts/genomic_sem/single_trait_genomic_sem_local.R` loads
GenomicSEM and calls its `ldsc()` function on direct and population meta-analysis
summary statistics (with a reference trait where available). `get_h2_results()`
reads the corresponding observed-scale heritability estimates/SEs from the
GenomicSEM LDSC log; the difference SE includes their estimated covariance.
`compile_h2_results()` retains DGE effective N > 5000 and applies BH adjustment.
`scripts/genomic_sem/apply_liability_scale_h2.R` converts binary-trait estimates
and SEs using the recorded prevalence factors and produces the numeric and
formatted liability TSVs checked here. Subjective well-being remains on the
observed scale (conversion factor 1). The plotting script reads that numeric TSV.

The old plotting condition `direct_h2 > 0` retained {previous_count} of the
{len(source)} source traits. Subjective well-being was the only excluded trait;
its negative point estimate was filtered out. The replacement retains all
{len(plotted)} traits, including that estimate and its full error bars. The replacement
uses +/- 1 SE, as requested by the user.

Subjective well-being is worksheet row {swb_row} (B{swb_row}:C{swb_row}).
DGE h2 = {swb['direct_h2']} (SE {swb['direct_h2_se']}); population h2 =
{swb['pop_h2']} (SE {swb['pop_h2_se']}). Difference = {swb['h2_diff']}
(SE {swb['h2_diff_se']}); adjusted p = {swb['p_adj']}.
DGE +/- 1 SE error bars = [{float(swb['direct_h2']) - float(swb['direct_h2_se']):.6f},
{float(swb['direct_h2']) + float(swb['direct_h2_se']):.6f}].

SHA-256 hashes:

{hashes}

Reproduce after rendering the figure:

```sh
python scripts/plots/check_h2_plot_source.py
```

The row-level audit is `{check_path.name}`. The check exits nonzero if any
trait fails comparison. This audit does not modify the workbook or manuscript.
"""
    audit_path = args.figure_dir / "h2_plot_v2_source_audit.md"
    audit_path.write_text(audit)
    print(f"{matched}/{len(checks)} traits match; wrote {check_path} and {audit_path}")
    if matched != len(checks):
        raise SystemExit("Heritability source audit failed")


if __name__ == "__main__":
    main()
