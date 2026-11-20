#!/usr/bin/env python3
"""Reproduce the submitted 13-PGI significance summaries from Table S11."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import norm

from compile_mcs_pgs_ratio_comparisons import ORDER, adjusted_pvalues

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_WORKBOOK = ROOT / "results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx"
LABELS = {"ADHD": "adhd", "Age-at-menarche": "agemenarche", "BMI": "bmi",
          "Cognitive performance": "cognition", "Depressive symptoms": "depsymp",
          "Drinks per week": "dpw", "EA": "ea", "Ever-smoker": "eversmoker",
          "Height": "height", "Household income": "hhincome", "Neuroticism": "neuroticism",
          "Self-rated health": "health", "Subjective well-being": "swb"}
SAME_TRAIT = {"cognition": "S7 Cognitive Assessment Outcome",
              "ea": "Average of English and Math GCSE grade scores"}
FAMILIES = {"dge_prediction": (4, "positive population effect", "one-sided"),
            "dge_ntc": (8, "nonzero average NTC", "two-sided"),
            "population_ntc": (29, "nonzero average NTC", "two-sided"),
            "paired_ratio": (44, "DGE-weight ratio larger than population-weight ratio", "one-sided")}


def summarize(workbook):
    book = load_workbook(workbook, read_only=True, data_only=True)
    try:
        sheet = book["Supplementary Table 11"]
        if any(sheet[cell].value != value for cell, value in {
                "E2": "β", "I2": "α", "AD2": "α", "AS2": "Δ ratio", "AV2": "One-sided P"}.items()):
            raise ValueError("Expected the submitted Table S11 effect and one-sided comparison layout")
        selected = {}
        for row in sheet.iter_rows(min_row=3, max_row=21, values_only=True):
            label, outcome = row[:2]
            if label in {"Cannabis", "Extraversion"}:
                if any(value is not None for value in row[2:48]):
                    raise ValueError("Cannabis and extraversion must retain blank numerical rows")
                continue
            if label not in LABELS:
                if label is not None:
                    raise ValueError("Unexpected Table S11 PGI: " + str(label))
                continue
            code = LABELS[label]
            if code in SAME_TRAIT and outcome != SAME_TRAIT[code]:
                continue
            if code in selected:
                raise ValueError("Duplicate same-trait PGI row: " + code)
            selected[code] = row
        if set(selected) != set(ORDER):
            raise ValueError("Expected exactly 13 same-trait PGI validation rows")
        records = []
        for code in ORDER:
            row = selected[code]
            for family, (column, hypothesis, sides) in FAMILIES.items():
                estimate, se = row[column:column + 2]
                if (not all(isinstance(value, (int, float)) and np.isfinite(value) for value in (estimate, se))
                        or se <= 0):
                    raise ValueError("Invalid estimate or standard error: " + code + "/" + family)
                z = estimate / se
                p = norm.sf(z) if sides == "one-sided" else 2 * norm.sf(abs(z))
                if family == "paired_ratio":
                    np.testing.assert_allclose([z, p], row[46:48], rtol=1e-8, atol=1e-12,
                                               err_msg="Table S11 signed statistic/P disagree: " + code)
                records.append(dict(pgi_code=code, phenotype=row[0], outcome=row[1], family=family,
                                    hypothesis=hypothesis, tails=sides, estimate=estimate, se=se, z=z, p=p))
    finally:
        book.close()
    frame = pd.DataFrame(records)
    summary = {}
    for family in FAMILIES:
        mask = frame.family == family
        frame.loc[mask, "q_bh"] = adjusted_pvalues(frame.loc[mask, "p"])
        selected_frame = frame.loc[mask]
        nominal = list(selected_frame.loc[selected_frame.p < .05, "pgi_code"])
        significant = list(selected_frame.loc[selected_frame.q_bh < .05, "pgi_code"])
        summary[family] = dict(n_tests=int(mask.sum()), nominal_count=len(nominal),
                               bh_count=len(significant), nominal_significant=nominal,
                               bh_significant=significant)
    return frame, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, default=DEFAULT_WORKBOOK,
                        help="Submitted workbook or regenerated final Table S11 workbook")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    frame, summary = summarize(args.workbook)
    args.output.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.output / "pgi_tests.tsv", sep="\t", index=False)
    (args.output / "pgi_test_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    provenance = dict(basename=args.workbook.name, sha256=hashlib.sha256(args.workbook.read_bytes()).hexdigest(),
                      source="Supplementary Table 11", families="Separate Benjamini-Hochberg correction across 13 PGIs per family")
    (args.output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
