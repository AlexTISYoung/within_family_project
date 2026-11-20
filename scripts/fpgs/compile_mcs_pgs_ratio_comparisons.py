#!/usr/bin/env python3
"""Compile the 13 signed one-sided paired PGI tests in Supplementary Note 6.4."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_ROOT = ROOT / "processed/mcs_pgs_ratio_comparison_20260909"
ORDER = ["height", "bmi", "ea", "cognition", "hhincome", "agemenarche", "health",
         "neuroticism", "swb", "depsymp", "adhd", "eversmoker", "dpw"]
NAMES = {"height": "Height", "bmi": "BMI", "ea": "Educational attainment (GCSE)",
         "cognition": "Cognitive performance", "hhincome": "Household income",
         "agemenarche": "Age at menarche", "health": "Self-rated health",
         "neuroticism": "Neuroticism", "swb": "Subjective well-being",
         "depsymp": "Depressive symptoms", "adhd": "ADHD",
         "eversmoker": "Ever smoked", "dpw": "Drinks per week"}


def adjusted_pvalues(p):
    """Benjamini-Hochberg adjustment, preserving the supplied family and order."""
    p = np.asarray(p, dtype=float)
    if p.ndim != 1 or not len(p) or not np.isfinite(p).all() or np.any((p < 0) | (p > 1)):
        raise ValueError("All planned tests must have valid P-values")
    order = np.argsort(p)
    adjusted = np.minimum(1, np.minimum.accumulate(
        (p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1])
    result = np.empty(len(p))
    result[order] = adjusted
    return result


def compile_comparisons(data):
    """Validate coefficients/uncertainty, then derive the manuscript hypothesis.

    Historical input columns named 'p' may use a two-sided hypothesis. They are
    deliberately recomputed from signed z; no refitting or SE change is needed.
    Extra sensitivity columns in historical inputs are not propagated.
    """
    data = data.copy()
    aliases = {"direct_weight_ratio": "ratio_dge", "population_weight_ratio": "ratio_population",
               "direct_weight_ratio_se": "ratio_dge_se", "population_weight_ratio_se": "ratio_population_se",
               "ratio_difference": "difference", "ratio_difference_se": "se_difference", "n": "sample_n"}
    for old, new in aliases.items():
        if new not in data and old in data:
            data[new] = data[old]
    required = ["pgi_code", "validation_code", "difference", "se_difference", "z"]
    if any(col not in data for col in required):
        raise ValueError("Missing required paired-comparison columns")
    if data.pgi_code.duplicated().any() or set(data.pgi_code) != set(ORDER):
        raise ValueError("Expected exactly the 13 submitted PGIs")
    if not (data.pgi_code == data.validation_code).all():
        raise ValueError("Paired tests require same-trait outcomes; EA uses GCSE")
    data = data.set_index("pgi_code").loc[ORDER].reset_index()
    if not np.isfinite(data[["difference", "se_difference", "z"]].to_numpy(dtype=float)).all() or (data.se_difference <= 0).any():
        raise ValueError("Paired estimates need finite signed z and positive standard errors")
    np.testing.assert_allclose(data.z, data.difference / data.se_difference, rtol=1e-8, atol=1e-12)
    if {"ratio_dge", "ratio_population"}.issubset(data):
        np.testing.assert_allclose(data.difference, data.ratio_dge - data.ratio_population, rtol=1e-10, atol=1e-12)
    if {"ratio_dge_se", "ratio_population_se", "ratio_covariance"}.issubset(data):
        np.testing.assert_allclose(data.se_difference ** 2,
            data.ratio_dge_se ** 2 + data.ratio_population_se ** 2 - 2 * data.ratio_covariance,
            rtol=1e-8, atol=1e-12)
    data["phenotype"] = data.pgi_code.map(NAMES)
    data["p"] = norm.sf(data.z)
    data["p_one_sided_dge_larger"] = data.p
    data["q_bh"] = adjusted_pvalues(data.p)
    data["nominal_significant"] = data.p < .05
    data["bh_significant"] = data.q_bh < .05
    columns = ["pgi_code", "phenotype", "validation_code", "sample_n", "ratio_dge", "ratio_population",
               "difference", "se_difference", "z", "p", "p_one_sided_dge_larger", "q_bh",
               "ratio_dge_se", "ratio_population_se", "ratio_covariance", "ratio_correlation",
               "n_clusters", "status", "method", "nominal_significant", "bh_significant"]
    return data[[column for column in columns if column in data]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", type=Path, default=DEFAULT_ROOT,
                        help="Root containing raw/**/*.comparison.tsv")
    parser.add_argument("--comparisons", type=Path,
                        help="Alternatively compile an existing aggregate paired-comparison TSV")
    parser.add_argument("--metadata", type=Path,
                        help="Optional discovery eligibility check: trait and n_eff_median_direct columns")
    parser.add_argument("--output", type=Path, help="Output directory; defaults to --results-root")
    args = parser.parse_args()
    paths = [args.comparisons] if args.comparisons else sorted((args.results_root / "raw").glob("**/*.comparison.tsv"))
    if not paths:
        raise ValueError("No paired comparisons found")
    frames = [pd.read_csv(path, sep="\t") for path in paths]
    if not args.comparisons and any(len(frame) != 1 for frame in frames):
        raise ValueError("Expected one phenotype result per raw comparison file")
    data = compile_comparisons(pd.concat(frames, ignore_index=True))
    if args.metadata:
        metadata = pd.read_csv(args.metadata, sep="\t").set_index("trait")
        eligibility = data.pgi_code.map(metadata.n_eff_median_direct)
        if not (eligibility >= 5000).all():
            raise ValueError("Every submitted PGI must have discovery DGE effective N >= 5000")
    output = args.output or args.results_root
    output.mkdir(parents=True, exist_ok=True)
    data.to_csv(output / "paired_ratio_comparisons.tsv", sep="\t", index=False)
    data.to_csv(output / "paired_ratio_comparisons.csv", index=False)
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Paired ratio comparisons"
    sheet.append(list(data.columns))
    for row in data.itertuples(index=False, name=None):
        sheet.append([None if pd.isna(value) else value for value in row])
    for cell in sheet[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="007C91")
        cell.alignment = Alignment(wrap_text=True)
    sheet.freeze_panes = "D2"
    sheet.auto_filter.ref = sheet.dimensions
    for column in sheet.columns:
        sheet.column_dimensions[column[0].column_letter].width = 22
    notes = workbook.create_sheet("Methods")
    for paragraph in [
        "Supplementary Note 6.4: difference = DGE-weight PGI ratio minus population-weight PGI ratio. Both PGIs use the same complete-case validation sample.",
        "The submitted family contains 13 eligible PGIs. The EA comparison uses GCSE grades; extra EA/cognition outcomes do not enlarge this testing family.",
        "The supplied joint four-model covariance accounts for both ratios and their correlation. Continuous analyses use union-kinship-component GLS scores; ever-smoker uses family-cluster Laplace scores.",
        "Signed one-sided normal Wald P = 1 - Phi(difference / SE), testing a larger DGE-weight ratio. Benjamini-Hochberg adjustment uses all 13 tests. P-values are recomputed from the signed statistic even when historical inputs have a two-sided p column.",
        "Discovery-weight uncertainty is not included. The separate Note 6.5 calibration simulations use their stated two-sided 5% null-rejection criterion.",
    ]:
        notes.append([paragraph])
        notes.cell(notes.max_row, 1).alignment = Alignment(wrap_text=True)
        notes.row_dimensions[notes.max_row].height = 50
    notes.column_dimensions["A"].width = 110
    workbook.save(output / "MCS_paired_PGI_ratio_comparisons.xlsx")
    audit = dict(tests=len(data), hypothesis="DGE-weight ratio > population-weight ratio",
                 eligible_pgis=list(data.pgi_code),
                 nominal_significant=list(data.loc[data.nominal_significant, "pgi_code"]),
                 bh_significant=list(data.loc[data.bh_significant, "pgi_code"]),
                 inputs=[dict(basename=path.name, sha256=hashlib.sha256(path.read_bytes()).hexdigest()) for path in paths])
    (output / "comparison_summary.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps({key: value for key, value in audit.items() if key != "inputs"}, indent=2))


if __name__ == "__main__":
    main()
