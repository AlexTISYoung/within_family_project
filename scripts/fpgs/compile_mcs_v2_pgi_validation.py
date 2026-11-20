#!/usr/bin/env python3
"""Compile MCS validation of v2 no-MCS PGIs into Supplementary Tables 10 and 11."""

import argparse
import copy
import re
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.views import Selection


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_WORKBOOK = PROJECT_ROOT / "results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx"

METRICS = [
    "delta",
    "delta_se",
    "beta",
    "beta_se",
    "alpha",
    "alpha_se",
    "alpha_p",
    "alpha_p_se",
    "alpha_m",
    "alpha_m_se",
    "alpha_m_minus_p",
    "alpha_m_minus_p_se",
    "alpha_delta",
    "alpha_delta_se",
    "r2",
    "r2_lower",
    "r2_upper",
    "parental_corr",
    "parental_corr_se",
]

TABLE_HEADERS = [
    "delta",
    "delta-SE",
    "beta",
    "beta-SE",
    "alpha",
    "alpha-SE",
    "alpha_p",
    "alpha_p-SE",
    "alpha_m",
    "alpha_m-SE",
    "alpha_m-alpha_p",
    "alpha_m-alpha_p-SE",
    "alpha/delta",
    "alpha/delta-SE",
    "R2",
    "R2 (lower CI)",
    "R2 (upper CI)",
    "Parental Corr.",
    "SE",
]

# Validation identities are matched to submitted Table 11 by labels, never old row indices.
# The last tuple member is retained only for compatibility with aggregate CSV files.
TABLE_VALIDATIONS = [
    ("adhd", "ADHD", "adhd", "S7 self-reported hyperactivity/inattention ", 3),
    ("agemenarche", "Age-at-menarche", "agemenarche", "Age at menarche", 5),
    ("bmi", "BMI", "bmi", "S7 BMI", 10),
    ("cannabis", "Cannabis", "cannabis", "Self-reported cannabis use, binary coding", 11),
    ("cognition", "Cognitive performance", "cognition", "S7 Cognitive Assessment Outcome", 13),
    ("cognition", "Cognitive performance", "cogverb", "S6 Word Activity Score", 15),
    (
        "cognition",
        "Cognitive performance",
        "ea",
        "Average of English and Math GCSE grade scores",
        16,
    ),
    (
        "depsymp",
        "Depressive symptoms",
        "depsymp",
        "S7 depressive symptoms, Kessler Scale",
        19,
    ),
    ("dpw", "Drinks per week", "dpw", "Number of drinks in last 4 weeks", 20),
    ("ea", "EA", "cognition", "S7 Cognitive Assessment Outcome", 21),
    ("ea", "EA", "cogverb", "S6 Word Activity Score", 23),
    ("ea", "EA", "ea", "Average of English and Math GCSE grade scores", 24),
    ("eversmoker", "Ever-smoker", "eversmoker", "Ever smoked cigarettes, binary coding", 27),
    ("extraversion", "Extraversion", "extraversion", "S7 OCEAN extraversion subscale", 28),
    ("height", "Height", "height", "S7 Height", 31),
    (
        "hhincome",
        "Household income",
        "hhincome",
        "S6 OECD equivalized weekly family income",
        32,
    ),
    ("neuroticism", "Neuroticism", "neuroticism", "S7 OCEAN neuroticism subscale", 37),
    ("health", "Self-rated health", "health", "Self-rated health on scale from 1 to 5", 40),
    (
        "swb",
        "Subjective well-being",
        "swb",
        "Sum of raw mental well-being scores transformed to metric scale",
        41,
    ),
]

EXCLUDED_PGIS = {"cannabis", "extraversion"}
VALIDATIONS = [row for row in TABLE_VALIDATIONS if row[0] not in EXCLUDED_PGIS]
TABLE10_ROWS = range(3, 19)


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--raw-root",
        type=Path,
        default=PROJECT_ROOT / "processed/pgi_validation_v2_mcs/raw",
    )
    parser.add_argument("--source-workbook", type=Path, default=DEFAULT_WORKBOOK)
    parser.add_argument("--long-results", type=Path, help="Optional previously compiled aggregate effects CSV.")
    parser.add_argument("--rerun-raw-root", type=Path,
                        help="Optional final model effects under <PGI>/<weight>/<outcome>/snipar_pgs.*.effects.txt.")
    parser.add_argument("--ratio-results", type=Path, required=True,
                        help="Aggregate direct_population_ratios.tsv with 34 eligible weight/outcome combinations.")
    parser.add_argument("--paired-results", type=Path, required=True,
                        help="Aggregate paired_ratio_comparisons.tsv with the 13 reported comparisons.")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=PROJECT_ROOT / "processed/pgi_validation_v2_mcs/review_package",
    )
    return parser.parse_args()


def read_effects(path):
    frame = pd.read_csv(
        path,
        sep=r"\s+",
        header=None,
        names=["term", "estimate", "se"],
        index_col="term",
    )
    frame["estimate"] = pd.to_numeric(frame["estimate"], errors="coerce")
    frame["se"] = pd.to_numeric(frame["se"], errors="coerce")
    return frame.dropna(subset=["estimate", "se"])


def result_prefix(raw_root, pgi_code, validation_code, weight_type):
    base = (
        raw_root
        / "fpgs_ad_hoc"
        / (pgi_code + "_v2_nomcs")
        / "mcs"
        / weight_type
    )
    if validation_code != pgi_code:
        base = base / validation_code
    if validation_code == "eversmoker":
        base = base / "logistic_lmm"
    return base / "snipar_pgs"


def parse_parental_correlation(log_path):
    pattern = re.compile(
        r"Estimated correlation between maternal and paternal PGSs:\s*"
        r"([-+0-9.eE]+)\s*S\.E\.\s*=\s*([-+0-9.eE]+)"
    )
    with open(log_path, encoding="utf-8") as handle:
        for line in handle:
            match = pattern.search(line)
            if match:
                return float(match.group(1)), float(match.group(2))
    raise ValueError("Parental correlation not found in {}".format(log_path))


def parse_sample_n(log_path):
    pattern = re.compile(
        r"Sample size of individuals with complete phenotype and PGS observations:\s*(\d+)"
    )
    with open(log_path, encoding="utf-8") as handle:
        for line in handle:
            match = pattern.search(line)
            if match:
                return int(match.group(1))
    raise ValueError("Analysis sample size not found in {}".format(log_path))


def ratio_and_se(numerator, denominator, var_num, var_den, covariance):
    ratio = numerator / denominator
    gradient = np.array([1.0 / denominator, -numerator / denominator ** 2])
    covariance_matrix = np.array([[var_num, covariance], [covariance, var_den]])
    variance = float(gradient.dot(covariance_matrix).dot(gradient))
    if variance < 0 and abs(variance) < 1e-12:
        variance = 0.0
    return ratio, np.sqrt(variance) if variance >= 0 else np.nan


def compile_one(raw_root, pgi_code, validation_code, weight_type):
    prefix = result_prefix(raw_root, pgi_code, validation_code, weight_type)
    effects_1 = read_effects(Path(str(prefix) + ".1.effects.txt"))
    effects_2 = read_effects(Path(str(prefix) + ".2.effects.txt"))
    vcov = pd.read_csv(Path(str(prefix) + ".2.vcov.txt"), sep=r"\s+", index_col=0)
    vcov = vcov.apply(pd.to_numeric)

    beta = float(effects_1.loc["proband", "estimate"])
    beta_se = float(effects_1.loc["proband", "se"])
    delta = float(effects_2.loc["proband", "estimate"])
    delta_se = float(effects_2.loc["proband", "se"])
    alpha_p = float(effects_2.loc["paternal", "estimate"])
    alpha_p_se = float(effects_2.loc["paternal", "se"])
    alpha_m = float(effects_2.loc["maternal", "estimate"])
    alpha_m_se = float(effects_2.loc["maternal", "se"])

    var_p = float(vcov.loc["paternal", "paternal"])
    var_m = float(vcov.loc["maternal", "maternal"])
    cov_pm = float(vcov.loc["paternal", "maternal"])
    var_delta = float(vcov.loc["proband", "proband"])
    cov_delta_avg = 0.5 * (
        float(vcov.loc["proband", "paternal"])
        + float(vcov.loc["proband", "maternal"])
    )

    alpha = 0.5 * (alpha_p + alpha_m)
    var_alpha = 0.25 * (var_p + var_m + 2.0 * cov_pm)
    alpha_se = np.sqrt(var_alpha)
    alpha_m_minus_p = alpha_m - alpha_p
    alpha_m_minus_p_se = np.sqrt(var_m + var_p - 2.0 * cov_pm)
    alpha_delta, alpha_delta_se = ratio_and_se(
        alpha,
        delta,
        var_alpha,
        var_delta,
        cov_delta_avg,
    )

    parental_corr, parental_corr_se = parse_parental_correlation(
        raw_root / "pgs_logs" / weight_type / (pgi_code + ".log")
    )

    is_logistic = validation_code == "eversmoker"
    if is_logistic:
        r2 = r2_lower = r2_upper = np.nan
        outcome_model = "Logistic mixed model with family random intercept"
        coefficient_scale = "Log odds per 1-SD PGI"
    else:
        r2 = beta ** 2 - beta_se ** 2
        # These reproduce the convention used by the v1 compiler exactly.
        r2_lower = (beta - 1.96 * beta_se) ** 2 - beta_se ** 2
        r2_upper = (beta + 1.96 * beta_se) ** 2 - beta_se ** 2
        if r2 < 0:
            r2_lower = r2_upper = np.nan  # Submitted table leaves these intervals undefined.
        outcome_model = "Linear mixed model"
        coefficient_scale = "SD outcome per 1-SD PGI"

    return {
        "delta": delta,
        "delta_se": delta_se,
        "beta": beta,
        "beta_se": beta_se,
        "alpha": alpha,
        "alpha_se": alpha_se,
        "alpha_p": alpha_p,
        "alpha_p_se": alpha_p_se,
        "alpha_m": alpha_m,
        "alpha_m_se": alpha_m_se,
        "alpha_m_minus_p": alpha_m_minus_p,
        "alpha_m_minus_p_se": alpha_m_minus_p_se,
        "alpha_delta": alpha_delta,
        "alpha_delta_se": alpha_delta_se,
        "r2": r2,
        "r2_lower": r2_lower,
        "r2_upper": r2_upper,
        "parental_corr": parental_corr,
        "parental_corr_se": parental_corr_se,
        "sample_n": parse_sample_n(Path(str(prefix) + ".log")),
        "outcome_model": outcome_model,
        "coefficient_scale": coefficient_scale,
    }


def build_long_results(raw_root):
    records = []
    missing = []
    for pgi_code, pgi_name, validation_code, validation_name, template_row in VALIDATIONS:
        for weight_type in ("direct", "population"):
            try:
                result = compile_one(raw_root, pgi_code, validation_code, weight_type)
            except (FileNotFoundError, ValueError, KeyError) as error:
                missing.append(
                    "{} / {} / {}: {}".format(
                        pgi_code, validation_code, weight_type, error
                    )
                )
                continue
            record = {
                "pgi_code": pgi_code,
                "pgi_phenotype": pgi_name,
                "validation_code": validation_code,
                "validation_phenotype": validation_name,
                "dataset": "MCS",
                "weight_type": weight_type,
                "template_row": template_row,
            }
            record.update(result)
            records.append(record)

    if missing:
        raise RuntimeError(
            "The MCS v2 result set is incomplete:\n  " + "\n  ".join(missing)
        )
    return pd.DataFrame.from_records(records)


def build_wide_results(long_results):
    keys = ["pgi_code", "validation_code", "weight_type"]
    expected = {(pgi, outcome, weight) for pgi, _, outcome, _, _ in VALIDATIONS
                for weight in ("direct", "population")}
    if long_results.duplicated(keys).any() or set(map(tuple,long_results[keys].to_numpy())) != expected:
        raise ValueError("Expected 34 unique eligible PGI/outcome/weight model records")
    rows = []
    for pgi_code, pgi_name, validation_code, validation_name, template_row in VALIDATIONS:
        row = {
            "PGI Phenotype": pgi_name,
            "Validation Phenotype": validation_name,
            "Validation Dataset": "MCS",
            "pgi_code": pgi_code,
            "validation_code": validation_code,
            "template_row": template_row,
        }
        subset = long_results[
            (long_results["pgi_code"] == pgi_code)
            & (long_results["validation_code"] == validation_code)
        ]
        for weight_type, prefix in (("direct", "DGE PGI"), ("population", "Population PGI")):
            effect_row = subset[subset["weight_type"] == weight_type].iloc[0]
            for metric, header in zip(METRICS, TABLE_HEADERS):
                row[prefix + " " + header] = effect_row[metric]
        rows.append(row)
    return pd.DataFrame.from_records(rows)


def normalized_label(value):
    return " ".join(str(value).replace("welbeing", "well-being").split())


def read_ratios(path):
    ratios = pd.read_csv(path, sep="\t")
    ratios = ratios.loc[~ratios.pgi_code.isin(EXCLUDED_PGIS)].copy()
    keys = ["pgi_code", "validation_code", "weight_type"]
    required = keys + ["direct_population_ratio", "direct_population_ratio_se"]
    if not set(required).issubset(ratios) or ratios.duplicated(keys).any():
        raise ValueError("Invalid or duplicate direct/population ratio records")
    expected = {(pgi, outcome, weight) for pgi, _, outcome, _, _ in VALIDATIONS
                for weight in ("direct", "population")}
    if set(map(tuple, ratios[keys].to_numpy())) != expected:
        raise ValueError("Ratio records must cover all 34 eligible submitted PGI/outcome/weight combinations")
    values = ratios[required[3:]].to_numpy(float)
    if not np.isfinite(values).all() or (values[:, 1] < 0).any():
        raise ValueError("Nonfinite ratio estimate or invalid ratio SE")
    return ratios.set_index(keys)


def read_paired(path):
    from math import erfc, sqrt
    paired = pd.read_csv(path, sep="\t")
    required = {"pgi_code", "validation_code", "difference", "se_difference", "z"}
    if not required.issubset(paired) or len(paired) != 13 or paired.pgi_code.duplicated().any():
        raise ValueError("Expected the 13 submitted paired ratio comparisons")
    expected = {pgi for pgi, _, _, _, _ in VALIDATIONS} - {"cannabis", "extraversion"}
    if set(paired.pgi_code) != expected or not (paired.pgi_code == paired.validation_code).all():
        raise ValueError("Paired comparisons must be same-trait outcomes, including GCSE for EA")
    if not np.isfinite(paired[["difference", "se_difference", "z"]].to_numpy(float)).all():
        raise ValueError("Nonfinite paired test")
    if (paired.se_difference <= 0).any():
        raise ValueError("Nonpositive paired SE")
    np.testing.assert_allclose(paired.z, paired.difference / paired.se_difference, rtol=1e-9, atol=1e-12)
    paired["p_one_sided_dge_larger"] = paired.z.map(lambda z: 0.5 * erfc(float(z) / sqrt(2)))
    return paired.set_index(["pgi_code", "validation_code"])


def write_workbook(source_workbook, output_path, wide_results, ratios, paired):
    """Replace estimates in the submitted layout; never inherit numerical results."""
    if Path(source_workbook).resolve() == Path(output_path).resolve():
        raise ValueError("Output workbook must be a separate file")
    workbook = load_workbook(source_workbook)
    for sheet in list(workbook.worksheets):
        if sheet.title not in {"Supplementary Table 10", "Supplementary Table 11"}:
            workbook.remove(sheet)
    table10 = workbook["Supplementary Table 10"]
    table11 = workbook["Supplementary Table 11"]
    if table10["A2"].value != "Phenotype" or table11["C2"].value != "δ" or table11["X2"].value != "δ":
        raise ValueError("Expected submitted November 20 Tables 10/11 layout")
    indices = {(normalized_label(table11.cell(row,1).value), normalized_label(table11.cell(row,2).value)):row
               for row in range(3,22)}
    if len(indices) != 19 or len(wide_results) != 17:
        raise ValueError("Expected 19 submitted labels and 17 eligible numerical rows")
    # All numerical columns are rebuilt, including otherwise untested paired cells.
    for row in range(3,22):
        for col in range(3,49):
            table11.cell(row,col).value = None
    for record in wide_results.to_dict("records"):
        key = (normalized_label(record["PGI Phenotype"]), normalized_label(record["Validation Phenotype"]))
        if key not in indices:
            raise ValueError("Validation row missing from submitted Table 11: " + str(key))
        row = indices[key]
        for prefix, weight, first_col in (("DGE PGI", "direct", 3), ("Population PGI", "population", 24)):
            ratio = ratios.loc[(record["pgi_code"], record["validation_code"], weight)]
            values = [record[prefix + " " + header] for header in TABLE_HEADERS]
            values[4:4] = [ratio.direct_population_ratio, ratio.direct_population_ratio_se]
            for col, value in enumerate(values, first_col):
                number = float(value)
                table11.cell(row,col).value = number if np.isfinite(number) else None
        paired_key = (record["pgi_code"], record["validation_code"])
        if paired_key in paired.index:
            result = paired.loc[paired_key]
            for col, field in enumerate(("difference","se_difference","z","p_one_sided_dge_larger"),45):
                table11.cell(row,col).value = float(result[field])
    table11.freeze_panes = "C3"
    table11.sheet_view.topLeftCell = "A1"
    workbook.save(output_path)
    workbook.close()


def write_table10_csv(source_workbook, output_path):
    workbook = load_workbook(source_workbook, data_only=True, read_only=True)
    source = workbook["Supplementary Table 10"]
    headers = [source.cell(2, column).value for column in range(1, 7)]
    if headers[0] != "Phenotype":
        raise ValueError("Expected submitted Table 10 phenotype descriptions")
    rows = [[source.cell(row,column).value for column in range(1,7)] for row in TABLE10_ROWS]
    pd.DataFrame(rows,columns=headers).to_csv(output_path,index=False)
    workbook.close()


def write_readme(output_path):
    output_path.write_text(
        "MCS PGI validation tables\n\n"
        "Tables 10 and 11 follow the submitted November 20 2026 workbook. "
        "Table 10 contains the submitted phenotype definitions. Table 11 is rebuilt "
        "from aggregate one- and two-generation model outputs, covariance-aware "
        "direct/population ratios, and the 13 paired comparisons. "
        "The paired alternative is that the DGE PGI ratio exceeds the population PGI ratio. "
        "Cannabis and extraversion retain label-only rows because they fail the effective-N threshold. "
        "Ever-smoker effects are log-odds; its continuous-outcome R2 cells remain blank. "
        "The source workbook is not overwritten.\n",encoding="utf-8")


def write_ever_smoker_results(long_results, output_path):
    rows = []
    specifications = [
        ("beta", "beta_se", "1-generation", "Proband PGI effect"),
        ("delta", "delta_se", "2-generation", "Proband PGI direct effect"),
        ("alpha_p", "alpha_p_se", "2-generation", "Paternal PGI effect"),
        ("alpha_m", "alpha_m_se", "2-generation", "Maternal PGI effect"),
        ("alpha", "alpha_se", "2-generation", "Average parental PGI effect"),
    ]
    selected = long_results[long_results["validation_code"] == "eversmoker"]
    for _, result in selected.iterrows():
        for estimate_name, se_name, generation, estimand in specifications:
            estimate = float(result[estimate_name])
            se = float(result[se_name])
            rows.append(
                {
                    "PGI weights": result["weight_type"],
                    "Model": generation + " logistic mixed model",
                    "Estimand": estimand,
                    "Log odds": estimate,
                    "SE": se,
                    "Odds ratio": np.exp(estimate),
                    "OR 95% CI lower": np.exp(estimate - 1.96 * se),
                    "OR 95% CI upper": np.exp(estimate + 1.96 * se),
                    "N": int(result["sample_n"]),
                }
            )
    pd.DataFrame.from_records(rows).to_csv(output_path, index=False)


def main():
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    long_results = (pd.read_csv(args.long_results) if args.long_results else build_long_results(args.raw_root))
    long_results = long_results.loc[~long_results.pgi_code.isin(EXCLUDED_PGIS)].copy()
    if args.rerun_raw_root:
        import sys
        sys.path.insert(0, str(PROJECT_ROOT / "scripts/plots"))
        from mcs_pgi_plot_policy import update_proband_effects
        long_results = update_proband_effects(long_results, args.rerun_raw_root)
    long_results.loc[long_results.r2 < 0, ["r2_lower", "r2_upper"]] = np.nan
    ratios = read_ratios(args.ratio_results)
    paired = read_paired(args.paired_results)
    wide_results = build_wide_results(long_results)

    long_results.drop(columns=["template_row"], errors="ignore").to_csv(
        args.output_dir / "mcs_v2_pgi_validation_long.csv", index=False
    )
    write_ever_smoker_results(
        long_results,
        args.output_dir / "ever_smoker_logistic_lmm_results.csv",
    )
    csv_columns = ["PGI Phenotype", "Validation Phenotype", "Validation Dataset"]
    csv_columns.extend(
        [prefix + " " + header for prefix in ("DGE PGI", "Population PGI") for header in TABLE_HEADERS]
    )
    wide_results[csv_columns].to_csv(
        args.output_dir / "MCS_model_effects.csv", index=False
    )
    write_table10_csv(
        args.source_workbook,
        args.output_dir / "Supplementary_Table_10_MCS.csv",
    )
    write_workbook(
        args.source_workbook,
        args.output_dir / "Supplementary_Tables_10_11_MCS.xlsx",
        wide_results, ratios, paired,
    )
    write_readme(args.output_dir / "README.txt")
    print("Compiled {} validation rows into {}".format(len(wide_results), args.output_dir))


if __name__ == "__main__":
    main()
