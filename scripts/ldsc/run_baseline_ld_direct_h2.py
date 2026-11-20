#!/usr/bin/env python3
"""Run baselineLD LDSC direct h2 estimates from v2-filtered HM3 sumstats."""

from __future__ import annotations

import argparse
import math
import os
import re
import subprocess
import sys
from pathlib import Path
from statistics import NormalDist

_CACHE_DIR = Path(__file__).resolve().parents[2] / "processed" / ".cache"
_CACHE_DIR.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(_CACHE_DIR / "matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(_CACHE_DIR))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from openpyxl import load_workbook


PHENOTYPES = [
    "aafb",
    "adhd",
    "agemenarche",
    "asthma",
    "aud",
    "bmi",
    "bpd",
    "bps",
    "cannabis",
    "cognition",
    "copd",
    "cpd",
    "depression",
    "depsymp",
    "dpw",
    "ea",
    "eczema",
    "eversmoker",
    "extraversion",
    "fev",
    "hayfever",
    "hdl",
    "health",
    "height",
    "hhincome",
    "hypertension",
    "income",
    "migraine",
    "morningperson",
    "nchildren",
    "nearsight",
    "neuroticism",
    "nonhdl",
    "swb",
]

LABEL_TO_PHENO = {
    "height": "height",
    "bmi": "bmi",
    "educational attainment": "ea",
    "adhd": "adhd",
    "non-hdl cholesterol": "nonhdl",
    "number of children": "nchildren",
    "hdl cholesterol": "hdl",
    "age at first birth (women)": "aafb",
    "self-rated health": "health",
    "blood pressure (systolic)": "bps",
    "blood pressure (diastolic)": "bpd",
    "neuroticism": "neuroticism",
    "depressive symptoms": "depsymp",
    "subjective well-being": "swb",
    "migraine": "migraine",
    "drinks per week": "dpw",
    "allergic rhinitis": "hayfever",
    "age-at-menarche": "agemenarche",
    "fev1": "fev",
    "cigarettes per day": "cpd",
    "ever-smoker": "eversmoker",
    "morning person": "morningperson",
    "household income": "hhincome",
    "cognitive performance": "cognition",
    "depression": "depression",
    "hypertension": "hypertension",
    "asthma": "asthma",
    "eczema": "eczema",
    "myopia": "nearsight",
    "individual income": "income",
    "extraversion": "extraversion",
    "alcohol use disorder": "aud",
    "copd": "copd",
    "cannabis": "cannabis",
}

PHENO_TO_LABEL = {
    "aafb": "Age at first birth (women)",
    "adhd": "ADHD",
    "agemenarche": "Age-at-menarche",
    "asthma": "Asthma",
    "aud": "Alcohol use disorder",
    "bmi": "BMI",
    "bpd": "Blood pressure (diastolic)",
    "bps": "Blood pressure (systolic)",
    "cannabis": "Cannabis",
    "cognition": "Cognitive performance",
    "copd": "COPD",
    "cpd": "Cigarettes per day",
    "depression": "Depression",
    "depsymp": "Depressive symptoms",
    "dpw": "Drinks-per-week",
    "ea": "EA",
    "eczema": "Eczema",
    "eversmoker": "Ever-smoker",
    "extraversion": "Extraversion",
    "fev": "FEV1",
    "hayfever": "Allergic rhinitis",
    "hdl": "HDL cholesterol",
    "health": "Self-rated health",
    "height": "Height",
    "hhincome": "Household income",
    "hypertension": "Hypertension",
    "income": "Individual income",
    "migraine": "Migraine",
    "morningperson": "Morning person",
    "nchildren": "Number of children",
    "nearsight": "Myopia",
    "neuroticism": "Neuroticism",
    "nonhdl": "Non-HDL cholesterol",
    "swb": "Subjective well-being",
}

BINARY_PHENOS = {
    "adhd",
    "asthma",
    "aud",
    "cannabis",
    "copd",
    "depression",
    "eczema",
    "eversmoker",
    "hayfever",
    "hypertension",
    "migraine",
    "nearsight",
    "rhinitis",
}

PREVALENCE_KEY = {
    "aud": "alcohol_use_disorder",
    "rhinitis": "hayfever",
}

PALETTE = [
    "#E93993",
    "#C46627",
    "#10258A",
    "#d71a1a",
    "#3cc035",
    "#5791C2",
    "#ec5945",
    "#925bcd",
    "#00441B",
    "#028189",
    "#67001F",
    "#424242",
    "#ec16e8",
    "#4B1DB7",
    "#6e0e10",
    "#377EB8",
    "#A65628",
    "#8bad55",
    "#FF7F00",
    "#672870",
    "#999999",
    "#9a4572",
    "#1B9E77",
    "#D95F02",
    "#7570B3",
    "#E7298A",
    "#66A61E",
    "#E6AB02",
    "#A6761D",
    "#666666",
    "#1F78B4",
    "#B2DF8A",
    "#FB9A99",
    "#FDBF6F",
]

H2_RE = re.compile(r"Total Observed scale h2:\s*([-+0-9.eE]+)\s*\(([-+0-9.eE]+)\)")
INTERCEPT_RE = re.compile(r"Intercept:\s*([-+0-9.eE]+)\s*\(([-+0-9.eE]+)\)")
RATIO_RE = re.compile(r"Ratio:\s*([-+0-9.eE]+)\s*\(([-+0-9.eE]+)\)")
LAMBDA_RE = re.compile(r"Lambda GC:\s*([-+0-9.eE]+)")
MEAN_CHI_RE = re.compile(r"Mean Chi\^2:\s*([-+0-9.eE]+)")
READ_RE = re.compile(r"Read summary statistics for\s+([0-9]+)\s+SNPs")
REF_MERGE_RE = re.compile(r"After merging with reference panel LD,\s+([0-9]+)\s+SNPs remain")
WEIGHT_MERGE_RE = re.compile(r"After merging with regression SNP LD,\s+([0-9]+)\s+SNPs remain")
CHISQ_RE = re.compile(
    r"Removed\s+([0-9]+)\s+SNPs with chi\^2 >\s+([-+0-9.eE]+)\s+\(([0-9]+)\s+SNPs remain\)"
)


def project_root() -> Path:
    return Path(__file__).resolve().parents[2]


def parse_args() -> argparse.Namespace:
    root = project_root()
    default_ldsc_py = root / "data" / "ldsc_baseline" / "ldsc_cbiit_patched" / "ldsc.py"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true", help="rerun LDSC even if a clean log exists")
    parser.add_argument("--compile-only", action="store_true", help="skip LDSC runs and just rebuild outputs")
    parser.add_argument(
        "--include-low-n",
        action="store_true",
        help="include traits with submitted Table 4 direct median effective N <= 5000",
    )
    parser.add_argument(
        "--phenotypes",
        default=",".join(PHENOTYPES),
        help="comma-separated phenotype ids to run/compile",
    )
    parser.add_argument("--ldsc-py", default=str(default_ldsc_py))
    parser.add_argument("--python", default=os.environ.get("WF_LDSC_PYTHON", sys.executable),
                        help="LDSC Python interpreter (default: WF_LDSC_PYTHON or the current interpreter)")
    parser.add_argument(
        "--input-dir",
        default=str(root / "processed" / "genomic_sem_local" / "single_trait_v2_filters"),
    )
    parser.add_argument(
        "--baseline-dir",
        default=str(root / "data" / "ldsc_baseline" / "extracted"),
    )
    parser.add_argument(
        "--submitted-tables", "--sheet3-v2", dest="sheet3_v2",
        default=str(root / "results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx"),
        help="Submitted workbook with Supplementary Table 4 (old flag retained as an alias).",
    )
    parser.add_argument(
        "--prevalence-file",
        default=str(root / "data" / "genomic_sem" / "prevalences.txt"),
    )
    parser.add_argument(
        "--sample-prev",
        type=float,
        default=0.5,
        help="sample prevalence used in the LDSC liability-threshold conversion",
    )
    parser.add_argument(
        "--out-dir",
        default=str(root / "processed" / "ldsc_baseline_direct_h2"),
    )
    return parser.parse_args()


def normalize_label(value: object) -> str:
    return " ".join(str(value).strip().lower().split())


def read_sheet3(path: Path) -> pd.DataFrame:
    wb = load_workbook(path, data_only=True, read_only=True)
    ws = wb["Supplementary Table 4"]
    if ws["A2"].value != "Phenotype" or ws["C2"].value != "Direct":
        raise ValueError("Expected submitted Supplementary Table 4 layout")
    rows = []
    for row in ws.iter_rows(min_row=3, values_only=True):
        label = row[0]
        if label is None or str(label).startswith("Note."):
            continue
        pheno = LABEL_TO_PHENO.get(normalize_label(label))
        if pheno is None:
            continue
        rows.append(
            {
                "phenotype": pheno,
                "trait": str(label),
                "n_cohorts": row[1],
                "sheet3_direct_median_n": row[2],
                "sheet3_population_median_n": row[3],
                "sheet3_direct_h2": row[4],
                "sheet3_direct_h2_se": row[5],
            }
        )
    wb.close()
    out = pd.DataFrame(rows)
    if len(out) != 34 or out.phenotype.duplicated().any():
        raise ValueError("Expected 34 unique submitted phenotypes")
    numeric_cols = [c for c in out.columns if c not in {"phenotype", "trait"}]
    out[numeric_cols] = out[numeric_cols].apply(pd.to_numeric, errors="coerce")
    return out


def liability_factor(sample_prev: float, population_prev: float) -> float:
    normal = NormalDist()
    threshold = normal.inv_cdf(1 - population_prev)
    density = normal.pdf(threshold)
    return (
        population_prev**2
        * (1 - population_prev) ** 2
        / (sample_prev * (1 - sample_prev) * density**2)
    )


def read_liability_factors(
    prevalence_path: Path, phenotypes: list[str], sample_prev: float
) -> pd.DataFrame:
    if not prevalence_path.exists():
        raise FileNotFoundError(f"Missing prevalence file: {prevalence_path}")
    if not (0 < sample_prev < 1):
        raise ValueError(f"--sample-prev must be between 0 and 1; got {sample_prev}")
    prevalences = pd.read_csv(prevalence_path, sep=r"\s+")
    if not {"phenotype", "prev"}.issubset(prevalences.columns):
        raise ValueError(f"Prevalence file must contain phenotype and prev columns: {prevalence_path}")

    prev_by_name = prevalences.set_index("phenotype")["prev"].to_dict()
    rows = []
    for pheno in phenotypes:
        if pheno not in BINARY_PHENOS:
            continue
        prevalence_pheno = PREVALENCE_KEY.get(pheno, pheno)
        population_prev = prev_by_name.get(prevalence_pheno, math.nan)
        if not isinstance(population_prev, (int, float)) or not (0 < population_prev < 1):
            raise ValueError(f"Missing/invalid population prevalence for binary phenotype: {pheno}")
        rows.append(
            {
                "phenotype": pheno,
                "prevalence_phenotype": prevalence_pheno,
                "population_prev": population_prev,
                "sample_prev": sample_prev,
                "liability_factor": liability_factor(sample_prev, population_prev),
            }
        )
    return pd.DataFrame(rows)


def parse_filter_stats(path: Path) -> dict[str, float]:
    if not path.exists():
        return {}
    stats = pd.read_csv(path, sep="\t")
    stats = stats.loc[stats["effect"] == "direct"]
    if stats.empty:
        return {}
    row = stats.iloc[0].to_dict()
    return {
        "filter_input_rows": row.get("input_rows"),
        "filter_output_rows": row.get("output_rows"),
        "filter_direct_median_n": row.get("median_n"),
        "filter_n_min": row.get("n_min"),
        "filter_maf_min": row.get("maf_min"),
        "filter_duplicated_snps_removed": row.get("duplicated_snps_removed"),
    }


def parse_log(path: Path) -> dict[str, float | int | str | bool | None]:
    text = path.read_text() if path.exists() else ""

    def pair(pattern: re.Pattern[str], name: str) -> dict[str, float | None]:
        match = pattern.search(text)
        if not match:
            return {name: math.nan, f"{name}_se": math.nan}
        return {name: float(match.group(1)), f"{name}_se": float(match.group(2))}

    out: dict[str, float | int | str | bool | None] = {
        "ldsc_log": str(path),
        "ldsc_clean_exit": "Analysis finished" in text and "Traceback" not in text,
    }
    out.update(pair(H2_RE, "baselineLD_direct_h2"))
    out.update(pair(INTERCEPT_RE, "baselineLD_intercept"))
    out.update(pair(RATIO_RE, "baselineLD_ratio"))

    for pattern, name in [
        (LAMBDA_RE, "baselineLD_lambda_gc"),
        (MEAN_CHI_RE, "baselineLD_mean_chi2"),
    ]:
        match = pattern.search(text)
        out[name] = float(match.group(1)) if match else math.nan

    for pattern, name in [
        (READ_RE, "ldsc_read_snps"),
        (REF_MERGE_RE, "ldsc_after_ref_merge_snps"),
        (WEIGHT_MERGE_RE, "ldsc_after_weight_merge_snps"),
    ]:
        match = pattern.search(text)
        out[name] = int(match.group(1)) if match else math.nan

    match = CHISQ_RE.search(text)
    if match:
        out["ldsc_chisq_removed_snps"] = int(match.group(1))
        out["ldsc_chisq_max"] = float(match.group(2))
        out["ldsc_regression_snps"] = int(match.group(3))
    else:
        out["ldsc_chisq_removed_snps"] = math.nan
        out["ldsc_chisq_max"] = math.nan
        out["ldsc_regression_snps"] = math.nan
    return out


def clean_log_exists(path: Path) -> bool:
    parsed = parse_log(path)
    return bool(parsed["ldsc_clean_exit"]) and not math.isnan(float(parsed["baselineLD_direct_h2"]))


def run_ldsc(pheno: str, args: argparse.Namespace, root: Path) -> None:
    input_dir = Path(args.input_dir)
    baseline_dir = Path(args.baseline_dir)
    out_dir = Path(args.out_dir) / pheno
    out_dir.mkdir(parents=True, exist_ok=True)
    out_prefix = out_dir / "direct.baselineLD"
    log_path = Path(str(out_prefix) + ".log")
    sumstats = input_dir / pheno / "direct.sumstats.gz"

    if not sumstats.exists():
        raise FileNotFoundError(f"Missing filtered direct sumstats for {pheno}: {sumstats}")
    if clean_log_exists(log_path) and not args.force:
        print(f"[skip] {pheno}: clean log already exists", flush=True)
        return

    cmd = [
        args.python,
        args.ldsc_py,
        "--h2",
        str(sumstats),
        "--ref-ld-chr",
        str(baseline_dir / "baselineLD."),
        "--frqfile-chr",
        str(baseline_dir / "1000G_Phase3_frq" / "1000G.EUR.QC."),
        "--w-ld-chr",
        str(baseline_dir / "1000G_Phase3_weights_hm3_no_MHC" / "weights.hm3_noMHC."),
        "--overlap-annot",
        "--out",
        str(out_prefix),
    ]
    env = os.environ.copy()
    env["LDSC_TOTAL_H2_ONLY"] = "1"
    print(f"[run] {pheno}: baselineLD direct h2", flush=True)
    result = subprocess.run(
        cmd,
        cwd=root,
        env=env,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    log_path.write_text(result.stdout)
    if result.returncode != 0:
        raise RuntimeError(f"LDSC failed for {pheno}; see {log_path}")


def compile_results(phenotypes: list[str], args: argparse.Namespace) -> pd.DataFrame:
    sheet = read_sheet3(Path(args.sheet3_v2))
    liability = read_liability_factors(Path(args.prevalence_file), phenotypes, args.sample_prev)
    rows = []
    for pheno in phenotypes:
        row = {"phenotype": pheno, "trait": PHENO_TO_LABEL.get(pheno, pheno)}
        row.update(parse_filter_stats(Path(args.input_dir) / pheno / "ldsc_v2_filter_stats.tsv"))
        row.update(parse_log(Path(args.out_dir) / pheno / "direct.baselineLD.log"))
        rows.append(row)
    results = pd.DataFrame(rows)
    results = results.merge(sheet, on="phenotype", how="left", suffixes=("", "_sheet3"))
    results["trait"] = results["trait_sheet3"].fillna(results["trait"])
    results = results.drop(columns=["trait_sheet3"])
    results = results.merge(liability, on="phenotype", how="left")
    results["h2_scale"] = np.where(results["liability_factor"].notna(), "liability", "observed")
    results["liability_factor"] = results["liability_factor"].fillna(1.0)
    results["sheet3_direct_h2_as_reported"] = results["sheet3_direct_h2"]
    results["sheet3_direct_h2_se_as_reported"] = results["sheet3_direct_h2_se"]
    results["baselineLD_direct_h2_observed"] = results["baselineLD_direct_h2"]
    results["baselineLD_direct_h2_se_observed"] = results["baselineLD_direct_h2_se"]
    results["baselineLD_direct_h2"] = results["baselineLD_direct_h2"] * results["liability_factor"]
    results["baselineLD_direct_h2_se"] = results["baselineLD_direct_h2_se"] * results["liability_factor"]
    results["included_direct_n_gt_5000"] = results["sheet3_direct_median_n"] > 5000
    results["baselineLD_minus_sheet3_direct_h2"] = (
        results["baselineLD_direct_h2"] - results["sheet3_direct_h2"]
    )
    results["baselineLD_vs_sheet3_direct_h2_z_independent_se"] = (
        results["baselineLD_minus_sheet3_direct_h2"]
        / np.sqrt(results["baselineLD_direct_h2_se"] ** 2 + results["sheet3_direct_h2_se"] ** 2)
    )
    ordered = [
        "phenotype",
        "trait",
        "h2_scale",
        "prevalence_phenotype",
        "population_prev",
        "sample_prev",
        "liability_factor",
        "included_direct_n_gt_5000",
        "sheet3_direct_median_n",
        "filter_direct_median_n",
        "filter_n_min",
        "filter_maf_min",
        "filter_input_rows",
        "filter_output_rows",
        "ldsc_read_snps",
        "ldsc_after_ref_merge_snps",
        "ldsc_after_weight_merge_snps",
        "ldsc_chisq_removed_snps",
        "ldsc_chisq_max",
        "ldsc_regression_snps",
        "sheet3_direct_h2",
        "sheet3_direct_h2_se",
        "baselineLD_direct_h2",
        "baselineLD_direct_h2_se",
        "sheet3_direct_h2_as_reported",
        "sheet3_direct_h2_se_as_reported",
        "baselineLD_direct_h2_observed",
        "baselineLD_direct_h2_se_observed",
        "baselineLD_minus_sheet3_direct_h2",
        "baselineLD_vs_sheet3_direct_h2_z_independent_se",
        "baselineLD_intercept",
        "baselineLD_intercept_se",
        "baselineLD_ratio",
        "baselineLD_ratio_se",
        "baselineLD_lambda_gc",
        "baselineLD_mean_chi2",
        "ldsc_clean_exit",
        "ldsc_log",
    ]
    return results[[c for c in ordered if c in results.columns]].sort_values("sheet3_direct_median_n", ascending=False)


def write_results(results: pd.DataFrame, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    tsv = out_dir / "baselineLD_direct_h2_comparison.tsv"
    csv = out_dir / "baselineLD_direct_h2_comparison.csv"
    xlsx = out_dir / "baselineLD_direct_h2_comparison.xlsx"
    factors = out_dir / "baselineLD_direct_h2_liability_prevalence_factors.tsv"
    results.to_csv(tsv, sep="\t", index=False)
    results.to_csv(csv, index=False)
    results.loc[
        results["h2_scale"] == "liability",
        ["phenotype", "trait", "prevalence_phenotype", "population_prev", "sample_prev", "liability_factor"],
    ].to_csv(factors, sep="\t", index=False)
    with pd.ExcelWriter(xlsx, engine="openpyxl") as writer:
        results.to_excel(writer, index=False, sheet_name="baselineLD_direct_h2")
    print(f"[write] {tsv}", flush=True)
    print(f"[write] {csv}", flush=True)
    print(f"[write] {xlsx}", flush=True)
    print(f"[write] {factors}", flush=True)


def plot_results(results: pd.DataFrame, out_dir: Path) -> None:
    dat = results.loc[
        results["included_direct_n_gt_5000"]
        & results["sheet3_direct_h2"].notna()
        & results["baselineLD_direct_h2"].notna()
        & results["sheet3_direct_h2_se"].notna()
        & results["baselineLD_direct_h2_se"].notna()
    ].copy()
    dat = dat.sort_values("trait")
    fig, ax = plt.subplots(figsize=(12, 10))
    shapes = ["o", "s", "^", "D", "v", "P", "X", "<", ">", "h", "*"]

    max_val = max(
        (dat["sheet3_direct_h2"] + dat["sheet3_direct_h2_se"]).max(),
        (dat["baselineLD_direct_h2"] + dat["baselineLD_direct_h2_se"]).max(),
    )
    min_val = min(
        (dat["sheet3_direct_h2"] - dat["sheet3_direct_h2_se"]).min(),
        (dat["baselineLD_direct_h2"] - dat["baselineLD_direct_h2_se"]).min(),
        0,
    )
    pad = 0.05 * (max_val - min_val)
    lo, hi = min_val - pad, max_val + pad
    ax.plot([lo, hi], [lo, hi], color="0.7", linewidth=1.0)
    ax.axhline(0, color="black", linestyle=":", linewidth=0.9)
    ax.axvline(0, color="black", linestyle=":", linewidth=0.9)

    for i, (_, row) in enumerate(dat.iterrows()):
        color = PALETTE[i % len(PALETTE)]
        marker = shapes[i % len(shapes)]
        ax.errorbar(
            row["sheet3_direct_h2"],
            row["baselineLD_direct_h2"],
            xerr=row["sheet3_direct_h2_se"],
            yerr=row["baselineLD_direct_h2_se"],
            fmt=marker,
            markersize=5.5,
            color=color,
            ecolor=color,
            elinewidth=0.7,
            capsize=0,
            label=row["trait"],
            alpha=0.95,
        )

    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel(r"Direct SNP $h^2$ from standard LDSC (Table S4)")
    ax.set_ylabel(r"Direct SNP $h^2$ with baselineLD model (liability scale for binary traits)")
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(0.02, 0.98),
        frameon=True,
        facecolor="white",
        edgecolor="black",
        fontsize=8,
        ncol=3,
    )
    ax.set_facecolor("white")
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(0.8)
    fig.tight_layout()
    png = out_dir / "baselineLD_direct_h2_vs_sheet3_v2.png"
    pdf = out_dir / "baselineLD_direct_h2_vs_sheet3_v2.pdf"
    fig.savefig(png, dpi=300)
    fig.savefig(pdf)
    plt.close(fig)
    print(f"[write] {png}", flush=True)
    print(f"[write] {pdf}", flush=True)


def main() -> int:
    args = parse_args()
    root = project_root()
    phenotypes = [p.strip() for p in args.phenotypes.split(",") if p.strip()]
    unknown = sorted(set(phenotypes) - set(PHENOTYPES))
    if unknown:
        raise ValueError(f"Unknown phenotype(s): {', '.join(unknown)}")

    required = [
        Path(args.ldsc_py),
        Path(args.baseline_dir) / "baselineLD.1.l2.ldscore.gz",
        Path(args.baseline_dir) / "1000G_Phase3_frq" / "1000G.EUR.QC.1.frq",
        Path(args.baseline_dir)
        / "1000G_Phase3_weights_hm3_no_MHC"
        / "weights.hm3_noMHC.1.l2.ldscore.gz",
        Path(args.sheet3_v2),
    ]
    missing = [str(p) for p in required if not p.exists()]
    if missing:
        raise FileNotFoundError("Missing required files:\n  " + "\n  ".join(missing))

    sheet = read_sheet3(Path(args.sheet3_v2))
    if not args.include_low_n:
        sheet_n = sheet.set_index("phenotype")["sheet3_direct_median_n"].to_dict()
        missing_n = [p for p in phenotypes if p not in sheet_n or pd.isna(sheet_n[p])]
        if missing_n:
            raise ValueError(
                "Missing sheet3_v2 direct median N for phenotype(s): " + ", ".join(missing_n)
            )
        skipped = [p for p in phenotypes if sheet_n[p] <= 5000]
        phenotypes = [p for p in phenotypes if sheet_n[p] > 5000]
        if skipped:
            print(
                "[filter] skipping direct median N <= 5000: " + ", ".join(skipped),
                flush=True,
            )

    if not args.compile_only:
        for pheno in phenotypes:
            run_ldsc(pheno, args, root)

    results = compile_results(phenotypes, args)
    write_results(results, Path(args.out_dir))
    plot_results(results, Path(args.out_dir))

    clean = int(results["ldsc_clean_exit"].fillna(False).sum())
    included = int(results["included_direct_n_gt_5000"].fillna(False).sum())
    plotted = int(
        (
            results["included_direct_n_gt_5000"].fillna(False)
            & results["baselineLD_direct_h2"].notna()
            & results["sheet3_direct_h2"].notna()
        ).sum()
    )
    print(
        f"[done] clean LDSC logs: {clean}/{len(results)}; eligible traits: {included}; plotted estimates: {plotted}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
