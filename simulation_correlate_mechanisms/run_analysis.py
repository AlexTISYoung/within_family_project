#!/usr/bin/env python
"""Run and collate SNIPar correlate simulations for six analysis scenarios."""

from __future__ import annotations

import argparse
from collections import OrderedDict
import gzip
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from typing import Any

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
from pysnptools.snpreader import Bed, SnpData


ANALYSIS_DIR = Path(__file__).resolve().parent
PROJECT_DIR = ANALYSIS_DIR.parent
SNIPAR_DIR = PROJECT_DIR / "tools" / "snipar_latest"
SEED_WRAPPER = ANALYSIS_DIR / "run_seeded_simulate.py"
STRUCTURE_SCRIPT = ANALYSIS_DIR / "simulate_structured.py"
GWAS_SCRIPT = SNIPAR_DIR / "snipar" / "scripts" / "gwas.py"
CORRELATE_SCRIPT = SNIPAR_DIR / "snipar" / "scripts" / "correlate.py"

METRICS = OrderedDict(
    [
        ("r_direct_population", "Direct-population correlation"),
        ("r_direct_avg_NTC", "Direct-average NTC correlation"),
        ("reg_population_direct", "Population-on-direct regression slope"),
        (
            "v_population_uncorr_direct",
            "Proportion of population-effect variance uncorrelated with direct effects",
        ),
    ]
)

SCENARIOS = OrderedDict(
    [
        (
            "direct_only",
            {
                "label": "Direct effects only",
                "description": "Direct genetic effects only under random mating",
                "am": 0,
                "r_par": np.nan,
                "v_indir": 0.0,
                "r_dir_indir": np.nan,
                "fst": 0.0,
                "env_fraction": 0.0,
                "ascertainment_fraction": 0.0,
            },
        ),
        (
            "assortative_mating",
            {
                "label": "Assortative mating",
                "description": "Direct effects with 20 generations of phenotypic assortative mating",
                "am": 1,
                "r_par": 0.5,
                "v_indir": 0.0,
                "r_dir_indir": np.nan,
                "fst": 0.0,
                "env_fraction": 0.0,
                "ascertainment_fraction": 0.0,
            },
        ),
        (
            "ige_positive",
            {
                "label": "Positive indirect effects",
                "description": "Parental indirect genetic variance equal to one quarter of direct genetic variance; effect correlation +0.5",
                "am": 0,
                "r_par": np.nan,
                "v_indir": 0.25,
                "r_dir_indir": 0.5,
                "fst": 0.0,
                "env_fraction": 0.0,
                "ascertainment_fraction": 0.0,
            },
        ),
        (
            "ige_negative",
            {
                "label": "Negative indirect effects",
                "description": "Parental indirect genetic variance equal to one quarter of direct genetic variance; effect correlation -0.5",
                "am": 0,
                "r_par": np.nan,
                "v_indir": 0.25,
                "r_dir_indir": -0.5,
                "fst": 0.0,
                "env_fraction": 0.0,
                "ascertainment_fraction": 0.0,
            },
        ),
        (
            "population_stratification",
            {
                "label": "Population stratification",
                "description": "Two equal mating populations with Fst=0.01 and a group environmental effect explaining 30% of phenotypic variance",
                "am": 0,
                "r_par": np.nan,
                "v_indir": 0.0,
                "r_dir_indir": np.nan,
                "fst": 0.01,
                "env_fraction": 0.30,
                "ascertainment_fraction": 0.0,
            },
        ),
        (
            "above_median_ascertainment",
            {
                "label": "Above-median ascertainment",
                "description": "Direct and uncorrelated parental indirect effects; analysis restricted to offspring above the phenotype median",
                "am": 0,
                "r_par": np.nan,
                "v_indir": 0.10,
                "r_dir_indir": 0.0,
                "fst": 0.0,
                "env_fraction": 0.0,
                "ascertainment_fraction": 0.5,
            },
        ),
    ]
)


def command_environment(threads: int) -> dict[str, str]:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(SNIPAR_DIR)
    env["NUMBA_NUM_THREADS"] = str(threads)
    env["OMP_NUM_THREADS"] = str(threads)
    env["OPENBLAS_NUM_THREADS"] = str(threads)
    env["MKL_NUM_THREADS"] = str(threads)
    return env


def run_command(command: list[str], log_path: Path, threads: int) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a", encoding="utf-8") as log:
        log.write("\n$ " + " ".join(command) + "\n")
        log.flush()
        subprocess.run(
            command,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
            env=command_environment(threads),
        )


def simulation_command(
    scenario: str,
    outprefix: Path,
    seed: int,
    n_families: int,
    n_snps: int,
    h2: float,
    n_am_generations: int,
    threads: int,
) -> list[str]:
    if scenario == "population_stratification":
        return [
            sys.executable,
            str(STRUCTURE_SCRIPT),
            str(outprefix),
            "--seed",
            str(seed),
            "--nfam",
            str(n_families),
            "--n-snps",
            str(n_snps),
            "--h2",
            str(h2),
            "--fst",
            "0.01",
            "--environmental-fraction",
            "0.30",
            "--threads",
            str(threads),
        ]

    command = [
        sys.executable,
        str(SEED_WRAPPER),
        "--seed",
        str(seed),
        "--threads",
        str(threads),
        str(n_snps),
        str(h2),
        str(outprefix),
        "--nfam",
        str(n_families),
        "--save_par_gts",
    ]
    if scenario == "assortative_mating":
        command += ["--n_am", str(n_am_generations), "--r_par", "0.5"]
    elif scenario == "ige_positive":
        command += ["--n_random", "1", "--v_indir", "0.25", "--r_dir_indir", "0.5"]
    elif scenario == "ige_negative":
        command += ["--n_random", "1", "--v_indir", "0.25", "--r_dir_indir", "-0.5"]
    elif scenario == "above_median_ascertainment":
        command += ["--n_random", "1", "--v_indir", "0.10", "--r_dir_indir", "0"]
    else:
        command += ["--n_random", "1"]
    return command


def combine_native_parent_offspring_beds(outprefix: Path) -> None:
    offspring = Bed(str(outprefix) + "chr_1.bed", count_A1=True).read(dtype=np.float32)
    parents = Bed(str(outprefix) + "chr_1_par.bed", count_A1=True).read(dtype=np.float32)
    if not np.array_equal(offspring.sid, parents.sid):
        raise ValueError("Offspring and parental SNP IDs do not match")
    combined = SnpData(
        iid=np.vstack((offspring.iid, parents.iid)),
        sid=offspring.sid,
        pos=offspring.pos,
        val=np.vstack((offspring.val, parents.val)),
    )
    Bed.write(
        str(outprefix) + "chr_1_combined.bed",
        combined,
        count_A1=True,
        _require_float32_64=False,
    )
    shutil.copyfile(
        str(outprefix) + "chr_1.bim",
        str(outprefix) + "chr_1_combined.bim",
    )


def gwas_command(outprefix: Path, threads: int) -> list[str]:
    return [
        sys.executable,
        str(GWAS_SCRIPT),
        str(outprefix) + "phenotype.txt",
        "--bed",
        str(outprefix) + "chr_@_combined",
        "--pedigree",
        str(outprefix) + "pedigree.txt",
        "--grm",
        str(outprefix) + "last_gen_rel.seg",
        "--chr_range",
        "1",
        "--out",
        str(outprefix) + "gwas_chr_@",
        "--cpus",
        "1",
        "--threads",
        str(threads),
        "--batch_size",
        "250",
        "--no_hdf5_out",
    ]


def write_independent_ldscores(sumstats_path: Path, ldscore_path: Path) -> None:
    snps = pd.read_csv(
        sumstats_path,
        sep=r"\s+",
        compression="gzip",
        usecols=["SNP", "pos"],
        dtype={"SNP": str},
    )
    output = pd.DataFrame(
        {
            "CHR": np.repeat(1, snps.shape[0]),
            "SNP": snps["SNP"],
            "BP": snps["pos"],
            "L2": np.repeat(1.0, snps.shape[0]),
        }
    )
    output.to_csv(ldscore_path, sep="\t", index=False, compression="gzip")


def correlate_command(outprefix: Path, threads: int, n_blocks: int) -> list[str]:
    return [
        sys.executable,
        str(CORRELATE_SCRIPT),
        str(outprefix) + "gwas_chr_@",
        str(outprefix) + "correlate",
        "--chr_range",
        "1",
        "--ldscores",
        str(outprefix) + "ld_chr_@",
        "--n_blocks",
        str(n_blocks),
        "--threads",
        str(threads),
        "--save_delete",
    ]


def count_sumstat_snps(path: Path) -> int:
    with gzip.open(path, "rt") as handle:
        return max(sum(1 for _ in handle) - 1, 0)


def read_correlate_results(path: Path) -> pd.DataFrame:
    data = pd.read_csv(path, sep=r"\s+")
    return data.set_index("correlation")


def native_metadata(outprefix: Path) -> dict[str, Any]:
    output: dict[str, Any] = {}
    variance_path = Path(str(outprefix) + "VCs.txt")
    if variance_path.exists():
        variance = pd.read_csv(variance_path, sep=r"\s+")
        final = variance.iloc[-1]
        output["final_genetic_variance"] = float(final["v_g"])
        output["final_phenotypic_variance"] = float(final["v_y"])
        output["final_h2"] = float(final["v_g"] / final["v_y"])
        output["realized_parent_direct_score_correlation"] = float(final["r_delta"])
        if "v_eg" in final.index:
            output["realized_parental_ige_variance"] = float(final["v_eg"])
            output["realized_direct_ige_covariance_component"] = float(final["c_ge"])

    causal_path = Path(str(outprefix) + "causal_effects.txt")
    if causal_path.exists():
        causal = pd.read_csv(causal_path, sep=r"\s+")
        if "indirect" in causal.columns:
            direct = pd.to_numeric(causal["direct"])
            indirect = pd.to_numeric(causal["indirect"])
            output["realized_direct_indirect_effect_correlation"] = float(
                np.corrcoef(direct, indirect)[0, 1]
            )
            output["realized_indirect_direct_effect_variance_ratio"] = float(
                np.var(indirect) / np.var(direct)
            )
    log_path = outprefix.parent / "pipeline.log"
    if log_path.exists():
        parental_correlations = re.findall(
            r"Parental phenotypic correlation: ([+-]?[0-9.]+)",
            log_path.read_text(encoding="utf-8"),
        )
        if parental_correlations:
            output["realized_final_parental_phenotypic_correlation"] = float(
                parental_correlations[-1]
            )
    return output


def structure_metadata(outprefix: Path) -> dict[str, Any]:
    path = Path(str(outprefix) + "structure_metadata.json")
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def apply_above_median_ascertainment(outprefix: Path) -> None:
    phenotype_path = Path(str(outprefix) + "phenotype.txt")
    full_phenotype_path = Path(str(outprefix) + "phenotype_full.txt")
    metadata_path = Path(str(outprefix) + "ascertainment_metadata.json")
    if metadata_path.exists():
        return

    source_path = full_phenotype_path if full_phenotype_path.exists() else phenotype_path
    phenotype = pd.read_csv(source_path, sep=r"\s+", dtype={"FID": str, "IID": str})
    if not full_phenotype_path.exists():
        shutil.copyfile(phenotype_path, full_phenotype_path)
    threshold = float(phenotype["phenotype"].median())
    retained = phenotype.loc[phenotype["phenotype"] > threshold].copy()
    retained.to_csv(phenotype_path, sep="\t", index=False)
    metadata = {
        "ascertainment_rule": "offspring phenotype greater than replicate-specific median",
        "ascertainment_threshold": threshold,
        "n_offspring_before_ascertainment": int(phenotype.shape[0]),
        "n_offspring_after_ascertainment": int(retained.shape[0]),
        "realized_ascertainment_fraction": float(retained.shape[0] / phenotype.shape[0]),
    }
    with metadata_path.open("w", encoding="utf-8") as handle:
        json.dump(metadata, handle, indent=2)


def ascertainment_metadata(outprefix: Path) -> dict[str, Any]:
    metadata = native_metadata(outprefix)
    path = Path(str(outprefix) + "ascertainment_metadata.json")
    with path.open(encoding="utf-8") as handle:
        metadata.update(json.load(handle))
    return metadata


def clean_large_intermediates(outprefix: Path) -> None:
    suffixes = [
        "chr_1.bed",
        "chr_1.bim",
        "chr_1.fam",
        "chr_1_par.bed",
        "chr_1_par.bim",
        "chr_1_par.fam",
        "chr_1_combined.bed",
        "chr_1_combined.bim",
        "chr_1_combined.fam",
        "phased_impute_chr_1.hdf5",
        "pedigree.txt",
        "chr_1.segments.gz",
        "last_gen_rel.seg",
    ]
    for suffix in suffixes:
        path = Path(str(outprefix) + suffix)
        if path.exists():
            path.unlink()


def run_replicate_scenario(
    results_dir: Path,
    replicate: int,
    scenario: str,
    seed: int,
    n_families: int,
    n_snps: int,
    h2: float,
    n_am_generations: int,
    n_blocks: int,
    threads: int,
    keep_intermediates: bool,
) -> list[dict[str, Any]]:
    scenario_dir = results_dir / f"replicate_{replicate:02d}" / scenario
    scenario_dir.mkdir(parents=True, exist_ok=True)
    prefix_name = (
        "population_stratification_fst001"
        if scenario == "population_stratification"
        else (
            "above_median_ascertainment_ige010_r0"
            if scenario == "above_median_ascertainment"
            else scenario
        )
    )
    outprefix = scenario_dir / f"{prefix_name}_"
    log_path = scenario_dir / "pipeline.log"
    corrs_path = Path(str(outprefix) + "correlate_corrs.txt")
    sumstats_path = Path(str(outprefix) + "gwas_chr_1.sumstats.gz")

    if not corrs_path.exists():
        if not sumstats_path.exists():
            combined_bed_path = Path(str(outprefix) + "chr_1_combined.bed")
            if not combined_bed_path.exists():
                offspring_bed_path = Path(str(outprefix) + "chr_1.bed")
                if scenario == "population_stratification" or not offspring_bed_path.exists():
                    run_command(
                        simulation_command(
                            scenario,
                            outprefix,
                            seed,
                            n_families,
                            n_snps,
                            h2,
                            n_am_generations,
                            threads,
                        ),
                        log_path,
                        threads,
                    )
                if scenario != "population_stratification":
                    combine_native_parent_offspring_beds(outprefix)
            if scenario == "above_median_ascertainment":
                apply_above_median_ascertainment(outprefix)
            run_command(gwas_command(outprefix, threads), log_path, threads)
        ldscore_path = Path(str(outprefix) + "ld_chr_1.l2.ldscore.gz")
        if not ldscore_path.exists():
            write_independent_ldscores(sumstats_path, ldscore_path)
        run_command(correlate_command(outprefix, threads, n_blocks), log_path, threads)

    results = read_correlate_results(corrs_path)
    if scenario == "population_stratification":
        metadata = structure_metadata(outprefix)
    elif scenario == "above_median_ascertainment":
        metadata = ascertainment_metadata(outprefix)
    else:
        metadata = native_metadata(outprefix)
    rows = []
    for metric, metric_label in METRICS.items():
        estimate = float(results.loc[metric, "est"])
        jackknife_se = float(results.loc[metric, "SE"])
        if scenario == "direct_only" and metric == "r_direct_avg_NTC":
            estimate = np.nan
            jackknife_se = np.nan
        row = {
            "replicate": replicate,
            "scenario": scenario,
            "scenario_label": SCENARIOS[scenario]["label"],
            "metric": metric,
            "metric_label": metric_label,
            "estimate": estimate,
            "jackknife_se": jackknife_se,
            "seed": seed,
            "n_families": n_families,
            "n_offspring": 2 * n_families,
            "n_offspring_analyzed": int(
                metadata.get("n_offspring_after_ascertainment", 2 * n_families)
            ),
            "n_snps_simulated": n_snps,
            "n_snps_in_sumstats": count_sumstat_snps(sumstats_path),
            "base_h2": h2,
        }
        row.update(metadata)
        rows.append(row)

    if not keep_intermediates:
        clean_large_intermediates(outprefix)
    return rows


def summarize_results(replicates: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for scenario, scenario_config in SCENARIOS.items():
        for metric, metric_label in METRICS.items():
            subset = replicates.loc[
                (replicates["scenario"] == scenario) & (replicates["metric"] == metric)
            ]
            valid = subset.loc[
                np.isfinite(subset["estimate"]) & np.isfinite(subset["jackknife_se"])
            ]
            n_valid = valid.shape[0]
            mean_estimate = float(valid["estimate"].mean()) if n_valid else np.nan
            empirical_sd = float(valid["estimate"].std(ddof=1)) if n_valid > 1 else np.nan
            monte_carlo_se = empirical_sd / math.sqrt(n_valid) if n_valid > 1 else np.nan
            mean_jackknife_se = (
                float(valid.loc[np.isfinite(valid["jackknife_se"]), "jackknife_se"].mean())
                if n_valid
                else np.nan
            )
            rows.append(
                {
                    "scenario": scenario,
                    "scenario_label": scenario_config["label"],
                    "metric": metric,
                    "metric_label": metric_label,
                    "mean_estimate": mean_estimate,
                    "empirical_sd": empirical_sd,
                    "monte_carlo_se": monte_carlo_se,
                    "mean_jackknife_se": mean_jackknife_se,
                    "n_valid_replicates": n_valid,
                    "n_replicates": subset.shape[0],
                }
            )
    return pd.DataFrame(rows)


def methods_text(args: argparse.Namespace) -> str:
    return f"""Simulation analysis of mechanisms affecting population and direct genetic effects

We used the SNIPar phenotype simulator and correlation estimator to examine how assortative mating, parental indirect genetic effects, and population stratification affect relationships among direct genetic effects (DGEs), population effects, and average non-transmitted coefficients (NTCs). We performed {args.replicates} independent simulation replicates for each scenario. Each replicate contained {args.n_families:,} nuclear families with two genotyped offspring ({2 * args.n_families:,} offspring in total) and {args.n_snps:,} independent causal SNPs. Founder minor-allele frequencies were sampled using SNIPar's default distribution, which has density proportional to 1/p and a minimum minor-allele frequency of 0.05. Direct SNP effects were sampled from a normal distribution and rescaled so that the direct genetic component explained 50% of phenotypic variance in the initial random-mating population (h2=0.5).

We considered six scenarios. The baseline phenotype was affected only by DGEs under random mating. For assortative mating, we simulated {args.n_am_generations} generations of phenotypic assortment, pairing parents to obtain a parental phenotypic correlation of 0.5; this number of generations was used to approach equilibrium. For the two parental indirect-genetic-effect scenarios, the combined parental indirect genetic component was scaled to have variance equal to one quarter of the direct genetic variance (SNIPar option v_indir=0.25). Per-SNP direct and indirect effects were sampled with correlations of +0.5 and -0.5, respectively. Residual variance was set by SNIPar after accounting for the specified direct, indirect, and direct-indirect covariance components.

For the population-stratification scenario, we simulated two equally sized subpopulations that mated only within subpopulation. The same direct-effect vector was used in both groups. Starting from common ancestral frequencies, we generated SNP-specific, oppositely directed allele-frequency contrasts on the logit scale and numerically scaled the contrasts so that the realized genome-wide ratio of between-subpopulation allele-frequency variance to p(1-p) was Fst=0.01. Direct effects were sampled independently of population structure. The sampled direct-effect vector was used without projection or residualization against either the allele-frequency contrast or its expected confounding-effect shape, thereby retaining finite-locus chance covariance between direct and confounding effects. We added a binary subpopulation environmental component to the phenotype. Its coefficient was solved from the realized data so that Var(E_group)/Var(Y)=0.30 after adding the component. This calibration retains the direct genetic and individual environmental components generated under the base h2=0.5 model; consequently, the direct genetic fraction of the final structured phenotype is lower than 0.5.

For the ascertainment scenario, we generated a random-mating phenotype with the same DGE variance as the baseline and added parental indirect genetic effects with variance equal to 10% of the direct-effect heritability (SNIPar option v_indir=0.1). Given the base h2 of 0.5, this specified parental indirect-effect variance of 0.05 on the unit phenotypic-variance scale. Direct and indirect SNP effects were sampled independently (r_dir_indir=0). Within each replicate, we calculated the median phenotype across all {2 * args.n_families:,} offspring and retained only offspring with phenotypes strictly above the median for association analysis. This retained {args.n_families:,} offspring per replicate. Parental genotypes, pedigrees, and relationship information remained available to the family-based model, and no correction for phenotype-dependent ascertainment was applied.

For each replicate, SNIPar generated phased genotypes for two siblings and both parents in every family. We combined offspring and parental genotypes and analyzed the simulated phenotype using SNIPar gwas.py with the complete-trio design and GRM, sibship, and residual variance components. The simulated sparse relationship file supplied the pairwise relationships used for the GRM component. The fitted parameterization yielded a DGE and separate paternal and maternal coefficients for each SNP. SNIPar defined the average NTC as the mean of the paternal and maternal coefficients and the corresponding population effect as the DGE plus the average NTC. We then applied correlate.py to estimate (i) the correlation between DGEs and population effects, (ii) the correlation between DGEs and average NTCs, (iii) the regression coefficient of population effects on DGEs, and (iv) the proportion of population-effect variance uncorrelated with DGEs. Correlate.py adjusted the SNP-effect moments for the SNP-specific sampling variances and covariances. SNPs with minor-allele frequency below 0.05 were excluded and SNPs with sampling correlations more than six standard deviations from the mean were removed. Because all simulated SNPs were generated independently, their LD scores were set to one. Standard errors were estimated using a {args.n_blocks}-block SNP jackknife.

The supplementary table reports the arithmetic mean of each correlate.py estimate across valid simulation replicates, its empirical between-replicate standard deviation, the Monte Carlo standard error of the mean, and the mean block-jackknife standard error. A replicate was considered valid for a quantity only when both its estimate and jackknife standard error were finite; the number of valid replicates is reported. The direct-average NTC correlation is undefined when genome-wide average-NTC variance is zero and was therefore set to missing for the DGE-only baseline scenario. Other estimates that depended on non-positive sampling-error-corrected variance estimates were also treated as missing.
"""


def style_workbook(workbook: Workbook) -> None:
    dark_fill = PatternFill("solid", fgColor="1F4E78")
    mid_fill = PatternFill("solid", fgColor="D9EAF7")
    light_fill = PatternFill("solid", fgColor="EEF5FA")
    white_font = Font(color="FFFFFF", bold=True)
    thin_gray = Side(style="thin", color="B7C9D6")

    for sheet in workbook.worksheets:
        sheet.freeze_panes = "A3" if sheet.title == "Results" else "A2"
        sheet.sheet_view.showGridLines = False
        for cell in sheet[1]:
            if cell.value is not None:
                cell.fill = dark_fill
                cell.font = white_font
                cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        if sheet.title == "Results":
            for cell in sheet[2]:
                if cell.value is not None:
                    cell.fill = mid_fill
                    cell.font = Font(bold=True)
                    cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        for row in sheet.iter_rows():
            for cell in row:
                cell.border = Border(bottom=thin_gray)
                if cell.row > (2 if sheet.title == "Results" else 1):
                    cell.alignment = Alignment(vertical="top", wrap_text=True)
        for row_number in range(3 if sheet.title == "Results" else 2, sheet.max_row + 1):
            if row_number % 2 == 1:
                for cell in sheet[row_number]:
                    cell.fill = light_fill


def write_workbook(
    path: Path,
    replicates: pd.DataFrame,
    summary: pd.DataFrame,
    args: argparse.Namespace,
    methods: str,
) -> None:
    workbook = Workbook()
    results_sheet = workbook.active
    results_sheet.title = "Results"

    parameter_headers = [
        "Scenario",
        "Description",
        "Replicates",
        "Families per replicate",
        "SNPs per replicate",
        "AM parental r",
        "Parental IGE variance / DGE variance",
        "DGE-IGE effect r",
        "Fst",
        "Environmental variance fraction",
        "Ascertainment retained fraction",
    ]
    subheaders = [
        "Mean estimate",
        "Empirical SD",
        "Monte Carlo SE",
        "Mean jackknife SE",
        "Valid replicates",
    ]
    metric_count = len(METRICS)
    results_sheet.merge_cells(start_row=1, start_column=1, end_row=1, end_column=len(parameter_headers))
    results_sheet.cell(1, 1, "Simulation parameters")
    for column, header in enumerate(parameter_headers, start=1):
        results_sheet.cell(2, column, header)
    start_column = len(parameter_headers) + 1
    for metric_index, (_, metric_label) in enumerate(METRICS.items()):
        first = start_column + metric_index * len(subheaders)
        last = first + len(subheaders) - 1
        results_sheet.merge_cells(start_row=1, start_column=first, end_row=1, end_column=last)
        results_sheet.cell(1, first, metric_label)
        for offset, subheader in enumerate(subheaders):
            results_sheet.cell(2, first + offset, subheader)

    for row_index, (scenario, config) in enumerate(SCENARIOS.items(), start=3):
        parameter_values = [
            config["label"],
            config["description"],
            args.replicates,
            args.n_families,
            args.n_snps,
            config["r_par"],
            config["v_indir"],
            config["r_dir_indir"],
            config["fst"],
            config["env_fraction"],
            config["ascertainment_fraction"],
        ]
        for column, value in enumerate(parameter_values, start=1):
            results_sheet.cell(row_index, column, value)
        for metric_index, metric in enumerate(METRICS):
            metric_summary = summary.loc[
                (summary["scenario"] == scenario) & (summary["metric"] == metric)
            ].iloc[0]
            values = [
                metric_summary["mean_estimate"],
                metric_summary["empirical_sd"],
                metric_summary["monte_carlo_se"],
                metric_summary["mean_jackknife_se"],
                metric_summary["n_valid_replicates"],
            ]
            first = start_column + metric_index * len(subheaders)
            for offset, value in enumerate(values):
                results_sheet.cell(row_index, first + offset, value)

    note_row = 3 + len(SCENARIOS) + 1
    note = (
        "Notes: Estimates are arithmetic means across independent replicates. Empirical SD is the between-replicate standard deviation; "
        "Monte Carlo SE is empirical SD/sqrt(number of valid replicates); mean jackknife SE is the mean SNIPar block-jackknife SE. "
        "A replicate is valid for pooling only when both its estimate and jackknife SE are finite. "
        "The population-on-direct slope is the regression of population effects on direct effects. Missing direct-average NTC correlations "
        "indicate that the sampling-error-corrected average-NTC variance was non-positive, as expected when the true average NTC is zero."
    )
    results_sheet.merge_cells(
        start_row=note_row,
        start_column=1,
        end_row=note_row + 2,
        end_column=start_column + len(subheaders) * metric_count - 1,
    )
    results_sheet.cell(note_row, 1, note)
    results_sheet.cell(note_row, 1).alignment = Alignment(wrap_text=True, vertical="top")

    detail_sheet = workbook.create_sheet("Replicate results")
    detail_columns = [
        "scenario_label",
        "replicate",
        "metric_label",
        "estimate",
        "jackknife_se",
        "seed",
        "n_families",
        "n_offspring",
        "n_offspring_analyzed",
        "n_snps_simulated",
        "n_snps_in_sumstats",
        "final_h2",
        "realized_parent_direct_score_correlation",
        "realized_final_parental_phenotypic_correlation",
        "realized_parental_ige_variance",
        "realized_direct_ige_covariance_component",
        "realized_direct_indirect_effect_correlation",
        "realized_indirect_direct_effect_variance_ratio",
        "realized_fst",
        "realized_environmental_variance_fraction",
        "group_environmental_mean_difference",
        "direct_score_group_mean_difference",
        "weighted_direct_confounding_effect_covariance",
        "direct_confounding_effect_correlation",
        "ascertainment_threshold",
        "n_offspring_before_ascertainment",
        "n_offspring_after_ascertainment",
        "realized_ascertainment_fraction",
    ]
    existing_detail_columns = [column for column in detail_columns if column in replicates.columns]
    for column, name in enumerate(existing_detail_columns, start=1):
        detail_sheet.cell(1, column, name)
    for row_index, row in enumerate(replicates[existing_detail_columns].itertuples(index=False), start=2):
        for column, value in enumerate(row, start=1):
            detail_sheet.cell(row_index, column, value)
    detail_sheet.auto_filter.ref = detail_sheet.dimensions

    settings_sheet = workbook.create_sheet("Scenario settings")
    settings_headers = [
        "Scenario",
        "Assortative mating",
        "Parental phenotypic correlation",
        "AM generations",
        "Parental IGE variance / DGE variance",
        "DGE-IGE effect correlation",
        "Fst",
        "Environmental variance fraction",
        "Ascertainment retained fraction",
        "Base direct h2",
        "Families per replicate",
        "Offspring per replicate",
        "SNPs",
        "Replicates",
        "Jackknife blocks",
    ]
    for column, name in enumerate(settings_headers, start=1):
        settings_sheet.cell(1, column, name)
    for row_index, (_, config) in enumerate(SCENARIOS.items(), start=2):
        values = [
            config["label"],
            "Yes" if config["am"] else "No",
            config["r_par"],
            args.n_am_generations if config["am"] else 0,
            config["v_indir"],
            config["r_dir_indir"],
            config["fst"],
            config["env_fraction"],
            config["ascertainment_fraction"],
            args.h2,
            args.n_families,
            2 * args.n_families,
            args.n_snps,
            args.replicates,
            args.n_blocks,
        ]
        for column, value in enumerate(values, start=1):
            settings_sheet.cell(row_index, column, value)

    methods_sheet = workbook.create_sheet("Methods")
    methods_sheet.cell(1, 1, "Methods text")
    for row_index, paragraph in enumerate(methods.strip().split("\n\n"), start=2):
        methods_sheet.cell(row_index, 1, paragraph)
        methods_sheet.cell(row_index, 1).alignment = Alignment(wrap_text=True, vertical="top")
        methods_sheet.row_dimensions[row_index].height = max(45, min(180, 15 * (len(paragraph) // 110 + 1)))

    style_workbook(workbook)
    results_sheet.auto_filter.ref = f"A2:{get_column_letter(results_sheet.max_column)}{2 + len(SCENARIOS)}"
    results_sheet.column_dimensions["A"].width = 26
    results_sheet.column_dimensions["B"].width = 48
    for column in range(3, results_sheet.max_column + 1):
        results_sheet.column_dimensions[get_column_letter(column)].width = 16
    for sheet in (detail_sheet, settings_sheet):
        for column in range(1, sheet.max_column + 1):
            max_length = max(len(str(sheet.cell(row, column).value or "")) for row in range(1, min(sheet.max_row, 100) + 1))
            sheet.column_dimensions[get_column_letter(column)].width = min(max(max_length + 2, 12), 34)
    methods_sheet.column_dimensions["A"].width = 120

    for sheet in (results_sheet, detail_sheet):
        for row in sheet.iter_rows():
            for cell in row:
                if isinstance(cell.value, float):
                    cell.number_format = "0.0000"
    workbook.save(path)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--outdir", type=Path, default=ANALYSIS_DIR / "results")
    parser.add_argument("--replicates", type=int, default=3)
    parser.add_argument("--n-families", type=int, default=10_000)
    parser.add_argument("--n-snps", type=int, default=1_000)
    parser.add_argument("--h2", type=float, default=0.5)
    parser.add_argument("--n-am-generations", type=int, default=20)
    parser.add_argument("--n-blocks", type=int, default=100)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--base-seed", type=int, default=2_026_090_100)
    parser.add_argument("--keep-intermediates", action="store_true")
    args = parser.parse_args()
    args.outdir = args.outdir.resolve()
    args.outdir.mkdir(parents=True, exist_ok=True)

    manifest = {
        "replicates": args.replicates,
        "n_families": args.n_families,
        "n_snps": args.n_snps,
        "h2": args.h2,
        "n_am_generations": args.n_am_generations,
        "n_blocks": args.n_blocks,
        "threads": args.threads,
        "base_seed": args.base_seed,
        "snipar_source": str(SNIPAR_DIR),
        "scenarios": SCENARIOS,
    }
    with (args.outdir / "analysis_manifest.json").open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, default=lambda value: None if pd.isna(value) else value)

    rows: list[dict[str, Any]] = []
    for replicate in range(1, args.replicates + 1):
        for scenario_index, scenario in enumerate(SCENARIOS):
            seed = args.base_seed + replicate * 100 + scenario_index
            print(f"Replicate {replicate}/{args.replicates}: {SCENARIOS[scenario]['label']}", flush=True)
            rows.extend(
                run_replicate_scenario(
                    args.outdir,
                    replicate,
                    scenario,
                    seed,
                    args.n_families,
                    args.n_snps,
                    args.h2,
                    args.n_am_generations,
                    args.n_blocks,
                    args.threads,
                    args.keep_intermediates,
                )
            )

    replicates = pd.DataFrame(rows)
    summary = summarize_results(replicates)
    replicates.to_csv(args.outdir / "replicate_results.tsv", sep="\t", index=False, na_rep="NA")
    summary.to_csv(args.outdir / "summary_results.tsv", sep="\t", index=False, na_rep="NA")
    methods = methods_text(args)
    (args.outdir / "methods.md").write_text(methods, encoding="utf-8")
    write_workbook(
        args.outdir / "SNIPar_correlate_simulation_supplementary_table.xlsx",
        replicates,
        summary,
        args,
        methods,
    )
    print(f"Results written to {args.outdir}", flush=True)


if __name__ == "__main__":
    main()
