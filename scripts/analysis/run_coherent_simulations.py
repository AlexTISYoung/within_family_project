#!/usr/bin/env python
"""Refit existing mechanism GWAS files with the coherent covariance estimator.

No genotypes, phenotypes or GWAS estimates are regenerated. Each subprocess
performs a full 100-block refitted jackknife; scenario MCSEs use finite point
estimates, independently of whether their within-replicate SE is available.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd
import scipy

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "processed/snipar_coherent_old_finn_ukb_20260907/simulations"
BASE = ROOT / "simulation_correlate_mechanisms/results"
SELECTION = ROOT / "processed/stabilizing_selection_correlate_20260907"
LABELS = {
    "direct_only": "Direct effects only",
    "assortative_mating": "Assortative mating",
    "stabilizing_selection": "Stabilizing selection",
    "ige_positive": "Positive indirect effects",
    "ige_negative": "Negative indirect effects",
    "population_stratification": "Population stratification",
    "above_median_ascertainment": "Above-median ascertainment",
    "selection_neutral_control": "Matched neutral control",
}
NULL_NTC = {"direct_only", "selection_neutral_control"}
Z975 = 1.959963984540054


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, content):
    Path(path).write_text(json.dumps(content, indent=2, allow_nan=False) + "\n")


def dn_covariance_boundary(prefix):
    """Flag singularity of the full-fit direct/average-NTC covariance only."""
    covariance = pd.read_csv(str(prefix) + "_covariance.tsv", sep="\t", index_col=0,
                             float_precision="round_trip")
    dn = covariance.loc[["direct", "avg_NTC"], ["direct", "avg_NTC"]].to_numpy(float)
    scale = np.sqrt(np.maximum(np.diag(dn), np.finfo(float).tiny))
    eigenvalues = np.linalg.eigvalsh(dn / np.outer(scale, scale))
    return bool(eigenvalues[0] <= 1e-8 * max(eigenvalues[-1], 1e-12))


def sources(base=BASE, selection=SELECTION):
    rows = []
    for scenario in LABELS:
        for replicate in range(1, 6):
            if scenario in ("stabilizing_selection", "selection_neutral_control"):
                directory = selection / scenario / f"replicate_{replicate:02d}"
                prefix = scenario
                if json.loads((directory / "status.json").read_text())["stage"] != "complete":
                    raise ValueError(f"Selection simulation is incomplete: {directory}")
            else:
                directory = base / f"replicate_{replicate:02d}" / scenario
                prefix = {
                    "population_stratification": "population_stratification_fst001",
                    "above_median_ascertainment": "above_median_ascertainment_ige010_r0",
                }.get(scenario, scenario)
            sumstats = directory / (prefix + "_gwas_chr_1.sumstats.gz")
            ld = directory / (prefix + "_ld_chr_1.l2.ldscore.gz")
            row = dict(scenario=scenario, scenario_label=LABELS[scenario], replicate=replicate,
                       sumstats=str(sumstats), sumstats_sha256=sha256(sumstats),
                       ldscores=str(ld), ldscores_sha256=sha256(ld),
                       display_in_figure=scenario != "selection_neutral_control")
            provenance = []
            for path in (directory / "config.json", directory / (prefix + "_selection_metadata.json"),
                         directory / (prefix + "_causal_effects.txt")):
                if path.exists():
                    provenance.append(dict(path=str(path), sha256=sha256(path)))
            row["generating_source_files"] = provenance
            rows.append(row)
    return rows


def run_one(source, args, code_hashes):
    directory = args.output / source["scenario"] / f"replicate_{source['replicate']:02d}"
    directory.mkdir(parents=True, exist_ok=True)
    prefix = directory / "coherent"
    # Retain the independent-LD weights with each fit so outputs can be moved.
    ld_sidecar = directory / Path(source["ldscores"]).name
    if Path(source["ldscores"]).resolve() != ld_sidecar.resolve():
        shutil.copy2(source["ldscores"], ld_sidecar)
    command = [sys.executable, str(ROOT / "tools/snipar_coherent/correlate.py"),
               source["sumstats"], str(prefix), "--ldscores", source["ldscores"],
               "--mode", "auto", "--effect-scale", "per-allele", "--min_maf", "0.05",
               "--corr_filter", "6", "--n_blocks", "100", "--jackknife", "refit",
               "--save_delete", "--max_iter", str(args.max_iter), "--tol", "1e-7"]
    manifest = dict(source=source, command=command, estimator_sha256=code_hashes)
    manifest_path = directory / "run_manifest.json"
    if manifest_path.exists() and json.loads(manifest_path.read_text()) != manifest:
        raise ValueError(f"Source/code/options changed for {directory}; use a new output directory")
    write_json(manifest_path, manifest)
    status_path = directory / "status.json"
    if status_path.exists() and json.loads(status_path.read_text()).get("stage") == "complete":
        return dict(source, output_prefix=str(prefix), status="complete", resumed=True)
    start = time.monotonic()
    write_json(status_path, dict(stage="running", started_utc=datetime.now(timezone.utc).isoformat()))
    environment = os.environ.copy()
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                "NUMEXPR_NUM_THREADS"):
        environment[key] = "1"
    environment["PYTHONUNBUFFERED"] = "1"
    with (directory / "correlate.log").open("w") as log:
        process = subprocess.run(command, cwd=ROOT, env=environment, stdout=log, stderr=subprocess.STDOUT)
    status = dict(stage="complete" if process.returncode == 0 else "failed",
                  returncode=process.returncode, elapsed_seconds=time.monotonic() - start)
    write_json(status_path, status)
    return dict(source, output_prefix=str(prefix), status=status["stage"], resumed=False)


def aggregate(completed, out):
    rows, basis_rows, run_rows = [], [], []
    verification = dict(runs=0, metric_estimates=0, jackknife_deletions=0,
                        max_covariance_identity_absolute_error=0.0,
                        max_standard_error_absolute_error=0.0,
                        max_metric_absolute_error=0.0,
                        direct_average_ntc_boundary_fits=0)
    for source in sorted(completed, key=lambda row: (list(LABELS).index(row["scenario"]), row["replicate"])):
        prefix = source["output_prefix"]
        diagnostics = json.loads(Path(prefix + "_diagnostics.json").read_text())
        if diagnostics["input"]["mode"] != "parental" or diagnostics["jackknife"] != "refit":
            raise ValueError(f"Unexpected estimator settings: {prefix}")
        if diagnostics["n_blocks"] != 100 or not diagnostics["converged"]:
            raise ValueError(f"Incomplete full jackknife/convergence: {prefix}")
        common = dict(scenario=source["scenario"], scenario_label=source["scenario_label"],
                      replicate=source["replicate"], n_snps=diagnostics["n_snps"], n_blocks=100,
                      boundary=diagnostics["boundary"],
                      dn_covariance_boundary=dn_covariance_boundary(prefix),
                      jackknife_boundary_count=diagnostics["jackknife_boundary_count"],
                      iterations=diagnostics["iterations"],
                      jackknife_max_iterations=diagnostics["jackknife_max_iterations"],
                      display_in_figure=source["display_in_figure"],
                      output_prefix=prefix)
        run_rows.append(dict(common, common_weight_is_psd=diagnostics["common_weight_is_psd"],
                             relative_score_step=diagnostics["relative_score_step"],
                             undefined_se_metrics=";".join(diagnostics["undefined_se_metrics"]),
                             warnings=";".join(diagnostics["warnings"])))
        metrics = pd.read_csv(prefix + "_corrs.txt", sep="\t")
        deletes = pd.read_csv(prefix + "_delete.txt", sep="\t")
        if len(metrics) != 14 or len(deletes) != 100:
            raise ValueError(f"Expected 14 metrics and 100 deletions: {prefix}")
        # Independently reconstruct the published metrics and their SEs from
        # the saved covariance and deletions, without invoking estimator code.
        basis = pd.read_csv(prefix + "_basis_covariance.tsv", sep="\t", index_col=0).to_numpy()
        transform = np.array([[1, 0, 0], [0, 0.5, 0.5], [1, 0.5, 0.5]])
        expanded = transform @ basis @ transform.T
        stored = pd.read_csv(prefix + "_covariance.tsv", sep="\t", index_col=0).to_numpy()
        np.testing.assert_allclose(expanded, stored, atol=1e-14, rtol=1e-10)
        verification["max_covariance_identity_absolute_error"] = max(
            verification["max_covariance_identity_absolute_error"], float(np.max(np.abs(expanded - stored))))
        scale = max(float(np.max(np.abs(expanded))), np.finfo(float).tiny)
        eigenvalues = np.linalg.eigvalsh(basis)
        if eigenvalues[0] < -1e-8 * max(float(eigenvalues[-1]), np.finfo(float).tiny):
            raise ValueError(f"Saved covariance is materially non-PSD: {prefix}")
        verification["direct_average_ntc_boundary_fits"] += int(common["dn_covariance_boundary"])
        names = ["direct", "avg_NTC", "population"]
        expected = {}
        for a in range(3):
            for b in range(a, 3):
                key = "var_" + names[a] if a == b else "cov_" + names[a] + "_" + names[b]
                expected[key] = expanded[a, b]
        for a, b in ((0, 2), (0, 1)):
            expected["r_" + names[a] + "_" + names[b]] = (
                np.clip(expanded[a, b] / np.sqrt(expanded[a, a] * expanded[b, b]), -1, 1)
                if min(expanded[a, a], expanded[b, b]) > 1e-10 * scale else np.nan)
        for a, b in ((0, 2), (1, 2), (0, 1), (2, 0), (2, 1), (1, 0)):
            expected["sqrt_var_ratio_" + names[a] + "_" + names[b]] = (
                np.sqrt(max(expanded[a, a], 0) / expanded[b, b])
                if expanded[b, b] > 1e-10 * scale else np.nan)
        for metric in metrics.itertuples(index=False):
            np.testing.assert_allclose(metric.est, expected[metric.correlation], atol=1e-12, rtol=1e-9,
                                       equal_nan=True)
            delete_values = deletes[metric.correlation].to_numpy()
            expected_se = (np.sqrt(99 / 100 * np.sum((delete_values - delete_values.mean()) ** 2))
                           if np.isfinite(delete_values).all() and np.isfinite(metric.est) else np.nan)
            np.testing.assert_allclose(metric.SE, expected_se, atol=1e-12, rtol=1e-9, equal_nan=True)
            if np.isfinite(metric.est):
                verification["max_metric_absolute_error"] = max(verification["max_metric_absolute_error"],
                                                                 abs(float(metric.est - expected[metric.correlation])))
            if np.isfinite(metric.SE):
                verification["max_standard_error_absolute_error"] = max(
                    verification["max_standard_error_absolute_error"], abs(float(metric.SE - expected_se)))
            undefined = source["scenario"] in NULL_NTC and metric.correlation == "r_direct_avg_NTC"
            rows.append(dict(common, metric=metric.correlation, estimate=metric.est,
                             jackknife_se=metric.SE, se=metric.SE,
                             n_finite_delete_estimates=int(np.isfinite(deletes[metric.correlation]).sum()),
                             finite_estimate=bool(np.isfinite(metric.est)),
                             finite_se=bool(np.isfinite(metric.SE)),
                             display_undefined_by_model=undefined,
                             display_estimate=np.nan if undefined else metric.est,
                             display_se=np.nan if undefined else metric.SE))
        for metric in pd.read_csv(prefix + "_moments.tsv", sep="\t").itertuples(index=False):
            basis_rows.append(dict(common, moment=metric.moment, estimate=metric.est, jackknife_se=metric.SE))
        verification["runs"] += 1
        verification["metric_estimates"] += len(metrics)
        verification["jackknife_deletions"] += len(deletes)
    replicates = pd.DataFrame(rows)
    summaries = []
    for (scenario, metric), group in replicates.groupby(["scenario", "metric"], sort=False):
        points = group.loc[np.isfinite(group.estimate), "estimate"]
        standard_errors = group.loc[np.isfinite(group.jackknife_se), "jackknife_se"]
        mean = float(points.mean()) if len(points) else np.nan
        sd = float(points.std(ddof=1)) if len(points) > 1 else np.nan
        mcse = sd / np.sqrt(len(points)) if len(points) > 1 else np.nan
        undefined = bool(group.display_undefined_by_model.iloc[0])
        summaries.append(dict(scenario=scenario, scenario_label=LABELS[scenario], metric=metric,
                              metric_label=metric, mean_estimate=mean, empirical_sd=sd,
                              monte_carlo_se=mcse, mean_jackknife_se=standard_errors.mean(),
                              n_valid_replicates=len(points), n_finite_estimates=len(points),
                              n_finite_se=len(standard_errors), n_replicates=len(group),
                              n_boundary_replicates=int(group.boundary.sum()),
                              n_dn_covariance_boundary_replicates=int(group.dn_covariance_boundary.sum()),
                              n_replicates_with_boundary_deletions=int((group.jackknife_boundary_count > 0).sum()),
                              display_in_figure=bool(group.display_in_figure.iloc[0]),
                              display_undefined_by_model=undefined,
                              display_mean_estimate=np.nan if undefined else mean,
                              display_monte_carlo_se=np.nan if undefined else mcse,
                              ci_lower=mean - Z975 * mcse, ci_upper=mean + Z975 * mcse,
                              display_ci_lower=np.nan if undefined else mean - Z975 * mcse,
                              display_ci_upper=np.nan if undefined else mean + Z975 * mcse))
    outputs = {
        "simulation_replicates.tsv": replicates,
        "simulation_summary.tsv": pd.DataFrame(summaries),
        "simulation_basis_moments.tsv": pd.DataFrame(basis_rows),
        "simulation_run_diagnostics.tsv": pd.DataFrame(run_rows),
    }
    for name, frame in outputs.items():
        frame.to_csv(out / name, sep="\t", index=False, na_rep="NA")
    verification["passed"] = True
    write_json(out / "simulation_output_verification.json", verification)
    return outputs


NOTES = """# Coherent simulation reanalysis

Existing family-GWAS summary statistics were reanalysed without regenerating
simulations. All 40 runs use the direct, paternal NTC and maternal NTC vector,
its full SNP-specific sampling covariance, per-allele effects, MAF >= 0.05,
the six-SD sampling-correlation outlier filter, supplied inverse LD-score weights
(all supplied LD scores are one), and 100 fully refitted genomic jackknife blocks.
The native command writes the full covariance estimates, sampling covariances,
diagnostics and every delete estimate within each replicate directory.

Scenario summaries average all finite point estimates. Monte Carlo SE is the
sample SD of those points divided by the square root of their count. Finite
within-replicate jackknife SEs are counted separately; they do not determine
which point estimates enter scenario means. The mean jackknife SE and the
MCSE measure different uncertainties. The 95% Monte Carlo intervals are
mean +/- 1.959963984540054 MCSE. Counts are reported for every metric.

Raw estimated direct-average NTC correlations and SEs are retained for both
direct-only and matched-neutral simulations. Their generating models have
no systematic NTC signal, so the true direct-NTC correlation is undefined;
display columns mark this correlation NA without deleting the raw estimates.
Neutral controls are reported separately and are not an additional main-figure
row. Ratios remain available according to the estimator's numerical definitions.
At PSD boundaries, jackknife/Wald inference is nonregular; boundary counts and
undefined delete estimates are retained, and no invalid deletion is discarded.

The original six scenarios have five replicates of 5,000 two-offspring families
and 1,000 unlinked causal SNPs (initial direct heritability 0.5). Assortative mating
uses 20 generations and parental phenotypic correlation 0.5. Positive and negative
parental IGEs use v_indir=0.25 and direct-indirect correlation +0.5 and -0.5.
Population stratification uses Fst=0.01 and an environmental population contrast
accounting for 30% of phenotypic variance, without projecting direct effects
off the population-frequency contrast. Ascertainment uses uncorrelated parental
IGEs with v_indir=0.10 and analyses offspring above their replicate median.

The five stabilizing-selection simulations and their five matched neutral controls
are complete. Each uses 20 generations, 20,000 breeding pairs, 1,000 unlinked causal
SNPs, initial genetic and residual variances 0.5, and final samples of 5,000
two-offspring families. Gaussian viability selection has fixed optimum zero and
fitness variance 0.25; controls use survival probability one. Seeds are
2026090701 through 2026090705, matched across selection/control. Effects are not
rescaled after selection; final offspring are measured before their own selection.
No causal IGEs, population structure or assortative mating are simulated in these
runs. The supplied LD scores of one follow the existing unlinked-locus analysis
convention; selection nevertheless generates statistical LD. Final-offspring
effect-weighted off-diagonal LD contributions are negative in all five selected
replicates. This illustrative strong-selection model tests a possible signature
and is not calibrated to empirical human selection strengths.
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--base-root", type=Path, default=BASE,
                        help="Outputs of simulation_correlate_mechanisms/run_analysis.py")
    parser.add_argument("--selection-root", type=Path, default=SELECTION,
                        help="Outputs of run_stabilizing_selection_correlate.py")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--max-iter", type=int, default=100)
    args = parser.parse_args()
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    inputs = sources(args.base_root, args.selection_root)
    code_hashes = {path: sha256(ROOT / path) for path in
                   ("tools/snipar_coherent/correlate.py", "tools/snipar_coherent/estimator.py")}
    optional_kernel = ROOT / "tools/snipar_coherent/fast_kernels.py"
    if optional_kernel.exists():
        code_hashes[str(optional_kernel.relative_to(ROOT))] = sha256(optional_kernel)
    try:
        numba_version = importlib.metadata.version("numba")
    except importlib.metadata.PackageNotFoundError:
        numba_version = None
    manifest = dict(estimator="snipar_coherent", sources=inputs, estimator_sha256=code_hashes,
                    runner=str(Path(__file__).resolve()), runner_sha256=sha256(__file__),
                    source_analysis_manifest=str(args.base_root / "analysis_manifest.json"),
                    source_analysis_manifest_sha256=sha256(args.base_root / "analysis_manifest.json"),
                    selection_batch_status=str(args.selection_root / "batch_status.json"),
                    selection_batch_status_sha256=sha256(args.selection_root / "batch_status.json"),
                    selection_generation_diagnostics=str(args.selection_root / "generation_diagnostics.tsv"),
                    selection_generation_diagnostics_sha256=sha256(args.selection_root / "generation_diagnostics.tsv"),
                    python=sys.executable, python_version=sys.version,
                    versions=dict(numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__, numba=numba_version),
                    parameters=dict(n_blocks=100, jackknife="refit", min_maf=0.05, corr_filter=6,
                                    mode="auto", effect_scale="per-allele", ld_weight="inverse",
                                    max_iter=args.max_iter, tol=1e-7, workers=args.workers))
    write_json(args.output / "simulation_manifest.json", manifest)
    (args.output / "Simulation_methods_and_notes.md").write_text(NOTES)
    generation_diagnostics = pd.read_csv(args.selection_root / "generation_diagnostics.tsv", sep="\t")
    generation_diagnostics.to_csv(args.output / "selection_generation_diagnostics.tsv", sep="\t", index=False)
    generation_diagnostics[generation_diagnostics.phase == "offspring_before_selection"].to_csv(
        args.output / "selection_final_diagnostics.tsv", sep="\t", index=False)
    completed, failures = [], []
    write_json(args.output / "batch_status.json", dict(complete=False, stage="running", expected_runs=40))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_one, source, args, code_hashes) for source in inputs]
        for future in as_completed(futures):
            try:
                record = future.result()
                (completed if record["status"] == "complete" else failures).append(record)
                print(record["scenario"], record["replicate"], record["status"], flush=True)
            except Exception as error:
                failures.append(dict(error=str(error)))
                print("FAILED:", str(error), flush=True)
            write_json(args.output / "batch_status.json", dict(complete=False, stage="running", expected_runs=40,
                                                               completed_runs=len(completed), failures=failures))
    if completed:
        aggregate(completed, args.output)
    write_json(args.output / "batch_status.json", dict(complete=len(completed) == 40 and not failures,
                                                       expected_runs=40, completed_runs=len(completed),
                                                       failures=failures))
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
