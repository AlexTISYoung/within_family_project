#!/usr/bin/env python3
"""Known-truth repeated validation-sample simulations for paired PGI ratios."""
import argparse
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.sparse.linalg import splu
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools/snipar_latest"))


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


COMPARE = load("paired_pgs_comparison", "scripts/fpgs/compare_mcs_pgs_ratios.py")
SIM = load("pgs_ratio_base_simulation", "scripts/analysis/simulate_pgs_direct_population_ratio.py")

SIGMA = np.array([[1., .6, .75, .45], [.6, 1., .45, .6],
                  [.75, .45, 1., .6], [.45, .6, .6, 1.]])


def generating_models(theta, families):
    total_variance = theta @ SIGMA @ theta + 1.
    associations = SIGMA @ theta
    models = []
    for selected in [[0, 1], [0], [2, 3], [2]]:
        conditional = np.linalg.solve(SIGMA[np.ix_(selected, selected)], associations[selected])
        residual_variance = total_variance - associations[selected] @ conditional
        covariance = SIM.make_covariance(families, residual_variance, .35)
        models.append(dict(selected=selected, beta=conditional, covariance=covariance,
                           solver=splu(covariance)))
    return models


def draw_fits(rng, theta, families, models):
    n = 2 * families
    independent = rng.normal(size=(families, 2, 4))
    independent[:, 1] = .35 * independent[:, 0] + np.sqrt(1 - .35 ** 2) * independent[:, 1]
    scores = independent.reshape(n, 4) @ np.linalg.cholesky(SIGMA).T
    y = .2 + scores @ theta + SIM.draw_siblings(rng, families, correlation=.35)
    fits = {}
    for name, model in zip(COMPARE.COEFFICIENTS, models):
        selected = model["selected"]
        design = np.column_stack([np.ones(n), scores[:, selected]])
        cols = ["intercept", "proband"] + (["parental"] if len(selected) == 2 else [])
        fits[name] = SIM.make_fit(design, cols, y, model["covariance"], model["solver"])
    return fits


def run_scenario(name, theta, repetitions, families, seed):
    rng = np.random.default_rng(seed)
    models = generating_models(theta, families)
    beta = np.array([model["beta"][0] for model in models])
    ratio_truth = beta[[0, 2]] / beta[[1, 3]]
    difference_truth = ratio_truth[0] - ratio_truth[1]
    labels = np.repeat(np.arange(families), 2)
    records = []
    for replicate in range(repetitions):
        fits = draw_fits(rng, theta, families, models)
        result = COMPARE.compare_fits(fits, labels=labels)["comparison"]
        records.append(dict(scenario=name, replicate=replicate,
                            ratio_dge=result["ratio_dge"], ratio_population=result["ratio_population"],
                            difference=result["difference"], se_difference=result["se_difference"],
                            ratio_dge_se=result["ratio_dge_se"], ratio_population_se=result["ratio_population_se"],
                            # Note 6.5 calibrates a two-sided 5% test; the empirical
                            # comparison in Note 6.4 uses a signed one-sided test.
                            ratio_covariance=result["ratio_covariance"],
                            p_two_sided=2 * norm.sf(abs(result["z"])), status=result["status"]))
    frame = pd.DataFrame(records)
    rms_se = np.sqrt(np.mean(frame.se_difference ** 2))
    empirical_sd = frame.difference.std(ddof=1)
    coverage = np.mean(np.abs(frame.difference - difference_truth) <= 1.96 * frame.se_difference)
    covariance = np.cov(frame.ratio_dge, frame.ratio_population)[0, 1]
    summary = dict(scenario=name, seed=seed, replicates=repetitions, n_families=families,
                   true_ratio_dge=ratio_truth[0], true_ratio_population=ratio_truth[1],
                   true_difference=difference_truth, mean_difference=frame.difference.mean(),
                   empirical_difference_sd=empirical_sd, rms_difference_se=rms_se,
                   se_to_empirical_sd=rms_se / empirical_sd, coverage_95=coverage,
                   ratio_covariance_empirical=covariance,
                   mean_estimated_ratio_covariance=frame.ratio_covariance.mean(),
                   ratio_covariance_calibration=frame.ratio_covariance.mean() / covariance,
                   rejection_p05=np.mean(frame.p_two_sided < .05),
                   non_ok_fraction=np.mean(frame.status != "ok"))
    summary["passed"] = bool(.92 < summary["se_to_empirical_sd"] < 1.08 and
                             .925 < coverage < .975 and
                             .85 < summary["ratio_covariance_calibration"] < 1.15)
    return summary, frame


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replicates", type=int, default=3000)
    parser.add_argument("--families", type=int, default=500)
    parser.add_argument("--seed", type=int, default=20260909)
    parser.add_argument("--out", type=Path, default=ROOT / "processed/mcs_paired_ratio_comparison_20260909/linear_simulations")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    scenarios = [("equal_ratio", np.array([.35, .2, .35, .2])),
                 ("different_ratio", np.array([.7, .5, 0., 0.]))]
    summaries, frames = [], []
    for index, (name, theta) in enumerate(scenarios):
        summary, frame = run_scenario(name, theta, args.replicates, args.families, args.seed + index)
        summaries.append(summary)
        frames.append(frame)
        print(json.dumps(summary), flush=True)
    pd.DataFrame(summaries).to_csv(args.out / "summary.tsv", sep="\t", index=False)
    pd.concat(frames, ignore_index=True).to_csv(args.out / "replicates.tsv", sep="\t", index=False)
    (args.out / "metadata.json").write_text(json.dumps(dict(arguments=vars(args),
      assumption="Known GLS covariance per model, redrawn correlated PGIs and phenotype each replicate, independent sibling-pair blocks. Discovery weights held fixed.",
      source=str(ROOT / "scripts/fpgs/compare_mcs_pgs_ratios.py"),
      passed=all(summary["passed"] for summary in summaries)), default=str, indent=2) + "\n")
    if not all(summary["passed"] for summary in summaries):
        raise SystemExit("Paired-ratio simulation calibration failed")


if __name__ == "__main__":
    main()
