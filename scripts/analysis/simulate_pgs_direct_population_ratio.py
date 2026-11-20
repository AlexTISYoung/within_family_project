#!/usr/bin/env python3
"""Validate the PGS ratio with repeated random-design sibling GLS regressions.

The parental score contains an innovation independent of the proband score.
That innovation contributes to the population model's residual covariance,
but only the two-generation residual is shared by the two estimators. The
simulation therefore checks marginal population SEs, not only conditional
sampling variation with all predictors held fixed.
"""

import argparse
import contextlib
import csv
import io
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
from scipy.sparse import block_diag, csc_matrix
from scipy.sparse.linalg import splu

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools/snipar_latest"))
from snipar import pgs


def make_covariance(n_families, variance, sibling_correlation):
    block = variance * np.array([[1., sibling_correlation],
                                 [sibling_correlation, 1.]])
    return block_diag([block] * n_families, format="csc")


def draw_siblings(rng, n_families, variance=1., correlation=.5):
    chol = np.linalg.cholesky(variance * np.array([[1., correlation],
                                                 [correlation, 1.]]))
    return (rng.normal(size=(n_families, 2)) @ chol.T).reshape(-1)


def make_fit(design, columns, y, covariance, solver=None):
    """Build genuine GLS estimates with the metadata retained by pgs.py."""
    solver = splu(csc_matrix(covariance)) if solver is None else solver
    inverse_design = solver.solve(design)
    coefficient_covariance = np.linalg.inv(design.T @ inverse_design)
    coefficients = coefficient_covariance @ (inverse_design.T @ y)
    model = SimpleNamespace(Z=design, y=y, n=len(y), V=covariance,
                            V_lu=solver, Vinv_Z=inverse_design,
                            Vinv_mat=solver.solve, Vinv_y=solver.solve(y))
    return dict(alpha=[coefficients, coefficient_covariance],
                cols=np.asarray(columns), ids=np.asarray([str(i) for i in range(len(y))]),
                model=model)


def run_scenario(name, replicates, n_families, seed, parental_effect,
                 innovation_correlation):
    rng = np.random.default_rng(seed)
    n = 2 * n_families
    direct = .55
    transmission = .65
    population = direct + transmission * parental_effect
    truth = direct / population
    direct_covariance = make_covariance(n_families, 1., .35)
    innovation_covariance = make_covariance(n_families, 1., innovation_correlation)
    population_covariance = direct_covariance + parental_effect ** 2 * innovation_covariance
    direct_solver = splu(direct_covariance)
    population_solver = splu(population_covariance)
    rows = []
    for replicate in range(replicates):
        proband = draw_siblings(rng, n_families, correlation=.5)
        covariate = rng.normal(size=n)
        parental = (transmission * proband + .25 * covariate +
                    draw_siblings(rng, n_families, correlation=innovation_correlation))
        error = draw_siblings(rng, n_families, correlation=.35)
        y = .1 + .2 * covariate + direct * proband + parental_effect * parental + error
        x1 = np.column_stack([np.ones(n), covariate, proband])
        x2 = np.column_stack([x1, parental])
        fit1 = make_fit(x1, ["intercept", "covariate", "proband"], y,
                        population_covariance, population_solver)
        fit2 = make_fit(x2, ["intercept", "covariate", "proband", "parental"], y,
                        direct_covariance, direct_solver)
        with contextlib.redirect_stdout(io.StringIO()):
            result = pgs.direct_population_ratio(fit1, fit2)
        rows.append(dict(scenario=name, replicate=replicate, truth=truth,
                         direct=result["direct"], population=result["population"],
                         ratio=result["ratio"], se=result["se"],
                         direct_se=result["direct_se"], population_se=result["population_se"],
                         covariance=result["covariance"]))
    values = {key: np.array([row[key] for row in rows])
              for key in ("direct", "population", "ratio", "se", "direct_se",
                          "population_se", "covariance")}
    empirical_covariance = np.cov(values["direct"], values["population"], ddof=1)[0, 1]
    mean_covariance = float(np.mean(values["covariance"]))
    ratio_sd = float(np.std(values["ratio"], ddof=1))
    rms_se = float(np.sqrt(np.mean(values["se"] ** 2)))
    coverage = float(np.mean(np.abs(values["ratio"] - truth) <= 1.96 * values["se"]))
    summary = dict(scenario=name, replicates=replicates, n_families=n_families,
                   seed=seed, true_direct=direct, true_population=population,
                   true_ratio=truth, mean_ratio=float(np.mean(values["ratio"])),
                   empirical_ratio_sd=ratio_sd, rms_delta_se=rms_se,
                   se_to_empirical_sd=rms_se / ratio_sd, coverage_95=coverage,
                   empirical_cross_covariance=float(empirical_covariance),
                   mean_estimated_cross_covariance=mean_covariance,
                   covariance_to_empirical=mean_covariance / empirical_covariance,
                   direct_se_to_sd=float(np.sqrt(np.mean(values["direct_se"] ** 2)) /
                                         np.std(values["direct"], ddof=1)),
                   population_se_to_sd=float(np.sqrt(np.mean(values["population_se"] ** 2)) /
                                             np.std(values["population"], ddof=1)))
    summary["passed"] = bool(.92 < summary["se_to_empirical_sd"] < 1.08 and
                             .925 < coverage < .975 and
                             .87 < summary["covariance_to_empirical"] < 1.13 and
                             .92 < summary["direct_se_to_sd"] < 1.08 and
                             .92 < summary["population_se_to_sd"] < 1.08)
    return summary, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replicates", type=int, default=4000)
    parser.add_argument("--families", type=int, default=500)
    parser.add_argument("--seed", type=int, default=20260908)
    parser.add_argument("--out", type=Path,
                        default=ROOT / "processed/pgs_direct_population_ratio_20260908/simulations")
    args = parser.parse_args()
    if args.replicates < 100 or args.families < 20:
        parser.error("Use at least 100 replicates and 20 families.")
    args.out.mkdir(parents=True, exist_ok=True)
    summaries, all_rows = [], []
    scenarios = [("proportional_covariance", .7, .35),
                 ("nonproportional_covariance", .7, .8),
                 ("no_parental_effect", 0., .35)]
    for i, (name, parental_effect, correlation) in enumerate(scenarios):
        summary, rows = run_scenario(name, args.replicates, args.families,
                                     args.seed + i, parental_effect, correlation)
        summaries.append(summary)
        all_rows.extend(rows)
        print(json.dumps(summary, sort_keys=True), flush=True)
    for filename, rows in [("summary.tsv", summaries), ("replicates.tsv", all_rows)]:
        with (args.out / filename).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
    manifest = dict(command=sys.argv, source=str(Path(pgs.__file__).resolve()),
                    assumptions="Random predictors; known GLS covariance; sibling pairs; "
                    "parental innovation independent of two-generation residual; "
                    "same participants and proband-score scale in both models.",
                    note="Variance components are held at their generating values to isolate "
                    "sampling covariance and delta-method calibration. Unit tests also fit REML.",
                    summaries=summaries, passed=all(row["passed"] for row in summaries))
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if not manifest["passed"]:
        raise SystemExit("Simulation calibration failed; inspect summary.tsv.")


if __name__ == "__main__":
    main()
