#!/usr/bin/env python3
"""Paired DGE-weight versus population-weight PGS direct/population ratios.

All four GLS models use the same phenotype observations. Their joint marginal
sampling covariance is estimated from stacked residual-score influences over
connected components of the union of the fitted kinship/family covariances.
This avoids treating the two PGIs, or their direct/population ratios, as
independent. The reported P-value tests the signed alternative that the DGE-weight
ratio is larger (Supplementary Note 6.4). This does not substitute a conditional full-model variance for a
population-model marginal variance. Scores themselves are never recomputed.
"""

import argparse
import json
from pathlib import Path
import warnings

import numpy as np
import numpy.ma as ma
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import norm

COEFFICIENTS = ["direct_weight_direct", "direct_weight_population",
                "population_weight_direct", "population_weight_population"]
RATIOS = ["direct_weight", "population_weight"]


def validate_fits(fits):
    ordered = [fits[name] for name in COEFFICIENTS]
    reference = ordered[0]
    for fit in ordered[1:]:
        if not np.array_equal(reference["ids"], fit["ids"]):
            raise ValueError("All four models must use identical individuals in identical order")
        if not np.array_equal(reference["model"].y, fit["model"].y):
            raise ValueError("All four models must use the same phenotype and scale")
    for direct, population in [(ordered[0], ordered[1]), (ordered[2], ordered[3])]:
        xi = direct["model"].Z[:, list(direct["cols"]).index("proband")]
        xj = population["model"].Z[:, list(population["cols"]).index("proband")]
        if not np.array_equal(xi, xj):
            raise ValueError("Within a PGI, both generations must use the same proband scores")
    return ordered


def union_components(fits):
    """Independent error blocks from every covariance's structural support."""
    ordered = validate_fits(fits)
    n = len(ordered[0]["ids"])
    graph = csr_matrix((n, n), dtype=bool)
    for fit in ordered:
        model = fit["model"]
        matrices = getattr(model, "_varcomp_mats", (model.V,))
        for matrix in matrices:
            support = csr_matrix(matrix).copy()
            support.eliminate_zeros()
            support.data = np.ones(support.nnz, dtype=bool)
            graph = graph.maximum(support.astype(bool))
    _, labels = connected_components(graph, directed=False)
    return labels


def gls_component_influence(fit, labels):
    """One proband-coefficient influence per independent covariance block.

    Component score is X_c' V_c^-1 (y_c-X_c beta). Its GLS bread is
    C=(X'V^-1X)^-1. Estimated Gaussian covariance parameters are first-order
    orthogonal to these mean scores under the fitted conditional mean model.
    """
    labels = np.asarray(labels)
    _, labels = np.unique(labels, return_inverse=True)
    model = fit["model"]
    beta, covariance = fit["alpha"]
    index = list(fit["cols"]).index("proband")
    weighted_residual = model.Vinv_y - model.Vinv_Z @ beta
    row_influence = (model.Z @ covariance[:, index]) * weighted_residual
    influence = np.bincount(labels, weights=row_influence)
    # Scores sum to zero at the GLS solution; centering also removes numerical
    # optimizer/linear-solver drift before the finite-cluster correction.
    return influence - np.mean(influence)


def ratio_contrast(beta, covariance, n_clusters=None):
    beta = np.asarray(beta, dtype=float)
    covariance = np.asarray(covariance, dtype=float)
    if beta.shape != (4,) or covariance.shape != (4, 4):
        raise ValueError("Expected four coefficients and a 4 by 4 covariance")
    if not np.all(np.isfinite(beta)) or not np.all(np.isfinite(covariance)):
        raise ValueError("Nonfinite coefficient or covariance")
    if np.linalg.eigvalsh(covariance).min() < -1e-10 * max(np.diag(covariance).max(), 1e-30):
        raise ValueError("Coefficient covariance must be positive semidefinite")
    d_d, p_d, d_p, p_p = beta
    result = dict(direct_weight_ratio=np.nan, population_weight_ratio=np.nan,
                  direct_weight_ratio_se=np.nan, population_weight_ratio_se=np.nan,
                  ratio_covariance=np.nan, ratio_correlation=np.nan,
                  ratio_difference=np.nan, ratio_difference_se=np.nan, z=np.nan, p=np.nan,
                  direct_weight_population_z=np.nan, population_weight_population_z=np.nan,
                  status="ok")
    if p_d == 0 or p_p == 0:
        result["status"] = "undefined_zero_denominator"
        return result, np.full((2, 2), np.nan), np.full((2, 4), np.nan)
    ratios = np.array([d_d / p_d, d_p / p_p])
    gradient = np.array([[1 / p_d, -d_d / p_d ** 2, 0., 0.],
                         [0., 0., 1 / p_p, -d_p / p_p ** 2]])
    ratio_covariance = gradient @ covariance @ gradient.T
    ses = np.sqrt(np.maximum(0., np.diag(ratio_covariance)))
    difference_gradient = gradient[0] - gradient[1]
    difference_se = np.sqrt(max(0., difference_gradient @ covariance @ difference_gradient))
    difference = ratios[0] - ratios[1]
    z = difference / difference_se if difference_se > 0 else np.nan
    result.update(direct_weight_ratio=ratios[0], population_weight_ratio=ratios[1],
                  direct_weight_ratio_se=ses[0], population_weight_ratio_se=ses[1],
                  ratio_covariance=ratio_covariance[0, 1],
                  ratio_correlation=(ratio_covariance[0, 1] / np.prod(ses)
                                     if np.prod(ses) > 0 else np.nan),
                  ratio_difference=difference, ratio_difference_se=difference_se,
                  z=z, p=norm.sf(z))
    denominator_ses = np.sqrt(np.diag(covariance)[[1, 3]])
    denominator_z = np.divide([p_d, p_p], denominator_ses,
                              out=np.full(2, np.nan), where=denominator_ses > 0)
    result["direct_weight_population_z"], result["population_weight_population_z"] = denominator_z
    flags = []
    if np.any(np.abs(denominator_z) < 1.96):
        flags.append("weak_denominator")
    if n_clusters is not None and n_clusters < 30:
        flags.append("few_clusters")
    if difference_se == 0:
        flags.append("zero_difference_variance")
    result["status"] = ";".join(flags) if flags else "ok"
    return result, ratio_covariance, gradient


def compare_fits(fits, labels=None, pgi_code="", validation_code=""):
    ordered = validate_fits(fits)
    labels = union_components(fits) if labels is None else np.asarray(labels)
    if len(labels) != len(ordered[0]["ids"]):
        raise ValueError("Component labels do not match the fitted sample")
    _, labels = np.unique(labels, return_inverse=True)
    sizes = np.bincount(labels)
    n_clusters = len(sizes)
    if n_clusters < 3:
        raise ValueError("At least three independent covariance components are needed")
    influences = np.column_stack([gls_component_influence(fit, labels) for fit in ordered])
    correction = n_clusters / (n_clusters - 1.)
    joint = influences.T @ influences * correction
    beta = np.array([fit["alpha"][0][list(fit["cols"]).index("proband")] for fit in ordered])
    comparison, ratio_covariance, gradient = ratio_contrast(beta, joint, n_clusters=n_clusters)
    comparison = dict(pgi_code=pgi_code, validation_code=validation_code,
                      n=len(labels), n_clusters=n_clusters, **comparison)
    # Compute the contrast SE from the scalar component influences to avoid
    # cancellation when the PGIs and their coefficient ratios are very similar.
    if np.all(np.isfinite(gradient)):
        contrast_influences = influences @ (gradient[0] - gradient[1])
        variance = correction * np.sum(contrast_influences ** 2)
        comparison["ratio_difference_se"] = np.sqrt(variance)
        if variance > 0:
            comparison["z"] = comparison["ratio_difference"] / np.sqrt(variance)
            comparison["p"] = norm.sf(comparison["z"])
    comparison["largest_cluster_size"] = int(sizes.max())
    comparison["largest_cluster_fraction"] = float(sizes.max() / len(labels))
    comparison["method"] = "Paired union-kinship-component GLS residual-score sandwich; delta method; G/(G-1)"
    if sizes.max() / len(labels) > .2:
        comparison["status"] = ("dominant_covariance_component" if comparison["status"] == "ok"
                                else comparison["status"] + ";dominant_covariance_component")
    comparison.update(ratio_dge=comparison["direct_weight_ratio"],
                      ratio_population=comparison["population_weight_ratio"],
                      difference=comparison["ratio_difference"],
                      se_difference=comparison["ratio_difference_se"],
                      ratio_dge_se=comparison["direct_weight_ratio_se"],
                      ratio_population_se=comparison["population_weight_ratio_se"],
                      sample_n=comparison["n"])
    diagnostics = []
    for index, (name, fit) in enumerate(zip(COEFFICIENTS, ordered)):
        term = list(fit["cols"]).index("proband")
        diagnostics.append(dict(coefficient=name, estimate=beta[index],
                                model_based_se=np.sqrt(fit["alpha"][1][term, term]),
                                sandwich_se=np.sqrt(joint[index, index]),
                                n=len(labels), n_clusters=n_clusters,
                                largest_cluster_size=int(sizes.max()),
                                singleton_clusters=int(np.sum(sizes == 1)),
                                fixed_effects=len(fit["cols"]),
                                maximum_absolute_centered_score=float(abs(influences[:, index]).max())))
    return dict(comparison=comparison, coefficient_vcov=joint, ratio_vcov=ratio_covariance,
                coefficients=beta, diagnostics=diagnostics)


def load_common_sample(args):
    from snipar import pgs
    from snipar.read import phenotype
    y = phenotype.read_phenotype(args.phenofile, column=args.phen)
    direct_pg = pgs.read_pgs(args.direct_pgs)
    population_pg = pgs.read_pgs(args.population_pgs)
    covariates = phenotype.read_covariates(args.covar, pheno_ids=y.ids) if args.covar else None
    arrays = [y, direct_pg, population_pg] + ([covariates] if covariates is not None else [])
    common = np.array([iid for iid in y.ids if all(iid in array.id_dict for array in arrays)])
    for array in arrays:
        if len(np.unique(array.ids)) != len(array.ids):
            raise ValueError("Duplicate individual IDs in an input")
        array.filter_ids(common)
    if not np.array_equal(direct_pg.fams, population_pg.fams):
        raise ValueError("The two PGI files have different family assignments")
    keep = np.isfinite(ma.filled(y.gts[:, 0], np.nan))
    if covariates is not None:
        keep &= np.all(np.isfinite(ma.filled(covariates.gts, np.nan)), axis=1)
    for pg in [direct_pg, population_pg]:
        required = ["proband", "paternal", "maternal"]
        if "parental" in pg.sid and "paternal" not in pg.sid:
            required = ["proband", "parental"]
        indices = [list(pg.sid).index(column) for column in required]
        keep &= np.all(np.isfinite(ma.filled(pg.gts[:, indices], np.nan)), axis=1)
    common = common[keep]
    for array in arrays:
        array.filter_ids(common)
    if len(common) < 30:
        raise ValueError("Fewer than 30 common complete observations")
    y.scale()
    direct_pg.scale()
    population_pg.scale()
    return y, direct_pg, population_pg, covariates


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct-pgs", required=True)
    parser.add_argument("--population-pgs", required=True)
    parser.add_argument("--phenofile", required=True)
    parser.add_argument("--phen", required=True)
    parser.add_argument("--covar")
    parser.add_argument("--grm")
    parser.add_argument("--sparse-thresh", type=float, default=.05)
    parser.add_argument("--pgi-code", required=True)
    parser.add_argument("--validation-code")
    parser.add_argument("--out", required=True)
    parser.add_argument("--robust-optimizer", action="store_true")
    args = parser.parse_args()
    from snipar import pgs, slmm
    if args.robust_optimizer:
        from run_mcs_direct_population_ratios import robust_scipy_optimize
        slmm.LinearMixedModel.scipy_optimize = robust_scipy_optimize
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    y, direct_pg, population_pg, covariates = load_common_sample(args)
    fits = {}
    for weight, pg in [("direct_weight", direct_pg), ("population_weight", population_pg)]:
        parsum = "parental" in pg.sid and "paternal" not in pg.sid
        for generation, effect in [(2, "direct"), (1, "population")]:
            fits[weight + "_" + effect] = pgs.fit_pgs_model(
                y, pg, generation, covariates=covariates, ibdrel_path=args.grm,
                sparse_thresh=args.sparse_thresh, parsum=parsum, return_fit=True,
                outprefix=args.out + "." + weight)
    result = compare_fits(fits, pgi_code=args.pgi_code,
                          validation_code=args.validation_code or args.phen)
    pd.DataFrame([result["comparison"]]).to_csv(args.out + ".comparison.tsv", sep="\t", index=False)
    pd.DataFrame(result["coefficient_vcov"], index=COEFFICIENTS, columns=COEFFICIENTS).to_csv(
        args.out + ".coefficient_vcov.tsv", sep="\t", index_label="coefficient")
    pd.DataFrame(result["ratio_vcov"], index=RATIOS, columns=RATIOS).to_csv(
        args.out + ".ratio_vcov.tsv", sep="\t", index_label="ratio")
    pd.DataFrame(result["diagnostics"]).to_csv(args.out + ".diagnostics.tsv", sep="\t", index=False)
    metadata = dict(arguments=vars(args), snipar_source=str(Path(pgs.__file__).resolve()),
                    uncertainty="Validation-sample uncertainty conditional on the previously estimated PGI weights; discovery-weight uncertainty is not included.",
                    assumptions="Independent connected covariance components; valid GLS conditional mean models; estimated covariance parameters treated by first-order orthogonality.")
    Path(args.out + ".metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(result["comparison"], indent=2))
    if result["comparison"]["status"] != "ok":
        warnings.warn("Paired PGS ratio comparison: " + result["comparison"]["status"], RuntimeWarning)


if __name__ == "__main__":
    main()
