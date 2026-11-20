import importlib.util
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csc_matrix
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("paired_ratio_simulation", ROOT / "scripts/analysis/simulate_paired_pgs_ratio_comparison.py")
SIM = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SIM)
COMPARE = SIM.COMPARE


def example_fits(families=60):
    theta = np.array([.35, .2, .35, .2])
    return SIM.draw_fits(np.random.default_rng(51), theta, families,
                         SIM.generating_models(theta, families))


def test_component_gls_influence_matches_explicit_block_score_bread():
    fits = example_fits()
    fit = fits[COMPARE.COEFFICIENTS[0]]
    model = fit["model"]
    residual = model.y - model.Z @ fit["alpha"][0]
    expected = []
    for start in range(0, 120, 2):
        ix = slice(start, start + 2)
        score = model.Z[ix].T @ np.linalg.solve(model.V[ix, ix].toarray(), residual[ix])
        expected.append((fit["alpha"][1] @ score)[1])
    expected = np.array(expected)
    expected -= expected.mean()
    actual = COMPARE.gls_component_influence(fit, np.repeat(np.arange(60), 2))
    np.testing.assert_allclose(actual, expected, rtol=1e-11, atol=1e-13)


def test_components_include_union_edges_from_different_models():
    fits = example_fits()
    fit = fits[COMPARE.COEFFICIENTS[0]]
    extra = csc_matrix(([.1, .1], ([1, 2], [2, 1])), shape=(120, 120))
    fit["model"]._varcomp_mats = (fit["model"].V, extra)
    labels = COMPARE.union_components(fits)
    assert labels[0] == labels[1] == labels[2] == labels[3]
    assert labels[3] != labels[4]
    assert len(np.unique(labels)) == 59


def test_paired_ratio_gradient_matches_finite_difference_and_all_covariances():
    beta = np.array([.4, .6, .5, .9])
    rng = np.random.default_rng(2)
    a = rng.normal(size=(4, 4))
    covariance = a @ a.T * .0001
    result, ratios_covariance, gradients = COMPARE.ratio_contrast(beta, covariance)
    finite = []
    for column in range(4):
        upper, lower = beta.copy(), beta.copy()
        upper[column] += 1e-6
        lower[column] -= 1e-6
        finite.append(((upper[0] / upper[1] - upper[2] / upper[3]) -
                       (lower[0] / lower[1] - lower[2] / lower[3])) / 2e-6)
    np.testing.assert_allclose(gradients[0] - gradients[1], finite, rtol=1e-8)
    expected_variance = np.array(finite) @ covariance @ np.array(finite)
    np.testing.assert_allclose(result["ratio_difference_se"] ** 2, expected_variance, rtol=1e-8)
    np.testing.assert_allclose(result["ratio_difference_se"] ** 2,
                               np.array([1, -1]) @ ratios_covariance @ np.array([1, -1]))


def test_signed_alternative_changes_tail_when_weight_order_is_reversed():
    beta = np.array([.4, .6, .5, .9])
    covariance = np.eye(4) * .001
    positive, _, _ = COMPARE.ratio_contrast(beta, covariance)
    negative, _, _ = COMPARE.ratio_contrast(beta[[2, 3, 0, 1]], covariance)
    assert positive["p"] < .5 < negative["p"]
    np.testing.assert_allclose(positive["p"] + negative["p"], 1)
    np.testing.assert_allclose(positive["p"], norm.sf(positive["z"]))
    assert not any(key.startswith("product_") for key in positive)


def test_weak_and_zero_denominators_are_flagged():
    beta = np.array([.08, .01, .09, .2])
    result, _, _ = COMPARE.ratio_contrast(beta, np.eye(4) * .001)
    assert result["status"] == "weak_denominator"
    assert np.isfinite(result["p"])
    beta[1] = 0.
    undefined, _, _ = COMPARE.ratio_contrast(beta, np.eye(4) * .001)
    assert undefined["status"] == "undefined_zero_denominator"
    assert np.isnan(undefined["p"])


def test_simulation_keeps_note_6_5_two_sided_null_rejection():
    summary, frame = SIM.run_scenario("equal_ratio", np.array([.35, .2, .35, .2]), 8, 60, 123)
    expected = 2 * norm.sf(abs(frame.difference / frame.se_difference))
    np.testing.assert_allclose(frame.p_two_sided, expected)
    assert summary["rejection_p05"] == np.mean(expected < .05)
    assert not any(key.startswith("product") for key in summary)


def test_identical_weight_scores_have_zero_paired_difference_uncertainty():
    fits = example_fits()
    fits["population_weight_direct"] = fits["direct_weight_direct"]
    fits["population_weight_population"] = fits["direct_weight_population"]
    result = COMPARE.compare_fits(fits)
    assert result["comparison"]["difference"] == 0
    assert result["comparison"]["se_difference"] < 1e-15
    np.testing.assert_allclose(result["ratio_vcov"][0], result["ratio_vcov"][1])


def test_four_models_must_share_sample_and_phenotype():
    fits = example_fits()
    fits[COMPARE.COEFFICIENTS[0]]["ids"] = fits[COMPARE.COEFFICIENTS[0]]["ids"][::-1]
    with pytest.raises(ValueError, match="individuals"):
        COMPARE.compare_fits(fits)


def test_reported_matrix_and_diagnostics_order_agree():
    fits = example_fits()
    result = COMPARE.compare_fits(fits, pgi_code="example", validation_code="outcome")
    covariance = result["coefficient_vcov"]
    assert [d["coefficient"] for d in result["diagnostics"]] == COMPARE.COEFFICIENTS
    np.testing.assert_allclose(np.sqrt(np.diag(covariance)), [d["sandwich_se"] for d in result["diagnostics"]])
    assert result["comparison"]["sample_n"] == 120
    assert result["comparison"]["n_clusters"] == 60
    assert result["comparison"]["largest_cluster_size"] == 2
    assert np.linalg.eigvalsh(covariance).min() > 0


def test_cli_refits_four_reml_models_on_the_common_complete_sample(tmp_path):
    rng = np.random.default_rng(331)
    n = 240
    ids = np.array([str(i) for i in range(n)])
    families = np.repeat(np.arange(n // 2).astype(str), 2)
    base = rng.normal(size=(n, 3))
    base[:, 0] += .5 * (base[:, 1] + base[:, 2])
    second = .8 * base + .6 * rng.normal(size=(n, 3))
    covariate = rng.normal(size=n)
    y = .9 * base[:, 0] + .3 * base[:, 1] + .2 * covariate + rng.normal(size=n)
    base[5, 2] = np.nan
    second[9, 1] = np.nan
    for name, scores in [("direct", base), ("population", second)]:
        frame = pd.DataFrame(dict(FID=families, IID=ids, FATHER_ID="NA", MOTHER_ID="NA",
                                  proband=scores[:, 0], paternal=scores[:, 1], maternal=scores[:, 2]))
        frame.to_csv(tmp_path / (name + ".pgs.txt"), sep=" ", index=False, na_rep="NA")
    pd.DataFrame(dict(FID=families, IID=ids, outcome=y)).to_csv(tmp_path / "phenotype.txt", sep=" ", index=False)
    pd.DataFrame(dict(FID=families, IID=ids, covariate=covariate)).to_csv(tmp_path / "covariates.txt", sep=" ", index=False)
    prefix = tmp_path / "comparison"
    command = [sys.executable, str(ROOT / "scripts/fpgs/compare_mcs_pgs_ratios.py"),
               "--direct-pgs", str(tmp_path / "direct.pgs.txt"),
               "--population-pgs", str(tmp_path / "population.pgs.txt"),
               "--phenofile", str(tmp_path / "phenotype.txt"), "--phen", "outcome",
               "--covar", str(tmp_path / "covariates.txt"), "--pgi-code", "test", "--out", str(prefix)]
    environment = dict(os.environ, PYTHONPATH=str(ROOT / "tools/snipar_latest"))
    completed = subprocess.run(command, env=environment, text=True, capture_output=True)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    output = pd.read_csv(str(prefix) + ".comparison.tsv", sep="\t").iloc[0]
    assert output.sample_n == n - 2
    assert output.n_clusters == n // 2
    covariance = pd.read_csv(str(prefix) + ".coefficient_vcov.tsv", sep="\t", index_col=0)
    assert list(covariance.columns) == COMPARE.COEFFICIENTS
    assert np.isfinite(output.difference) and output.se_difference > 0
