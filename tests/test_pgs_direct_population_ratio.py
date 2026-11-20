"""Cross-model GLS covariance and direct/population delta-method checks."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest
from snipar import pgs
from snipar.gtarray import gtarray

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "simulate_pgs_ratio", ROOT / "scripts/analysis/simulate_pgs_direct_population_ratio.py")
SIM = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SIM)


def example_fits(scale=1.7, nonproportional=False):
    rng = np.random.default_rng(731)
    n = 80
    x = rng.normal(size=n)
    parent = .7 * x + rng.normal(size=n)
    x1 = np.column_stack([np.ones(n), x])
    x2 = np.column_stack([x1, parent])
    v2 = SIM.make_covariance(n // 2, 1., .25)
    v1 = scale * v2
    if nonproportional:
        v1 = v2 + SIM.make_covariance(n // 2, .7, .8)
    y = .1 + .7 * x + .4 * parent + rng.normal(size=n)
    fit1 = SIM.make_fit(x1, ["intercept", "proband"], y, v1)
    fit2 = SIM.make_fit(x2, ["intercept", "proband", "parental"], y, v2)
    return fit1, fit2


@pytest.mark.parametrize("nonproportional", [False, True])
def test_cross_covariance_matches_dense_gls_linear_maps(nonproportional):
    fit1, fit2 = example_fits(nonproportional=nonproportional)
    a1 = fit1["alpha"][1] @ fit1["model"].Vinv_Z.T
    a2 = fit2["alpha"][1] @ fit2["model"].Vinv_Z.T
    expected = a1 @ fit2["model"].V.toarray() @ a2.T
    actual = pgs.pgs_model_cross_covariance(fit1, fit2)
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-14)


def test_nested_proportional_covariance_uses_direct_residual_scale():
    scale = 1.7
    fit1, fit2 = example_fits(scale=scale)
    cross = pgs.pgs_model_cross_covariance(fit1, fit2)
    np.testing.assert_allclose(cross[:, :2], fit1["alpha"][1] / scale,
                               rtol=1e-12, atol=1e-14)
    assert not np.isclose(cross[1, 1], fit1["alpha"][1][1, 1] / np.sqrt(scale))


def test_delta_method_uses_both_model_variances_and_shared_covariance():
    fit1, fit2 = example_fits(nonproportional=True)
    result = pgs.direct_population_ratio(fit1, fit2)
    population = fit1["alpha"][0][1]
    direct = fit2["alpha"][0][1]
    cross = pgs.pgs_model_cross_covariance(fit1, fit2)[1, 1]
    joint = np.array([[fit2["alpha"][1][1, 1], cross],
                      [cross, fit1["alpha"][1][1, 1]]])
    gradient = np.array([1. / population, -direct / population ** 2])
    np.testing.assert_allclose(result["ratio"], direct / population)
    np.testing.assert_allclose(result["se"], np.sqrt(gradient @ joint @ gradient))
    np.testing.assert_allclose(result["covariance"], cross)
    np.testing.assert_allclose(result["population_se"], np.sqrt(joint[1, 1]))


def test_cross_covariance_rejects_different_participants_or_order():
    fit1, fit2 = example_fits()
    fit2["ids"] = fit2["ids"][::-1]
    with pytest.raises(ValueError, match="(?i)(sample|individual|participant|ids|align|order)"):
        pgs.pgs_model_cross_covariance(fit1, fit2)


def test_cross_covariance_rejects_different_phenotype_scales():
    fit1, fit2 = example_fits()
    fit2["model"].y = 2 * fit2["model"].y
    with pytest.raises(ValueError, match="phenotype|scale"):
        pgs.pgs_model_cross_covariance(fit1, fit2)


def test_zero_denominator_is_explicitly_undefined():
    fit1, fit2 = example_fits()
    fit1["alpha"][0][1] = 0.
    with pytest.warns(RuntimeWarning, match="undefined_zero_denominator"):
        result = pgs.direct_population_ratio(fit1, fit2)
    assert result["status"] == "undefined_zero_denominator"
    assert np.isnan(result["ratio"]) and np.isnan(result["se"])


@pytest.mark.parametrize("invalid_direct", [np.nan, np.inf, -np.inf])
def test_nonfinite_direct_coefficient_is_explicitly_invalid(invalid_direct):
    fit1, fit2 = example_fits()
    fit2["alpha"][0][1] = invalid_direct
    with pytest.warns(RuntimeWarning, match="invalid_direct_coefficient"):
        result = pgs.direct_population_ratio(fit1, fit2)
    assert result["status"] == "invalid_direct_coefficient"
    assert np.isnan(result["ratio"]) and np.isnan(result["se"])


def test_weak_denominator_retains_delta_se_and_flags_approximation():
    fit1, fit2 = example_fits()
    fit1["alpha"][0][1] = np.sqrt(fit1["alpha"][1][1, 1])
    with pytest.warns(RuntimeWarning, match="weak_denominator"):
        result = pgs.direct_population_ratio(fit1, fit2)
    assert result["status"] == "weak_denominator"
    assert np.isfinite(result["ratio"]) and result["se"] > 0


def test_ratio_is_invariant_to_common_phenotype_and_score_rescaling():
    fit1, fit2 = example_fits()
    original = pgs.direct_population_ratio(fit1, fit2)
    x1 = fit1["model"].Z.copy()
    x2 = fit2["model"].Z.copy()
    x1[:, 1] *= 3.
    x2[:, 1] *= 3.
    scaled1 = SIM.make_fit(x1, fit1["cols"], 2 * fit1["model"].y, 4 * fit1["model"].V)
    scaled2 = SIM.make_fit(x2, fit2["cols"], 2 * fit2["model"].y, 4 * fit2["model"].V)
    scaled = pgs.direct_population_ratio(scaled1, scaled2)
    np.testing.assert_allclose(scaled["ratio"], original["ratio"], rtol=1e-12)
    np.testing.assert_allclose(scaled["se"], original["se"], rtol=1e-12)


def test_saved_output_contains_labeled_covariances_and_ratio(tmp_path):
    fit1, fit2 = example_fits()
    prefix = str(tmp_path / "test")
    result = pgs.direct_population_ratio(fit1, fit2, outprefix=prefix)
    output = np.genfromtxt(prefix + ".direct_population_ratio.txt", names=True,
                           dtype=None, encoding="utf-8", delimiter="\t")
    np.testing.assert_allclose(output["ratio"], result["ratio"])
    np.testing.assert_allclose(output["se"], result["se"])
    cross = np.loadtxt(prefix + ".1_2.cross_vcov.txt", dtype=str, delimiter="\t")
    assert list(cross[0, 1:]) == list(fit2["cols"])
    assert list(cross[1:, 0]) == list(fit1["cols"])
    np.testing.assert_allclose(cross[1:, 1:].astype(float),
                               pgs.pgs_model_cross_covariance(fit1, fit2))


def test_cross_covariance_matches_fixed_design_monte_carlo():
    fit1, fit2 = example_fits(nonproportional=True)
    rng = np.random.default_rng(41)
    a1 = fit1["alpha"][1] @ fit1["model"].Vinv_Z.T
    a2 = fit2["alpha"][1] @ fit2["model"].Vinv_Z.T
    errors = np.linalg.cholesky(fit2["model"].V.toarray()) @ rng.normal(size=(80, 30000))
    empirical = np.cov(np.vstack([a1 @ errors, a2 @ errors]))[:2, 2:]
    expected = pgs.pgs_model_cross_covariance(fit1, fit2)
    # Sampling precision is set by the marginal variances, including entries
    # whose true cross covariance is zero.
    covariance1 = a1 @ fit2["model"].V @ a1.T
    covariance2 = fit2["alpha"][1]
    monte_carlo_se = np.sqrt((np.diag(covariance1)[:, None] *
                             np.diag(covariance2)[None, :] + expected ** 2) / 30000)
    assert np.all(np.abs(empirical - expected) < 4.5 * monte_carlo_se)


def test_real_reml_fit_retains_metadata_and_legacy_return_api():
    rng = np.random.default_rng(661)
    n_families = 100
    n = 2 * n_families
    ids = np.array([str(i) for i in range(n)])
    families = np.repeat(np.arange(n_families).astype(str), 2)
    x = SIM.draw_siblings(rng, n_families)
    parent = .7 * x + SIM.draw_siblings(rng, n_families, correlation=.4)
    y_data = .7 * x + .3 * parent + SIM.draw_siblings(rng, n_families, correlation=.3)
    scores = gtarray(np.column_stack([x, parent]), ids=ids,
                     sid=np.array(["proband", "parental"]), fams=families)
    phenotype = gtarray(y_data[:, None], ids=ids, sid=np.array(["phenotype"]), fams=families)
    fit1 = pgs.fit_pgs_model(phenotype, scores, 1, return_fit=True)
    fit2 = pgs.fit_pgs_model(phenotype, scores, 2, parsum=True, return_fit=True)
    result = pgs.direct_population_ratio(fit1, fit2)
    assert np.isfinite(result["ratio"]) and result["se"] > 0
    expected_cross = (fit1["alpha"][1] @ fit1["model"].Vinv_Z.T @
                      fit2["model"].Z @ fit2["alpha"][1])
    np.testing.assert_allclose(pgs.pgs_model_cross_covariance(fit1, fit2), expected_cross)
    legacy = pgs.fit_pgs_model(phenotype, scores, 1)
    assert isinstance(legacy, tuple) and len(legacy) == 2
    np.testing.assert_allclose(legacy[0][0], fit1["alpha"][0])


@pytest.mark.parametrize("restrict_sample", [False, True])
def test_paired_fits_use_identical_complete_cases_with_missing_parent_scores(restrict_sample):
    rng = np.random.default_rng(1697)
    n_families = 60
    n = 2 * n_families
    ids = np.array([str(i) for i in range(n)])
    families = np.repeat(np.arange(n_families).astype(str), 2)
    x = SIM.draw_siblings(rng, n_families)
    parent = .7 * x + SIM.draw_siblings(rng, n_families, correlation=.4)
    y_data = .7 * x + .3 * parent + SIM.draw_siblings(rng, n_families, correlation=.3)
    parent[[2, 15, 31]] = np.nan
    scores = gtarray(np.column_stack([x, parent]), ids=ids,
                     sid=np.array(["proband", "parental"]), fams=families)
    phenotype = gtarray(y_data[:, None], ids=ids, sid=np.array(["phenotype"]), fams=families)
    kwargs = {"sample_ids": ids[:-2]} if restrict_sample else {}
    fit1, fit2, result = pgs.fit_pgs_model_pair(phenotype, scores, parsum=True, **kwargs)
    np.testing.assert_array_equal(fit1["ids"], fit2["ids"])
    assert result["n"] == n - 3 - (2 if restrict_sample else 0)
    assert not np.isin(ids[[2, 15, 31]], fit1["ids"]).any()
    if restrict_sample:
        assert not np.isin(ids[-2:], fit1["ids"]).any()
