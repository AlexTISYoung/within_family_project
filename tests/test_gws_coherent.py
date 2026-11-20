"""Independent numerical checks for the direct/population GWS estimator."""

from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.optimize import minimize


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from gws_comparison import coherent_estimator as estimator
from tools.snipar_coherent import estimator as core_estimator


METRIC_NAMES = [
    "var_direct", "cov_direct_population", "var_population",
    "slope_direct_on_population", "slope_population_on_direct",
    "r_direct_population", "var_ratio_population_direct",
    "var_ratio_direct_population", "sqrt_var_ratio_population_direct",
    "sqrt_var_ratio_direct_population", "mean_direct", "mean_population",
    "intercept_direct_on_population", "intercept_population_on_direct",
]


def _exact_effects(covariance, mean=(0.0, 0.0), repetitions=8):
    """Balanced observations with the specified ML-normalized covariance."""
    rows = np.sqrt(2.0) * np.linalg.cholesky(covariance).T
    return np.tile(np.concatenate((rows, -rows)), (repetitions, 1)) + mean


def _heteroskedastic_sample(n=240, seed=6308):
    rng = np.random.default_rng(seed)
    signal = np.array([[1.2, 0.38], [0.38, 0.7]])
    sd = rng.uniform(0.12, 0.85, size=(n, 2))
    correlation = rng.uniform(-0.65, 0.65, size=n)
    noise = np.zeros((n, 2, 2))
    noise[:, 0, 0], noise[:, 1, 1] = sd[:, 0]**2, sd[:, 1]**2
    noise[:, 0, 1] = noise[:, 1, 0] = correlation * sd.prod(axis=1)
    y = np.einsum("nij,nj->ni", np.linalg.cholesky(signal + noise),
                  rng.normal(size=(n, 2))) + np.array([0.45, -0.7])
    return y, noise


def _metric_map(covariance, mean):
    names, values = estimator.derived_gws_metrics(covariance, mean)
    assert list(names) == METRIC_NAMES
    return dict(zip(names, values))


def _jackknife_covariance(delete_values):
    # Keep invalid coordinates invalid, without discarding any deletion.
    delete_values = np.asarray(delete_values)
    b, k = delete_values.shape
    covariance = np.full((k, k), np.nan)
    valid = np.all(np.isfinite(delete_values), axis=0)
    delta = delete_values[:, valid] - delete_values[:, valid].mean(axis=0)
    covariance[np.ix_(valid, valid)] = (b - 1) / b * delta.T @ delta
    return covariance


def test_homoskedastic_free_mean_recovers_ml_covariance_not_ddof_one():
    signal = np.array([[0.7, -0.11], [-0.11, 0.4]])
    noise = np.array([[0.15, -0.075], [-0.075, 0.2]])
    true_mean = np.array([0.35, -0.8])
    effects = _exact_effects(signal + noise, true_mean)
    sampling = np.broadcast_to(noise, (len(effects), 2, 2)).copy()
    covariance, mean, diagnostics = estimator.fit_gws_covariance(
        effects, sampling, tol=1e-10)
    assert diagnostics["converged"]
    np.testing.assert_allclose(mean, true_mean, atol=2e-9)
    np.testing.assert_allclose(covariance, signal, rtol=2e-7, atol=2e-9)
    # Estimating the mean does not change the Gaussian ML divisor from n to n-1.
    ddof_one = np.cov(effects, rowvar=False, ddof=1) - noise
    assert np.linalg.norm(covariance - ddof_one) > 0.01


def test_free_mean_fit_is_translation_invariant_with_heterogeneous_errors():
    effects, sampling = _heteroskedastic_sample(n=160)
    offset = np.array([10000.0, -27000.0])
    covariance, mean, _ = estimator.fit_gws_covariance(
        effects, sampling, tol=1e-10)
    translated_covariance, translated_mean, _ = estimator.fit_gws_covariance(
        effects + offset, sampling, tol=1e-10)
    np.testing.assert_allclose(translated_covariance, covariance,
                               rtol=3e-7, atol=2e-8)
    np.testing.assert_allclose(translated_mean - offset, mean,
                               rtol=3e-7, atol=2e-8)
    total_precision = np.linalg.inv(covariance + sampling)
    expected_mean = np.linalg.solve(
        total_precision.sum(axis=0),
        np.einsum("nij,nj->i", total_precision, effects))
    np.testing.assert_allclose(mean, expected_mean, atol=2e-8)
    assert np.linalg.norm(mean - effects.mean(axis=0)) > 1e-3


def test_zero_mean_fit_agrees_with_existing_covariance_estimator():
    effects, sampling = _heteroskedastic_sample(n=120, seed=927)
    expected_covariance, _ = core_estimator.fit_covariance(
        effects, sampling, tol=1e-9, max_iter=200)
    covariance, mean, diagnostics = estimator.fit_gws_covariance(
        effects, sampling, fit_mean=False, tol=1e-9, max_iter=200)
    assert diagnostics["converged"]
    np.testing.assert_array_equal(mean, np.zeros(2))
    np.testing.assert_allclose(covariance, expected_covariance,
                               rtol=3e-7, atol=1e-8)


def test_heteroskedastic_fit_matches_independent_joint_gaussian_optimization():
    effects, sampling = _heteroskedastic_sample(n=320, seed=4926)
    covariance, mean, diagnostics = estimator.fit_gws_covariance(
        effects, sampling, tol=1e-10, max_iter=200)
    assert diagnostics["converged"]
    assert np.linalg.eigvalsh(covariance).min() > 0.1

    # Independently optimize both means and a Cholesky-parameterized covariance;
    # the production profile-mean and Fisher-score routines are not used here.
    def unpack(parameters):
        lower = np.array([[np.exp(parameters[2]), 0.0],
                          [parameters[3], np.exp(parameters[4])]])
        return parameters[:2], lower @ lower.T

    def objective(parameters):
        fitted_mean, fitted_covariance = unpack(parameters)
        total = fitted_covariance + sampling
        residual = effects - fitted_mean
        quadratic = np.einsum(
            "ni,ni->n", residual,
            np.linalg.solve(total, residual[:, :, None])[:, :, 0])
        return 0.5 * np.mean(np.linalg.slogdet(total)[1] + quadratic)

    start = np.r_[effects.mean(axis=0), np.log(0.9), 0.1, np.log(0.8)]
    optimum = minimize(objective, start, method="BFGS",
                       options={"gtol": 2e-8, "maxiter": 1000})
    expected_mean, expected_covariance = unpack(optimum.x)
    np.testing.assert_allclose(mean, expected_mean, rtol=2e-5, atol=2e-6)
    np.testing.assert_allclose(covariance, expected_covariance,
                               rtol=2e-5, atol=2e-6)

    lower = np.linalg.cholesky(covariance)
    parameters = np.r_[mean, np.log(lower[0, 0]), lower[1, 0],
                       np.log(lower[1, 1])]
    np.testing.assert_allclose(objective(parameters), optimum.fun, atol=2e-10)
    step = 1e-5
    derivative = np.array([
        (objective(parameters + step * unit)
         - objective(parameters - step * unit)) / (2 * step)
        for unit in np.eye(5)
    ])
    assert np.max(np.abs(derivative)) < 2e-6


@pytest.mark.parametrize("covariance", [
    np.array([[0.7, -0.11], [-0.11, 0.4]]),
    np.array([[0.25, 0.5], [0.5, 1.0]]),
])
def test_metrics_preserve_covariance_regression_and_ratio_identities(covariance):
    mean = np.array([0.35, -0.8])
    metric = _metric_map(covariance, mean)
    dd, dp, pp = covariance[0, 0], covariance[0, 1], covariance[1, 1]
    expected = [dd, dp, pp, dp / pp, dp / dd, dp / np.sqrt(dd * pp),
                pp / dd, dd / pp, np.sqrt(pp / dd), np.sqrt(dd / pp),
                *mean, mean[0] - dp / pp * mean[1],
                mean[1] - dp / dd * mean[0]]
    np.testing.assert_allclose(list(metric.values()), expected, atol=1e-13)
    np.testing.assert_allclose(
        metric["slope_direct_on_population"]
        * metric["slope_population_on_direct"],
        metric["r_direct_population"]**2, atol=1e-13)
    np.testing.assert_allclose(
        metric["sqrt_var_ratio_population_direct"]
        * metric["sqrt_var_ratio_direct_population"], 1.0, atol=1e-13)


def test_noisy_homoskedastic_fit_respects_psd_boundary():
    observed = np.array([[0.6, 0.3], [0.3, 0.2]])
    effects = _exact_effects(observed)
    sampling = np.tile(0.15 * np.eye(2), (len(effects), 1, 1))
    eigenvalues, eigenvectors = np.linalg.eigh(observed - 0.15 * np.eye(2))
    expected = (eigenvectors * np.maximum(eigenvalues, 0)) @ eigenvectors.T
    covariance, mean, diagnostics = estimator.fit_gws_covariance(
        effects, sampling, tol=1e-9)
    assert diagnostics["converged"]
    assert np.linalg.eigvalsh(covariance).min() >= -1e-10
    np.testing.assert_allclose(covariance, expected, rtol=3e-6, atol=2e-8)
    metric = _metric_map(covariance, mean)
    assert -1.0 <= metric["r_direct_population"] <= 1.0
    np.testing.assert_allclose(metric["r_direct_population"], 1.0, atol=2e-7)


@pytest.mark.parametrize("fit_mean", [True, False])
def test_jackknife_refits_each_mean_covariance_and_all_raw_moments(fit_mean):
    effects, sampling = _heteroskedastic_sample(n=48, seed=628)
    blocks = np.tile([105, 17, 901, 42], 12)
    result = estimator.fit_gws_jackknife(
        effects, sampling, fit_mean=fit_mean, blocks=blocks,
        tol=1e-9, max_iter=200)
    assert list(result["names"]) == METRIC_NAMES
    assert set(result["block_labels"]) == set(blocks)

    def raw_covariance(y, s):
        if fit_mean:
            return np.cov(y, rowvar=False, ddof=1) - s.mean(axis=0)
        return y.T @ y / len(y) - s.mean(axis=0)

    expected_raw = raw_covariance(effects, sampling)
    np.testing.assert_allclose(result["raw_covariance"], expected_raw, atol=1e-12)
    expected_raw_mean = effects.mean(axis=0) if fit_mean else np.zeros(2)
    _, raw_values = estimator.derived_gws_metrics(expected_raw, expected_raw_mean)
    np.testing.assert_allclose(result["raw_values"], raw_values,
                               atol=1e-12, equal_nan=True)
    expected_delete_values, expected_raw_values = [], []
    for index, block in enumerate(result["block_labels"]):
        keep = blocks != block
        covariance, mean, diagnostics = estimator.fit_gws_covariance(
            effects[keep], sampling[keep], fit_mean=fit_mean,
            tol=1e-9, max_iter=200)
        assert diagnostics["converged"]
        np.testing.assert_allclose(result["delete_covariance"][index], covariance,
                                   rtol=2e-6, atol=2e-8)
        np.testing.assert_allclose(result["delete_mean"][index], mean,
                                   rtol=2e-6, atol=2e-8)
        _, values = estimator.derived_gws_metrics(covariance, mean)
        expected_delete_values.append(values)
        raw = raw_covariance(effects[keep], sampling[keep])
        np.testing.assert_allclose(result["raw_delete_covariance"][index], raw,
                                   atol=1e-12)
        raw_mean = effects[keep].mean(axis=0) if fit_mean else np.zeros(2)
        _, values = estimator.derived_gws_metrics(raw, raw_mean)
        expected_raw_values.append(values)

    for prefix, expected in [("", expected_delete_values),
                             ("raw_", expected_raw_values)]:
        np.testing.assert_allclose(result[prefix + "delete_values"], expected,
                                   rtol=2e-6, atol=2e-8, equal_nan=True)
        expected_covariance = _jackknife_covariance(expected)
        np.testing.assert_allclose(result[prefix + "sampling_covariance"],
                                   expected_covariance, rtol=5e-6, atol=2e-8,
                                   equal_nan=True)
        np.testing.assert_allclose(result[prefix + "se"]**2,
                                   np.diag(expected_covariance),
                                   rtol=5e-6, atol=2e-8, equal_nan=True)


def test_default_jackknife_deletes_each_snp_once():
    effects = _exact_effects(np.array([[1.1, 0.3], [0.3, 0.8]]),
                             mean=(0.4, -0.3), repetitions=3)
    sampling = np.tile(np.array([[0.08, -0.02], [-0.02, 0.11]]),
                       (len(effects), 1, 1))
    result = estimator.fit_gws_jackknife(effects, sampling, tol=1e-9)
    np.testing.assert_array_equal(result["block_labels"], np.arange(len(effects)))
    assert result["delete_values"].shape == (len(effects), len(METRIC_NAMES))
    for index in range(len(effects)):
        keep = np.arange(len(effects)) != index
        expected_mean = effects[keep].mean(axis=0)
        residual = effects[keep] - expected_mean
        expected_covariance = residual.T @ residual / keep.sum() - sampling[0]
        np.testing.assert_allclose(result["delete_mean"][index], expected_mean,
                                   atol=2e-8)
        np.testing.assert_allclose(result["delete_covariance"][index],
                                   expected_covariance, rtol=2e-6, atol=2e-8)


def test_undefined_deletion_propagates_without_dropping_replicates():
    effects = np.array([[3.0, 1.5], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]])
    sampling = np.tile(0.1 * np.eye(2), (len(effects), 1, 1))
    result = estimator.fit_gws_jackknife(effects, sampling, tol=1e-9)
    correlation = list(result["names"]).index("r_direct_population")
    assert np.isfinite(result["values"][correlation])
    assert result["delete_values"].shape[0] == len(effects)
    assert np.isnan(result["delete_values"][0, correlation])
    assert np.all(np.isfinite(result["delete_values"][1:, correlation]))
    assert np.isnan(result["se"][correlation])
    assert np.all(np.isnan(result["sampling_covariance"][correlation]))
    assert np.all(np.isnan(result["sampling_covariance"][:, correlation]))
    for name in ["var_direct", "var_population", "mean_direct", "mean_population"]:
        assert np.isfinite(result["se"][list(result["names"]).index(name)])


@pytest.mark.parametrize("fault", ["three_effects", "nan", "asymmetric", "indefinite"])
def test_rejects_invalid_effects_and_sampling_covariances(fault):
    effects, sampling = _heteroskedastic_sample(n=12)
    if fault == "three_effects":
        effects = np.column_stack((effects, effects[:, 0]))
        sampling = np.tile(np.eye(3), (len(effects), 1, 1))
    elif fault == "nan":
        effects[0, 0] = np.nan
    elif fault == "asymmetric":
        sampling[0, 0, 1] += 0.1
    else:
        sampling[0] = [[1.0, 2.0], [2.0, 1.0]]
    with pytest.raises(ValueError):
        estimator.fit_gws_covariance(effects, sampling)
