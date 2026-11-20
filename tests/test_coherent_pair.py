"""Numerical and inferential checks for the zero-mean pair adapter."""
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.snipar_coherent import estimator as core
from tools.snipar_coherent import pair


def sample(n=120, seed=5206):
    rng = np.random.default_rng(seed)
    signal = np.array([[1.1, .24], [.24, .7]])
    sd = rng.uniform(.15, .7, size=(n, 2))
    correlation = rng.uniform(-.4, .4, size=n)
    s = np.zeros((n, 2, 2))
    s[:, 0, 0], s[:, 1, 1] = sd[:, 0]**2, sd[:, 1]**2
    s[:, 0, 1] = s[:, 1, 0] = correlation * sd.prod(axis=1)
    y = np.einsum('nij,nj->ni', np.linalg.cholesky(signal + s),
                  rng.normal(size=(n, 2)))
    ld = rng.uniform(.8, 3.0, n)
    return y, s, ld


def analytic_effects(covariance, repetitions=4):
    rows = np.sqrt(2) * np.linalg.cholesky(covariance).T
    return np.tile(np.concatenate((rows, -rows)), (repetitions, 1))


def independent_jackknife(delete):
    delete = np.asarray(delete)
    b, k = delete.shape
    result = np.full((k, k), np.nan)
    valid = np.isfinite(delete).all(axis=0)
    deviation = delete[:, valid] - delete[:, valid].mean(axis=0)
    result[np.ix_(valid, valid)] = (b - 1) / b * deviation.T @ deviation
    return result


def test_homoskedastic_solution_is_uncentered_product_mean_minus_noise():
    signal = np.array([[.8, -.12], [-.12, .6]])
    noise = np.array([[.2, .05], [.05, .15]])
    y = analytic_effects(signal + noise) + [.3, -.6]
    s = np.broadcast_to(noise, (len(y), 2, 2)).copy()
    result = pair.fit_pair(y, s, n_blocks=4, tol=1e-10)
    expected = y.T @ y / len(y) - noise
    np.testing.assert_allclose(result['covariance'], expected, atol=1e-9)
    assert np.linalg.norm(result['covariance'] - (np.cov(y, rowvar=False) - noise)) > .3
    assert result['diagnostics']['fit_mean'] is False


def test_heteroskedastic_ld_weighted_fit_matches_independent_gaussian_optimization():
    y, s, ld = sample(n=260)
    result = pair.fit_pair(y, s, ld, n_blocks=4, tol=1e-10)

    def unpack(x):
        lower = np.array([[np.exp(x[0]), 0], [x[1], np.exp(x[2])]])
        return lower @ lower.T

    def objective(x):
        total = s + unpack(x)
        quadratic = np.einsum('ni,ni->n', y, np.linalg.solve(total, y[:, :, None])[:, :, 0])
        return .5 * np.average(np.linalg.slogdet(total)[1] + quadratic, weights=1/ld)

    optimum = minimize(objective, [0, .2, -.2], method='BFGS',
                       options={'gtol': 1e-8, 'maxiter': 1000})
    np.testing.assert_allclose(result['covariance'], unpack(optimum.x), rtol=3e-6, atol=3e-7)
    assert np.linalg.eigvalsh(result['covariance']).min() > .1


def test_simultaneous_snp_specific_allele_flips_leave_estimator_unchanged():
    y, s, ld = sample(n=80)
    signs = np.where(np.arange(len(y)) % 3 == 0, -1, 1)
    first = pair.fit_pair(y, s, ld, n_blocks=5, tol=1e-9)
    second = pair.fit_pair(y * signs[:, None], s, ld, n_blocks=5, tol=1e-9)
    np.testing.assert_allclose(first['values'], second['values'], atol=1e-12)
    np.testing.assert_allclose(first['delete_values'], second['delete_values'], atol=1e-12)


def test_trait_rescaling_preserves_correlation_and_jackknife_se():
    y, s, ld = sample(n=80)
    scale = np.array([1.0, .001])
    first = pair.fit_pair(y, s, ld, n_blocks=5, tol=1e-9)
    second = pair.fit_pair(y * scale, s * np.outer(scale, scale), ld,
                           n_blocks=5, tol=1e-9)
    index = first['names'].index('r_direct_population')
    np.testing.assert_allclose(first['values'][index], second['values'][index], atol=1e-10)
    np.testing.assert_allclose(first['se'][index], second['se'][index], atol=1e-10)
    np.testing.assert_allclose(first['covariance'] * np.outer(scale, scale),
                               second['covariance'], rtol=1e-9)
    assert first['full_pair_singular'] == second['full_pair_singular']


def test_every_deletion_refits_with_full_warmstart_and_has_joint_jackknife_covariance(monkeypatch):
    y, s, ld = sample(n=50, seed=4406)
    blocks = np.tile([105, 17, 901, 42, 96], 10)
    calls, events = [], []
    original = core._fit_covariance_validated

    def record(effects, sampling_covariance, ldscores, **kwargs):
        calls.append((len(effects), kwargs.get('initial')))
        return original(effects, sampling_covariance, ldscores, **kwargs)

    monkeypatch.setattr(core, '_fit_covariance_validated', record)
    result = pair.fit_pair(y, s, ld, blocks=blocks, tol=1e-9, progress=events.append)
    assert len(calls) == 6
    assert calls[0][0] == 50 and calls[0][1] is None
    for n, initial in calls[1:]:
        assert n == 40
        np.testing.assert_array_equal(initial, result['covariance'])
    assert events[0]['stage'] == 'full_fit'
    assert [x['completed_blocks'] for x in events[1:]] == list(range(1, 6))
    for i, label in enumerate(result['block_labels']):
        keep = blocks != label
        independent, _ = original(y[keep], s[keep], ld[keep], tol=1e-9, max_iter=200)
        np.testing.assert_allclose(result['delete_covariance'][i], independent, atol=3e-8)
    expected = independent_jackknife(result['delete_values'])
    np.testing.assert_allclose(result['sampling_covariance'], expected, atol=1e-13)
    np.testing.assert_allclose(result['se'], np.sqrt(np.diag(expected)), atol=1e-13)
    np.testing.assert_array_equal(result['moment_delete'], result['delete_values'][:, :3])
    np.testing.assert_array_equal(result['moment_covariance'], expected[:3, :3])


def test_scalar_diagnostic_and_all_deletions_equal_direct_inverse_ld_products():
    y, s, ld = sample(n=83)
    result = pair.fit_pair(y, s, ld, n_blocks=7, chunk_size=11, tol=1e-9)
    products = y[:, :, None] * y[:, None, :] - s
    np.testing.assert_allclose(result['raw_covariance'], np.average(products, weights=1/ld, axis=0), atol=1e-14)
    for index in range(7):
        keep = result['block_ids'] != index
        raw = np.average(products[keep], weights=1/ld[keep], axis=0)
        np.testing.assert_allclose(result['raw_delete_covariance'][index], raw, atol=1e-14)
    expected = independent_jackknife(result['raw_delete_values'])
    np.testing.assert_allclose(result['raw_sampling_covariance'], expected, atol=1e-13)
    np.testing.assert_allclose(result['raw_se'], np.sqrt(np.diag(expected)), atol=1e-13)


def test_external_genotype_sd_transform_reproduces_heterozygosity_weighted_scalar_correlation():
    y, s, ld = sample(n=60)
    freq = np.linspace(.06, .91, len(y))
    h = 2 * freq * (1 - freq)
    result = pair.fit_pair(y * np.sqrt(h)[:, None], s * h[:, None, None], ld, n_blocks=4)
    scalar = np.einsum('n,nij->ij', h/ld, y[:, :, None]*y[:, None, :] - s)
    expected_r = scalar[0, 1] / np.sqrt(scalar[0, 0] * scalar[1, 1])
    index = result['names'].index('r_direct_population')
    np.testing.assert_allclose(result['raw_values'][index], expected_r, atol=1e-14)


def test_balanced_default_has_200_blocks_without_old_off_by_one():
    y = analytic_effects(np.eye(2), repetitions=103)
    s = np.tile(.1 * np.eye(2), (len(y), 1, 1))
    result = pair.fit_pair(y, s)
    sizes = np.asarray(result['diagnostics']['block_sizes'])
    assert len(sizes) == 200
    assert sizes.sum() == len(y)
    assert sizes.max() - sizes.min() <= 1
    assert result['delete_values'].shape == (200, 10)


def test_zero_variance_deletion_propagates_na_without_flagging_interior_full_fit():
    y = np.concatenate((np.zeros((40, 2)), analytic_effects(8 * np.eye(2), repetitions=5)))
    s = np.tile(.1 * np.eye(2), (len(y), 1, 1))
    result = pair.fit_pair(y, s, n_blocks=3)
    index = result['names'].index('r_direct_population')
    assert not result['full_pair_singular']
    assert result['diagnostics']['jackknife_boundary_count'] == 1
    assert np.isfinite(result['values'][index])
    assert np.isnan(result['delete_values'][-1, index])
    assert np.isnan(result['se'][index])
    assert np.isnan(result['sampling_covariance'][index]).all()
    assert np.isfinite(result['moment_se']).all()


def test_psd_boundary_is_a_covariance_fit_not_scalar_correlation_clipping():
    observed = np.array([[.6, .3], [.3, .2]])
    y = analytic_effects(observed, repetitions=8)
    s = np.tile(.15 * np.eye(2), (len(y), 1, 1))
    result = pair.fit_pair(y, s, n_blocks=4, tol=1e-9)
    values, vectors = np.linalg.eigh(observed - .15 * np.eye(2))
    expected = (vectors * np.maximum(values, 0)) @ vectors.T
    np.testing.assert_allclose(result['covariance'], expected, atol=2e-8)
    assert result['full_pair_singular']
    index = result['names'].index('r_direct_population')
    np.testing.assert_allclose(result['values'][index], 1, atol=1e-10)
    assert result['raw_values'][index] > 1
    assert not result['diagnostics']['raw_covariance_is_psd']


def test_metric_algebra_names_and_unit_invariant_singularity():
    for covariance in (np.array([[.7, .2], [.2, .4]]), np.array([[.25, .5], [.5, 1]])):
        names, values = pair.derived_pair_metrics(covariance, ('direct', 'bolt_population'))
        metric = dict(zip(names, values))
        assert len(names) == 10 and all('NTC' not in x for x in names)
        np.testing.assert_allclose(metric['slope_direct_on_bolt_population'] * metric['slope_bolt_population_on_direct'],
                                   metric['r_direct_bolt_population']**2, atol=1e-14)
        np.testing.assert_allclose(metric['sqrt_var_ratio_direct_bolt_population'] * metric['sqrt_var_ratio_bolt_population_direct'], 1, atol=1e-14)
        scale = np.array([1e-12, 1e5])
        assert pair.pair_singular(covariance) == pair.pair_singular(covariance * np.outer(scale, scale))
        new_names, new_values = pair.derived_pair_metrics(covariance * np.outer(scale, scale), ('direct', 'bolt_population'))
        np.testing.assert_allclose(new_values[new_names.index('r_direct_bolt_population')], metric['r_direct_bolt_population'], atol=1e-14)


def test_raw_indefinite_matrix_is_retained_and_invalid_roots_are_nan():
    covariance = np.array([[-.2, .3], [.3, .5]])
    names, values = pair.derived_pair_metrics(covariance, coherent=False)
    metric = dict(zip(names, values))
    assert metric['var_direct'] == -.2
    assert metric['var_ratio_direct_population'] == -.4
    assert np.isnan(metric['sqrt_var_ratio_direct_population'])
    assert np.isnan(metric['r_direct_population'])
    _, values = pair.derived_pair_metrics(np.array([[1., 2.], [2., 1.]]), coherent=False)
    assert values[5] == 2
    with pytest.raises(ValueError, match='materially invalid'):
        pair.derived_pair_metrics(np.array([[1., 2.], [2., 1.]]))


@pytest.mark.parametrize('kwargs', [dict(n_blocks=1), dict(n_blocks=1000),
                                  dict(blocks=[None]*20), dict(effect_names=('D', 'D')),
                                  dict(max_iter=0), dict(tol=0), dict(progress=10)])
def test_rejects_invalid_configuration(kwargs):
    y, s, ld = sample(n=20)
    with pytest.raises(ValueError):
        pair.fit_pair(y, s, ld, **kwargs)
