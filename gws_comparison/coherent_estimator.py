"""Coherent, sampling-error-corrected moments at independent GWS lead SNPs.

The nonredundant input is [direct effect, external population effect].  The
default Gaussian working model fits a free mean and a PSD signal covariance;
it therefore estimates centered covariance and SD ratios.  It does not infer
an average NTC from differences between studies.  Equal scalar locus weights
are used.  Selection bias, residual LD, and uncertainty in supplied sampling
covariances are not corrected by this fit.

The covariance estimate is profile maximum likelihood, not REML and not an
unbiased finite-panel sample covariance.  The latter is supplied separately as
an unconstrained diagnostic.  Point estimates always come from the full fit.
"""
from __future__ import annotations

from pathlib import Path
import sys

import numpy as np

# Also support importing this module with only gws_comparison on sys.path.
_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))
from tools.snipar_coherent import estimator as _core


def _validate(effects, sampling_covariance):
    y, s, _ = _core._validate(effects, sampling_covariance, None)
    if y.shape[1] != 2:
        raise ValueError('GWS effects must have shape (n,2) in direct/population order')
    return y, s


def _options(fit_mean, max_iter, tol):
    if not isinstance(fit_mean, (bool, np.bool_)):
        raise ValueError('fit_mean must be boolean')
    if not np.isfinite(max_iter) or int(max_iter) != max_iter or max_iter < 1:
        raise ValueError('max_iter must be a positive integer')
    if not np.isfinite(tol) or tol <= 0:
        raise ValueError('tol must be finite and positive')


def _profile(y, s, sigma, fit_mean):
    """Profile the mean exactly at this covariance, in scaled coordinates."""
    total = s + sigma
    precision = np.linalg.inv(total)
    information = precision.sum(axis=0)
    mean = (np.linalg.solve(information, np.einsum('nij,nj->i', precision, y))
            if fit_mean else np.zeros(2))
    residual = y - mean
    sign, logdet = np.linalg.slogdet(total)
    if np.any(sign <= 0):
        raise RuntimeError('Total GWS covariance lost positive definiteness')
    criterion = .5 * np.mean(logdet + np.einsum('ni,nij,nj->n', residual, precision, residual))
    mean_score = (np.linalg.norm(np.einsum('nij,nj->i', precision, residual)) / len(y)
                  if fit_mean else 0.0)
    return mean, residual, float(criterion), float(mean_score)


def _singular(covariance):
    """Full direct/population singularity after covariance-diagonal scaling."""
    scale = np.sqrt(np.maximum(np.diag(covariance), np.finfo(float).tiny))
    spectrum = np.linalg.eigvalsh(covariance / np.outer(scale, scale))
    return bool(spectrum[0] <= 1e-8 * max(spectrum[-1], 1e-12))


def _fit_validated(y, s, fit_mean=True, max_iter=200, tol=1e-7, initial=None):
    # A numerical origin keeps the free-mean fit translation invariant, even
    # when its mean is much larger than its across-locus standard deviation.
    origin = y.mean(axis=0) if fit_mean else np.zeros(2)
    centered = y - origin
    scale = np.sqrt(np.mean(centered * centered + np.diagonal(s, axis1=1, axis2=2), axis=0))
    outer_scale = np.outer(scale, scale)
    y_scaled, s_scaled = centered / scale, s / outer_scale
    weight = np.ones(len(y))
    if initial is None:
        raw = y_scaled.T @ y_scaled / len(y) - s_scaled.mean(axis=0)
        sigma = _core._project_psd(raw)
    else:
        initial = np.asarray(initial, dtype=float)
        if initial.shape != (2, 2) or not np.all(np.isfinite(initial)):
            raise ValueError('initial must be a finite (2,2) covariance matrix')
        sigma = _core._project_psd(initial / outer_scale)
    mean, residual, criterion, mean_score = _profile(y_scaled, s_scaled, sigma, fit_mean)
    objective_trace = [criterion]
    backtracking_steps = 0
    for iteration in range(1, int(max_iter) + 1):
        information, rhs = _core._normal_equations(residual, s_scaled, weight, sigma, 20000)
        candidate = _core.psd_gls(information, rhs, 2)
        change = np.linalg.norm(candidate - sigma) / max(np.linalg.norm(sigma), 1e-5)
        if change <= tol:
            break
        step = 1.0
        while step >= 2.0 ** -24:
            trial = sigma + step * (candidate - sigma)
            trial_mean, trial_residual, trial_criterion, trial_mean_score = _profile(
                y_scaled, s_scaled, trial, fit_mean)
            if trial_criterion <= criterion + 1e-13 * max(1.0, abs(criterion)):
                sigma, mean, residual = trial, trial_mean, trial_residual
                criterion, mean_score = trial_criterion, trial_mean_score
                objective_trace.append(criterion)
                break
            step *= .5
            backtracking_steps += 1
        else:
            raise RuntimeError('GWS covariance fit stalled before satisfying the constrained score')
    else:
        raise RuntimeError('GWS covariance fit did not converge within %d iterations '
                           '(relative score step %.3g)' % (max_iter, change))
    # Roundoff-only PSD cleanup, followed by a final profile/score certificate.
    sigma = _core._project_psd(sigma)
    mean, residual, criterion, mean_score = _profile(y_scaled, s_scaled, sigma, fit_mean)
    information, rhs = _core._normal_equations(residual, s_scaled, weight, sigma, 20000)
    certificate = np.linalg.norm(_core.psd_gls(information, rhs, 2) - sigma) / max(np.linalg.norm(sigma), 1e-5)
    if certificate > tol + max(1e-12, .01 * tol):
        raise RuntimeError('GWS covariance fit failed its final constrained-score certificate')
    covariance = sigma * outer_scale
    fitted_mean = origin + mean * scale
    singular = _singular(covariance)
    eigenvalues = np.linalg.eigvalsh(sigma)
    diagnostics = dict(
        converged=True, iterations=iteration, fit_mean=bool(fit_mean),
        covariance_target='centered' if fit_mean else 'uncentered_second_moment',
        estimator='profile_gaussian_ml' if fit_mean else 'zero_mean_gaussian_ml',
        relative_score_step=float(certificate), profile_mean_score=mean_score,
        scaled_objective=criterion, objective_trace=objective_trace,
        backtracking_steps=backtracking_steps, full_dp_singular=singular,
        boundary=singular, min_scaled_eigenvalue=float(eigenvalues[0]),
        linear_algebra_backend=('numba_fused' if _core.fast_kernels is not None
                                and _core.fast_kernels.AVAILABLE else 'numpy'),
    )
    return covariance, fitted_mean, diagnostics


def fit_gws_covariance(effects, sampling_covariance, fit_mean=True,
                       max_iter=200, tol=1e-7, initial=None):
    """Return (PSD covariance, mean, diagnostics) for [D, P_external].

    Each sampling covariance must be positive definite and have the same
    basis and units as the effects.  A free mean is reprofiled for every
    covariance trial.  ``fit_mean=False`` supplies a zero-mean sensitivity fit.
    Nonconvergence raises an error rather than returning a partial estimate.
    """
    _options(fit_mean, max_iter, tol)
    y, s = _validate(effects, sampling_covariance)
    return _fit_validated(y, s, fit_mean, max_iter, tol, initial)


def derived_gws_metrics(covariance, mean):
    """Return metric names/values from a single [D,P] matrix and mean.

    With a free mean the square-root variance ratios are SD ratios, not ratios
    of uncentered RMS magnitudes.  The same algebra also reports raw diagnostic
    matrices: a materially indefinite raw matrix may give |r|>1 or negative
    variance ratios; its undefined square roots remain NaN.
    """
    c, mu = np.asarray(covariance, dtype=float), np.asarray(mean, dtype=float)
    if c.shape != (2, 2) or mu.shape != (2,) or not np.isfinite(c).all() or not np.isfinite(mu).all():
        raise ValueError('Expected a finite (2,2) covariance and length-2 mean')
    vd, cp, vp = c[0, 0], .5 * (c[0, 1] + c[1, 0]), c[1, 1]
    threshold = 1e-10 * max(float(np.max(np.abs(c))), np.finfo(float).tiny)
    slope_dp = cp / vp if vp > threshold else np.nan
    slope_pd = cp / vd if vd > threshold else np.nan
    correlation = cp / np.sqrt(vd * vp) if vd > threshold and vp > threshold else np.nan
    if np.linalg.eigvalsh((c + c.T) / 2)[0] >= -threshold:
        correlation = float(np.clip(correlation, -1, 1))
    ratio_pd = vp / vd if vd > threshold else np.nan
    ratio_dp = vd / vp if vp > threshold else np.nan
    sqrt_pd = np.sqrt(max(vp, 0) / vd) if vd > threshold and vp >= -threshold else np.nan
    sqrt_dp = np.sqrt(max(vd, 0) / vp) if vp > threshold and vd >= -threshold else np.nan
    names = [
        'var_direct', 'cov_direct_population', 'var_population',
        'slope_direct_on_population', 'slope_population_on_direct',
        'r_direct_population', 'var_ratio_population_direct',
        'var_ratio_direct_population', 'sqrt_var_ratio_population_direct',
        'sqrt_var_ratio_direct_population', 'mean_direct', 'mean_population',
        'intercept_direct_on_population', 'intercept_population_on_direct',
    ]
    values = [vd, cp, vp, slope_dp, slope_pd, correlation, ratio_pd, ratio_dp,
              sqrt_pd, sqrt_dp, mu[0], mu[1], mu[0] - slope_dp * mu[1],
              mu[1] - slope_pd * mu[0]]
    return names, np.asarray(values, dtype=float)


def _raw(y, s, fit_mean):
    mean = y.mean(axis=0) if fit_mean else np.zeros(2)
    residual = y - mean
    divisor = len(y) - 1 if fit_mean else len(y)
    return residual.T @ residual / divisor - s.mean(axis=0), mean


def _metric_jackknife(delete, full):
    covariance = _core._jackknife_covariance(delete)
    missing = ~np.isfinite(full)
    covariance[missing, :] = covariance[:, missing] = np.nan
    return covariance, np.sqrt(np.maximum(np.diag(covariance), 0))


def fit_gws_jackknife(effects, sampling_covariance, fit_mean=True,
                      blocks=None, max_iter=200, tol=1e-7):
    """Fit all statistics and refit after deleting each lead SNP or block.

    By default every SNP is one deletion unit.  Explicit blocks must contain
    approximately equally weighted, independent locus groups for the ordinary
    equal-block jackknife formula.  Undefined full/deletion values yield NaN
    SEs for that statistic; no deletion is dropped.  Failed fits raise errors.
    """
    _options(fit_mean, max_iter, tol)
    y, s = _validate(effects, sampling_covariance)
    n = len(y)
    if blocks is None:
        labels, block_ids = np.arange(n), np.arange(n)
    else:
        supplied = np.asarray(blocks)
        if supplied.shape != (n,) or any(x is None or str(x).lower() in ('nan', 'nat', '') for x in supplied):
            raise ValueError('blocks must supply one nonmissing label per retained SNP')
        labels, block_ids = np.unique(supplied, return_inverse=True)
    counts = np.bincount(block_ids)
    if len(labels) < 2 or n - counts.max() < 2:
        raise ValueError('At least two blocks are needed, each leaving at least two SNPs')
    covariance, mean, diagnostics = _fit_validated(y, s, fit_mean, max_iter, tol)
    names, values = derived_gws_metrics(covariance, mean)
    raw_covariance, raw_mean = _raw(y, s, fit_mean)
    _, raw_values = derived_gws_metrics(raw_covariance, raw_mean)
    b, k = len(labels), len(names)
    delete_values, raw_delete_values = np.empty((b, k)), np.empty((b, k))
    delete_covariance, raw_delete_covariance = np.empty((b, 2, 2)), np.empty((b, 2, 2))
    delete_mean, raw_delete_mean = np.empty((b, 2)), np.empty((b, 2))
    delete_iterations, delete_singular = [], []
    for block in range(b):
        keep = block_ids != block
        try:
            cov, mu, detail = _fit_validated(y[keep], s[keep], fit_mean, max_iter, tol, covariance)
        except RuntimeError as exc:
            raise RuntimeError('GWS jackknife block %s failed: %s' % (labels[block], exc)) from exc
        delete_covariance[block], delete_mean[block] = cov, mu
        delete_values[block] = derived_gws_metrics(cov, mu)[1]
        raw_cov, raw_mu = _raw(y[keep], s[keep], fit_mean)
        raw_delete_covariance[block], raw_delete_mean[block] = raw_cov, raw_mu
        raw_delete_values[block] = derived_gws_metrics(raw_cov, raw_mu)[1]
        delete_iterations.append(detail['iterations'])
        delete_singular.append(detail['full_dp_singular'])
    sampling_covariance, se = _metric_jackknife(delete_values, values)
    raw_sampling_covariance, raw_se = _metric_jackknife(raw_delete_values, raw_values)
    warnings = []
    if diagnostics['full_dp_singular'] or any(delete_singular):
        warnings.append('A PSD boundary was encountered; jackknife SEs are descriptive and ordinary Wald inference may be unreliable.')
    if counts.max() > 2 * counts.min():
        warnings.append('Highly unequal block sizes: the ordinary equal-block jackknife may be poorly calibrated.')
    undefined = [name for name, error in zip(names, se) if not np.isfinite(error)]
    if undefined:
        warnings.append('An undefined full-sample or deletion statistic has SE=NA; no invalid deletion was dropped.')
    diagnostics.update(
        n_snps=n, n_blocks=b, block_labels=[str(x) for x in labels],
        block_sizes=counts.tolist(), jackknife='refit',
        jackknife_boundary_count=int(sum(delete_singular)),
        jackknife_boundary=delete_singular,
        jackknife_max_iterations=max(delete_iterations),
        jackknife_iterations=delete_iterations, undefined_se_metrics=undefined,
        raw_covariance_min_eigenvalue=float(np.linalg.eigvalsh(raw_covariance)[0]),
        raw_covariance_is_psd=bool(np.linalg.eigvalsh(raw_covariance)[0] >= 0),
        raw_normalization='n-1' if fit_mean else 'n', warnings=warnings,
    )
    return dict(
        covariance=covariance, mean=mean, names=names, values=values, se=se,
        sampling_covariance=sampling_covariance, delete_values=delete_values,
        delete_covariance=delete_covariance, delete_mean=delete_mean,
        block_labels=labels, raw_covariance=raw_covariance, raw_mean=raw_mean,
        raw_delete_covariance=raw_delete_covariance, raw_delete_mean=raw_delete_mean,
        raw_values=raw_values, raw_delete_values=raw_delete_values,
        raw_sampling_covariance=raw_sampling_covariance, raw_se=raw_se,
        full_dp_singular=diagnostics['full_dp_singular'], diagnostics=diagnostics,
    )
