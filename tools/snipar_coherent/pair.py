"""Coherent zero-mean moments for any two nonredundant effect estimates.

This adapter fits the supplied pair directly; it does not give the second
effect an NTC interpretation or infer other effects by subtraction.  Input
effects, sampling covariances, and LD scores must already be aligned and in
the desired units.  No centering or genotype-frequency scaling is performed.
"""
from __future__ import annotations

import numpy as np

from . import estimator as _core


def _names(effect_names):
    names = tuple(effect_names)
    if (len(names) != 2 or len(set(names)) != 2
            or any(not isinstance(x, str) or not x.strip() for x in names)):
        raise ValueError('effect_names must contain two distinct nonempty strings')
    return names


def pair_singular(covariance):
    """Test singularity after diagonal standardization, independent of units."""
    covariance = np.asarray(covariance, dtype=float)
    if covariance.shape != (2, 2) or not np.isfinite(covariance).all():
        raise ValueError('covariance must be a finite (2,2) matrix')
    variance = np.diag(covariance)
    if np.any(variance <= 0):
        return True
    scale = np.sqrt(variance)
    standardized = covariance / scale[:, None] / scale[None, :]
    spectrum = np.linalg.eigvalsh((standardized + standardized.T) / 2)
    return bool(spectrum[0] <= 1e-8 * max(spectrum[-1], 1e-12))


def derived_pair_metrics(covariance, effect_names=('direct', 'population'),
                         coherent=True):
    """Return ten statistics from one pair matrix.

    Slopes are through-origin latent-effect regression coefficients under the
    zero-mean convention.  Square-root variance ratios are ratios of RMS
    magnitudes.  The unconstrained diagnostic (``coherent=False``) retains
    out-of-range correlations and negative variance ratios; undefined roots
    remain NaN.  A strictly zero denominator variance gives NaN.  No absolute
    variance threshold is imposed, preserving changes of phenotype units.
    """
    first, second = _names(effect_names)
    covariance = np.asarray(covariance, dtype=float)
    if covariance.shape != (2, 2) or not np.isfinite(covariance).all():
        raise ValueError('covariance must be a finite (2,2) matrix')
    v1, v2 = covariance[0, 0], covariance[1, 1]
    cross = (covariance[0, 1] + covariance[1, 0]) / 2
    slope12 = cross / v2 if v2 > 0 else np.nan
    slope21 = cross / v1 if v1 > 0 else np.nan
    correlation = cross / np.sqrt(v1) / np.sqrt(v2) if v1 > 0 and v2 > 0 else np.nan
    if coherent and np.isfinite(correlation):
        if abs(correlation) > 1 + 1e-7:
            raise ValueError('coherent covariance has a materially invalid correlation')
        correlation = np.clip(correlation, -1, 1)
    ratio21 = v2 / v1 if v1 > 0 else np.nan
    ratio12 = v1 / v2 if v2 > 0 else np.nan
    sqrt21 = np.sqrt(v2) / np.sqrt(v1) if v1 > 0 and v2 >= 0 else np.nan
    sqrt12 = np.sqrt(v1) / np.sqrt(v2) if v2 > 0 and v1 >= 0 else np.nan
    names = [
        'var_' + first, 'cov_' + first + '_' + second, 'var_' + second,
        'slope_' + first + '_on_' + second,
        'slope_' + second + '_on_' + first,
        'r_' + first + '_' + second,
        'var_ratio_' + second + '_' + first,
        'var_ratio_' + first + '_' + second,
        'sqrt_var_ratio_' + second + '_' + first,
        'sqrt_var_ratio_' + first + '_' + second,
    ]
    return names, np.asarray([v1, cross, v2, slope12, slope21, correlation,
                             ratio21, ratio12, sqrt21, sqrt12], dtype=float)


def _metric_jackknife(delete_values, values):
    covariance = _core._jackknife_covariance(delete_values)
    undefined = ~np.isfinite(values)
    covariance[undefined, :] = covariance[:, undefined] = np.nan
    return covariance, np.sqrt(np.maximum(np.diag(covariance), 0))


def _blocks(n, n_blocks, supplied):
    if supplied is None:
        if (not np.isfinite(n_blocks) or int(n_blocks) != n_blocks
                or not 2 <= n_blocks <= n):
            raise ValueError('n_blocks must be an integer between 2 and n')
        labels = np.arange(int(n_blocks))
        sizes = np.full(int(n_blocks), n // int(n_blocks), dtype=int)
        sizes[:n % int(n_blocks)] += 1
        ids = np.repeat(labels, sizes)
    else:
        supplied = np.asarray(supplied)
        if (supplied.shape != (n,) or any(x is None or str(x).lower() in
                                        ('nan', 'nat', '') for x in supplied)):
            raise ValueError('blocks must contain one nonmissing label per SNP')
        labels, ids = np.unique(supplied, return_inverse=True)
        sizes = np.bincount(ids)
    if len(labels) < 2 or n - sizes.max() < 2:
        raise ValueError('At least two blocks are required, each leaving at least two SNPs')
    return labels, ids, sizes


def _raw_moments(y, s, ld, block_ids, n_blocks, chunk_size):
    """Accumulate the same scalar inverse-LD weight for every matrix entry."""
    weight = 1 / ld
    weight /= weight.sum()
    mass = np.bincount(block_ids, weights=weight, minlength=n_blocks)
    totals = np.zeros((n_blocks, 3))
    i, j = np.triu_indices(2)
    for start in range(0, len(y), chunk_size):
        sl = slice(start, min(start + chunk_size, len(y)))
        products = (y[sl, i] * y[sl, j] - s[sl, i, j]) * weight[sl, None]
        for k in range(3):
            totals[:, k] += np.bincount(block_ids[sl], weights=products[:, k],
                                        minlength=n_blocks)
    full = totals.sum(axis=0)
    delete = (full - totals) / (1 - mass[:, None])
    return full, delete


def fit_pair(effects, sampling_covariance, ldscores=None, n_blocks=200,
             blocks=None, effect_names=('direct', 'population'), max_iter=200,
             tol=1e-7, chunk_size=20000, progress=None):
    """Fit a coherent pair covariance and a fully refitted block jackknife.

    Rows must be genomically ordered when explicit block labels are absent.
    Default blocks have approximately equal SNP counts.  Each deletion starts
    from the full fitted covariance, then refits all Gaussian product weights
    and the PSD constraint.  Failed fits raise; undefined deletion statistics
    yield NaN SEs without discarding any deletion.  ``progress`` may be a
    callback accepting one dictionary after the full fit and each deletion.

    Supplied sampling covariance must be calibrated and positive definite.
    Inverse LD-score weighting approximates LD redundancy; it is not LD
    deconvolution.  Sampling-covariance estimation uncertainty is not included.
    Boundary SEs are descriptive, not ordinary calibrated Wald uncertainty.
    """
    effect_names = _names(effect_names)
    if progress is not None and not callable(progress):
        raise ValueError('progress must be callable or None')
    for value, name in ((max_iter, 'max_iter'), (chunk_size, 'chunk_size')):
        if not np.isfinite(value) or int(value) != value or value < 1:
            raise ValueError(name + ' must be a positive integer')
    if not np.isfinite(tol) or tol <= 0:
        raise ValueError('tol must be finite and positive')
    y, s, ld = _core._validate(effects, sampling_covariance, ldscores)
    if y.shape[1] != 2:
        raise ValueError('pair effects must have shape (n,2)')
    n = len(y)
    labels, ids, sizes = _blocks(n, n_blocks, blocks)
    b = len(labels)
    options = dict(max_iter=int(max_iter), tol=tol, chunk_size=int(chunk_size))
    covariance, diagnostics = _core._fit_covariance_validated(y, s, ld, **options)
    names, values = derived_pair_metrics(covariance, effect_names)
    full_singular = pair_singular(covariance)
    if progress is not None:
        progress(dict(stage='full_fit', n_snps=n, n_blocks=b,
                      iterations=diagnostics['iterations'],
                      full_pair_singular=full_singular))
    delete_covariance = np.empty((b, 2, 2))
    delete_values = np.empty((b, len(names)))
    deletion_iterations, deletion_singular = [], []
    for block in range(b):
        keep = ids != block
        try:
            deleted, detail = _core._fit_covariance_validated(
                y[keep], s[keep], ld[keep], initial=covariance, **options)
        except RuntimeError as exc:
            raise RuntimeError('Pair jackknife block %s failed: %s'
                               % (labels[block], exc)) from exc
        delete_covariance[block] = deleted
        delete_values[block] = derived_pair_metrics(deleted, effect_names)[1]
        deletion_iterations.append(detail['iterations'])
        deletion_singular.append(pair_singular(deleted))
        if progress is not None:
            progress(dict(stage='jackknife', completed_blocks=block + 1,
                          n_blocks=b, block_label=str(labels[block]),
                          iterations=detail['iterations'],
                          pair_singular=deletion_singular[-1]))
    metric_covariance, se = _metric_jackknife(delete_values, values)
    raw_moments, raw_moment_delete = _raw_moments(y, s, ld, ids, b, int(chunk_size))
    raw_covariance = _core._matrix(raw_moments, 2)
    raw_delete_covariance = np.asarray([_core._matrix(x, 2) for x in raw_moment_delete])
    raw_values = derived_pair_metrics(raw_covariance, effect_names, coherent=False)[1]
    raw_delete_values = np.asarray([
        derived_pair_metrics(cov, effect_names, coherent=False)[1]
        for cov in raw_delete_covariance])
    raw_sampling_covariance, raw_se = _metric_jackknife(raw_delete_values, raw_values)
    warnings = []
    if full_singular or any(deletion_singular):
        warnings.append('A PSD boundary was encountered; jackknife SEs are descriptive and ordinary Wald inference may be unreliable.')
    if sizes.max() > 2 * sizes.min():
        warnings.append('Highly unequal block sizes: the ordinary equal-block jackknife may be poorly calibrated.')
    undefined = [name for name, error in zip(names, se) if not np.isfinite(error)]
    if undefined:
        warnings.append('An undefined full-sample or deletion statistic has SE=NA; no invalid deletion was dropped.')
    diagnostics.update(
        effect_names=list(effect_names), covariance_target='uncentered_second_moment',
        fit_mean=False, n_snps=n, n_blocks=b, block_labels=[str(x) for x in labels],
        block_sizes=sizes.tolist(), jackknife='refit',
        full_pair_singular=full_singular,
        jackknife_boundary_count=int(sum(deletion_singular)),
        jackknife_pair_singular=deletion_singular,
        jackknife_iterations=deletion_iterations,
        jackknife_max_iterations=max(deletion_iterations),
        undefined_se_metrics=undefined,
        raw_covariance_min_eigenvalue=float(np.linalg.eigvalsh(raw_covariance)[0]),
        raw_covariance_is_psd=bool(np.linalg.eigvalsh(raw_covariance)[0] >= 0),
        raw_weight='inverse_LD_score', raw_normalization='sum_weights',
        warnings=warnings,
    )
    return dict(
        covariance=covariance, effect_names=list(effect_names),
        names=names, metric_names=names, values=values, estimates=values, se=se,
        sampling_covariance=metric_covariance, metric_covariance=metric_covariance,
        moment_names=names[:3], moments=values[:3],
        moment_covariance=metric_covariance[:3, :3], moment_se=se[:3],
        moment_delete=delete_values[:, :3], delete_values=delete_values,
        delete_covariance=delete_covariance, block_labels=labels, block_ids=ids,
        raw_covariance=raw_covariance, raw_moments=raw_moments,
        raw_moment_delete=raw_moment_delete,
        raw_moment_covariance=raw_sampling_covariance[:3, :3],
        raw_moment_se=raw_se[:3], raw_values=raw_values, raw_se=raw_se,
        raw_sampling_covariance=raw_sampling_covariance,
        raw_delete_values=raw_delete_values, raw_delete_covariance=raw_delete_covariance,
        full_pair_singular=full_singular, diagnostics=diagnostics,
    )
