#!/usr/bin/env python3
"""Collect fitted genome-wide covariance results for Figure 1 and Table S4.

The submitted workbook supplies names, cohort counts and effective-N metadata.
Effect estimates and standard errors always come from the fitted result files.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import norm

from manuscript_helpers import PRIMARY, ROOT, read, singular_dn


def bh(p):
    p = np.asarray(p, dtype=float)
    if not np.isfinite(p).all():
        raise ValueError("All eligible tests must have finite P values")
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum(1, np.minimum.accumulate(
        (p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1])
    return adjusted


def collect(fits, workbook, traits):
    book = load_workbook(workbook, read_only=True, data_only=True)
    sheet = book['Supplementary Table 4']
    metadata = {row[0]: row for row in sheet.iter_rows(min_row=3, values_only=True)
                if isinstance(row[0], str) and isinstance(row[2], (int, float))}
    rows = []
    for trait in traits:
        meta = metadata[trait['name']]
        row = dict(phenotype_code=trait['code'], phenotype=trait['name'], category=trait['category'],
                   n_cohorts=meta[1], n_eff_median_direct=meta[2], n_eff_median_population=meta[3])
        if meta[2] < 5000:
            row.update(fit_status='not_fitted_below_effective_n', dn_covariance_boundary=None, eligible=False)
            rows.append(row)
            continue
        prefix = fits / 'phenotypes' / trait['code'] / 'meta_v2_old_finn_ukb'
        points = read(str(prefix) + '_corrs.txt').set_index('correlation')
        if points.index.duplicated().any():
            raise ValueError(f"Duplicate fitted metrics: {trait['code']}")
        diagnostic = json.loads(Path(str(prefix) + '_diagnostics.json').read_text())
        if not diagnostic['converged'] or diagnostic['jackknife'] != 'refit' or diagnostic['n_blocks'] != 200:
            raise ValueError(f"Expected a converged 200-block refit: {trait['code']}")
        covariance = read(str(prefix) + '_covariance.tsv', matrix=True)
        dn = covariance.loc[['direct', 'avg_NTC'], ['direct', 'avg_NTC']].to_numpy(float)
        singular = singular_dn(dn)
        deletes = read(str(prefix) + '_delete.txt')
        if len(deletes) != 200:
            raise ValueError(f"Missing jackknife deletions: {trait['code']}")
        row.update(fit_status='fitted', n_snps=diagnostic['n_snps'], n_blocks=200,
                   dn_covariance_boundary=singular)
        for metric in points.index:
            estimate, se = points.loc[metric, ['est', 'SE']]
            values = deletes[metric].to_numpy(float)
            expected = (np.sqrt(199 / 200 * np.sum((values - values.mean()) ** 2))
                        if np.isfinite(values).all() and np.isfinite(estimate) else np.nan)
            np.testing.assert_allclose(se, expected, rtol=2e-8, atol=1e-12, equal_nan=True)
            row[metric], row[metric + '_se'] = estimate, se
        row['eligible'] = meta[2] >= 5000 and not singular
        rows.append(row)
    book.close()
    result = pd.DataFrame(rows)
    for metric, null, alternative in zip(PRIMARY, [1, 0, 1], ['less', 'two-sided', 'two-sided']):
        eligible = result.eligible
        se = result.loc[eligible, metric + '_se'].to_numpy(float)
        if not (np.isfinite(se) & (se > 0)).all():
            raise ValueError(f"Invalid standard error in eligible family: {metric}")
        z = (result.loc[eligible, metric].to_numpy(float) - null) / se
        p = norm.cdf(z) if alternative == 'less' else 2 * norm.sf(np.abs(z))
        result.loc[eligible, metric + '_p'] = p
        result.loc[eligible, metric + '_fdr'] = bh(p)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fits', required=True, type=Path)
    parser.add_argument('--workbook', type=Path, default=ROOT / 'results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx')
    parser.add_argument('--traits', type=Path, default=ROOT / 'config/traits.json')
    parser.add_argument('--output', type=Path, help='Default: FITS/empirical_results.tsv')
    args = parser.parse_args()
    result = collect(args.fits, args.workbook, json.loads(args.traits.read_text())['phenotypes'])
    output = args.output or args.fits / 'empirical_results.tsv'
    output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output, sep='\t', index=False, na_rep='NA')
    print(f"Collected {len(result)} traits; {int(result.eligible.sum())} eligible tests per metric")


if __name__ == '__main__':
    main()
