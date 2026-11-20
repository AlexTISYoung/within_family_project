#!/usr/bin/env python3
"""Verify completed joint simulations without changing their inputs or fits."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_joint_mechanism_simulations import OUT, ROOT, PROFILES


def audit(out):
    spec = importlib.util.spec_from_file_location('coherent_cli_audit', ROOT / 'tools/snipar_coherent/correlate.py')
    cli = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cli)
    rows = []
    for path in sorted((out / 'simulations').glob('*/replicate_*/status.json')):
        directory = path.parent
        if json.loads(path.read_text())['stage'] != 'complete':
            continue
        meta = json.loads((directory / 'joint_simulation_metadata.json').read_text())
        config = meta['config']
        diag = json.loads((directory / 'coherent_diagnostics.json').read_text())
        assert diag['converged'] and diag['jackknife'] == 'refit'
        assert diag['n_blocks'] == config['blocks'] == 100
        point = pd.read_csv(directory / 'coherent_corrs.txt', sep='\t').set_index('correlation')
        delete = pd.read_csv(directory / 'coherent_delete.txt', sep='\t')[point.index]
        assert len(delete) == 100
        assert point.index.is_unique and len(point) == 14
        values = delete.to_numpy(float)
        centered = values - values.mean(axis=0)
        se = np.sqrt(99 / 100 * np.sum(centered ** 2, axis=0))
        se[~np.isfinite(point.est.to_numpy())] = np.nan
        np.testing.assert_allclose(se, point.SE, rtol=1e-8, atol=1e-11, equal_nan=True)
        for data in [point.est, delete]:
            np.testing.assert_allclose(data['var_population'], data['var_direct'] + data['var_avg_NTC']
                                       + 2 * data['cov_direct_avg_NTC'], rtol=1e-10, atol=1e-12)
        basis = pd.read_csv(directory / 'coherent_basis_covariance.tsv', sep='\t', index_col=0).to_numpy(float)
        eigenvalues = np.linalg.eigvalsh(basis)
        assert eigenvalues.min() >= -1e-10 * np.abs(eigenvalues).max()
        np.testing.assert_allclose(meta['initial']['direct_variance'], config['h2'])
        np.testing.assert_allclose(meta['initial']['indirect_variance'], config['h2'] * config['ige'], atol=1e-12)
        assert meta['analysis_offspring'] == (5000 if config.get('ascertain') else 10000)
        # Re-run input preparation only: check the proposed correlation filter
        # rather than asserting it was enabled in the original command.
        args = cli.build_parser().parse_args([
            str(directory / 'joint_gwas_chr_1.sumstats.gz'), str(directory / 'unused_audit_prefix'),
            '--ldscores', str(directory / 'joint_ld_chr_1.l2.ldscore.gz'), '--corr_filter', '6'])
        prepared = cli.prepare_inputs(args)
        filtered = prepared[-1]['qc']
        assert filtered['rows_retained'] == diag['n_snps'] - filtered['excluded_corr']
        final = meta['history'][-1]
        recent = [x for x in meta['history'] if 10 <= x['generation'] < 20]
        rows.append(dict(profile=config['profile'], replicate=config['replicate'],
            n_snps=diag['n_snps'], n_delete_fits=len(delete), full_fit_boundary=diag['boundary'],
            boundary_deletions=diag['jackknife_boundary_count'],
            corr_filter_used=diag['input']['corr_filter'],
            snps_excluded_if_corr_filter_6=filtered['excluded_corr'],
            actual_causal_effect_correlation=meta['initial']['realized_effect_correlation'],
            initial_direct_variance=meta['initial']['direct_variance'],
            initial_combined_parent_ige_variance=meta['initial']['indirect_variance'],
            fixed_environmental_residual_variance=meta['fixed_residual_variance'],
            analysis_offspring=meta['analysis_offspring'],
            final_pre_ascertainment_direct_variance=final['genetic_variance'],
            final_pre_ascertainment_phenotypic_variance=final['phenotypic_variance'],
            final_pre_ascertainment_ige_variance=final['indirect_variance'],
            selection_VS_over_final_pre_ascertainment_VP=(config['selection'] / final['phenotypic_variance']
                                                         if config['selection'] else np.inf),
            mean_mate_correlation_last_ten_generations=np.mean([x['mate_phenotype_correlation'] for x in recent]),
            final_ld_variance=final['signed_offdiagonal_ld_variance'],
            point_sha256=hashlib.sha256((directory / 'coherent_corrs.txt').read_bytes()).hexdigest(),
            delete_sha256=hashlib.sha256((directory / 'coherent_delete.txt').read_bytes()).hexdigest()))
    frame = pd.DataFrame(rows)
    assert len(frame) == 60 and set(frame.profile) == set(PROFILES)
    assert (frame.groupby('profile').size() == 5).all()
    frame.to_csv(out / 'joint_simulation_validation.tsv', sep='\t', index=False, na_rep='NA')
    result = dict(complete=True, simulation_runs=len(frame), delete_fits=int(frame.n_delete_fits.sum()),
                  all_metric_SEs_reconstructed=True, all_covariance_identities_verified=True,
                  correlation_filter_enabled_in_original_runs=False,
                  total_snps_excluded_by_optional_six_SD_filter=int(frame.snps_excluded_if_corr_filter_6.sum()),
                  simulation_only=True, empirical_job_owner='Separate worker, per user instruction')
    (out / 'joint_simulation_validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    audit(parser.parse_args().output)
