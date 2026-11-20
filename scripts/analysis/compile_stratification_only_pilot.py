#!/usr/bin/env python3
"""Audit and summarize the IGE-free stratification-only pilot."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pandas as pd

from run_stratification_only_pilot import OUT, ROOT
from manuscript_helpers import excel

PRIMARY = ['r_direct_population', 'r_direct_avg_NTC', 'sqrt_var_ratio_population_direct']


def collect(out):
    rows, audits = [], []
    for scenario in ['control', 'stratification']:
        for replicate in range(1, 6):
            directory = out / scenario / f'replicate_{replicate:02d}'
            status = directory / 'status.json'
            if not status.exists() or json.loads(status.read_text()).get('stage') != 'complete':
                continue
            config = json.loads((directory / 'config.json').read_text())['config']
            metadata = json.loads((directory / 'pilot_structure_metadata.json').read_text())
            diag = json.loads((directory / 'coherent_diagnostics.json').read_text())
            point = pd.read_csv(directory / 'coherent_corrs.txt', sep='\t').set_index('correlation')
            delete = pd.read_csv(directory / 'coherent_delete.txt', sep='\t')[point.index]
            assert len(delete) == 100 and len(point) == 14 and point.index.is_unique
            assert diag['converged'] and diag['jackknife'] == 'refit'
            values = delete.to_numpy()
            se = np.sqrt(99 / 100 * np.sum((values - values.mean(axis=0)) ** 2, axis=0))
            se[~np.isfinite(point.est)] = np.nan
            np.testing.assert_allclose(se, point.SE, atol=1e-11, rtol=1e-8, equal_nan=True)
            for data in [point.est, delete]:
                np.testing.assert_allclose(data['var_population'], data['var_direct'] + data['var_avg_NTC']
                                           + 2 * data['cov_direct_avg_NTC'], atol=1e-12, rtol=1e-9)
            matrix = pd.read_csv(directory / 'coherent_basis_covariance.tsv', sep='\t', index_col=0).to_numpy()
            eig = np.linalg.eigvalsh(matrix)
            assert eig.min() >= -1e-10 * np.abs(eig).max()
            np.testing.assert_allclose(metadata['realized_fst'], config['fst'], atol=1e-12)
            np.testing.assert_allclose(metadata['realized_environmental_variance_fraction'], config['environmental_fraction'], atol=1e-12)
            np.testing.assert_allclose(metadata['direct_genetic_variance'], .5, atol=1e-10)
            assert metadata['n_offspring'] == 10000
            assert not config['indirect_effects'] and not config['selection'] and not config['ascertainment']
            for metric, row in point.iterrows():
                rows.append(dict(scenario=scenario, replicate=replicate, metric=metric, estimate=row.est,
                    jackknife_se=row.SE, boundary=diag['boundary'], boundary_deletions=diag['jackknife_boundary_count']))
            audits.append(dict(scenario=scenario, replicate=replicate, **metadata,
                n_retained_snps=diag['n_snps'], input_qc=json.dumps(diag['input']['qc']),
                all_SEs_verified=True, covariance_closure_verified=True,
                sumstats_sha256=hashlib.sha256((directory / 'pilot_gwas_chr_1.sumstats.gz').read_bytes()).hexdigest(),
                point_sha256=hashlib.sha256((directory / 'coherent_corrs.txt').read_bytes()).hexdigest(),
                delete_sha256=hashlib.sha256((directory / 'coherent_delete.txt').read_bytes()).hexdigest()))
    results = pd.DataFrame(rows)
    audit = pd.DataFrame(audits)
    summaries = []
    if results.empty:
        return results, pd.DataFrame(), pd.DataFrame(), audit
    for (scenario, metric), group in results.groupby(['scenario', 'metric'], sort=False):
        values = group.estimate[np.isfinite(group.estimate)]
        summaries.append(dict(scenario=scenario, metric=metric, mean_estimate=values.mean(),
            monte_carlo_se=values.std(ddof=1) / np.sqrt(len(values)), n_replicates=len(group), n_valid=len(values),
            minimum=values.min(), maximum=values.max(), full_fit_boundaries=int(group.boundary.sum()),
            undefined_by_model=scenario == 'control' and metric == 'r_direct_avg_NTC'))
    summaries = pd.DataFrame(summaries)
    left = results[results.scenario == 'stratification'].set_index(['replicate', 'metric']).estimate
    right = results[results.scenario == 'control'].set_index(['replicate', 'metric']).estimate
    difference = (left - right).dropna()
    contrasts = []
    for metric in PRIMARY:
        if metric == 'r_direct_avg_NTC':
            continue
        values = difference[difference.index.get_level_values('metric') == metric]
        contrasts.append(dict(metric=metric, mean_stratification_minus_control=values.mean(),
                              paired_monte_carlo_se=values.std(ddof=1) / np.sqrt(len(values)), n_pairs=len(values)))
    # Confirm matched effect directions, rather than assuming RNG calls match.
    for replicate in sorted(set(audit[audit.scenario == 'control'].replicate) & set(audit[audit.scenario == 'stratification'].replicate)):
        effects = [pd.read_csv(out / scenario / f'replicate_{replicate:02d}' / 'pilot_causal_effects.txt', sep=r'\s+').direct.to_numpy()
                   for scenario in ['control', 'stratification']]
        np.testing.assert_allclose(effects[0] / np.linalg.norm(effects[0]), effects[1] / np.linalg.norm(effects[1]), atol=1e-12)
    return results, summaries, pd.DataFrame(contrasts), audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--publish', type=Path)
    args = parser.parse_args()
    out = args.output
    results, summary, contrasts, audit = collect(out)
    if results.empty:
        raise ValueError('No completed results')
    for name, frame in [('replicate_results', results), ('summary_results', summary),
                         ('matched_contrasts', contrasts), ('validation', audit)]:
        frame.to_csv(out / (name + '.tsv'), sep='\t', index=False, na_rep='NA')
    overview = summary[summary.metric.isin(PRIMARY)].copy()
    overview.loc[overview.undefined_by_model, ['mean_estimate', 'monte_carlo_se']] = np.nan
    notes = pd.DataFrame([
        ('Design', 'Five paired seeds; 5,000 families, two offspring per family, 1,000 causal SNPs, base direct genetic variance 0.5; all parents genotyped.'),
        ('Stratification', 'Two equally sized, separately mating populations. Specified frequency Fst=0.001; a population environmental contrast has Var(E_group)/Var(Y)=0.20. Coefficients are calibrated once, retaining chance covariance with genetic signal.'),
        ('Control', 'The same generator with Fst=0 and environmental fraction=0. No selection, ascertainment, IGEs or multigeneration evolution in either scenario.'),
        ('Effects', 'Direct-effect vectors are independently drawn from the frequency contrast. No residualization. Within each paired replicate the effect direction is identical, with scalar normalization to direct variance 0.5 in each population.'),
        ('GWAS', 'SNIPar family linear mixed model with observed parental genotypes, sibling/kinship variance components and an intercept. No ancestry PCs or population-indicator adjustment: this deliberately tests uncorrected structure.'),
        ('Estimator', 'One coherent parental-basis covariance fit, inverse supplied LD scores (all one), per-allele effects, MAF>=0.05, six-SD sampling-correlation filter, 100 fully refitted jackknife blocks. P=D+(maternal NTC+paternal NTC)/2.'),
        ('Uncertainty', 'Across-replicate Monte Carlo SE=SD/sqrt(5). Within-replicate jackknife SEs are separate and are audited from all deletions. Paired contrasts use the SD of matched replicate differences.'),
        ('Boundaries', 'The neutral NTC correlation is undefined by model and hidden in the overview. Raw finite estimates remain in the full results. PSD-boundary jackknife intervals are descriptive.'),
        ('Scope', 'This is the requested stratification-only pilot, not the selection/ascertainment interaction experiment or a calibration of residual stratification in the empirical study.')
    ], columns=['Item', 'Description'])
    excel(out / 'Stratification_only_pilot.xlsx', {'Primary results': overview, 'Matched changes': contrasts,
          'All summary statistics': summary, 'Replicate estimates': results, 'Validation': audit, 'Methods': notes})
    primary = summary.set_index(['scenario', 'metric'])
    change = contrasts.set_index('metric').loc['r_direct_population']
    control = primary.loc[('control', 'r_direct_population')]
    structured = primary.loc[('stratification', 'r_direct_population')]
    n = int(change.n_pairs)
    lines = ['# Stratification-only pilot\n',
        f'Completed runs: {len(audit)}/10; matched replicates: {n}/5. '
        'No production selection/ascertainment interaction simulations were launched by this pilot.\n',
        '## Main result\n',
        f'The mean DGE-population correlation was {control.mean_estimate:.4f} (MCSE {control.monte_carlo_se:.4f}) '
        f'in DGE-only controls and {structured.mean_estimate:.4f} (MCSE {structured.monte_carlo_se:.4f}) under stratification. '
        f'The paired change was {change.mean_stratification_minus_control:.4f} (MCSE {change.paired_monte_carlo_se:.4f}). '
        f'Stratification estimates ranged from {structured.minimum:.4f} to {structured.maximum:.4f}.\n']
    table = ['| Scenario | DGE-population correlation | DGE-average NTC correlation | RMS population/DGE |',
             '|---|---:|---:|---:|']
    for scenario in ['control', 'stratification']:
        fields = []
        for metric in PRIMARY:
            row = primary.loc[(scenario, metric)]
            fields.append('Undefined by model' if row.undefined_by_model else f'{row.mean_estimate:.4f} ({row.monte_carlo_se:.4f})')
        table.append('| ' + scenario + ' | ' + ' | '.join(fields) + ' |')
    lines += ['\n'.join(table) + '\n',
              '\nParentheses give across-replicate Monte Carlo SEs, not mean GWAS/jackknife SEs.\n',
              '## Methods and checks\n']
    lines += [f'**{row.Item}:** {row.Description}\n' for row in notes.itertuples()]
    lines.append(f'All {len(audit)*100:,} deletion fits were checked against reported SEs and covariance identities. '
                 'The requested Fst, environmental variance fraction and direct variance targets were independently verified in every completed replicate.\n')
    lines.append('Figure: points show replicate means and whiskers show +/-1.96 Monte Carlo SE. '
                 'The DGE-only NTC correlation is undefined by model and is not plotted. '
                 'DGE, direct genetic effect; NTC, non-transmitted coefficient; RMS, root mean square.\n')
    (out / 'Pilot_report.md').write_text('\n'.join(lines))
    status = dict(complete=len(audit) == 10, completed_runs=len(audit), paired_replicates=n,
                  indirect_effects=False, production_interaction_jobs_started=False,
                  control_mean_r=control.mean_estimate, stratification_mean_r=structured.mean_estimate,
                  paired_change=change.mean_stratification_minus_control, paired_change_mcse=change.paired_monte_carlo_se)
    (out / 'validation_summary.json').write_text(json.dumps(status, indent=2) + '\n')
    plotter = ROOT / 'scripts/plots/plot_stratification_only_pilot.R'
    if plotter.exists():
        subprocess.run(['Rscript', str(plotter), str(out)], check=True)
    if args.publish:
        destination = args.publish
        destination.mkdir(parents=True, exist_ok=True)
        for path in out.iterdir():
            if path.is_file() and path.suffix in {'.tsv', '.xlsx', '.md', '.json'} and 'pid' not in path.name:
                shutil.copy2(path, destination / path.name)
        if (out / 'figures').exists():
            shutil.copytree(out / 'figures', destination / 'figures', dirs_exist_ok=True)
        shutil.copytree(out / 'code', destination / 'code', dirs_exist_ok=True)
        shutil.copy2(Path(__file__), destination / 'code' / Path(__file__).name)
        if plotter.exists():
            shutil.copy2(plotter, destination / 'code' / plotter.name)
        for scenario in ['control', 'stratification']:
            for path in (out / scenario).glob('replicate_*/*'):
                if path.is_file() and (path.name.startswith('coherent_') or path.name in
                    {'config.json', 'status.json', 'pilot_structure_metadata.json', 'pilot_causal_effects.txt'}):
                    target = destination / 'simulation_outputs' / scenario / path.parent.name / path.name
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(path, target)
        (destination / 'checksums.sha256').write_text('\n'.join(
            hashlib.sha256(p.read_bytes()).hexdigest() + '  ' + str(p.relative_to(destination))
            for p in sorted(destination.rglob('*')) if p.is_file() and p.name != 'checksums.sha256') + '\n')
    print(json.dumps(status, indent=2))


if __name__ == '__main__':
    main()
