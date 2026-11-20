#!/usr/bin/env python3
"""Audit the IGE-free factorial experiment and summarize paired interactions."""

import argparse
import fcntl
import hashlib
import itertools
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd

from manuscript_helpers import excel
from run_structure_selection_ascertainment import OUT, ROOT, save_json

PRIMARY = ['r_direct_population', 'r_direct_avg_NTC', 'sqrt_var_ratio_population_direct']
FACTORS = ['stratification', 'selection', 'ascertainment']
LABELS = {
    'p0_s0_a0': 'DGE-only control',
    'p1_s0_a0': 'Stratification',
    'p0_s1_a0': 'Stabilizing selection',
    'p1_s1_a0': 'Stratification + selection',
    'p0_s0_a1': 'Ascertainment',
    'p1_s0_a1': 'Stratification + ascertainment',
    'p0_s1_a1': 'Selection + ascertainment',
    'p1_s1_a1': 'Stratification + selection + ascertainment',
}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def jackknife_se(values):
    values = np.asarray(values)
    return np.sqrt((len(values) - 1) / len(values) * np.sum((values - values.mean(axis=0)) ** 2, axis=0))


def audit_world(directory):
    meta = json.loads((directory / 'world_metadata.json').read_text())
    cfg = meta['config']
    effects = pd.read_csv(directory / 'world_causal_effects.tsv', sep='\t')
    offspring = pd.read_csv(directory / 'world_offspring_components.tsv', sep='\t')
    np.testing.assert_allclose(effects.direct / effects.raw_direct,
                               (effects.direct / effects.raw_direct).iloc[0], atol=1e-12)
    assert (effects.indirect == 0).all() and not meta['indirect_effects']
    assert not meta['effects_residualized'] and not meta['effects_rescaled_after_founders']
    np.testing.assert_allclose(meta['specified_founder_frequency_fst'], cfg['fst'] if cfg['stratification'] else 0, atol=1e-12)
    np.testing.assert_allclose(meta['initial_environmental_fraction'], cfg['environment_fraction'] if cfg['stratification'] else 0, atol=1e-12)
    np.testing.assert_allclose(meta['history'][0]['genetic_variance'], cfg['h2'], atol=1e-12)
    assert len(meta['history']) == cfg['generations'] + 1
    if cfg['selection']:
        np.testing.assert_allclose(meta['fixed_selection_width'] / meta['initial_phenotypic_variance'], cfg['selection_width'])
    else:
        assert meta['fixed_selection_width'] is None
    assert len(offspring) == 2 * cfg['families']
    retained = offspring.phenotype > offspring.phenotype.median()
    np.testing.assert_array_equal(offspring.retained_above_median, retained)
    assert retained.sum() == cfg['families']
    for ascertained in (False, True):
        selected = offspring[retained] if ascertained else offspring
        path = directory / ('world_phenotype_ascertained.txt' if ascertained else 'world_phenotype.txt')
        phenotype = pd.read_csv(path, sep=r'\s+')
        np.testing.assert_array_equal(phenotype.IID, selected.IID)
        np.testing.assert_allclose(phenotype.phenotype, selected.phenotype)
        assert meta['ascertainment'][int(ascertained)]['n_offspring'] == len(selected)
    history = pd.DataFrame(meta['history']).assign(world=cfg['world'], replicate=cfg['replicate'])
    history['baseline_selection_width_ratio'] = cfg['selection_width'] if cfg['selection'] else np.inf
    history['realized_selection_width_ratio'] = (meta['fixed_selection_width'] / history.phenotypic_variance
                                               if cfg['selection'] else np.inf)
    final = meta['history'][-1]
    audit = dict(world=cfg['world'], replicate=cfg['replicate'], seed=cfg['seed'],
        specified_founder_fst=meta['specified_founder_frequency_fst'],
        initial_sampled_frequency_fst=meta['history'][0]['sampled_allele_frequency_fst'],
        final_sampled_frequency_fst=final['sampled_allele_frequency_fst'],
        initial_environment_fraction=meta['initial_environmental_fraction'],
        final_environment_fraction=final['environmental_variance_fraction'],
        initial_direct_variance=meta['history'][0]['genetic_variance'],
        final_direct_variance=final['genetic_variance'], final_phenotypic_variance=final['phenotypic_variance'],
        final_direct_environment_covariance=final['direct_environment_covariance'],
        final_signed_offdiagonal_ld_variance=final['signed_offdiagonal_ld_variance'],
        final_direct_group_mean_difference=final['direct_group_mean_difference'],
        fixed_environment_coefficient=meta['fixed_environmental_group_coefficient'],
        fixed_selection_width=meta['fixed_selection_width'], generations=cfg['generations'],
        ascertained_high_environment_group_fraction=meta['ascertainment'][1]['high_environment_group_fraction'],
        ascertained_environment_fraction=meta['ascertainment'][1]['environmental_variance_fraction'],
        ascertained_phenotypic_variance=meta['ascertainment'][1]['phenotypic_variance'],
        targets_verified=True, ascertainment_verified=True, effects_sha256=sha256(directory / 'world_causal_effects.tsv'))
    return audit, history, effects.direct.to_numpy()


def collect(out):
    rows, audits, world_audits, histories, effects_by_rep = [], [], [], [], {}
    audited_worlds = set()
    for directory in sorted((out / 'analyses').glob('*/replicate_*')):
        status_path = directory / 'status.json'
        if not status_path.exists():
            continue
        status = json.loads(status_path.read_text())
        if status.get('stage') != 'complete':
            continue
        world = Path(status['world_directory'])
        if world not in audited_worlds:
            audit, history, effects = audit_world(world)
            world_audits.append(audit)
            histories.append(history)
            effects_by_rep.setdefault(status['replicate'], []).append(effects / np.linalg.norm(effects))
            audited_worlds.add(world)
        point = pd.read_csv(directory / 'coherent_corrs.txt', sep='\t').set_index('correlation')
        delete = pd.read_csv(directory / 'coherent_delete.txt', sep='\t')[point.index]
        diag = json.loads((directory / 'coherent_diagnostics.json').read_text())
        assert diag['converged'] and diag['jackknife'] == 'refit'
        assert len(delete) == diag['n_blocks'] == status['blocks'] and len(point) == 14 and point.index.is_unique
        se = jackknife_se(delete)
        se[~np.isfinite(point.est)] = np.nan
        np.testing.assert_allclose(se, point.SE, atol=1e-11, rtol=1e-8, equal_nan=True)
        for data in (point.est, delete):
            np.testing.assert_allclose(data['var_population'], data['var_direct'] + data['var_avg_NTC']
                                       + 2 * data['cov_direct_avg_NTC'], atol=1e-12, rtol=1e-9)
        matrix = pd.read_csv(directory / 'coherent_basis_covariance.tsv', sep='\t', index_col=0).to_numpy()
        eigenvalues = np.linalg.eigvalsh(matrix)
        assert eigenvalues.min() >= -1e-10 * np.abs(eigenvalues).max()
        record = dict(scenario=status['scenario'], label=LABELS[status['scenario']], replicate=status['replicate'],
                      **{factor: status[factor] for factor in FACTORS})
        for metric, row in point.iterrows():
            rows.append(dict(record, metric=metric, estimate=row.est, jackknife_se=row.SE))
        # These two coordinates are defined even when a correlation with N is not.
        for metric, values, deletions in (
            ('aligned_NTC_over_DGE', point.est.cov_direct_avg_NTC / point.est.var_direct,
             delete.cov_direct_avg_NTC / delete.var_direct),
            ('uncorrelated_NTC_variance_over_DGE', point.est.var_avg_NTC / point.est.var_direct
             - (point.est.cov_direct_avg_NTC / point.est.var_direct) ** 2,
             delete.var_avg_NTC / delete.var_direct - (delete.cov_direct_avg_NTC / delete.var_direct) ** 2)):
            rows.append(dict(record, metric=metric, estimate=values, jackknife_se=float(jackknife_se(deletions))))
        audits.append(dict(record, n_snps=diag['n_snps'], n_blocks=diag['n_blocks'],
            boundary=diag['boundary'], boundary_deletions=diag['jackknife_boundary_count'],
            all_SEs_verified=True, covariance_closure_verified=True,
            input_qc=json.dumps(diag['input']['qc']),
            sumstats_sha256=sha256(directory / 'gwas_chr_1.sumstats.gz'),
            point_sha256=sha256(directory / 'coherent_corrs.txt'), delete_sha256=sha256(directory / 'coherent_delete.txt')))
    for effects in effects_by_rep.values():
        for other in effects[1:]:
            np.testing.assert_allclose(effects[0], other, atol=1e-12)
    return (pd.DataFrame(rows), pd.DataFrame(audits), pd.DataFrame(world_audits),
            pd.concat(histories, ignore_index=True) if histories else pd.DataFrame())


def summarize(results):
    rows = []
    for (scenario, metric), group in results.groupby(['scenario', 'metric'], sort=False):
        values = group.estimate[np.isfinite(group.estimate)]
        rows.append(dict(scenario=scenario, label=LABELS[scenario], metric=metric,
            **{factor: bool(group.iloc[0][factor]) for factor in FACTORS},
            mean_estimate=values.mean(), monte_carlo_se=values.std(ddof=1) / np.sqrt(len(values)),
            n_replicates=len(group), n_valid=len(values), minimum=values.min(), maximum=values.max(),
            undefined_by_model=scenario == 'p0_s0_a0' and metric == 'r_direct_avg_NTC'))
    return pd.DataFrame(rows)


def paired_contrasts(results):
    """All conditional main effects, two-way interactions and the three-way interaction."""
    rows, replicate_rows = [], []
    for order in (1, 2, 3):
        for active in itertools.combinations(FACTORS, order):
            fixed = [x for x in FACTORS if x not in active]
            for fixed_values in itertools.product((False, True), repeat=len(fixed)):
                settings = dict(zip(fixed, fixed_values))
                terms = {}
                for values in itertools.product((False, True), repeat=len(active)):
                    factors = dict(settings, **dict(zip(active, values)))
                    scenario = 'p%d_s%d_a%d' % tuple(factors[x] for x in FACTORS)
                    terms[scenario] = (-1) ** (len(active) - sum(values))
                name = ' x '.join(active)
                condition = ', '.join('%s=%d' % x for x in settings.items()) or 'all factors'
                for metric, group in results.groupby('metric', sort=False):
                    # The neutral model has no NTC variance, so r(D,N) contrasts
                    # involving it have no population-level target.
                    if metric == 'r_direct_avg_NTC' and 'p0_s0_a0' in terms:
                        continue
                    wide = group.pivot(index='replicate', columns='scenario', values='estimate').reindex(columns=list(terms))
                    wide = wide.replace([np.inf, -np.inf], np.nan).dropna()
                    if wide.empty:
                        continue
                    differences = wide.mul(pd.Series(terms)).sum(axis=1)
                    record = dict(contrast=name, order=order, condition=condition, metric=metric,
                                  formula=' '.join('%+d*%s' % (value, key) for key, value in terms.items()))
                    rows.append(dict(record, mean_change=differences.mean(),
                        paired_monte_carlo_se=differences.std(ddof=1) / np.sqrt(len(differences)), n_pairs=len(differences)))
                    replicate_rows.extend(dict(record, replicate=replicate, change=value)
                                          for replicate, value in differences.items())
    return pd.DataFrame(rows), pd.DataFrame(replicate_rows)


def methods(out):
    cfg = json.loads(next((out / 'worlds').glob('*/replicate_*/config.json')).read_text())['config']
    return pd.DataFrame([
        ('Design', f"A 2 x 2 x 2 factorial design crossed population stratification, stabilizing selection and offspring ascertainment. Five matched seeds per condition; {cfg['snps']:,} causal, physically unlinked biallelic SNPs; {cfg['families']:,} final families with two offspring each and both parents genotyped. No IGEs or primary phenotypic assortative mating were simulated."),
        ('Founders', f"Allele frequencies were drawn using SNIPar's native frequency generator (minimum ancestral MAF 0.05). Structured populations were initialized with equally sized subpopulations and specified-frequency Fst={cfg['fst']}. Direct effects were drawn independently of the frequency contrast and scaled once to realized founder genetic variance {cfg['h2']}. They were not residualized against ancestry or rescaled later. Matched worlds shared the same direct-effect direction."),
        ('Environment', f"Independent Gaussian environmental noise had fixed variance {1-cfg['h2']}. A centered subpopulation indicator was assigned a fixed coefficient calibrated in founders to Var(E_group)/Var(Y)={cfg['environment_fraction']}, including chance covariance between the genetic and environmental components. The coefficient was not recalibrated in later generations. Controls had no frequency or environmental contrast."),
        ('Selection and mating', f"Populations evolved for {cfg['generations']} generations with {cfg['breeding_pairs']:,} breeding pairs in total. Structured groups mated separately and retained equal census sizes, with no migration. Sex-specific survival probability was exp(-Y^2/(2 V_S)), with a shared fixed optimum of zero and fixed V_S={cfg['selection_width']} times initial phenotypic variance. Neutral worlds had survival probability one. Survivors mated randomly within group; reproduction was sampled with replacement at intermediate generations, while final sampled parents were unique within sex. Full-sibling mating was excluded. Offspring were sampled before viability selection."),
        ('Ascertainment', 'The final offspring sample was analyzed both in full and retaining only offspring with phenotypes strictly above the pooled median. Both analyses shared the same genotypes, phenotype values and parents. Ascertainment therefore halved offspring N and could alter ancestry composition and family structure; no inverse-probability weighting was applied.'),
        ('GWAS', 'SNIPar family linear mixed models jointly included offspring and observed parental genotypes, with sibling and kinship variance components and an intercept. No ancestry PCs or population indicator were fitted. Sparse kinship represented known siblings and first cousins, not all distant relatedness accumulated during forward simulation. This experiment concerns uncorrected population structure, not a calibration of residual stratification in the empirical meta-analysis.'),
        ('Moment estimation', f"The coherent parental-basis covariance estimator used per-allele effects, MAF >= 0.05, a six-SD sampling-correlation filter, supplied LD scores of one, and {cfg['blocks']} fully refitted block-jackknife deletions. Physically unlinked loci may nevertheless develop structure- or selection-induced LD. Population effects were defined as P=D+(maternal NTC+paternal NTC)/2. Primary outputs were r(D,P), r(D,average NTC), and sqrt(Var(P)/Var(D))."),
        ('Uncertainty and interactions', 'Across-replicate MCSE was SD/sqrt(n), and displayed intervals were mean +/- 1.96 MCSE; these describe Monte Carlo precision, not a biological prediction interval. Paired changes and difference-in-differences were calculated within each seed before averaging. They are paired by causal effect directions and seed, not by identical evolved genotypes. All reported within-replicate jackknife SEs and the covariance identity were independently audited. Only five replicates were run, so MCSEs and normal intervals are approximate.'),
        ('Interpretation', 'The DGE-only neutral model has zero NTC variance, making r(D,NTC) undefined; its numerical estimates remain in the raw results but are omitted from the main display and interaction contrasts involving that condition. PSD constraints can generate boundary estimates, especially for weak NTC signals. More stable normalized coordinates k=Cov(D,N)/Var(D) and u^2=Var(N)/Var(D)-k^2 are also reported. The three primary metrics contain only two independent normalized covariance quantities.'),
        ('Realized parameters', 'Initial and final sampled-frequency Fst, environmental component fractions, genetic and phenotypic variance, group mean differences, and signed off-diagonal LD variance are reported. Sampled-frequency Fst includes finite-sample/drift effects; it is distinguished from the calibrated founder-frequency target. Environmental component fraction is Var(E_group)/Var(Y), not a regression R-squared when D and environment covary. Pooled signed LD includes structure and drift as well as selection.'),
    ], columns=['Item', 'Description'])


def report(out, summary, contrasts, notes, status):
    lines = ['# Stratification, stabilizing selection and ascertainment',
             '\nCompleted analyses: %d/40; completed worlds: %d/20. %s' %
             (status['completed_analyses'], status['completed_worlds'], 'Complete.' if status['complete'] else 'Interim results; the batch is not complete.'),
             '\n## Primary results', '\nParentheses give Monte Carlo SE across replicates.',
             '\n| Scenario | Replicates | r(DGE, population) | r(DGE, average NTC) | RMS population/DGE |',
             '|---|---:|---:|---:|---:|']
    for scenario, label in LABELS.items():
        group = summary[summary.scenario == scenario].set_index('metric')
        if group.empty:
            continue
        fields = ['Undefined by model' if group.loc[m, 'undefined_by_model'] else
                  '%.4f (%.4f)' % (group.loc[m, 'mean_estimate'], group.loc[m, 'monte_carlo_se']) for m in PRIMARY]
        lines.append('| %s | %d | %s |' % (label, group.iloc[0].n_replicates, ' | '.join(fields)))
    lines += ['\n## Paired interactions',
              '\nThese are difference-in-differences, not differences between unpaired scenario means.',
              '\n| Interaction | Condition | Metric | Mean interaction (MCSE) | Pairs |',
              '|---|---|---|---:|---:|']
    for row in contrasts[(contrasts.order >= 2) & contrasts.metric.isin(PRIMARY)].itertuples() if not contrasts.empty else []:
        lines.append('| %s | %s | %s | %.4f (%.4f) | %d |' %
                     (row.contrast, row.condition, row.metric, row.mean_change, row.paired_monte_carlo_se, row.n_pairs))
    lines += ['\n## Methods', *['\n**%s:** %s' % (x.Item, x.Description) for x in notes.itertuples()],
              '\n## Figure legend', '\nPoints show scenario means and whiskers mean +/-1.96 MCSE across matched replicates. '
              'Columns show the DGE-population correlation, DGE-average NTC correlation, and RMS population/DGE magnitude ratio. '
              'Shape distinguishes full-sample and above-median ascertainment analyses. DGE: direct genetic effect; '
              'NTC: non-transmitted coefficient; RMS: root mean square; MCSE: Monte Carlo standard error; '
              'Fst: allele-frequency differentiation; IGE: indirect genetic effect; LD: linkage disequilibrium. '
              'The neutral DGE-only NTC correlation is undefined and omitted.']
    (out / 'Interaction_report.md').write_text('\n'.join(lines) + '\n')


def publish(out, destination):
    destination.mkdir(parents=True, exist_ok=True)
    for path in out.iterdir():
        if path.is_file() and path.suffix in {'.tsv', '.xlsx', '.md', '.json'} and 'pid' not in path.name:
            shutil.copy2(path, destination / path.name)
    for name in ('figures', 'code'):
        if (out / name).exists():
            shutil.copytree(out / name, destination / name, dirs_exist_ok=True)
    for path in (Path(__file__), ROOT / 'scripts/plots/plot_structure_selection_ascertainment.R'):
        if path.exists():
            target = destination / 'code' / path.relative_to(ROOT)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, target)
    for category in ('worlds', 'analyses'):
        for path in (out / category).glob('*/replicate_*/*'):
            if path.is_file() and (path.name.startswith('coherent_') or path.name in
                {'config.json', 'status.json', 'world_metadata.json', 'world_causal_effects.tsv'}):
                target = destination / 'simulation_outputs' / path.relative_to(out)
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(path, target)
    (destination / 'checksums.sha256').write_text('\n'.join(
        sha256(p) + '  ' + str(p.relative_to(destination))
        for p in sorted(destination.rglob('*')) if p.is_file() and p.name != 'checksums.sha256') + '\n')


def compile_review(args):
    results, audit, worlds, history = collect(args.output)
    if results.empty:
        print('No completed analyses yet')
        return
    summary = summarize(results)
    contrasts, replicate_contrasts = paired_contrasts(results)
    notes = methods(args.output)
    status = dict(complete=len(audit) == 40 and len(worlds) == 20,
                  completed_analyses=len(audit), completed_worlds=len(worlds), indirect_effects=False,
                  fully_audited_jackknife_deletions=int(audit.n_blocks.sum()),
                  expected_analyses=40, expected_worlds=20)
    overview = summary[summary.metric.isin(PRIMARY)].copy()
    overview.loc[overview.undefined_by_model, ['mean_estimate', 'monte_carlo_se']] = np.nan
    for name, frame in [('replicate_results', results), ('summary_results', summary), ('primary_results', overview),
                        ('matched_contrasts', contrasts), ('replicate_contrasts', replicate_contrasts),
                        ('validation', audit), ('world_diagnostics', worlds), ('generation_history', history)]:
        frame.to_csv(args.output / (name + '.tsv'), sep='\t', index=False, na_rep='NA')
    excel(args.output / 'Structure_selection_ascertainment.xlsx', {
        'Run status': pd.DataFrame([('Analysis status', 'Complete' if status['complete'] else 'INTERIM: batch incomplete'),
            ('Completed analyses', len(audit)), ('Planned analyses', 40),
            ('Audited population histories', len(worlds)), ('Planned population histories', 20),
            ('Planned matched replicates per condition', 5)], columns=['Item', 'Value']),
        'Primary results': overview, 'Paired interactions': contrasts,
        'All summary statistics': summary, 'Replicate estimates': results,
        'Paired replicate contrasts': replicate_contrasts, 'Realized parameters': worlds,
        'Generation history': history, 'Validation': audit, 'Methods': notes})
    report(args.output, summary, contrasts, notes, status)
    save_json(args.output / 'validation_summary.json', status)
    plotter = ROOT / 'scripts/plots/plot_structure_selection_ascertainment.R'
    if plotter.exists():
        subprocess.run(['Rscript', str(plotter), str(args.output)], check=True)
    if args.publish:
        publish(args.output, args.publish)
    print(json.dumps(status, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--publish', type=Path)
    parser.add_argument('--watch', action='store_true')
    parser.add_argument('--launch', action='store_true')
    parser.add_argument('--interval', type=float, default=60.)
    parser.add_argument('--hours', type=float, default=6.)
    args = parser.parse_args()
    if args.interval <= 0 or args.hours <= 0:
        parser.error('Polling interval and duration must be positive')
    if args.launch:
        if not args.watch:
            parser.error('--launch requires --watch')
        with (args.output / 'review_watcher.log').open('a') as log:
            process = subprocess.Popen([sys.executable, '-u', str(Path(__file__).resolve())] +
                [x for x in sys.argv[1:] if x != '--launch'], stdin=subprocess.DEVNULL,
                stdout=log, stderr=subprocess.STDOUT, start_new_session=True, cwd=ROOT)
        save_json(args.output / 'review_watcher_pid.json', dict(pid=process.pid, launched_unix=time.time()))
        print('Detached review publisher:', process.pid)
        return
    previous = None
    deadline = time.time() + args.hours * 3600
    while True:
        batch_path = args.output / 'batch_status.json'
        batch = json.loads(batch_path.read_text()) if batch_path.exists() else {}
        signature = json.dumps(batch, sort_keys=True)
        if not args.watch or signature != previous:
            if args.watch:
                command = [sys.executable, str(Path(__file__).resolve()), '--output', str(args.output)]
                if args.publish:
                    command += ['--publish', str(args.publish)]
                subprocess.run(command, cwd=ROOT, check=True)
            else:
                # Serialize runner refreshes and Dropbox exports, including plots.
                with (args.output / '.review.lock').open('a') as lock:
                    fcntl.flock(lock, fcntl.LOCK_EX)
                    compile_review(args)
            previous = signature
        if not args.watch:
            return
        finished = 'failures' in batch
        timed_out = time.time() >= deadline
        watcher = dict(finished=finished, timed_out=timed_out, batch_complete=bool(batch.get('complete')),
                       updated_unix=time.time(), publish_directory=str(args.publish) if args.publish else None)
        save_json(args.output / 'review_watcher_status.json', watcher)
        if finished or timed_out:
            print(json.dumps(watcher), flush=True)
            return
        time.sleep(args.interval)


if __name__ == '__main__':
    main()
