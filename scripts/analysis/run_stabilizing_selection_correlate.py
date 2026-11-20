#!/usr/bin/env python3
"""Run reproducible, resumable stabilizing-selection and matched-neutral analyses."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'simulation_correlate_mechanisms'))
from run_analysis import (SEED_WRAPPER, combine_native_parent_offspring_beds, correlate_command,
                          gwas_command, read_correlate_results, run_command, write_independent_ldscores)
from manuscript_helpers import jackknife_se, sqrt_ratio

OUT = ROOT / 'processed/stabilizing_selection_correlate_20260907'
SCENARIOS = {'stabilizing_selection': 'Stabilizing selection',
             'selection_neutral_control': 'Matched neutral control'}


def run_one(scenario, replicate, args):
    directory = args.output / scenario / f'replicate_{replicate:02d}'
    directory.mkdir(parents=True, exist_ok=True)
    prefix = directory / (scenario + '_')
    config = dict(scenario=scenario, replicate=replicate, seed=2026090700 + replicate,
                  nfam=args.nfam, n_breeding_pairs=args.breeding_pairs, n_snps=args.snps,
                  n_generations=args.generations, base_h2=0.5,
                  selection_variance=0.25 if scenario == 'stabilizing_selection' else None,
                  n_blocks=args.blocks, simulation_threads=1, gwas_threads=args.threads)
    for rel in ['tools/snipar_latest/snipar/simulate.py', 'tools/snipar_latest/snipar/scripts/simulate.py',
                'tools/snipar_latest/snipar/correlate.py', 'tools/snipar_latest/snipar/scripts/gwas.py']:
        config[rel + '_sha256'] = hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
    config_path = directory / 'config.json'
    if config_path.exists() and json.loads(config_path.read_text()) != config:
        raise ValueError(f'Configuration/code changed for {directory}; use a new output directory')
    config_path.write_text(json.dumps(config, indent=2) + '\n')
    start = time.time()
    status_path = directory / 'status.json'

    def status(stage):
        status_path.write_text(json.dumps(dict(stage=stage, elapsed_seconds=time.time()-start), indent=2))

    try:
        simulation_suffixes = ['chr_1.bed', 'chr_1.bim', 'chr_1.fam',
                               'chr_1_par.bed', 'chr_1_par.bim', 'chr_1_par.fam',
                               'phenotype.txt', 'pedigree.txt', 'last_gen_rel.seg',
                               'causal_effects.txt', 'selection_metadata.json', 'VCs.txt']
        if not all(Path(str(prefix) + suffix).exists() for suffix in simulation_suffixes):
            status('simulation')
            command = [sys.executable, str(SEED_WRAPPER), '--seed', str(config['seed']), '--threads', '1',
                       str(args.snps), '0.5', str(prefix), '--nfam', str(args.nfam), '--save_par_gts',
                       '--n_stabilizing', str(args.generations), '--selection_nfam', str(args.breeding_pairs),
                       '--selection_variance', '0.25' if scenario == 'stabilizing_selection' else 'inf']
            run_command(command, directory / 'simulate.log', 1)
        if not Path(str(prefix) + 'chr_1_combined.bed').exists():
            status('combine_genotypes')
            combine_native_parent_offspring_beds(prefix)
        if not Path(str(prefix) + 'gwas_chr_1.sumstats.gz').exists():
            status('gwas')
            run_command(gwas_command(prefix, args.threads), directory / 'gwas.log', args.threads)
        if not Path(str(prefix) + 'ld_chr_1.l2.ldscore.gz').exists():
            write_independent_ldscores(Path(str(prefix) + 'gwas_chr_1.sumstats.gz'),
                                       Path(str(prefix) + 'ld_chr_1.l2.ldscore.gz'))
        if not Path(str(prefix) + 'correlate_delete.txt').exists():
            status('correlate')
            run_command(correlate_command(prefix, args.threads, args.blocks), directory / 'correlate.log', args.threads)
        point = read_correlate_results(Path(str(prefix) + 'correlate_corrs.txt'))
        delete = pd.read_csv(str(prefix) + 'correlate_delete.txt', sep=r'\s+')
        rows = []
        for metric in point.index:
            rows.append(dict(scenario=scenario, scenario_label=SCENARIOS[scenario], replicate=replicate,
                             metric=metric, estimate=point.loc[metric, 'est'], jackknife_se=point.loc[metric, 'SE']))
        for numerator, denominator in [('population', 'direct'), ('direct', 'population')]:
            estimate = sqrt_ratio(point.loc['var_' + numerator, 'est'], point.loc['var_' + denominator, 'est']).item()
            values = sqrt_ratio(delete['var_' + numerator], delete['var_' + denominator])
            rows.append(dict(scenario=scenario, scenario_label=SCENARIOS[scenario], replicate=replicate,
                             metric='rms_' + numerator + '_' + denominator, estimate=estimate,
                             jackknife_se=jackknife_se(values) if np.isfinite(estimate) else np.nan))
            delete['rms_' + numerator + '_' + denominator] = values
        pd.DataFrame(rows).to_csv(directory / 'results.tsv', sep='\t', index=False, na_rep='NA')
        delete.to_csv(directory / 'delete_estimates.tsv', sep='\t', index=False, na_rep='NA')
        status('complete')
        return scenario, replicate, 'complete'
    except Exception as error:
        status_path.write_text(json.dumps(dict(stage='failed', error=str(error), elapsed_seconds=time.time()-start)))
        raise


def collate(out):
    files = sorted(out.glob('*/replicate_*/results.tsv'))
    if not files:
        return
    results = pd.concat([pd.read_csv(path, sep='\t') for path in files], ignore_index=True)
    results.to_csv(out / 'replicate_results.tsv', sep='\t', index=False, na_rep='NA')
    rows, histories = [], []
    for (scenario, metric), group in results.groupby(['scenario', 'metric'], sort=False):
        valid = group.estimate[np.isfinite(group.estimate)]
        rows.append(dict(scenario=scenario, scenario_label=SCENARIOS[scenario], metric=metric, metric_label=metric,
                         mean_estimate=valid.mean(), empirical_sd=valid.std(ddof=1),
                         monte_carlo_se=valid.std(ddof=1) / np.sqrt(len(valid)) if len(valid)>1 else np.nan,
                         mean_jackknife_se=group.jackknife_se.mean(), n_valid_replicates=len(valid),
                         n_replicates=len(group)))
    summary = pd.DataFrame(rows)
    summary.to_csv(out / 'summary_results.tsv', sep='\t', index=False, na_rep='NA')
    for path in out.glob('*/replicate_*/*selection_metadata.json'):
        metadata = json.loads(path.read_text())
        for row in metadata['history']:
            histories.append(dict(scenario=path.parent.parent.name, replicate=int(path.parent.name.split('_')[-1]), **row))
    pd.DataFrame(histories).to_csv(out / 'generation_diagnostics.tsv', sep='\t', index=False)
    print(summary[summary.metric.isin(['r_direct_population', 'r_direct_avg_NTC', 'rms_population_direct'])].to_string(index=False), flush=True)


def main():
    os.environ.setdefault('PYTHONUNBUFFERED', '1')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--replicate', type=int, action='append')
    parser.add_argument('--scenario', choices=list(SCENARIOS), action='append')
    parser.add_argument('--nfam', type=int, default=5000)
    parser.add_argument('--breeding-pairs', type=int, default=20000)
    parser.add_argument('--snps', type=int, default=1000)
    parser.add_argument('--generations', type=int, default=20)
    parser.add_argument('--blocks', type=int, default=100)
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--launch', action='store_true')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.launch:
        command = [sys.executable, str(Path(__file__).resolve())] + [v for v in sys.argv[1:] if v != '--launch']
        with (args.output / 'runner.log').open('a') as log:
            process = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                                       start_new_session=True, cwd=ROOT)
        (args.output / 'runner_pid.txt').write_text(str(process.pid) + '\n')
        print(f'Detached runner PID {process.pid}; log {args.output / "runner.log"}')
        return
    failures = []
    (args.output / 'batch_status.json').write_text(json.dumps(dict(complete=False, stage='running'), indent=2))
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = [executor.submit(run_one, scenario, replicate, args)
                   for scenario in (args.scenario or list(SCENARIOS)) for replicate in (args.replicate or range(1, 6))]
        for future in as_completed(futures):
            try:
                print(future.result(), flush=True)
            except Exception as error:
                failures.append(str(error))
                print('FAILED: ' + str(error), flush=True)
    collate(args.output)
    (args.output / 'batch_status.json').write_text(json.dumps(dict(complete=not failures, failures=failures), indent=2))
    if failures:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
