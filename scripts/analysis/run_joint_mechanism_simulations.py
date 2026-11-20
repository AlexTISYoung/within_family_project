#!/usr/bin/env python3
"""Matched native-SNIPar simulations for literature-bounded mechanism sensitivity.

Independent of the empirical coherent-estimator batch. Does not modify either
the native simulator or existing simulation results. Long batches can detach.
"""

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
OUT = ROOT / 'processed/mechanism_plausibility_20260908'
sys.path.insert(0, str(ROOT / 'tools/snipar_latest'))
sys.path.insert(0, str(ROOT / 'simulation_correlate_mechanisms'))
from run_analysis import (combine_native_parent_offspring_beds, gwas_command,
                          run_command, write_independent_ldscores)

# Selection widths are fixed in founder phenotype-variance units. EA widths,
# IGE parameters, and median ascertainment are sensitivities, not estimates.
PROFILES = {
    'height_neutral': dict(h2=.8, mating=0., selection=None, ige=0., rho=0.),
    'height_am': dict(h2=.8, mating=.24, selection=None, ige=0., rho=0.),
    'height_selection': dict(h2=.8, mating=0., selection=30., ige=0., rho=0.),
    'height_joint': dict(h2=.8, mating=.24, selection=30., ige=0., rho=0.),
    'ea_am': dict(h2=.5, mating=.35, selection=None, ige=0., rho=0.),
    'ea_joint': dict(h2=.5, mating=.35, selection=60., ige=0., rho=0.),
    'ea_joint_positive_ige': dict(h2=.5, mating=.35, selection=60., ige=.10, rho=.5),
    'ea_joint_uncorrelated_ige': dict(h2=.5, mating=.35, selection=60., ige=.25, rho=0.),
    'ea_joint_positive_ige_ascertained': dict(h2=.5, mating=.35, selection=60., ige=.10, rho=.5, ascertain=True),
    'ea_high_am_joint': dict(h2=.5, mating=.55, selection=60., ige=.10, rho=.5),
    'bmi_joint': dict(h2=.6, mating=.16, selection=60., ige=0., rho=0.),
    'weak_selection_uncorrelated_ige': dict(h2=.5, mating=0., selection=20., ige=.25, rho=0.),
}


def save_json(path, data):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def simulate(config, prefix):
    from numba import njit, set_num_threads
    from pysnptools.snpreader import Bed, SnpData
    from snipar import simulate as native

    @njit
    def seed_numba(seed):
        np.random.seed(seed)

    np.random.seed(config['seed'])
    set_num_threads(1)
    seed_numba(config['seed'])
    n, m = config['breeding_pairs'], config['snps']
    haps, maps, ids, alleles, positions, chromosomes = native.simulate_first_gen(n, m)
    # A random-mating warm-up supplies actual grandparents for founder IGEs.
    grand = haps
    fathers, mothers = np.random.permutation(n), np.random.permutation(n)
    haps = [native.produce_next_gen_unlinked(fathers, mothers, h[:, 0], h[:, 1])[0] for h in grand]
    # Common Gaussian draws give exact matched DGE effects across paired models.
    effects = np.random.randn(m)
    independent = np.random.randn(m)
    causal = np.arange(m)
    g = native.compute_genetic_component(haps, causal, effects)
    effects *= np.sqrt(config['h2'] / np.var(np.concatenate(g)))
    g = native.compute_genetic_component(haps, causal, effects)
    origin = np.mean(np.concatenate(g))
    g = tuple(x - origin for x in g)
    rho = config['rho']
    indirect = rho * effects / np.std(effects) + np.sqrt(1 - rho ** 2) * independent
    grand_i = native.compute_genetic_component(grand, causal, indirect)
    initial_i = grand_i[0][fathers] + grand_i[1][mothers]
    indirect *= np.sqrt(config['ige'] * config['h2'] / np.var(initial_i))
    grand_i = native.compute_genetic_component(grand, causal, indirect)
    indirect_origin = np.mean(grand_i[0][fathers] + grand_i[1][mothers])
    initial_i = grand_i[0][fathers] + grand_i[1][mothers] - indirect_origin
    genetic_y = np.concatenate([g[sex] + initial_i for sex in range(2)])
    residual_variance = 1 - np.var(genetic_y)
    if residual_variance <= 0:
        raise ValueError('Initial total genetic variance exceeds one')
    y = tuple(x + initial_i + np.sqrt(residual_variance) * np.random.randn(n) for x in g)
    initial = dict(direct_variance=float(np.var(np.concatenate(g))),
                   indirect_variance=float(np.var(initial_i)),
                   total_genetic_variance=float(np.var(genetic_y)),
                   realized_effect_correlation=float(np.corrcoef(effects, indirect)[0, 1]) if config['ige'] else None)
    del grand, grand_i, genetic_y
    variance = np.inf if config['selection'] is None else config['selection']
    history = []
    for generation in range(config['generations']):
        final = generation == config['generations'] - 1
        pairs = config['families'] if final else n
        history.append(dict(generation=generation, phase='before_selection',
                            **native.stabilizing_selection_diagnostics(haps, effects, g, y,
                                                                       (np.arange(n), np.arange(n)))))
        survivors = tuple(np.flatnonzero(np.random.random(n) <
                          native.stabilizing_selection_weights(y[sex], variance)) for sex in range(2))
        if any(len(x) < pairs for x in survivors) and final:
            raise ValueError('Insufficient unique final parents')
        fathers, mothers = tuple(np.random.choice(x, pairs, replace=not final) for x in survivors)
        if config['mating'] > 0:
            rank_f, rank_m = native.am_indices(y[0][fathers], y[1][mothers], config['mating'])
            fathers, mothers = fathers[rank_f], mothers[rank_m]
        # Local swaps remove sibling pairs without re-randomizing the assortment.
        for attempt in range(1000):
            bad = np.flatnonzero(fathers == mothers)
            if not len(bad):
                break
            for i in bad:
                j = np.random.randint(pairs)
                mothers[i], mothers[j] = mothers[j], mothers[i]
        else:
            raise ValueError('Could not remove full-sibling matings')
        history[-1].update(mate_phenotype_correlation=float(np.corrcoef(y[0][fathers], y[1][mothers])[0, 1]),
                           mate_direct_correlation=float(np.corrcoef(g[0][fathers], g[1][mothers])[0, 1]),
                           male_survivors=len(survivors[0]), female_survivors=len(survivors[1]))
        new_haps = [native.produce_next_gen_unlinked(fathers, mothers, h[:, 0], h[:, 1])[0] for h in haps]
        new_g = tuple(x - origin for x in native.compute_genetic_component(new_haps, causal, effects))
        parent_i = native.compute_genetic_component(haps, causal, indirect)
        child_i = parent_i[0][fathers] + parent_i[1][mothers] - indirect_origin
        new_y = tuple(x + child_i + np.sqrt(residual_variance) * np.random.randn(pairs) for x in new_g)
        if final:
            missing = np.full(n, np.nan)
            parent_ped = native.create_ped_output(*g, *y, missing, missing, missing, missing, gen=0)
            child_ped = native.create_ped_output(*new_g, *new_y, y[0][fathers], y[1][mothers],
                         g[0][fathers], g[1][mothers], father_indices=fathers, mother_indices=mothers,
                         gen=1, header=False)
            ped = np.vstack([parent_ped, child_ped])
            history.append(dict(generation=generation + 1, phase='offspring_before_selection',
                                indirect_variance=float(np.var(child_i)),
                                **native.stabilizing_selection_diagnostics(new_haps, effects, new_g, new_y,
                                                                          (np.arange(pairs), np.arange(pairs)))))
        else:
            haps, g, y = new_haps, new_g, new_y
        print('Generation', generation + 1, 'complete', flush=True)
    p = str(prefix)
    np.savetxt(p + 'pedigree.txt', ped, fmt='%s')
    np.savetxt(p + 'last_gen_rel.seg', native.selection_family_relationships(ped), fmt='%s', delimiter='\t')
    phenotype = child_ped[:, [0, 1, 5]]
    if config.get('ascertain'):
        phenotype = phenotype[phenotype[:, 2].astype(float) > np.median(phenotype[:, 2].astype(float))]
    np.savetxt(p + 'phenotype.txt', np.vstack([['FID', 'IID', 'phenotype'], phenotype]), fmt='%s')
    for i, chromosome in enumerate(chromosomes):
        bim = np.vstack([np.repeat(chromosome, m), ids[i], maps[i], positions[i], alleles[i][:, 0], alleles[i][:, 1]]).T
        for suffix, hap, iid in [('', new_haps[i], child_ped[:, :2]), ('_par', haps[i], parent_ped[1:, :2])]:
            snpdata = SnpData(iid=iid, sid=ids[i], pos=bim[:, [0, 2, 3]],
                             val=hap.sum(axis=3, dtype=np.uint8).reshape(-1, m))
            Bed.write(p + 'chr_' + str(chromosome) + suffix + '.bed', snpdata,
                      count_A1=True, _require_float32_64=False)
            np.savetxt(p + 'chr_' + str(chromosome) + suffix + '.bim', bim, fmt='%s', delimiter='\t')
    pd.DataFrame(dict(SNP=ids[0], direct=effects, indirect=indirect)).to_csv(p + 'causal_effects.tsv', sep='\t', index=False)
    save_json(p + 'simulation_metadata.json', dict(config=config, initial=initial,
              fixed_residual_variance=float(residual_variance), history=history,
              analysis_offspring=len(phenotype), effects_rescaled_after_founders=False))


def run_one(name, replicate, args):
    directory = args.output / 'simulations' / name / f'replicate_{replicate:02d}'
    directory.mkdir(parents=True, exist_ok=True)
    prefix = directory / 'joint_'
    config = dict(PROFILES[name], profile=name, replicate=replicate, seed=2026090800 + replicate,
                  families=args.families, breeding_pairs=args.breeding_pairs, snps=args.snps,
                  generations=args.generations, blocks=args.blocks)
    hashes = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in [
              Path(__file__).resolve(), ROOT / 'tools/snipar_latest/snipar/simulate.py',
              ROOT / 'tools/snipar_coherent/correlate.py', ROOT / 'tools/snipar_coherent/estimator.py',
              ROOT / 'tools/snipar_coherent/fast_kernels.py']}
    manifest = dict(config=config, source_sha256=hashes)
    config_file = directory / 'config.json'
    if config_file.exists() and json.loads(config_file.read_text()) != manifest:
        raise ValueError(f'Configuration/source changed; use a new output path: {directory}')
    save_json(config_file, manifest)
    status_path = directory / 'status.json'
    if status_path.exists() and json.loads(status_path.read_text()).get('stage') == 'complete':
        return name, replicate, 'complete'
    start = time.monotonic()
    try:
        def status(stage):
            save_json(status_path, dict(stage=stage, elapsed_seconds=time.monotonic() - start))
        if not Path(str(prefix) + 'simulation_metadata.json').exists():
            status('simulation')
            run_command([sys.executable, str(Path(__file__).resolve()), '--simulate-config', str(config_file)],
                        directory / 'simulation.log', 1)
        if not Path(str(prefix) + 'chr_1_combined.bed').exists():
            status('combine_genotypes')
            combine_native_parent_offspring_beds(prefix)
        if not Path(str(prefix) + 'gwas_chr_1.sumstats.gz').exists():
            status('gwas')
            run_command(gwas_command(prefix, 2), directory / 'gwas.log', 2)
        ld = Path(str(prefix) + 'ld_chr_1.l2.ldscore.gz')
        if not ld.exists():
            write_independent_ldscores(Path(str(prefix) + 'gwas_chr_1.sumstats.gz'), ld)
        if not (directory / 'coherent_delete.txt').exists():
            status('coherent')
            run_command([sys.executable, str(ROOT / 'tools/snipar_coherent/correlate.py'),
                         str(prefix) + 'gwas_chr_1.sumstats.gz', str(directory / 'coherent'),
                         '--ldscores', str(ld), '--n_blocks', str(args.blocks), '--save_delete',
                         '--jackknife', 'refit', '--max_iter', '200'], directory / 'coherent.log', 1)
        status('complete')
        return name, replicate, 'complete'
    except Exception as error:
        save_json(status_path, dict(stage='failed', error=str(error), elapsed_seconds=time.monotonic() - start))
        return name, replicate, 'failed'


def collate(out):
    rows, histories = [], []
    for path in sorted((out / 'simulations').glob('*/replicate_*/status.json')):
        if json.loads(path.read_text())['stage'] != 'complete':
            continue
        directory = path.parent
        metadata = json.loads((directory / 'joint_simulation_metadata.json').read_text())
        config = metadata['config']
        diagnostics = json.loads((directory / 'coherent_diagnostics.json').read_text())
        point = pd.read_csv(directory / 'coherent_corrs.txt', sep='\t')
        for row in point.to_dict('records'):
            rows.append(dict(profile=config['profile'], replicate=config['replicate'],
                             boundary=diagnostics['boundary'], boundary_deletions=diagnostics['jackknife_boundary_count'], **row))
        for row in metadata['history']:
            histories.append(dict(profile=config['profile'], replicate=config['replicate'], **row))
    if not rows:
        return
    frame = pd.DataFrame(rows)
    frame.to_csv(out / 'joint_simulation_replicates.tsv', sep='\t', index=False, na_rep='NA')
    pd.DataFrame(histories).to_csv(out / 'joint_generation_diagnostics.tsv', sep='\t', index=False, na_rep='NA')
    records = []
    for (profile, metric), group in frame.groupby(['profile', 'correlation'], sort=False):
        values = group.est.dropna()
        records.append(dict(profile=profile, metric=metric, mean_estimate=values.mean(),
                            monte_carlo_se=values.std(ddof=1) / np.sqrt(len(values)),
                            n_valid=len(values), n_replicates=len(group), boundary_replicates=int(group.boundary.sum())))
    pd.DataFrame(records).to_csv(out / 'joint_simulation_summary.tsv', sep='\t', index=False, na_rep='NA')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--profile', action='append', choices=list(PROFILES))
    parser.add_argument('--replicate', action='append', type=int)
    parser.add_argument('--families', type=int, default=5000)
    parser.add_argument('--breeding-pairs', type=int, default=20000)
    parser.add_argument('--snps', type=int, default=1000)
    parser.add_argument('--generations', type=int, default=20)
    parser.add_argument('--blocks', type=int, default=100)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--launch', action='store_true')
    parser.add_argument('--simulate-config', type=Path)
    parser.add_argument('--collate', action='store_true')
    args = parser.parse_args()
    if args.simulate_config:
        simulate(json.loads(args.simulate_config.read_text())['config'], args.simulate_config.parent / 'joint_')
        return
    args.output.mkdir(parents=True, exist_ok=True)
    if args.collate:
        collate(args.output)
        return
    if args.launch:
        with (args.output / 'runner.log').open('a') as log:
            child = subprocess.Popen([sys.executable, str(Path(__file__).resolve())] +
                                     [x for x in sys.argv[1:] if x != '--launch'], stdin=subprocess.DEVNULL,
                                     stdout=log, stderr=subprocess.STDOUT, start_new_session=True, cwd=ROOT)
        save_json(args.output / 'runner_pid.json', dict(pid=child.pid))
        print('Detached local runner:', child.pid)
        return
    results = []
    save_json(args.output / 'simulation_batch_status.json', dict(complete=False, results=[]))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_one, name, rep, args) for name in (args.profile or PROFILES)
                   for rep in (args.replicate or range(1, 6))]
        for future in as_completed(futures):
            results.append(future.result())
            print(results[-1], flush=True)
            collate(args.output)
            save_json(args.output / 'simulation_batch_status.json', dict(complete=False, results=results))
    failures = [x for x in results if x[2] != 'complete']
    save_json(args.output / 'simulation_batch_status.json', dict(complete=not failures, failures=failures, results=results))
    if failures:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
