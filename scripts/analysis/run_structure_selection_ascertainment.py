#!/usr/bin/env python3
"""IGE-free factorial simulations of structure, selection and ascertainment."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'processed/structure_selection_ascertainment_20260908'
sys.path.insert(0, str(ROOT / 'tools/snipar_latest'))
sys.path.insert(0, str(ROOT / 'simulation_correlate_mechanisms'))
from run_analysis import gwas_command, run_command, write_independent_ldscores
from simulate_structured import structured_frequencies, realized_fst, calibrate_group_effect

WORLDS = {f'p{p}_s{s}': dict(stratification=bool(p), selection=bool(s))
          for p in range(2) for s in range(2)}


def save_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(value, indent=2) + '\n')
    temp.replace(path)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def choose_parents(rng, phenotypes, groups, counts, width, final, avoid_siblings=True):
    fathers, mothers = [], []
    for group, count in enumerate(counts):
        pool = np.flatnonzero(groups == group)
        survivors = [pool[rng.random(len(pool)) < np.exp(-phenotypes[sex][pool] ** 2 / (2 * width))]
                     for sex in range(2)]
        if any(len(x) < (count if final else 2) for x in survivors):
            raise ValueError('Not enough surviving parents')
        father, mother = [rng.choice(x, count, replace=not final) for x in survivors]
        if avoid_siblings:
            for attempt in range(1000):
                bad = np.flatnonzero(father == mother)
                if not len(bad):
                    break
                for i in bad:
                    j = rng.integers(count)
                    mother[i], mother[j] = mother[j], mother[i]
            else:
                raise RuntimeError('Unable to remove sibling matings')
        fathers.append(father)
        mothers.append(mother)
    return np.concatenate(fathers), np.concatenate(mothers)


def diagnostics(haps, effects, genetic, phenotype, groups, group_coefficient, generation, phase):
    from snipar import simulate as native
    n = len(groups)
    result = native.stabilizing_selection_diagnostics([haps], effects, genetic, phenotype,
                                                       (np.arange(n), np.arange(n)))
    scores, y = np.concatenate(genetic), np.concatenate(phenotype)
    z = np.tile(groups.astype(float), 2)
    if len(np.unique(groups)) == 2:
        z -= .5
        p0, p1 = [haps[groups == g].mean(axis=(0, 1, 3)) for g in range(2)]
        fst = realized_fst(p0, p1)
        mean_g = [scores[np.tile(groups, 2) == g].mean() for g in range(2)]
        mean_y = [y[np.tile(groups, 2) == g].mean() for g in range(2)]
        contrast = p1 - p0
        corr = np.corrcoef(effects, contrast)[0, 1]
    else:
        fst, corr = 0., np.nan
        mean_g = mean_y = [np.nan, np.nan]
    environment = group_coefficient * z
    result.update(generation=generation, phase=phase, sampled_allele_frequency_fst=fst,
        environmental_variance_fraction=float(np.var(environment) / np.var(y)),
        environmental_component_variance=float(np.var(environment)),
        direct_group_mean_difference=float(mean_g[1] - mean_g[0]),
        phenotype_group_mean_difference=float(mean_y[1] - mean_y[0]),
        direct_effect_frequency_contrast_correlation=float(corr),
        direct_environment_covariance=float(np.mean((scores - scores.mean()) * (environment - environment.mean()))),
        environmental_noise_variance=float(np.var(y - scores - environment)))
    return result


def simulate(config, prefix):
    from numba import njit, set_num_threads
    from pysnptools.snpreader import Bed, SnpData
    from snipar import simulate as native

    @njit
    def seed_numba(seed):
        np.random.seed(seed)

    set_num_threads(1)
    np.random.seed(config['seed'])
    seed_numba(config['seed'])
    rng = np.random.default_rng(config['seed'])
    m, n = config['snps'], config['breeding_pairs']
    ancestral = native.simulate_freqs(m, min_maf=.05)
    contrast = rng.normal(size=m)
    raw_effect = rng.normal(size=m)
    target_fst = config['fst'] if config['stratification'] else 0.
    if target_fst:
        p0, p1, contrast_scale = structured_frequencies(ancestral, contrast, target_fst)
        groups = np.repeat([0, 1], n // 2)
        haps = np.concatenate([native.simulate_haplotypes(p, n // 2) for p in (p0, p1)])
    else:
        p0 = p1 = ancestral
        contrast_scale = 0.
        groups = np.zeros(n, dtype=int)
        haps = native.simulate_haplotypes(ancestral, n)
    effects = raw_effect.copy()
    genetic = native.compute_genetic_component([haps], np.arange(m), effects)
    effects *= np.sqrt(config['h2'] / np.var(np.concatenate(genetic)))
    genetic = native.compute_genetic_component([haps], np.arange(m), effects)
    origin = np.concatenate(genetic).mean()
    genetic = tuple(x - origin for x in genetic)
    residual_variance = 1 - config['h2']
    phenotype = tuple(x + np.sqrt(residual_variance) * rng.normal(size=n) for x in genetic)
    # Calibrate once, retaining finite-locus covariance of D with ancestry.
    if target_fst:
        y, coefficient, initial_fraction = calibrate_group_effect(
            np.concatenate(phenotype), np.tile(groups, 2), config['environment_fraction'])
        phenotype = tuple(np.split(y, 2))
    else:
        coefficient, initial_fraction = 0., 0.
    initial_vp = np.var(np.concatenate(phenotype))
    width = config['selection_width'] * initial_vp if config['selection'] else np.inf
    histories = []
    for generation in range(config['generations']):
        histories.append(diagnostics(haps, effects, genetic, phenotype, groups, coefficient,
                                     generation, 'breeders_before_selection'))
        final = generation == config['generations'] - 1
        pairs = config['families'] if final else n
        counts = [pairs // 2, pairs // 2] if target_fst else [pairs]
        fathers, mothers = choose_parents(rng, phenotype, groups, counts, width, final,
                                           avoid_siblings=generation > 0)
        child_groups = np.repeat(np.arange(len(counts)), counts)
        histories[-1]['realized_mate_phenotype_correlation'] = float(np.corrcoef(
            phenotype[0][fathers], phenotype[1][mothers])[0, 1])
        within = []
        for group in range(len(counts)):
            mask = child_groups == group
            within.append(float(np.corrcoef(phenotype[0][fathers[mask]], phenotype[1][mothers[mask]])[0, 1]))
        histories[-1]['mean_within_group_mate_phenotype_correlation'] = float(np.mean(within))
        new_haps, _ = native.produce_next_gen_unlinked(fathers, mothers, haps[:, 0], haps[:, 1])
        new_genetic = tuple(x - origin for x in native.compute_genetic_component([new_haps], np.arange(m), effects))
        environment = coefficient * (child_groups - .5) if target_fst else np.zeros(pairs)
        new_phenotype = tuple(x + environment + np.sqrt(residual_variance) * rng.normal(size=pairs) for x in new_genetic)
        if final:
            missing = np.full(n, np.nan)
            parent_ped = native.create_ped_output(*genetic, *phenotype, missing, missing, missing, missing, gen=0)
            child_ped = native.create_ped_output(*new_genetic, *new_phenotype, phenotype[0][fathers], phenotype[1][mothers],
                genetic[0][fathers], genetic[1][mothers], father_indices=fathers, mother_indices=mothers, gen=1, header=False)
            ped = np.vstack([parent_ped, child_ped])
            histories.append(diagnostics(new_haps, effects, new_genetic, new_phenotype, child_groups, coefficient,
                                         generation + 1, 'offspring_before_ascertainment'))
        else:
            haps, genetic, phenotype, groups = new_haps, new_genetic, new_phenotype, child_groups
        print('Generation %d/%d complete' % (generation + 1, config['generations']), flush=True)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    p = str(prefix)
    np.savetxt(p + 'pedigree.txt', ped, fmt='%s')
    np.savetxt(p + 'last_gen_rel.seg', native.selection_family_relationships(ped, parent_siblings=config['generations'] > 1),
               fmt='%s', delimiter='\t')
    child_y = child_ped[:, 5].astype(float)
    threshold = float(np.median(child_y))
    ascertainment = []
    for ascertained in [False, True]:
        keep = child_y > threshold if ascertained else np.ones(len(child_y), dtype=bool)
        table = np.vstack([['FID', 'IID', 'phenotype'], child_ped[keep][:, [0, 1, 5]]])
        np.savetxt(p + ('phenotype_ascertained.txt' if ascertained else 'phenotype.txt'), table, fmt='%s')
        child_group_vector = np.repeat(child_groups, 2)
        selected_environment = coefficient * (child_group_vector[keep] - .5) if target_fst else np.zeros(keep.sum())
        ascertainment.append(dict(ascertainment=ascertained, threshold=threshold if ascertained else None,
            n_offspring=int(keep.sum()), n_families=int(len(np.unique(child_ped[keep, 0]))),
            high_environment_group_fraction=float(child_group_vector[keep].mean()) if target_fst else None,
            phenotypic_variance=float(np.var(child_y[keep])),
            environmental_variance_fraction=float(np.var(selected_environment) / np.var(child_y[keep]))))
    # Only the unique parents of analyzed offspring are needed in the BED.
    parent_index = np.sort(np.concatenate([2 * fathers, 2 * mothers + 1]))
    parent_iid = parent_ped[1:][parent_index, :2]
    parent_genotypes = haps.sum(axis=3, dtype=np.uint8).reshape(-1, m)[parent_index]
    child_genotypes = new_haps.sum(axis=3, dtype=np.uint8).reshape(-1, m)
    sid = np.asarray(['rs%d' % (i + 1) for i in range(m)])
    positions = np.arange(1, m + 1)
    pos = np.column_stack([np.ones(m, dtype=int), positions, positions])
    snpdata = SnpData(iid=np.vstack([child_ped[:, :2], parent_iid]), sid=sid, pos=pos,
                      val=np.vstack([child_genotypes, parent_genotypes]))
    Bed.write(p + 'chr_1_combined.bed', snpdata, count_A1=True, _require_float32_64=False)
    bim = np.column_stack([pos[:, 0], sid, positions, positions, np.repeat('A1', m), np.repeat('A2', m)])
    np.savetxt(p + 'chr_1_combined.bim', bim, fmt='%s', delimiter='\t')
    pd.DataFrame(dict(SNP=sid, ancestral_frequency=ancestral, frequency_group0=p0, frequency_group1=p1,
                      raw_direct=raw_effect, direct=effects, indirect=np.zeros(m))).to_csv(
                          p + 'causal_effects.tsv', sep='\t', index=False)
    pd.DataFrame(dict(FID=child_ped[:, 0], IID=child_ped[:, 1], group=np.repeat(child_groups, 2),
                      phenotype=child_y, direct=child_ped[:, 8].astype(float),
                      retained_above_median=child_y > threshold)).to_csv(p + 'offspring_components.tsv', sep='\t', index=False)
    save_json(p + 'metadata.json', dict(config=config, specified_founder_frequency_fst=realized_fst(p0, p1),
        frequency_contrast_scale=contrast_scale, initial_environmental_fraction=initial_fraction,
        fixed_environmental_group_coefficient=coefficient, fixed_noise_variance=residual_variance,
        fixed_selection_width=width if np.isfinite(width) else None, initial_phenotypic_variance=float(initial_vp),
        effects_residualized=False, indirect_effects=False, effects_rescaled_after_founders=False,
        history=histories, ascertainment=ascertainment))


def freeze_code(out):
    paths = [Path(__file__), ROOT / 'simulation_correlate_mechanisms/simulate_structured.py',
             ROOT / 'simulation_correlate_mechanisms/run_analysis.py', ROOT / 'tools/snipar_latest/snipar/simulate.py',
             ROOT / 'tools/snipar_latest/snipar/scripts/gwas.py', ROOT / 'tools/snipar_coherent/correlate.py',
             ROOT / 'tools/snipar_coherent/estimator.py']
    recorded = out / 'code_manifest.json'
    if recorded.exists():
        hashes = json.loads(recorded.read_text())
        for relative, expected in hashes.items():
            if digest(out / 'code' / relative) != expected:
                raise ValueError('Frozen code changed: ' + relative)
        # Native generation/GWAS executes repository modules. Do not silently
        # mix changed source into a partly completed matched experiment.
        for path in paths[:-2]:
            if digest(path) != hashes[str(path.relative_to(ROOT))]:
                raise ValueError('Simulation source changed; use a new output directory')
        return hashes
    hashes = {}
    for path in paths:
        relative = path.relative_to(ROOT)
        target = out / 'code' / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, target)
        hashes[str(relative)] = digest(target)
    save_json(recorded, hashes)
    return hashes


def run_world(world, replicate, args, hashes):
    directory = args.output / 'worlds' / world / f'replicate_{replicate:02d}'
    directory.mkdir(parents=True, exist_ok=True)
    prefix = directory / 'world_'
    config = dict(WORLDS[world], world=world, replicate=replicate, seed=2026091800 + replicate,
        h2=.5, fst=args.fst, environment_fraction=args.environment_fraction,
        selection_width=args.selection_width, families=args.families, breeding_pairs=args.breeding_pairs,
        snps=args.snps, generations=args.generations, blocks=args.blocks)
    config_file = directory / 'config.json'
    manifest = dict(config=config, source_sha256=hashes)
    if config_file.exists() and json.loads(config_file.read_text()) != manifest:
        raise ValueError('Configuration changed; use a new output path')
    save_json(config_file, manifest)
    start = time.time()
    status_path = directory / 'status.json'
    try:
        if not Path(str(prefix) + 'metadata.json').exists():
            save_json(status_path, dict(stage='simulation', started_unix=start))
            run_command([sys.executable, str(Path(__file__).resolve()), '--simulate-config', str(config_file)],
                        directory / 'simulation.log', 1)
        for ascertained in [False, True]:
            name = world + '_a%d' % ascertained
            output = args.output / 'analyses' / name / f'replicate_{replicate:02d}'
            output.mkdir(parents=True, exist_ok=True)
            record = dict(config, scenario=name, ascertainment=ascertained, world_directory=str(directory),
                          source_sha256=hashes)
            status = output / 'status.json'
            if status.exists() and json.loads(status.read_text()).get('stage') == 'complete':
                continue
            save_json(status_path, dict(stage='analysis', scenario=name, started_unix=start))
            sumstats = output / 'gwas_chr_1.sumstats.gz'
            if not sumstats.exists():
                save_json(status, dict(record, stage='gwas'))
                command = gwas_command(prefix, 1)
                command[2] = str(prefix) + ('phenotype_ascertained.txt' if ascertained else 'phenotype.txt')
                command[command.index('--out') + 1] = str(output / 'gwas_chr_@')
                run_command(command, output / 'gwas.log', 1)
            ld = output / 'ldscores.l2.ldscore.gz'
            if not ld.exists():
                write_independent_ldscores(sumstats, ld)
            if not (output / 'coherent_diagnostics.json').exists():
                save_json(status, dict(record, stage='coherent'))
                cli = args.output / 'code/tools/snipar_coherent/correlate.py'
                command = [sys.executable, str(cli), str(sumstats), str(output / 'coherent'),
                    '--ldscores', str(ld), '--chr_range', '1', '--n_blocks', str(args.blocks),
                    '--min_maf', '.05', '--corr_filter', '6', '--jackknife', 'refit', '--save_delete', '--max_iter', '200']
                run_command(command, output / 'coherent.log', 1)
            diag = json.loads((output / 'coherent_diagnostics.json').read_text())
            if not diag['converged'] or diag['n_blocks'] != args.blocks or diag['jackknife'] != 'refit':
                raise ValueError('Invalid coherent output')
            save_json(status, dict(record, stage='complete', elapsed_seconds=time.time() - start,
                                  n_snps=diag['n_snps'], boundary=diag['boundary']))
        save_json(status_path, dict(stage='complete', elapsed_seconds=time.time() - start))
        return dict(world=world, replicate=replicate, stage='complete')
    except Exception as exc:
        record = dict(world=world, replicate=replicate, stage='failed', error=str(exc), elapsed_seconds=time.time() - start)
        save_json(status_path, record)
        return record


def refresh_review(args):
    compiler = ROOT / 'scripts/analysis/compile_structure_selection_ascertainment.py'
    if not compiler.exists():
        return
    command = [sys.executable, str(compiler), '--output', str(args.output)]
    if args.publish:
        command += ['--publish', str(args.publish)]
    try:
        subprocess.run(command, cwd=ROOT, check=True)
        (args.output / 'review_refresh_error.json').unlink(missing_ok=True)
    except Exception as exc:
        save_json(args.output / 'review_refresh_error.json', dict(error=str(exc), updated_unix=time.time()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--fst', type=float, default=.001)
    parser.add_argument('--environment-fraction', type=float, default=.20)
    parser.add_argument('--selection-width', type=float, default=30.)
    parser.add_argument('--families', type=int, default=5000)
    parser.add_argument('--breeding-pairs', type=int, default=40000)
    parser.add_argument('--snps', type=int, default=1000)
    parser.add_argument('--generations', type=int, default=20)
    parser.add_argument('--blocks', type=int, default=100)
    parser.add_argument('--replicate', type=int, action='append')
    parser.add_argument('--world', choices=list(WORLDS), action='append')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--launch', action='store_true')
    parser.add_argument('--simulate-config', type=Path)
    parser.add_argument('--publish', type=Path)
    args = parser.parse_args()
    if args.simulate_config:
        simulate(json.loads(args.simulate_config.read_text())['config'], args.simulate_config.parent / 'world_')
        return
    if (args.families % 2 or args.breeding_pairs % 2 or args.breeding_pairs < args.families or
            not 0 < args.fst < 1 or not 0 < args.environment_fraction < 1 or args.selection_width <= 0 or
            args.generations < 1 or args.workers < 1):
        parser.error('Invalid population sizes or parameters')
    args.output.mkdir(parents=True, exist_ok=True)
    if args.launch:
        with (args.output / 'runner.log').open('a') as log:
            process = subprocess.Popen([sys.executable, str(Path(__file__).resolve())] +
                [x for x in sys.argv[1:] if x != '--launch'], stdin=subprocess.DEVNULL,
                stdout=log, stderr=subprocess.STDOUT, start_new_session=True, cwd=ROOT)
        save_json(args.output / 'runner_pid.json', dict(pid=process.pid, launched_unix=time.time()))
        print('Detached IGE-free simulation runner:', process.pid)
        return
    hashes = freeze_code(args.output)
    jobs = [(name, replicate) for replicate in (args.replicate or range(1, 6)) for name in (args.world or WORLDS)]
    results = []
    save_json(args.output / 'batch_status.json', dict(complete=False, expected_worlds=len(jobs), results=results))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_world, name, replicate, args, hashes) for name, replicate in jobs]
        for future in as_completed(futures):
            result = future.result()
            results.append(result)
            print(result, flush=True)
            save_json(args.output / 'batch_status.json', dict(complete=False, expected_worlds=len(jobs), results=results))
            refresh_review(args)
    failures = [x for x in results if x['stage'] != 'complete']
    save_json(args.output / 'batch_status.json', dict(complete=not failures, expected_worlds=len(jobs), results=results, failures=failures))
    refresh_review(args)
    if failures:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
