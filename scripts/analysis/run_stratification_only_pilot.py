#!/usr/bin/env python3
"""First-stage pilot: mild stratification versus matched DGE-only controls."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'processed/stratification_only_pilot_20260908'
sys.path.insert(0, str(ROOT / 'simulation_correlate_mechanisms'))
from run_analysis import run_command, gwas_command, write_independent_ldscores
from run_structure_selection_ascertainment import digest, save_json


def run_one(scenario, replicate, out):
    directory = out / scenario / f'replicate_{replicate:02d}'
    directory.mkdir(parents=True, exist_ok=True)
    prefix = directory / 'pilot_'
    config = dict(scenario=scenario, replicate=replicate, seed=2026092800 + replicate,
                  families=5000, offspring=10000, snps=1000, base_h2=.5, blocks=100,
                  fst=.001 if scenario == 'stratification' else 0.,
                  environmental_fraction=.20 if scenario == 'stratification' else 0.,
                  indirect_effects=False, selection=False, ascertainment=False,
                  multigeneration_evolution=False)
    manifest = dict(config=config, source_sha256=json.loads((out / 'code_manifest.json').read_text()))
    config_file = directory / 'config.json'
    if config_file.exists() and json.loads(config_file.read_text()) != manifest:
        raise ValueError('Configuration/code changed; use a new output directory')
    save_json(config_file, manifest)
    status = directory / 'status.json'
    if status.exists() and json.loads(status.read_text()).get('stage') == 'complete':
        return dict(scenario=scenario, replicate=replicate, stage='complete')
    start = time.time()
    try:
        if not Path(str(prefix) + 'structure_metadata.json').exists():
            save_json(status, dict(stage='simulation', started_unix=start))
            run_command([sys.executable, str(ROOT / 'simulation_correlate_mechanisms/simulate_structured.py'),
                str(prefix), '--seed', str(config['seed']), '--nfam', '5000', '--n-snps', '1000',
                '--h2', '.5', '--fst', str(config['fst']), '--environmental-fraction',
                str(config['environmental_fraction']), '--threads', '1'], directory / 'simulation.log', 1)
        sumstats = Path(str(prefix) + 'gwas_chr_1.sumstats.gz')
        if not sumstats.exists():
            save_json(status, dict(stage='gwas', started_unix=start))
            run_command(gwas_command(prefix, 1), directory / 'gwas.log', 1)
        ld = directory / 'ldscores.l2.ldscore.gz'
        if not ld.exists():
            write_independent_ldscores(sumstats, ld)
        if not (directory / 'coherent_diagnostics.json').exists():
            save_json(status, dict(stage='coherent', started_unix=start))
            run_command([sys.executable, str(out / 'code/coherent/correlate.py'), str(sumstats),
                str(directory / 'coherent'), '--ldscores', str(ld), '--chr_range', '1',
                '--corr_filter', '6', '--min_maf', '.05', '--n_blocks', '100',
                '--jackknife', 'refit', '--save_delete', '--max_iter', '200'], directory / 'coherent.log', 1)
        diag = json.loads((directory / 'coherent_diagnostics.json').read_text())
        if not diag['converged'] or diag['jackknife'] != 'refit' or diag['n_blocks'] != 100:
            raise ValueError('Incomplete coherent fit')
        record = dict(scenario=scenario, replicate=replicate, stage='complete',
                      elapsed_seconds=time.time() - start, n_snps=diag['n_snps'])
    except Exception as exc:
        record = dict(scenario=scenario, replicate=replicate, stage='failed', error=str(exc),
                      elapsed_seconds=time.time() - start)
    save_json(status, record)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--launch', action='store_true')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.launch:
        with (args.output / 'runner.log').open('a') as log:
            process = subprocess.Popen([sys.executable, str(Path(__file__).resolve())] +
                [x for x in sys.argv[1:] if x != '--launch'], stdin=subprocess.DEVNULL,
                stdout=log, stderr=subprocess.STDOUT, start_new_session=True, cwd=ROOT)
        save_json(args.output / 'runner_pid.json', dict(pid=process.pid, launched_unix=time.time()))
        print('Detached stratification-only pilot:', process.pid)
        return
    sources = {str(path.relative_to(ROOT)): path for path in [Path(__file__),
        ROOT / 'scripts/analysis/run_structure_selection_ascertainment.py',
        ROOT / 'simulation_correlate_mechanisms/run_analysis.py',
        ROOT / 'simulation_correlate_mechanisms/simulate_structured.py',
        ROOT / 'tools/snipar_latest/snipar/simulate.py',
        ROOT / 'tools/snipar_latest/snipar/scripts/gwas.py',
        ROOT / 'tools/snipar_coherent/correlate.py', ROOT / 'tools/snipar_coherent/estimator.py']}
    hashes = {name: digest(path) for name, path in sources.items()}
    manifest = args.output / 'code_manifest.json'
    if manifest.exists() and json.loads(manifest.read_text()) != hashes:
        raise ValueError('Source changed; use a new output directory')
    save_json(manifest, hashes)
    for name, path in sources.items():
        target = args.output / 'code' / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, target)
    (args.output / 'code/coherent').mkdir(exist_ok=True)
    for name in ['correlate.py', 'estimator.py']:
        shutil.copy2(ROOT / 'tools/snipar_coherent' / name, args.output / 'code/coherent' / name)
    records = []
    save_json(args.output / 'batch_status.json', dict(complete=False, results=records, expected_runs=10))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_one, scenario, replicate, args.output) for replicate in range(1, 6)
                   for scenario in ['control', 'stratification']]
        for future in as_completed(futures):
            records.append(future.result())
            print(records[-1], flush=True)
            save_json(args.output / 'batch_status.json', dict(complete=False, results=records, expected_runs=10))
    failures = [x for x in records if x['stage'] != 'complete']
    save_json(args.output / 'batch_status.json', dict(complete=not failures, results=records, expected_runs=10, failures=failures))
    if failures:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
