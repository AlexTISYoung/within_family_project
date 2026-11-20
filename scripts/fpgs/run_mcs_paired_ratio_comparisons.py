#!/usr/bin/env python3
"""Run the 12 eligible linear paired comparisons using existing MCS scores."""

# Resolve external paths from the shared WF_* configuration.
import sys as _wf_sys
from pathlib import Path as _WfPath
_wf_sys.path.insert(0, str(_WfPath(__file__).resolve().parents[2]))
from config.paths import project_path

import concurrent.futures
import argparse
from functools import partial
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

PROJECT = Path(project_path('${WF_PROJECT_ROOT}'))
OUTPUT = PROJECT / 'processed/mcs_pgs_ratio_comparison_20260909'
PRIVATE = Path(project_path('${WF_DATA_ROOT}/mcs/private/latest'))
TRAITS = ['height', 'bmi', 'ea', 'cognition', 'hhincome', 'agemenarche',
          'health', 'neuroticism', 'swb', 'depsymp', 'adhd', 'dpw']

def build_command(trait, args):
    prefix = args.output / 'raw' / trait / 'ratio_comparison'
    covar = args.phenotype_root / 'phen/covar_reduced.txt'
    if trait == 'agemenarche':
        covar = args.age_menarche_covariates
    command = [sys.executable, str(Path(__file__).with_name('compare_mcs_pgs_ratios.py')),
        '--direct-pgs', str(args.scores_root / 'direct' / (trait + '.pgs.txt')),
        '--population-pgs', str(args.scores_root / 'population' / (trait + '.pgs.txt')),
        '--phenofile', str(args.phenotype_root / 'phen/phenotypes.txt'), '--phen', trait,
        '--covar', str(covar), '--grm', str(args.phenotype_root / 'king/mcs_all_sample.seg'),
        '--sparse-thresh', '0.05', '--pgi-code', trait, '--validation-code', trait,
        '--out', str(prefix)]
    return prefix, command


def run(trait, args):
    prefix, command = build_command(trait, args)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    record = dict(pgi_code=trait, validation_code=trait, command=command,
                  started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                  optimizer='standard')
    with open(str(prefix) + '.log', 'w') as log:
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        log_path = Path(str(prefix) + '.log')
        error = log_path.read_text().lower()
        if any(token in error for token in ['optimization', 'optimisation', 'optimizer', 'l-bfgs']):
            log_path.rename(str(prefix) + '.standard_optimizer_failed.log')
            command = command + ['--robust-optimizer']
            with log_path.open('w') as log:
                result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
            record.update(command=command, optimizer='robust_L-BFGS-B')
    record.update(returncode=result.returncode,
                  finished_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    Path(str(prefix) + '.run.json').write_text(json.dumps(record, indent=2) + '\n')
    print(trait, result.returncode, flush=True)
    return record

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT)
    parser.add_argument('--private-root', type=Path, default=PRIVATE)
    parser.add_argument('--scores-root', type=Path,
                        help='Root containing direct/ and population/ PGI score files')
    parser.add_argument('--phenotype-root', type=Path,
                        help='Root containing phen/ and king/ authorized participant inputs')
    parser.add_argument('--age-menarche-covariates', type=Path)
    parser.add_argument('--snipar-root', type=Path, default=PROJECT / 'tools/snipar_latest')
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('--workers must be positive')
    args.scores_root = args.scores_root or args.private_root / 'processed/pgs/v2_nomcs'
    args.phenotype_root = args.phenotype_root or args.private_root / 'raw/downloaded/NCDS_SFTP_1TB_1/imputed'
    args.age_menarche_covariates = args.age_menarche_covariates or args.scores_root / 'agemenarche.covar_rank_complete.txt'
    for name in ('output', 'private_root', 'scores_root', 'phenotype_root', 'age_menarche_covariates', 'snipar_root'):
        setattr(args, name, getattr(args, name).expanduser().resolve())
    if args.dry_run:
        print(json.dumps([{'trait': trait, 'command': build_command(trait, args)[1]} for trait in TRAITS], indent=2))
        return 0
    for name in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS']:
        os.environ[name] = '1'
    os.environ['PYTHONPATH'] = str(args.snipar_root) + os.pathsep + os.environ.get('PYTHONPATH', '')
    source_files = [Path(__file__), Path(__file__).with_name('compare_mcs_pgs_ratios.py'),
                    args.snipar_root / 'snipar/pgs.py', args.snipar_root / 'snipar/slmm.py']
    hashes = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
              for path in source_files}
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / 'linear_source_hashes.json').write_text(json.dumps(hashes, indent=2) + '\n')
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as executor:
        results = list(executor.map(partial(run, args=args), TRAITS))
    (args.output / 'linear_run_manifest.json').write_text(json.dumps(results, indent=2) + '\n')
    return int(any(record['returncode'] for record in results))


if __name__ == '__main__':
    raise SystemExit(main())
