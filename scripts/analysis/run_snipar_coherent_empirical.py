#!/usr/bin/env python
"""Run the 32 submitted coherent covariance analyses from old_finn_ukb aggregates.

The 34-row trait registry also supports meta-analysis and QC. Cannabis and
extraversion have no submitted covariance results and are excluded here.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse
import hashlib
import gzip
import io
import json
import os
import subprocess
import sys
import time

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
COVARIANCE_EXCLUDED = {'cannabis', 'extraversion'}


def load_trait_codes(path, allowed_codes=None):
    """Read an explicit covariance list, or select 32 traits from the canonical registry.

Only the repository's canonical 34-row metadata registry is filtered. An explicit
list requesting an excluded covariance analysis fails instead of silently running
or omitting that analysis.
"""
    payload = json.loads(Path(path).read_text())
    values = payload.get('phenotypes') if isinstance(payload, dict) else None
    if not isinstance(values, list) or not values:
        raise ValueError('Trait configuration must contain a nonempty phenotypes list')
    codes = [value.get('code') if isinstance(value, dict) else value for value in values]
    if not all(isinstance(code, str) and code for code in codes):
        raise ValueError('Each phenotype must be a code string or an object with a nonempty code')
    if len(codes) != len(set(codes)):
        raise ValueError('Trait configuration contains duplicate phenotype codes')
    if Path(path).resolve() == (ROOT / 'config/traits.json').resolve():
        codes = [code for code in codes if code not in COVARIANCE_EXCLUDED]
    elif set(codes) & COVARIANCE_EXCLUDED:
        raise ValueError('No submitted covariance estimates for: ' + ', '.join(sorted(set(codes) & COVARIANCE_EXCLUDED)))
    if allowed_codes is None:
        registry = json.loads((ROOT / 'config/traits.json').read_text())
        allowed_codes = {entry['code'] for entry in registry['phenotypes']} - COVARIANCE_EXCLUDED
    unknown = sorted(set(codes) - set(allowed_codes))
    if unknown:
        raise ValueError('Traits are outside the submitted manuscript registry: ' + ', '.join(unknown))
    return codes


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def save_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(data, indent=2) + '\n')
    temporary.replace(path)


def reproduction_inputs(source, manifest, command, code_sha, ld_sha, canonical_ld_sha):
    """Fingerprint inputs and all fit arguments, including optional provenance."""
    exists = manifest is not None and manifest.is_file()
    inputs = dict(source_sha256=digest(source), command=command,
                  code_sha256=code_sha, ldscores_sha256=ld_sha,
                  canonical_ld_sha256=canonical_ld_sha,
                  cohort_manifest=str(manifest) if manifest is not None else None,
                  cohort_manifest_sha256=digest(manifest) if exists else None,
                  provenance_status='available' if exists else 'missing_manifest')
    if not exists:
        inputs['provenance_reason'] = (
            'The cohort input manifest was not supplied; the analysis uses the '
            'provided aggregate statistics and cannot independently establish '
            'their cohort composition from a manifest.'
        )
    signature = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()
    return inputs, signature


def resume_is_valid(record, signature, directory):
    """Never reuse a fit after an input, option, code or saved output changes."""
    if record.get('status') != 'complete' or record.get('reproduction_signature') != signature:
        return False
    outputs = record.get('output_sha256', {})
    return bool(outputs) and all(
        (directory / name).is_file() and digest(directory / name) == expected
        for name, expected in outputs.items()
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project-root', type=Path, default=ROOT)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--code', type=Path, default=ROOT / 'tools/snipar_coherent')
    p.add_argument('--traits', type=Path, default=ROOT / 'config/traits.json',
                   help='Explicit submitted covariance codes; default selects 32 eligible traits from the canonical 34-row registry')
    p.add_argument('--meta-root', type=Path,
                   help='External directory containing one subdirectory per trait with meta_v2_old_finn_ukb.sumstats.gz')
    p.add_argument('--ld-dir', type=Path, help='External directory containing the 22 original chromosome LD-score files')
    p.add_argument('--cohort-manifest-dir', type=Path,
                   help='Optional provenance directory with <trait>_inputfiles_v2.json; absence is recorded, not a fit failure')
    p.add_argument('--workers', type=int, default=8)
    p.add_argument('--max-iter', type=int, default=100)
    p.add_argument('--resume', action='store_true')
    p.add_argument('--reuse-ld-reference', action='store_true', help='Verify and reuse the existing audited canonical LD reference.')
    p.add_argument('--average-basis-traits', nargs='*', default=[], help='Traits whose native inputs supply only direct and average-NTC estimates.')
    args = p.parse_args()
    if args.workers < 1 or args.max_iter < 1:
        p.error('--workers and --max-iter must be positive')
    args.project_root = args.project_root.expanduser().resolve()
    args.meta_root = (args.meta_root or args.project_root / 'processed/package_output').expanduser().resolve()
    args.ld_dir = (args.ld_dir or args.project_root / 'snipar_ldscores').expanduser().resolve()
    args.output = args.output.expanduser().resolve()
    args.code = args.code.expanduser().resolve()
    if args.cohort_manifest_dir is not None:
        args.cohort_manifest_dir = args.cohort_manifest_dir.expanduser().resolve()
    traits = load_trait_codes(args.traits)
    if set(args.average_basis_traits) - set(traits):
        p.error('--average-basis-traits must be a subset of the selected phenotype codes')
    args.output.mkdir(parents=True, exist_ok=True)
    traits = sorted(traits, key=lambda trait: -(args.meta_root/trait/'meta_v2_old_finn_ukb.sumstats.gz').stat().st_size)
    code_sha = {x.name: digest(x) for x in args.code.glob('*.py')}
    code_sha['runner'] = digest(Path(__file__))
    ld_sha = {x.name: digest(x) for x in sorted(args.ld_dir.glob('*.l2.ldscore.gz'))}
    if len(ld_sha) != 22:
        raise ValueError('Expected 22 original LD score files')
    reference = args.output/'reference'
    reference.mkdir(exist_ok=True)
    if args.reuse_ld_reference:
        previous_batch = json.loads((args.output/'batch_status.json').read_text())
        if previous_batch['ldscores_sha256'] != ld_sha:
            raise ValueError('Original LD source files changed; cannot reuse the canonical reference')
        unique_ld = reference/'ldscores_unique.tsv.gz'
        ld_qc = json.loads((reference/'ld_reference_qc.json').read_text())
        if digest(unique_ld) != ld_qc['unique_reference_sha256']:
            raise ValueError('Canonical LD reference hash changed')
        if not (reference/'excluded_duplicate_ld_rows.tsv').is_file():
            raise ValueError('Canonical LD exclusion audit is missing')
    else:
        ld_parts = []
        for path in sorted(args.ld_dir.glob('*.l2.ldscore.gz')):
            part = pd.read_csv(path, sep=r'\s+', usecols=['SNP','L2'], dtype={'SNP':str})
            part['source_file'] = path.name
            ld_parts.append(part)
        ld_all = pd.concat(ld_parts, ignore_index=True)
        missing_id = ld_all.SNP.isna()
        duplicates = ld_all.SNP.duplicated(keep=False) & ~missing_id
        ld_all.loc[duplicates].to_csv(reference/'excluded_duplicate_ld_rows.tsv',sep='\t',index=False)
        unique_ld = reference/'ldscores_unique.tsv.gz'
        with gzip.GzipFile(filename=str(unique_ld), mode='wb', mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding='utf-8', newline='') as handle:
                ld_all.loc[~duplicates & ~missing_id,['SNP','L2']].to_csv(handle,sep='\t',index=False)
        ld_qc = dict(input_rows=len(ld_all), duplicate_ids=int(ld_all.loc[duplicates,'SNP'].nunique()),
                     excluded_duplicate_rows=int(duplicates.sum()), missing_id_rows=int(missing_id.sum()),
                     retained_unique_ids=int((~duplicates & ~missing_id).sum()),
                     policy='Exclude every SNP identifier appearing more than once across the original LD files; never select or average conflicting scores.',
                     unique_reference_sha256=digest(unique_ld))
        save_json(reference/'ld_reference_qc.json',ld_qc)
        del ld_parts,ld_all,part
    start = time.time()
    status = dict(started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                  complete=False, workers=args.workers, code_sha256=code_sha,
                  ldscores_sha256=ld_sha, ld_reference_qc=ld_qc, results={})
    save_json(args.output/'batch_status.json', status)
    environment = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
                       OMP_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1', PYTHONUNBUFFERED='1')

    def task(trait):
        source = args.meta_root/trait/'meta_v2_old_finn_ukb.sumstats.gz'
        manifest = (args.cohort_manifest_dir/(trait+'_inputfiles_v2.json')
                    if args.cohort_manifest_dir is not None else None)
        directory = args.output/'phenotypes'/trait
        directory.mkdir(parents=True, exist_ok=True)
        resultfile = directory/'run_status.json'
        prefix = directory/'meta_v2_old_finn_ukb'
        command = [sys.executable, str(args.code/'correlate.py'), str(source), str(prefix),
                   '--ldscores', str(unique_ld),
                   '--chr_range', '1-22', '--n_blocks', '200', '--save_delete',
                   '--corr_filter', '6', '--min_maf', '.05', '--jackknife', 'refit',
                   '--duplicate-snps', 'drop',
                   '--max_iter', str(args.max_iter)]
        if trait in args.average_basis_traits:
            command += ['--mode', 'average']
        inputs, signature = reproduction_inputs(source, manifest, command, code_sha,
                                               ld_sha, ld_qc['unique_reference_sha256'])
        if args.resume and resultfile.exists():
            old = json.loads(resultfile.read_text())
            if resume_is_valid(old, signature, directory):
                return trait, old
        record = dict(phenotype=trait, command=command, source=str(source),
                      code_sha256=code_sha, status='running', started=time.time(),
                      reproduction_inputs=inputs, reproduction_signature=signature,
                      provenance_status=inputs['provenance_status'])
        if 'provenance_reason' in inputs:
            record['provenance_reason'] = inputs['provenance_reason']
        if trait in args.average_basis_traits:
            record['basis_selection_reason'] = 'Original input has no retained complete parental vectors; use its native direct/average-NTC vector and full sampling covariance.'
        save_json(resultfile, record)
        try:
            stat = source.stat()
            record.update(source_bytes=stat.st_size, source_mtime_ns=stat.st_mtime_ns,
                          source_sha256=inputs['source_sha256'],
                          cohort_manifest=inputs['cohort_manifest'],
                          cohort_manifest_sha256=inputs['cohort_manifest_sha256'])
            provenance_copy = directory/'input_cohort_manifest.json'
            if manifest is not None and manifest.is_file():
                provenance_copy.write_bytes(manifest.read_bytes())
            elif provenance_copy.exists():
                provenance_copy.unlink()
            save_json(resultfile, record)
            with open(directory/'correlate.log', 'w') as log:
                completed = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=environment)
            record['returncode'] = completed.returncode
            if completed.returncode:
                record['status'] = 'failed'
                record['message'] = (directory/'correlate.log').read_text()[-4000:]
            else:
                diagnostics = json.loads(Path(str(prefix)+'_diagnostics.json').read_text())
                record.update(status='complete', n_snps=diagnostics['n_snps'],
                              boundary=diagnostics['boundary'],
                              jackknife_boundary_count=diagnostics['jackknife_boundary_count'],
                              undefined_se_metrics=diagnostics['undefined_se_metrics'])
                outputs = [Path(str(prefix) + suffix) for suffix in
                           ('_diagnostics.json', '_corrs.txt', '_covariance.tsv', '_delete.txt')]
                record['output_sha256'] = {path.name: digest(path) for path in outputs}
            if source.stat().st_mtime_ns != stat.st_mtime_ns or source.stat().st_size != stat.st_size:
                record.update(status='failed', message='Input changed during analysis')
        except Exception as exc:
            record.update(status='failed', message=str(exc))
        record['elapsed_seconds'] = time.time() - record['started']
        save_json(resultfile, record)
        return trait, record

    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = [executor.submit(task, trait) for trait in traits]
        for future in as_completed(futures):
            trait, record = future.result()
            status['results'][trait] = record
            status['elapsed_seconds'] = time.time() - start
            save_json(args.output/'batch_status.json', status)
            print('%s: %s (%.1fs)' % (trait, record['status'], record['elapsed_seconds']), flush=True)
    status['failures'] = [trait for trait, rec in status['results'].items() if rec['status'] != 'complete']
    status['complete'] = not status['failures'] and len(status['results']) == len(traits)
    status['finished_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    save_json(args.output/'batch_status.json', status)
    return 0 if status['complete'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
