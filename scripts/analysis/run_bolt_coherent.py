#!/usr/bin/env python3
"""Fit genome-wide direct/external-BOLT covariance beside the original inputs."""
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import os
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import numpy as np
import pandas as pd
from tools.snipar_coherent.pair import fit_pair

TRAITS = {
    'height': ('Height', 'height', 3),
    'bmi': ('BMI', 'BMI', 5),
    'eversmoker': ('Ever-smoker', 'ever.smoked', 6),
    'aafb': ('Age at first birth (women)', 'AAFB', 8),
    'ea': ('Educational attainment', 'EA', 12),
    'hdl': ('HDL cholesterol', 'HDL', 15),
    'neuroticism': ('Neuroticism', 'Neuroticism', 18),
    'fev': ('FEV1', 'FEV1', 19),
}


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for piece in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(piece)
    return h.hexdigest()


def safe(value):
    if isinstance(value, dict):
        return {str(k): safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [safe(x) for x in value]
    if isinstance(value, np.generic):
        return safe(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    if isinstance(value, Path):
        return str(value)
    return value


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(safe(value), indent=2, allow_nan=False) + '\n')


def read_ld(directory):
    frames, hashes = [], {}
    for chrom in range(1, 23):
        path = directory / f'{chrom}.l2.ldscore.gz'
        hashes[path.name] = digest(path)
        frames.append(pd.read_csv(path, sep=r'\s+', usecols=['SNP', 'L2']))
    ld = pd.concat(frames, ignore_index=True)
    qc = {'rows_read': len(ld)}
    duplicates = ld[ld.SNP.duplicated(keep=False)]
    conflict = duplicates.groupby('SNP').L2.nunique(dropna=False)
    conflict = set(conflict[conflict > 1].index)
    qc['conflicting_ids_excluded'] = len(conflict)
    ld = ld[~ld.SNP.isin(conflict)].drop_duplicates('SNP')
    qc['unique_ids_after_deduplication'] = len(ld)
    return ld, dict(files_sha256=hashes, qc=qc)


def prepare(identifier, args, ld):
    phenotype, bolt_name, row = TRAITS[identifier]
    meta_root = getattr(args, 'meta_root', None) or args.project_root / 'processed/package_output'
    meta = meta_root / identifier / 'meta_v2_old_finn_ukb.sumstats.gz'
    bolt_path = args.bolt_dir / (bolt_name + '.tab')
    before = (meta.stat().st_size, meta.stat().st_mtime_ns, bolt_path.stat().st_size, bolt_path.stat().st_mtime_ns)
    hashes = {'meta': digest(meta), 'bolt': digest(bolt_path)}
    if args.local_bolt_hashes:
        local = json.loads(args.local_bolt_hashes.read_text())
        assert hashes['bolt'] == local[bolt_name + '.tab'], 'BOLT input does not match the supplied reference checksum'
    bolt = pd.read_csv(bolt_path, sep=r'\s+', usecols=['SNP', 'CHR', 'BP', 'ALLELE1', 'ALLELE0', 'BETA', 'SE'])
    qc = {'bolt_rows': len(bolt)}
    qc['bolt_duplicate_id_rows_excluded'] = int(bolt.SNP.duplicated(keep=False).sum())
    bolt = bolt[~bolt.SNP.duplicated(keep=False)].rename(columns={'CHR': 'bolt_chr', 'BP': 'bolt_pos', 'BETA': 'bolt_beta', 'SE': 'bolt_se'})
    bolt_ids = set(bolt.SNP)
    columns = ['chromosome', 'pos', 'SNP', 'freq', 'A1', 'A2', 'direct_Beta', 'direct_SE']
    parts, total = [], 0
    for chunk in pd.read_csv(meta, sep=r'\s+', usecols=columns, chunksize=250000):
        total += len(chunk)
        part = chunk[chunk.SNP.isin(bolt_ids)]
        if len(part):
            parts.append(part)
    qc['meta_rows_read'] = total
    data = pd.concat(parts, ignore_index=True)
    qc['meta_rows_with_bolt_id'] = len(data)
    qc['meta_duplicate_id_rows_excluded'] = int(data.SNP.duplicated(keep=False).sum())
    data = data[~data.SNP.duplicated(keep=False)].merge(bolt, on='SNP', validate='one_to_one')
    for column in ['A1', 'A2', 'ALLELE1', 'ALLELE0']:
        data[column] = data[column].astype(str).str.upper()
    same = (data.A1 == data.ALLELE1) & (data.A2 == data.ALLELE0)
    reverse = (data.A1 == data.ALLELE0) & (data.A2 == data.ALLELE1)
    valid_alleles = data.A1.isin(list('ACGT')) & data.A2.isin(list('ACGT')) & (data.A1 != data.A2)
    align = (same | reverse) & valid_alleles
    qc['allele_mismatch_rows_excluded'] = int((~align).sum())
    qc['allele_reversed_rows'] = int((reverse & align).sum())
    data.loc[reverse, 'bolt_beta'] *= -1
    data = data[align].copy()
    equal_position = (data.chromosome == data.bolt_chr) & (data.pos == data.bolt_pos)
    qc['coordinate_disagreement_rows'] = int((~equal_position).sum())
    qc['coordinate_disagreement_rows_excluded'] = 0
    # Unique rsID plus an identical/swapped allele pair identifies the variant.
    # Preserve this original matching rule; source coordinate annotations can
    # disagree. Use one reference (BOLT) consistently for genomic jackknifing.
    data['chromosome'] = data.bolt_chr
    data['pos'] = data.bolt_pos
    numeric = ['chromosome', 'pos', 'freq', 'direct_Beta', 'direct_SE', 'bolt_beta', 'bolt_se']
    valid = np.isfinite(data[numeric].to_numpy(float)).all(axis=1)
    valid &= (data.direct_SE > 0) & (data.bolt_se > 0)
    valid &= data.chromosome.isin(range(1, 23)) & (data.pos > 0)
    qc['incomplete_or_invalid_pair_rows_excluded'] = int((~valid).sum())
    data = data[valid].copy()
    maf = (data.freq > .05) & (data.freq < .95)
    qc['maf_rows_excluded'] = int((~maf).sum())
    data = data[maf].merge(ld, on='SNP', how='left', validate='one_to_one')
    ldpass = np.isfinite(data.L2) & (data.L2 > 0)
    qc['missing_or_nonpositive_ld_rows_excluded'] = int((~ldpass).sum())
    data = data[ldpass].sort_values(['chromosome', 'pos', 'SNP']).reset_index(drop=True)
    qc['rows_retained'] = len(data)
    assert len(data) >= args.n_blocks and data.SNP.is_unique
    after = (meta.stat().st_size, meta.stat().st_mtime_ns, bolt_path.stat().st_size, bolt_path.stat().st_mtime_ns)
    assert before == after, 'Input file changed while preparing analysis'
    effects = data[['direct_Beta', 'bolt_beta']].to_numpy(float)
    sampling = np.zeros((len(data), 2, 2))
    sampling[:, 0, 0] = data.direct_SE.to_numpy() ** 2
    sampling[:, 1, 1] = data.bolt_se.to_numpy() ** 2
    metadata = dict(analysis_id=identifier, phenotype=phenotype, supplementary_table_4_row=row,
                    meta_file=meta.name, bolt_file=bolt_path.name, input_sha256=hashes, input_stat_unchanged=True,
                    local_bolt_hash_verified=bool(args.local_bolt_hashes), qc=qc,
                    effect_basis=['direct', 'bolt_population'], effect_scale='per-allele', mean_model='zero',
                    sampling_cross_covariance=0.0, sampling_independence='Documented approximately independent DGE and unrelated BOLT estimation design; not an empirically supplied covariance',
                    filter_definition='Unique SNP IDs; exact/swap ACGT alleles; valid autosomal BOLT coordinates; finite pair and positive SEs; strict 0.05<freq<0.95; finite positive LD',
                    genomic_coordinate_source='BOLT CHR and BP',
                    coordinate_disagreement_policy='Retain unique allele-matched SNP IDs; record annotation disagreements without asserting their cause',
                    native_ntc_filter_applied=False, constant_zero_pair_correlation_filter='No effect: pair sampling correlations are all zero',
                    strand_complement_matching=False, genotype_sd_rescaling=False,
                    input_variant='Non-unified FinnGen/UKB meta-analysis for the eight submitted BOLT comparisons')
    # SNP IDs and full arrays remain in the in-place analysis directory.
    identifiers = data[['SNP', 'chromosome', 'pos']].copy()
    return effects, sampling, data.L2.to_numpy(float), identifiers, metadata


def run_trait(identifier, args, ld, ld_metadata):
    run = args.output / 'fits' / identifier
    run.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    write_json(run / 'status.json', {'stage': 'preparing', 'complete': False})
    effects, sampling, scores, snps, metadata = prepare(identifier, args, ld)
    write_json(run / 'input_manifest.json', metadata)
    snps.to_csv(run / 'retained_snps.tsv.gz', sep='\t', index=False)
    np.savez_compressed(run / 'prepared_pair.npz', effects=effects, sampling_covariance=sampling, ldscores=scores)
    def progress(info):
        write_json(run / 'status.json', dict(stage='fitting', complete=False, progress=info,
                                           elapsed_seconds=time.monotonic() - started))
    fit = fit_pair(effects, sampling, ldscores=scores, n_blocks=args.n_blocks,
                   effect_names=('direct', 'bolt_population'), max_iter=300, tol=1e-7,
                   chunk_size=20000, progress=progress)
    export = args.output / 'export'
    export.mkdir(exist_ok=True)
    table = pd.DataFrame(dict(analysis_id=identifier, phenotype=TRAITS[identifier][0],
                              metric=fit['metric_names'], estimate=fit['estimates'], se=fit['se'],
                              n_snps=len(effects), n_blocks=args.n_blocks,
                              full_pair_singular=fit['full_pair_singular']))
    table.to_csv(export / (identifier + '_results.tsv'), sep='\t', index=False, na_rep='NA')
    for suffix, matrix, names in [('fitted_covariance', fit['covariance'], ['direct', 'bolt_population']),
                                  ('metric_sampling_covariance', fit['metric_covariance'], fit['metric_names'])]:
        pd.DataFrame(matrix, index=names, columns=names).to_csv(export / (identifier + '_' + suffix + '.tsv'), sep='\t', na_rep='NA')
    np.savez_compressed(run / 'refitted_jackknife.npz', metric_names=np.asarray(fit['metric_names']),
                        delete_values=fit['delete_values'], delete_covariance=fit['delete_covariance'],
                        raw_delete_values=fit['raw_delete_values'])
    write_json(run / 'full_diagnostics.json', fit['diagnostics'])
    detail = {k: v for k, v in fit['diagnostics'].items()
              if k not in ['block_labels', 'block_sizes', 'jackknife_iterations', 'jackknife_singular', 'jackknife_boundary', 'jackknife_pair_singular']}
    metadata.update(fit_diagnostics=detail, full_pair_singular=fit['full_pair_singular'],
                    elapsed_seconds=time.monotonic() - started, ld_reference=ld_metadata)
    write_json(export / (identifier + '_diagnostics.json'), metadata)
    write_json(run / 'status.json', {'stage': 'complete', 'complete': True,
                                   'elapsed_seconds': time.monotonic() - started})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project-root', type=Path, required=True)
    parser.add_argument('--bolt-dir', type=Path, required=True)
    parser.add_argument('--meta-root', type=Path, help='Directory with one non-unified meta-analysis file per trait')
    parser.add_argument('--ld-dir', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--traits', nargs='+', choices=list(TRAITS), default=list(TRAITS))
    parser.add_argument('--n-blocks', type=int, default=200)
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--local-bolt-hashes', type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    try:
        from numba import set_num_threads
        set_num_threads(args.threads)
    except ImportError:
        pass
    ld, ld_metadata = read_ld(args.ld_dir)
    write_json(args.output / 'reference/LD_reference.json', ld_metadata)
    for identifier in args.traits:
        run_trait(identifier, args, ld, ld_metadata)
    # Only a non-sensitive completion notice is emitted; results stay in place.
    print('Requested in-place BOLT fits completed.', flush=True)


if __name__ == '__main__':
    main()
