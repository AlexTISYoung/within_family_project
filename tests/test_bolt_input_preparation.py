"""Synthetic checks of the scientific inputs to the genome-wide BOLT fit.

Only temporary, invented summary statistics are used. The fixture contains
known allele orientations and deliberately invalid records, plus decoy meta
versions, so the expected retained measurements are specified independently
of the preparation routine.
"""
from argparse import Namespace
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.analysis.run_bolt_coherent import prepare


@pytest.fixture
def synthetic_inputs(tmp_path):
    meta_rows, bolt_rows, ld_rows = [], [], []

    def add(snp, *, chrom=1, pos=500, frequency=.2, alleles=('A', 'G'),
            direct=.1, direct_se=.02, bolt=.3, bolt_se=.04,
            bolt_alleles=None, bolt_chrom=None, bolt_pos=None, ld=2.):
        meta_rows.append(dict(chromosome=chrom, pos=pos, SNP=snp, freq=frequency,
                              A1=alleles[0], A2=alleles[1], direct_Beta=direct,
                              direct_SE=direct_se))
        b1, b0 = bolt_alleles or alleles
        bolt_rows.append(dict(SNP=snp, CHR=chrom if bolt_chrom is None else bolt_chrom,
                              BP=pos if bolt_pos is None else bolt_pos,
                              ALLELE1=b1, ALLELE0=b0, BETA=bolt, SE=bolt_se))
        if ld is not None:
            ld_rows.append(dict(SNP=snp, L2=ld))

    # Unsorted rows and mixed case require harmonization and genomic ordering.
    # The last two frequencies are just inside both strict MAF boundaries.
    add('good_forward', chrom=2, pos=50, direct=.11, direct_se=.02,
        bolt=.31, bolt_se=.04, ld=1.5)
    add('good_reverse', pos=20, alleles=('c', 't'), bolt_alleles=('T', 'C'),
        direct=-.21, direct_se=.03, bolt=.41, bolt_se=.05, ld=2.5)
    add('good_low_interior', pos=10, frequency=.050001, direct=.17,
        direct_se=.06, bolt=-.27, bolt_se=.07, ld=3.5)
    add('good_high_interior', pos=10, frequency=.949999, direct=-.19,
        direct_se=.08, bolt=.29, bolt_se=.09, ld=4.5)

    add('duplicate_meta')
    meta_rows.append(dict(meta_rows[-1], direct_Beta=8.))
    add('duplicate_bolt')
    bolt_rows.append(dict(bolt_rows[-1], BETA=9.))
    add('position_mismatch', bolt_pos=501)
    add('chromosome_mismatch', bolt_chrom=2)
    add('maf_equal_low', frequency=.05)
    add('maf_equal_high', frequency=.95)
    add('zero_direct_se', direct_se=0.)
    add('negative_direct_se', direct_se=-.02)
    add('zero_bolt_se', bolt_se=0.)
    add('negative_bolt_se', bolt_se=-.04)
    add('missing_direct_se', direct_se=np.nan)
    add('infinite_bolt_effect', bolt=np.inf)
    add('missing_ld', ld=None)
    add('zero_ld', ld=0.)
    add('negative_ld', ld=-1.)
    add('nan_ld', ld=np.nan)
    add('strand_complement_only', bolt_alleles=('T', 'C'))
    add('indel', alleles=('A', 'AT'))
    add('identical_alleles', alleles=('A', 'A'))
    add('nonautosomal', chrom=23)
    add('invalid_position', pos=0)
    add('meta_only')
    bolt_rows.pop()
    bolt_rows.append(dict(SNP='bolt_only', CHR=1, BP=500, ALLELE1='A',
                          ALLELE0='G', BETA=.1, SE=.1))

    meta_dir = tmp_path / 'processed/package_output/height'
    meta_dir.mkdir(parents=True)
    meta_path = meta_dir / 'meta_v2_old_finn_ukb.sumstats.gz'
    pd.DataFrame(meta_rows).to_csv(meta_path, sep=' ', index=False, na_rep='NA')
    # Decoys differ numerically, so silently selecting a different generation
    # would invalidate all known effect expectations.
    for filename in ('meta.sumstats.gz', 'meta_v2.sumstats.gz'):
        decoy = pd.DataFrame(meta_rows)
        decoy['direct_Beta'] = 1234.
        decoy.to_csv(meta_dir / filename, sep=' ', index=False, na_rep='NA')
    bolt_dir = tmp_path / 'unrelated_gwas'
    bolt_dir.mkdir()
    pd.DataFrame(bolt_rows).to_csv(bolt_dir / 'height.tab', sep='\t', index=False,
                                 na_rep='NA')
    args = Namespace(project_root=tmp_path, bolt_dir=bolt_dir,
                     n_blocks=2, local_bolt_hashes=None)
    return args, pd.DataFrame(ld_rows), meta_path


def test_allele_alignment_preserves_dge_and_correctly_orients_bolt(synthetic_inputs):
    args, ld, _ = synthetic_inputs
    y, sampling, scores, snps, metadata = prepare('height', args, ld)
    # Same-position ties are sorted by SNP. Discordant meta annotations do not
    # alter the measurements; BOLT chromosome and position determine ordering.
    assert snps.SNP.tolist() == ['good_high_interior', 'good_low_interior',
                               'good_reverse', 'position_mismatch',
                               'good_forward', 'chromosome_mismatch']
    assert snps.chromosome.tolist() == [1, 1, 1, 1, 2, 2]
    assert snps.pos.tolist() == [10, 10, 20, 501, 50, 500]
    np.testing.assert_allclose(y, [[-.19, .29], [.17, -.27],
                                  [-.21, -.41], [.1, .3], [.11, .31], [.1, .3]],
                               rtol=0, atol=1e-15)
    np.testing.assert_allclose(sampling[:, 0, 0], np.square([.08, .06, .03, .02, .02, .02]))
    np.testing.assert_allclose(sampling[:, 1, 1], np.square([.09, .07, .05, .04, .04, .04]))
    assert np.count_nonzero(sampling[:, 0, 1]) == 0
    assert np.count_nonzero(sampling[:, 1, 0]) == 0
    np.testing.assert_allclose(scores, [4.5, 3.5, 2.5, 2., 1.5, 2.])
    assert metadata['effect_basis'] == ['direct', 'bolt_population']
    assert metadata['effect_scale'] == 'per-allele'
    assert metadata['genotype_sd_rescaling'] is False
    assert metadata['native_ntc_filter_applied'] is False
    assert metadata['genomic_coordinate_source'] == 'BOLT CHR and BP'


def test_invalid_and_duplicate_records_cannot_enter_the_pair(synthetic_inputs):
    args, ld, _ = synthetic_inputs
    _, _, _, snps, metadata = prepare('height', args, ld)
    assert set(snps.SNP) == {'good_forward', 'good_reverse', 'good_low_interior',
                             'good_high_interior', 'position_mismatch',
                             'chromosome_mismatch'}
    assert snps.SNP.is_unique
    qc = metadata['qc']
    assert qc['bolt_duplicate_id_rows_excluded'] == 2
    assert qc['meta_duplicate_id_rows_excluded'] == 2
    assert qc['coordinate_disagreement_rows'] == 2
    assert qc['coordinate_disagreement_rows_excluded'] == 0
    assert qc['maf_rows_excluded'] == 2
    assert qc['missing_or_nonpositive_ld_rows_excluded'] == 4
    assert qc['allele_mismatch_rows_excluded'] == 3
    # Four nonpositive SEs, one missing SE, one infinite effect, chromosome 23,
    # and position 0 are ineligible even though their IDs/alleles match.
    assert qc['incomplete_or_invalid_pair_rows_excluded'] == 8
    assert qc['rows_retained'] == 6


def test_only_bolt_coordinates_define_order_and_coordinate_eligibility(synthetic_inputs):
    args, ld, requested_meta = synthetic_inputs
    y0, s0, ld0, ids0, _ = prepare('height', args, ld)
    meta = pd.read_csv(requested_meta, sep=r'\s+')
    # A missing coordinate annotation must not override an eligible, unique
    # allele-matched BOLT record. IDs, alleles, effects and SEs stay unchanged.
    meta[['chromosome', 'pos']] = np.nan
    meta.to_csv(requested_meta, sep=' ', index=False, na_rep='NA')
    y1, s1, ld1, ids1, metadata = prepare('height', args, ld)
    pd.testing.assert_frame_equal(ids1, ids0)
    np.testing.assert_array_equal(y1, y0)
    np.testing.assert_array_equal(s1, s0)
    np.testing.assert_array_equal(ld1, ld0)
    # The records with BOLT chromosome 23 and BOLT position zero are excluded
    # in both cases, irrespective of their now-missing meta coordinates.
    assert 'nonautosomal' not in set(ids1.SNP)
    assert 'invalid_position' not in set(ids1.SNP)
    assert metadata['qc']['coordinate_disagreement_rows_excluded'] == 0


def test_requested_old_finn_ukb_version_is_used_even_with_decoys(synthetic_inputs):
    import hashlib
    args, ld, requested_meta = synthetic_inputs
    y, _, _, _, metadata = prepare('height', args, ld)
    assert metadata['meta_file'] == requested_meta.name
    assert metadata['input_sha256']['meta'] == hashlib.sha256(requested_meta.read_bytes()).hexdigest()
    assert 'meta_path' not in metadata and 'bolt_path' not in metadata
    assert metadata['input_stat_unchanged'] is True
    assert np.max(np.abs(y[:, 0])) < 1  # Alternative versions contain 1234.
    assert metadata['mean_model'] == 'zero'


def test_missing_requested_version_does_not_fall_back_to_other_meta(synthetic_inputs):
    args, ld, requested_meta = synthetic_inputs
    requested_meta.unlink()
    assert (requested_meta.parent / 'meta.sumstats.gz').exists()
    assert (requested_meta.parent / 'meta_v2.sumstats.gz').exists()
    with pytest.raises(FileNotFoundError):
        prepare('height', args, ld)
