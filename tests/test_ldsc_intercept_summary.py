"""The submitted intercept family contains all32 eligible traits, including boundaries."""
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/analysis'))
from summarize_ldsc_intercepts import summarize
from collect_empirical_results import bh


def test_intercept_counts_match_the_manuscript():
    frame, summary = summarize(ROOT / 'results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx')
    assert summary == {'direct': {'n_tests': 32, 'n_significant': 17},
                       'population': {'n_tests': 32, 'n_significant': 29}}
    assert len(frame) == 64
    assert not set(frame.phenotype) & {'Cannabis', 'Extraversion'}
    assert frame.groupby('effect').phenotype.nunique().to_dict() == {'direct':32, 'population':32}
    assert (frame.loc[frame.intercept < 1, 'p'] > .5).all()


def test_bh_keeps_original_trait_order_and_monotone_sorted_values():
    values = np.array([.04, .001, .03, .8])
    np.testing.assert_allclose(bh(values), [.05333333333333334, .004, .05333333333333334, .8])
