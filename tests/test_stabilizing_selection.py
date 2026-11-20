import contextlib
import io
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd
from numba import njit, set_num_threads

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'tools/snipar_latest'))
from snipar.simulate import (forward_sim_stabilizing_selection, selection_family_relationships,
                             simulate_first_gen, stabilizing_selection_diagnostics,
                             stabilizing_selection_weights)


@njit
def seed_numba(seed):
    np.random.seed(seed)


class SelectionUnitTests(unittest.TestCase):
    def test_gaussian_fitness_and_neutral_limit(self):
        x = np.array([-2., -1., 0., 1., 2.])
        w = stabilizing_selection_weights(x, 0.25)
        np.testing.assert_allclose(w, np.exp(-2 * x ** 2))
        np.testing.assert_array_equal(w, w[::-1])
        np.testing.assert_array_equal(stabilizing_selection_weights(x, np.inf), np.ones(5))

    def test_invalid_parameters(self):
        for variance in (0, -1, np.nan):
            with self.assertRaises(ValueError):
                stabilizing_selection_weights([0, 1], variance)
        with self.assertRaises(ValueError):
            stabilizing_selection_weights([0, np.nan], 1)

    def test_offdiagonal_ld_partition(self):
        haps = np.zeros((2, 2, 2, 2), dtype=bool)
        haps[0, :, 0, :] = True
        haps[1, :, 1, :] = True
        scores = (np.full(2, 2.), np.full(2, 2.))
        result = stabilizing_selection_diagnostics([haps], np.ones(2), scores, scores,
                                                   (np.arange(2), np.arange(2)))
        self.assertEqual(result['genetic_variance'], 0)
        self.assertEqual(result['genotypic_diagonal_variance'], 2)
        self.assertEqual(result['signed_offdiagonal_ld_variance'], -2)

    def test_relationships_with_unused_breeders(self):
        ped = np.array([
            ['FID', 'IID', 'FATHER_ID', 'MOTHER_ID'],
            ['0_0', '0_0_0', 'x', 'y'], ['0_0', '0_0_1', 'x', 'y'],
            ['1_0', '1_0_0', '0_0_0', '0_2_1'], ['1_0', '1_0_1', '0_0_0', '0_2_1'],
            ['1_1', '1_1_0', '0_3_0', '0_0_1'], ['1_1', '1_1_1', '0_3_0', '0_0_1'],
        ])
        result = selection_family_relationships(ped)
        self.assertEqual((result[:, 3] == 'FS').sum(), 2)
        self.assertEqual((result[:, 3] == '3rd').sum(), 4)
        self.assertEqual(len(selection_family_relationships(ped, parent_siblings=False)), 3)


class SelectionForwardTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        set_num_threads(1)
        cls.results = {}
        for variance in (0.25, np.inf):
            np.random.seed(9007)
            seed_numba(9007)
            with contextlib.redirect_stdout(io.StringIO()):
                haps, maps, *_ = simulate_first_gen(4000, 100, maf=0.3)
                cls.results[variance] = forward_sim_stabilizing_selection(
                    haps, maps, 6, 100, 0.5, variance, 1000)

    def test_no_effect_rescaling_and_matched_founders(self):
        selected, neutral = self.results[0.25], self.results[np.inf]
        np.testing.assert_array_equal(selected[6], neutral[6])
        for result in (selected, neutral):
            self.assertFalse(result[8]['effects_rescaled_after_selection'])
            self.assertEqual(result[8]['residual_variance'], 0.5)
            self.assertAlmostEqual(result[8]['history'][0]['genetic_variance'], 0.5)

    def test_inherited_negative_ld(self):
        selected = self.results[0.25][8]['history'][-1]
        neutral = self.results[np.inf][8]['history'][-1]
        self.assertLess(selected['signed_offdiagonal_ld_variance'], -0.04)
        self.assertLess(selected['signed_offdiagonal_ld_variance'], neutral['signed_offdiagonal_ld_variance'])

    def test_final_offspring_are_not_ascertained(self):
        result = self.results[0.25]
        self.assertEqual(result[0][0].shape, (1000, 2, 100, 2))
        self.assertEqual(result[1][0].shape, (4000, 2, 100, 2))
        self.assertEqual(result[8]['history'][-1]['n_individuals'], 2000)
        self.assertEqual(result[8]['history'][-1]['phase'], 'offspring_before_selection')
        self.assertEqual(len(np.unique(result[2])), 1000)
        self.assertEqual(len(np.unique(result[3])), 1000)
        self.assertFalse((result[2] == result[3]).any())

    def test_selection_reduces_breeder_phenotype_variance(self):
        history = self.results[0.25][8]['history']
        for before, after in zip(history[:-1:2], history[1:-1:2]):
            self.assertLess(after['phenotypic_variance'], before['phenotypic_variance'])


if __name__ == '__main__':
    unittest.main()
