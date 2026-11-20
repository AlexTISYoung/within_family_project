"""Verify manuscript Figure 1 selection from portable aggregate inputs."""
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/analysis"))
spec = importlib.util.spec_from_file_location("manuscript_figure1", ROOT / "scripts/analysis/build_selected_coherent_figure.py")
figure = importlib.util.module_from_spec(spec)
spec.loader.exec_module(figure)


def test_released_covariance_preserves_submitted_values_and_exclusions():
    from openpyxl import load_workbook
    data = pd.read_csv(ROOT / 'results/manuscript/covariance/empirical_results.tsv', sep='\t').set_index('phenotype')
    book = load_workbook(ROOT / 'results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx',
                         read_only=True, data_only=True)
    numeric = missing = 0
    for row in book['Supplementary Table 4'].iter_rows(min_row=3, max_row=36, values_only=True):
        for metric, column in zip(figure.PRIMARY, (19, 21, 23)):
            for suffix, index in (('', column), ('_se', column+1)):
                expected, actual = row[index], data.loc[row[0], metric+suffix]
                if isinstance(expected, (int, float)):
                    numeric += 1
                    np.testing.assert_allclose(actual, expected, rtol=1e-11, atol=1e-12)
                else:
                    missing += 1
                    assert pd.isna(actual)
    book.close()
    assert (numeric, missing) == (180, 24)
    assert data.loc[['Cannabis', 'Extraversion'], 'fit_status'].eq('not_fitted_below_effective_n').all()


class FigureOneInputsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = Path(self.tmp.name) / "results.tsv"

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, rows):
        pd.DataFrame(rows).to_csv(self.path, sep="\t", index=False, na_rep="NA")
        return self.path

    def empirical(self, code, n=6000, boundary=False, category="Health"):
        row = dict(phenotype_code=code, phenotype=code, category=category,
                   n_eff_median_direct=n, dn_covariance_boundary=boundary)
        for metric in figure.PRIMARY:
            row[metric] = 0.8
            row[metric + "_se"] = 0.02
        return row

    def simulations(self):
        rows = []
        for index, (sid, scenario, _) in enumerate(figure.SELECTED):
            for metric in figure.PRIMARY:
                undefined = sid == "A1" and metric == "r_direct_avg_NTC"
                rows.append(dict(id=sid, scenario=scenario, metric=metric,
                                 mean_estimate=np.nan if undefined else 0.8 + index / 100,
                                 monte_carlo_se=np.nan if undefined else 0.01,
                                 n_replicates=5, full_dn_singular_replicates=2 if sid == "A1" else 0,
                                 undefined_by_model=undefined))
        return rows

    def test_empirical_filters_and_category_sample_size_order(self):
        rows = [self.empirical("healthy", 10000), self.empirical("too_small", 4999),
                self.empirical("singular", boundary=True), self.empirical("missing_se"),
                self.empirical("anthro_low", 5000, category="Anthropometric"),
                self.empirical("anthro_high", 20000, category="Anthropometric")]
        rows[3][figure.PRIMARY[1] + "_se"] = np.nan
        rows[0]["source_path"] = "/private/unused/source"
        included, excluded = figure.collect_empirical(self.write(rows))
        self.assertEqual(included.phenotype_code.tolist(), ["anthro_high", "anthro_low", "healthy"])
        self.assertEqual(set(excluded.phenotype_code), {"too_small", "singular", "missing_se"})
        self.assertNotIn("source_path", included)
        self.assertTrue(excluded.exclusion_reason.str.len().gt(0).all())

    def test_boolean_false_is_not_interpreted_as_truthy_string(self):
        row = self.empirical("keep")
        row["dn_covariance_boundary"] = "False"
        included, _ = figure.collect_empirical(self.write([row]))
        self.assertEqual(len(included), 1)

    def test_selected_scenario_metrics_are_preserved_and_ordered(self):
        rows = self.simulations()
        rows.append(dict(rows[-1], id="UNSELECTED", scenario="other"))
        result = figure.collect_simulations(self.write(rows[::-1]))
        self.assertEqual(len(result), 30)
        self.assertEqual(result.id.drop_duplicates().tolist(), [x[0] for x in figure.SELECTED])
        self.assertEqual(result.loc[result.id == "A2", "estimate"].tolist(), [0.81] * 3)
        self.assertTrue(result.loc[(result.id == "A1") & (result.metric == "r_direct_avg_NTC"), "estimate"].isna().all())
        self.assertTrue((result.loc[result.id == "A1", "full_dn_singular_replicates"] == 2).all())

    def test_missing_or_duplicate_metric_is_rejected(self):
        rows = self.simulations()
        with self.assertRaisesRegex(ValueError, "three primary metrics"):
            figure.collect_simulations(self.write(rows[1:]))
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            figure.collect_simulations(self.write(rows + [rows[0]]))

    def test_wrong_scenario_or_replicate_count_is_rejected(self):
        rows = self.simulations()
        rows[0]["scenario"] = "another_neutral_control"
        with self.assertRaisesRegex(ValueError, "ID/name mismatch"):
            figure.collect_simulations(self.write(rows))
        rows = self.simulations()
        rows[0]["n_replicates"] = 4
        with self.assertRaisesRegex(ValueError, "five replicates"):
            figure.collect_simulations(self.write(rows))

    def test_singularity_counts_must_match_between_metrics(self):
        rows = self.simulations()
        rows[0]["full_dn_singular_replicates"] = 1
        with self.assertRaisesRegex(ValueError, "fit property"):
            figure.collect_simulations(self.write(rows))


if __name__ == "__main__":
    unittest.main()
