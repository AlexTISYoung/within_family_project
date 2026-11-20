"""Submitted PGI testing families and directional comparison regression tests."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
from openpyxl import load_workbook
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/fpgs"))
from compile_mcs_pgs_ratio_comparisons import ORDER, adjusted_pvalues, compile_comparisons
from summarize_manuscript_pgi import DEFAULT_WORKBOOK, summarize


def submitted_comparisons():
    tests, _ = summarize(DEFAULT_WORKBOOK)
    frame = tests.loc[tests.family == "paired_ratio"].copy()
    frame["validation_code"] = frame.pgi_code
    return frame.rename(columns={"estimate": "difference", "se": "se_difference"})


def test_submitted_text_counts_and_named_significant_traits():
    frame, summary = summarize(DEFAULT_WORKBOOK)
    assert len(frame) == 52
    assert all(family["n_tests"] == 13 for family in summary.values())
    assert summary["dge_prediction"]["bh_count"] == 11
    assert summary["dge_ntc"]["nominal_count"] == 5
    assert summary["dge_ntc"]["bh_significant"] == ["height"]
    assert set(summary["population_ntc"]["bh_significant"]) == {"height", "ea", "cognition", "hhincome", "health"}
    assert summary["paired_ratio"]["nominal_significant"] == ["ea"]
    assert summary["paired_ratio"]["bh_count"] == 0
    ea = frame.loc[(frame.family == "paired_ratio") & (frame.pgi_code == "ea")].iloc[0]
    assert ea.outcome == "Average of English and Math GCSE grade scores"
    assert .0056 < ea.p < .0058
    assert .073 < ea.q_bh < .075


def test_compiler_recomputes_signed_p_and_omits_historical_sensitivities():
    source = submitted_comparisons()
    source["p"] = 2 * norm.sf(abs(source.z))
    source["product_p"] = .01
    source["p_holm"] = .1
    source["largest_contrast_variance_fraction"] = .425
    actual = compile_comparisons(source)
    assert list(actual.pgi_code) == ORDER
    np.testing.assert_allclose(actual.p, norm.sf(actual.z))
    np.testing.assert_allclose(actual.q_bh, adjusted_pvalues(norm.sf(actual.z)))
    assert (actual.loc[actual.z < 0, "p"] > .5).all()
    assert not {"product_p", "p_holm", "largest_contrast_variance_fraction"} & set(actual)


def test_bh_preserves_full_family_and_original_order():
    p = np.array([.04, .001, .01] + [.9] * 10)
    actual = adjusted_pvalues(p)
    np.testing.assert_allclose(actual[:3], [.04 * 13 / 3, .013, .065])
    np.testing.assert_allclose(actual[3:], .9)
    with pytest.raises(ValueError):
        adjusted_pvalues([.1, np.nan])


def test_compiler_requires_all13_same_trait_comparisons_and_valid_variance():
    source = submitted_comparisons()
    with pytest.raises(ValueError, match="13"):
        compile_comparisons(source.iloc[:-1])
    wrong_outcome = source.copy()
    wrong_outcome.loc[wrong_outcome.pgi_code == "ea", "validation_code"] = "cognition"
    with pytest.raises(ValueError, match="same-trait"):
        compile_comparisons(wrong_outcome)
    source.loc[source.index[0], "se_difference"] = 0
    with pytest.raises(ValueError, match="positive"):
        compile_comparisons(source)


def test_summary_rejects_filled_excluded_rows_and_wrong_signed_p(tmp_path):
    book = load_workbook(DEFAULT_WORKBOOK)
    sheet = book["Supplementary Table 11"]
    sheet["C6"] = .1
    invalid = tmp_path / "invalid.xlsx"
    book.save(invalid)
    with pytest.raises(ValueError, match="blank"):
        summarize(invalid)
    sheet["C6"] = None
    sheet["AV14"] = 2 * sheet["AV14"].value
    book.save(invalid)
    book.close()
    with pytest.raises(AssertionError, match="signed statistic"):
        summarize(invalid)
