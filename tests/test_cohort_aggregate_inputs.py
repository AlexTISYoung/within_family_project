"""Check the curated cohort aggregates against the submitted table membership."""

import csv
import importlib.util
import math
import sys
from pathlib import Path

import pytest
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]
ANALYSIS = ROOT / "scripts" / "analysis"
sys.path.insert(0, str(ANALYSIS))
SPEC = importlib.util.spec_from_file_location(
    "cohort_table_builder", ANALYSIS / "build_supplementary_tables_1_2_v2_workbook.py"
)
builder = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(builder)
INPUTS = ROOT / "results" / "manuscript" / "cohort_aggregates"
SUBMITTED = ROOT / "results" / "submitted" / "Tan_supplementary_tables_revision_Nov_20_2026.xlsx"


def read_rows(filename):
    with (INPUTS / filename).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def table_inputs():
    return (read_rows("table2_cohort_statistics.tsv"),
            read_rows("table2_reference_correlations.tsv"))


def test_submitted_tables_reconstruct_from_included_aggregates():
    stats, correlations = table_inputs()
    builder.validate_inputs(stats, correlations)
    assert len(stats) == len(correlations) == 204
    assert not {row["input_key"].lower() for row in stats} & {"hunt", "moba"}
    for row in stats + correlations:
        assert row["source_file"] == f"aggregate:{row['phenotype']}:{row['input_key']}"
    expected = load_workbook(SUBMITTED, data_only=True)
    actual = load_workbook(SUBMITTED, data_only=True)
    builder.build_table1(actual["Supplementary Table 1"], stats)
    builder.build_table2(actual["Supplementary Table 2"], stats,
                         {builder.key(row): row for row in correlations})
    for name in ("Supplementary Table 1", "Supplementary Table 2"):
        before, after = expected[name], actual[name]
        assert (after.max_row, after.max_column) == (before.max_row, before.max_column)
        for row in before:
            for cell in row:
                want, got = cell.value, after[cell.coordinate].value
                if isinstance(want, (int, float)):
                    assert isinstance(got, (int, float)), (name, cell.coordinate)
                    assert math.isclose(want, got, rel_tol=1e-13, abs_tol=1e-13), (name, cell.coordinate)
                else:
                    assert got == want, (name, cell.coordinate)


def test_table_builder_rejects_duplicate_reference_keys():
    stats, correlations = table_inputs()
    with pytest.raises(ValueError, match="Duplicate"):
        builder.validate_inputs(stats, correlations + [dict(correlations[0])])


def test_table_builder_rejects_incomplete_aggregates():
    stats, correlations = table_inputs()
    with pytest.raises(ValueError, match="Expected 204"):
        builder.validate_inputs(stats[:-1], correlations[:-1])


def test_figure7_contains_only_the_seven_submitted_cohorts():
    rows = read_rows("ea_h2_forest.tsv")
    assert len(rows) == 7
    assert {row["cohort"] for row in rows} == {"eb", "ft", "gs", "ll", "qimr", "str", "ukb"}
    assert set(rows[0]) == {"phenotype", "cohort", "direct_h2", "direct_h2_se",
                            "population_h2", "population_h2_se", "source"}
    for row in rows:
        assert row["phenotype"] == "ea"
        assert row["source"] == f"aggregate:ea:{row['cohort']}"
        for effect in ("direct", "population"):
            assert math.isfinite(float(row[f"{effect}_h2"]))
            assert 0 < float(row[f"{effect}_h2_se"]) < .25
    assert any(float(row["direct_h2"]) < 0 for row in rows)
