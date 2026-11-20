"""Guard the submitted workbook schemas against obsolete table numbering."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/plots"))
sys.path.insert(0, str(ROOT / "scripts/fpgs"))
import mcs_pgi_plot_policy as policy
import compile_mcs_v2_pgi_validation as compiler


def model_rows(include_excluded=False):
    rows = []
    for pgi, name, outcome, label, _ in (compiler.TABLE_VALIDATIONS if include_excluded else compiler.VALIDATIONS):
        for weight in ("direct", "population"):
            rows.append(dict(pgi_code=pgi, pgi_phenotype=name, validation_code=outcome,
                validation_phenotype=label, weight_type=weight,
                **{metric: (i + 1) / 100 for i, metric in enumerate(compiler.METRICS)}))
    return pd.DataFrame(rows)


def test_discovery_filter_reads_submitted_table4():
    selected, audit = policy.filter_pgi_results(model_rows(include_excluded=True), figure_kind="effects")
    assert audit["retained_pgi_count"] == 13
    assert audit["retained_comparison_count"] == 15
    assert len(selected) == 30
    assert {row["pgi_code"] for row in audit["excluded_below_threshold"]} == {"cannabis", "extraversion"}
    assert set(selected.loc[selected.pgi_code == "ea", "validation_code"]) == {"ea", "cognition", "cogverb"}


def test_table11_rebuild_does_not_reuse_submitted_estimates(tmp_path):
    long = model_rows()
    wide = compiler.build_wide_results(long)
    ratio_rows = long[["pgi_code", "validation_code", "weight_type"]].copy()
    ratio_rows["direct_population_ratio"] = 1.25
    ratio_rows["direct_population_ratio_se"] = .07
    ratio_path = tmp_path / "ratios.tsv"
    ratio_rows.to_csv(ratio_path, sep="\t", index=False)
    ratios = compiler.read_ratios(ratio_path)
    paired = pd.DataFrame([dict(pgi_code=pgi, validation_code=pgi,
        difference=.2, se_difference=.1, z=2.)
        for pgi in sorted(set(long.pgi_code) - {"cannabis", "extraversion"})])
    paired_path = tmp_path / "paired.tsv"
    paired.to_csv(paired_path, sep="\t", index=False)
    paired = compiler.read_paired(paired_path)
    before = compiler.DEFAULT_WORKBOOK.read_bytes()
    target = tmp_path / "tables.xlsx"
    compiler.write_workbook(compiler.DEFAULT_WORKBOOK, target, wide, ratios, paired)
    assert compiler.DEFAULT_WORKBOOK.read_bytes() == before
    actual = load_workbook(target, data_only=True)
    original = load_workbook(compiler.DEFAULT_WORKBOOK, data_only=True)
    assert actual.sheetnames == ["Supplementary Table 10", "Supplementary Table 11"]
    assert list(actual["Supplementary Table 10"].values) == list(original["Supplementary Table 10"].values)
    sheet = actual["Supplementary Table 11"]
    assert sheet["C2"].value == "δ" and sheet["X2"].value == "δ"
    for row in range(3, 22):
        if row in (6,16):
            assert all(sheet.cell(row,col).value is None for col in range(3,49))
            continue
        # Effects, covariance-aware ratio, and parental estimates occupy distinct slots.
        np.testing.assert_allclose([sheet.cell(row, c).value for c in (3, 7, 8, 9, 24, 28, 29, 30)],
                                   [.01, 1.25, .07, .05, .01, 1.25, .07, .05])
    assert sum(sheet.cell(row, 45).value is not None for row in range(3,22)) == 13
    assert sheet["AS6"].value is None  # Cannabis does not meet the effective-N threshold.
    assert sheet["AS8"].value is None  # Additional cognition validation is not a paired test.


def test_r_cross_trait_reader_matches_all_496_submitted_pairs(tmp_path):
    import shutil
    import subprocess
    import pytest
    rscript = shutil.which("Rscript")
    if rscript is None:
        pytest.skip("Rscript is unavailable")
    target = tmp_path / "cross_trait.tsv"
    code = '''args <- commandArgs(trailingOnly=TRUE)
source(file.path(args[1],"scripts/plots/submitted_tables.R"))
x <- submitted_cross_trait(args[2],args[1])
write.table(x,args[3],sep="\\t",quote=FALSE,row.names=FALSE)
'''
    script = tmp_path / "read_submitted.R"
    script.write_text(code)
    subprocess.run([rscript,str(script),str(ROOT),str(compiler.DEFAULT_WORKBOOK),str(target)],check=True)
    actual = pd.read_csv(target,sep="\t")
    workbook = load_workbook(compiler.DEFAULT_WORKBOOK,data_only=True)
    expected = [row for row in workbook["Supplementary Table 9"].iter_rows(min_row=3,values_only=True)
                if isinstance(row[6],(int,float))]
    assert len(actual) == len(expected) == 496
    np.testing.assert_allclose(actual[["direct_rg","direct_rg_se","pop_rg","pop_rg_se","p","p_adj"]],
        [[r[i] for i in (2,3,4,5,6,8)] for r in expected],rtol=1e-13,atol=1e-15)
    assert ((actual.pheno1=="aafb")|(actual.pheno2=="aafb")).sum()==31
    assert ((actual.pheno1=="bmi")|(actual.pheno2=="bmi")).sum()==31
