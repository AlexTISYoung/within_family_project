"""Exercise real R munging with invented native-schema meta-analysis inputs."""
import csv
import gzip
import os
from pathlib import Path
import shutil
import subprocess

import pytest
from openpyxl import Workbook

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts/genomic_sem/single_trait_genomic_sem_local.R"
RSCRIPT = shutil.which("Rscript")


@pytest.fixture(scope="module", autouse=True)
def r_packages():
    if not RSCRIPT:
        pytest.skip("Rscript is unavailable")
    check = subprocess.run([RSCRIPT, "-e",
        'p<-c("GenomicSEM","data.table","dplyr","stringr","readxl");'
        'quit(status=if(all(vapply(p,requireNamespace,logical(1),quietly=TRUE))) 0 else 1)'],
        capture_output=True, text=True)
    if check.returncode:
        pytest.skip("Required GenomicSEM munging packages are unavailable")


@pytest.fixture
def inputs(tmp_path):
    reference = tmp_path / "reference inputs"
    hm3 = reference / "PH3_Reference/w_hm3.snplist"
    hm3.parent.mkdir(parents=True)
    hm3.write_text("SNP\tA1\tA2\n" + "\n".join(
        "rs" + str(i) + "\tA\tC" for i in range(1, 14) if i != 10) + "\n")
    meta = tmp_path / "explicit meta inputs"
    meta.mkdir()
    workbook = tmp_path / "submitted.xlsx"
    book = Workbook()
    sheet = book.active
    sheet.title = "Supplementary Table 4"
    sheet.append([None, None, "Median effective N", None])
    sheet.append(["Phenotype", "# cohorts", "Direct", "Population"])
    sheet.append(["Height", 3, 10000, 20000])
    book.save(workbook)
    # A hidden historical override must never supersede the explicitly selected
    # source or rescue a missing meta-analysis input.
    hidden = reference / "meta_v2_overrides/height_meta_v2.sumstats.gz"
    hidden.parent.mkdir()
    hidden.write_text("INVALID HIDDEN OVERRIDE\n")
    output = tmp_path / "munged output"
    environment = dict(os.environ, GENOMIC_SEM_META_V2_DIR=str(meta),
        GENOMIC_SEM_REF_DIR=str(reference), GENOMIC_SEM_OUT_DIR=str(output),
        SHEET3_V2_XLSX=str(workbook), META_RESULTS_XLSX=str(tmp_path / "absent.xlsx"))
    return dict(meta=meta, reference=reference, workbook=workbook, output=output, env=environment)


def write_meta(path, missing_p=False):
    columns = ["SNP", "freq", "A1", "A2", "direct_N", "direct_Z", "direct_P",
               "population_N", "population_Z", "population_P"]
    records = []
    for i in range(1, 14):
        records.append(dict(zip(columns, ["rs" + str(i), .2, "A", "C", 9000, 2, .0455002638963584,
                                        18000, -3, .00269979606326019])))
    records[1]["population_N"] = 15999
    records[2]["direct_N"] = 7999
    records[3]["freq"] = .05
    records[4]["freq"] = .96
    for effect in ("direct", "population"):
        records[5][effect + "_P"] = "NA"
        records[6][effect + "_P"] = 0
        records[7][effect + "_N"] = "Inf"
        records[11][effect + "_Z"] = "Inf"
        records[12][effect + "_P"] = 1.1
    records[8]["A2"] = "D"
    # rs10 deliberately is not in HM3. rs11 exercises the inclusive N threshold.
    records[10]["direct_N"] = 8000
    records[10]["population_N"] = 16000
    records.append(dict(records[0], direct_Z=-4))
    if missing_p:
        columns.remove("direct_P")
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)


def run(inputs, *flags):
    return subprocess.run([RSCRIPT, str(SCRIPT), "--phenotypes=height", "--v2-filters", *flags],
                          cwd=ROOT, env=inputs["env"], capture_output=True, text=True, timeout=90)


def read_gzip_table(path):
    with gzip.open(path, "rt") as handle:
        header = handle.readline().split()
        return [dict(zip(header, line.split())) for line in handle if line.strip()]


@pytest.mark.parametrize("layout", ["flat", "nested"])
def test_munge_only_filters_both_effects_without_reference_or_ld(inputs, layout):
    path = inputs["meta"] / ("height_meta_v2.sumstats.gz" if layout == "flat" else "height/meta_v2.sumstats.gz")
    write_meta(path)
    process = run(inputs, "--munge-only")
    assert process.returncode == 0, process.stdout + process.stderr
    folder = inputs["output"] / "height"
    direct = {row["SNP"]: row for row in read_gzip_table(folder / "direct.sumstats.gz")}
    population = {row["SNP"]: row for row in read_gzip_table(folder / "population.sumstats.gz")}
    assert set(direct) == {"rs1", "rs2", "rs11"}
    assert set(population) == {"rs1", "rs3", "rs11"}
    assert float(direct["rs11"]["N"]) == 8000
    assert float(population["rs11"]["N"]) == 16000
    assert float(direct["rs1"]["Z"]) > 0
    assert float(population["rs1"]["Z"]) < 0
    with (folder / "ldsc_v2_filter_stats.tsv").open() as handle:
        audit = list(csv.DictReader(handle, delimiter="\t"))
    assert [(row["effect"], row["input_rows"], row["output_rows"], row["duplicated_snps_removed"])
            for row in audit] == [("direct", "14", "3", "1"), ("population", "14", "3", "1")]
    assert not list(inputs["output"].rglob("*.RData"))
    assert not list(inputs["output"].rglob("h2*"))
    assert not (inputs["reference"] / "ld_ref_panel").exists()
    assert "no LDSC fits or h2 result compilation" in process.stderr


def test_file_checks_obey_mode_and_do_not_create_outputs(inputs):
    write_meta(inputs["meta"] / "height_meta_v2.sumstats.gz")
    munging = run(inputs, "--munge-only", "--check-files")
    assert munging.returncode == 0, munging.stdout + munging.stderr
    assert not inputs["output"].exists()
    normal = run(inputs, "--check-files")
    assert normal.returncode == 2
    assert "height_reference" in normal.stderr and "ldsc_reference_dir" in normal.stderr
    pair = run(inputs, "--without-reference", "--check-files")
    assert pair.returncode == 2
    assert "height_reference" not in pair.stderr and "ldsc_reference_dir" in pair.stderr
    (inputs["reference"] / "ld_ref_panel/eur_w_ld_chr").mkdir(parents=True)
    pair = run(inputs, "--without-reference", "--check-files")
    assert pair.returncode == 0, pair.stdout + pair.stderr
    assert not inputs["output"].exists()


@pytest.mark.parametrize("missing", ["hm3", "workbook"])
def test_munge_only_still_requires_hm3_and_submitted_thresholds(inputs, missing):
    write_meta(inputs["meta"] / "height_meta_v2.sumstats.gz")
    path = (inputs["reference"] / "PH3_Reference/w_hm3.snplist" if missing == "hm3" else inputs["workbook"])
    path.unlink()
    process = run(inputs, "--munge-only", "--check-files")
    assert process.returncode == 2
    assert ("hm3_snplist" if missing == "hm3" else "sheet3_v2") in process.stderr


def test_missing_explicit_meta_does_not_fall_back_to_override(inputs):
    process = run(inputs, "--munge-only", "--check-files")
    assert process.returncode == 2
    assert "height_meta_v2" in process.stderr
    assert not inputs["output"].exists()


def test_flat_and_nested_inputs_are_rejected_as_ambiguous(inputs):
    write_meta(inputs["meta"] / "height_meta_v2.sumstats.gz")
    write_meta(inputs["meta"] / "height/meta_v2.sumstats.gz")
    process = run(inputs, "--munge-only", "--check-files")
    assert process.returncode != 0
    assert "Ambiguous meta_v2 inputs for height" in process.stderr
    assert not inputs["output"].exists()


def test_native_p_columns_are_required_without_schema_guessing(inputs):
    write_meta(inputs["meta"] / "height_meta_v2.sumstats.gz", missing_p=True)
    process = run(inputs, "--munge-only")
    assert process.returncode != 0
    assert "Missing native meta_v2 column(s)" in process.stderr
    assert "direct_P" in process.stderr
    assert not list(inputs["output"].rglob("direct.sumstats.gz"))


def test_without_reference_has_a_separate_default_output(inputs):
    write_meta(inputs["meta"] / "height_meta_v2.sumstats.gz")
    (inputs["reference"] / "ld_ref_panel/eur_w_ld_chr").mkdir(parents=True)
    inputs["env"].pop("GENOMIC_SEM_OUT_DIR")
    process = run(inputs, "--without-reference", "--check-files")
    assert process.returncode == 0, process.stdout + process.stderr
    assert "single_trait_v2_filters_without_reference" in process.stderr
