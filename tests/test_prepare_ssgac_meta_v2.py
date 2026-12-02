"""The portal-name adapter must not transform statistics or install partial batches."""
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("prepare_ssgac_meta_v2", ROOT / "scripts/analysis/prepare_ssgac_meta_v2.py")
adapter = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(adapter)
HEADER = "SNP freq A1 A2 direct_N direct_Z direct_P population_N population_Z population_P"
ROW = "rs1 .25 A G 100 2 .0455 200 3 .0027\n"


def download(directory, code, header=HEADER):
    directory.mkdir(parents=True, exist_ok=True)
    name = adapter.load_mapping()["phenotypes"][code]["portal_filename"]
    target = directory / name
    with gzip.open(target, "wt") as handle:
        handle.write(header + "\n" + ROW)
    return target


def test_complete_mapping_and_default_batch_preserve_inputs(tmp_path):
    mapping = adapter.load_mapping()
    expected_aliases = {"ea":"educational_attainment", "nchildren":"number_of_children",
                        "aafb":"age_at_first_birth_women", "nonhdl":"non_hdl_cholesterol",
                        "fev":"fev1", "nearsight":"myopia", "swb":"subjective_wellbeing",
                        "copd":"chronic_obstructive_pulmonary_disease"}
    for code, suffix in expected_aliases.items():
        assert mapping["phenotypes"][code]["portal_filename"] == "tan_2024_" + suffix + ".gz"
    sources = {code:download(tmp_path / "downloads", code) for code in mapping["phenotypes"]}
    before = {code:hashlib.sha256(path.read_bytes()).hexdigest() for code,path in sources.items()}
    output = tmp_path / "analysis"
    receipt = adapter.prepare(tmp_path / "downloads", output)
    assert len(receipt["files"]) == 34
    assert receipt["release"] == "December 2026"
    assert receipt["portal_url"] == "https://thessgac.com/papers/18"
    for entry in receipt["files"]:
        code = entry["phenotype"]
        target = output / (code + "_meta_v2.sumstats.gz")
        assert target.is_symlink() and target.resolve() == sources[code]
        assert entry["sha256"] == before[code] == hashlib.sha256(sources[code].read_bytes()).hexdigest()
        assert entry["header"] == HEADER.split()
    saved = (output / "ssgac_meta_v2_receipt.json").read_text()
    assert str(tmp_path) not in saved
    assert json.loads(saved) == receipt


@pytest.mark.parametrize("fault", ["missing", "header", "truncated", "crc"])
def test_bad_later_input_leaves_no_partial_output(tmp_path, fault):
    source = tmp_path / "downloads"
    download(source, "height")
    if fault != "missing":
        path = download(source, "ea", HEADER.replace("direct_P", "direct_pval") if fault == "header" else HEADER)
        if fault == "truncated":
            path.write_bytes(path.read_bytes()[:-4])
        elif fault == "crc":
            content = bytearray(path.read_bytes())
            content[-8] ^= 1
            path.write_bytes(content)
    output = tmp_path / "new_parent/analysis"
    with pytest.raises((FileNotFoundError, ValueError)):
        adapter.prepare(source, output, ["height", "ea"])
    assert not output.parent.exists()


def test_existing_results_are_preserved_and_check_only_never_writes(tmp_path):
    source = tmp_path / "downloads"
    download(source, "fev")
    output = tmp_path / "analysis"
    output.mkdir()
    sentinel = output / "previous.txt"
    sentinel.write_text("keep")
    with pytest.raises(ValueError, match="refusing to mix"):
        adapter.prepare(source, output, ["fev"])
    receipt = adapter.prepare(source, output, ["fev"], check_only=True)
    assert len(receipt["files"]) == 1
    assert list(output.iterdir()) == [sentinel] and sentinel.read_text() == "keep"


def test_link_failure_rolls_back_staging(tmp_path, monkeypatch):
    source = tmp_path / "downloads"
    download(source, "height")
    download(source, "ea")
    output = tmp_path / "analysis"
    original = Path.symlink_to

    def fail_second(path, target, **kwargs):
        if path.name == "ea_meta_v2.sumstats.gz":
            raise OSError("simulated filesystem failure")
        return original(path, target, **kwargs)

    monkeypatch.setattr(Path, "symlink_to", fail_second)
    with pytest.raises(OSError, match="simulated"):
        adapter.prepare(source, output, ["height", "ea"])
    assert not output.exists()
    assert not list(tmp_path.glob(".analysis-*"))


def test_cli_uses_canonical_subset_names(tmp_path):
    source = tmp_path / "downloads"
    for code in ("ea", "fev", "nchildren"):
        download(source, code)
    output = tmp_path / "analysis"
    subprocess.run([sys.executable, str(ROOT / "scripts/analysis/prepare_ssgac_meta_v2.py"),
                    "--source-dir", str(source), "--output-dir", str(output),
                    "--phenotypes", "ea", "fev", "nchildren"], check=True)
    assert sorted(path.name for path in output.glob("*.gz")) == [
        "ea_meta_v2.sumstats.gz", "fev_meta_v2.sumstats.gz", "nchildren_meta_v2.sumstats.gz"]
