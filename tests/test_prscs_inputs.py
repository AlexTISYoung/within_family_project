"""Exercise both leave-MCS-out schemas and preserve historical PRS-CS outputs."""
import gzip
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def load_helper(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts/prscs" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


formatter = load_helper("format_gwas")
median = load_helper("get_median_n")


class PrscsInputTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def source(self, suffix="P", compressed=True):
        header = (f"SNP A1 A2 chromosome pos direct_Beta direct_{suffix} direct_N "
                  f"population_Beta population_{suffix} population_N unused\n")
        rows = (
            "synthetic1 A G 1 10 0.1 0.01 100 0.3 0.001 200 ignore\n"
            "synthetic2 C T 2 20 -0.2 0 NA 0.4 1e-20 300 ignore\n"
            "synthetic1 G A 3 30 0.9 0.9 101 0.8 0.8 900 ignore\n"
            "synthetic3 T A 4 40 NA NA 900 -0.5 0.3 401 ignore\n"
        )
        path = self.base / ("meta_v2_nomcs.sumstats.gz" if compressed else "historical.sumstats")
        opener = gzip.open if compressed else open
        with opener(path, "wt") as handle:
            handle.write(header + rows)
        return path

    def test_both_schemas_match_historical_outputs_for_each_effect(self):
        for suffix, compressed in (("P", True), ("pval", False)):
            source = self.source(suffix, compressed)
            complete = pd.read_csv(source, sep=r"\s+")
            for effect in ("direct", "population"):
                with self.subTest(suffix=suffix, effect=effect):
                    output, bim = self.base / "summary.txt", self.base / "validation.bim"
                    subprocess.run([sys.executable, str(ROOT / "scripts/prscs/format_gwas.py"),
                                    str(source), "--effecttype", effect, "--outpath", str(output),
                                    "--bimout", str(bim)], check=True, capture_output=True, text=True)
                    expected = complete[["SNP", "A1", "A2", f"{effect}_Beta", f"{effect}_{suffix}"]].rename(
                        columns={f"{effect}_Beta": "BETA", f"{effect}_{suffix}": "P"})
                    expected = expected.drop_duplicates(subset="SNP").reset_index(drop=True)
                    self.assertEqual(output.read_text(), expected.to_csv(sep=" ", index=False))
                    expected_bim = complete[["chromosome", "SNP", "pos", "A1", "A2"]].copy()
                    expected_bim["position"] = 0
                    expected_bim = expected_bim[["chromosome", "SNP", "position", "pos", "A1", "A2"]]
                    self.assertEqual(bim.read_text(), expected_bim.to_csv(sep=" ", index=False, header=False))
                    subprocess.run([sys.executable, str(ROOT / "scripts/prscs/get_median_n.py"),
                                    "--sumstats", str(source), "--effect", effect, "--pheno", "height",
                                    "--outpath", str(self.base)], check=True, capture_output=True, text=True)
                    self.assertEqual((self.base / f"{effect}_median_n.txt").read_text(),
                                     str(int(complete[f"{effect}_N"].median())))

    def test_only_required_columns_are_loaded(self):
        source = self.source()
        with patch.object(formatter.pd, "read_csv", wraps=pd.read_csv) as reader:
            formatter.format_gwas(source, "direct", self.base / "summary.txt", self.base / "validation.bim")
        self.assertEqual(len(reader.call_args_list), 2)
        self.assertEqual(reader.call_args_list[0].kwargs["nrows"], 0)
        self.assertEqual(set(reader.call_args_list[1].kwargs["usecols"]),
                         {"SNP", "A1", "A2", "direct_Beta", "direct_P", "chromosome", "pos"})
        with patch.object(median.pd, "read_csv", wraps=pd.read_csv) as reader:
            self.assertEqual(median.get_median_n(source, "direct"), 101)
        self.assertEqual(reader.call_args.kwargs["usecols"], ["direct_N"])

    def test_native_p_takes_precedence_when_both_names_exist(self):
        source = self.source(compressed=False)
        data = pd.read_csv(source, sep=r"\s+")
        data["direct_pval"] = 0.99
        data.to_csv(source, sep=" ", index=False, na_rep="NA")
        output = self.base / "summary.txt"
        formatter.format_gwas(source, "direct", output, self.base / "validation.bim")
        self.assertEqual(pd.read_csv(output, sep=r"\s+").loc[0, "P"], 0.01)

    def test_missing_p_column_fails_before_creating_outputs(self):
        source = self.source(suffix="unsupported", compressed=False)
        output, bim = self.base / "summary.txt", self.base / "validation.bim"
        with self.assertRaisesRegex(ValueError, "direct_P or direct_pval"):
            formatter.format_gwas(source, "direct", output, bim)
        self.assertFalse(output.exists())
        self.assertFalse(bim.exists())


if __name__ == "__main__":
    unittest.main()
