"""Check manuscript scope, external command contracts and safe preflight failures."""
import importlib.util
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("manuscript_pgi", ROOT / "workflows/pgi.py")
pgi = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pgi)


class PgiWorkflowTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)
        self.raw = json.loads((ROOT / "config/pgi.example.json").read_text())
        self.raw["output_root"] = "run"
        self.raw["ld_reference"] = "reference"
        self.raw["tools"] = {"analysis_python": [sys.executable], "prscs": [sys.executable, "PRSCS.py"],
                             "snipar_python": [sys.executable]}
        self.raw["sumstats"] = {trait: f"input/{trait}.sumstats" for trait in pgi.TRAITS}
        self.raw["genotypes"]["bed_prefix"] = "genotypes/chr@"
        self.raw["genotypes"]["imputed_parent_prefix"] = "parents/chr@"
        self.config_file = self.base / "config.json"
        self.save()

    def tearDown(self):
        self.tmp.cleanup()

    def save(self):
        self.config_file.write_text(json.dumps(self.raw))

    def config(self):
        return pgi.load_config(self.config_file)

    def test_full_scope_and_prscs_contract(self):
        plan = pgi.make_plan(self.config())
        weights = [x for x in plan["steps"] if "/prscs_chr" in x["label"]]
        self.assertEqual(len(weights), 13 * 2 * 22)
        self.assertNotIn("cannabis", plan["traits"])
        self.assertNotIn("extraversion", plan["traits"])
        for effect in pgi.EFFECTS:
            selected = [x for x in weights if x["label"].startswith(f"height/{effect}/")]
            self.assertEqual(len(selected), 22)
            self.assertEqual([next(a for a in x["argv"] if a.startswith("--chrom=")) for x in selected],
                             [f"--chrom={i}" for i in range(1, 23)])
            for step in selected:
                self.assertIn("--seed=1", step["argv"])
                self.assertFalse(any(a.startswith("--phi=") for a in step["argv"]))
                self.assertTrue(step["median_n_file"].endswith(f"{effect}_median_n.txt"))

    def test_scoring_uses_parents_and_same_weight_contract_without_regression(self):
        plan = pgi.make_plan(self.config(), "scores", ["ea"])
        self.assertEqual(len(plan["steps"]), 2)
        for step in plan["steps"]:
            argv = step["argv"]
            self.assertIn("--imp", argv)
            self.assertIn("--scale_pgs", argv)
            self.assertNotIn("--phenofile", argv)
            self.assertNotIn("--no_am_adj", argv)
            self.assertEqual(argv[argv.index("--SNP") + 1], "sid")
            self.assertEqual(argv[argv.index("--beta_col") + 1], "ldpred_beta")
            self.assertEqual(argv[argv.index("--chr_range") + 1], "1-22")

    def test_excluded_trait_and_wrong_discovery_sample_are_rejected(self):
        with self.assertRaises(ValueError):
            pgi.make_plan(self.config(), traits=["cannabis"])
        self.raw["discovery_sample"] = "eur_meta_including_mcs"
        self.save()
        with self.assertRaises(ValueError):
            self.config()

    def test_dry_run_has_no_output_side_effects(self):
        result = subprocess.run([sys.executable, str(ROOT / "workflows/pgi.py"), "--config",
                                 str(self.config_file), "--traits", "height", "--dry-run"],
                                text=True, capture_output=True, check=True)
        plan = json.loads(result.stdout)
        self.assertEqual(plan["traits"], ["height"])
        self.assertFalse((self.base / "run").exists())

    def test_missing_inputs_fail_before_outputs_are_created(self):
        config = self.config()
        with self.assertRaisesRegex(ValueError, "Missing PRS-CS"):
            pgi.execute(config, pgi.make_plan(config, "weights", ["height"]))
        self.assertFalse((self.base / "run").exists())

    def weights_input(self, direct_suffix, population_suffix):
        reference = self.base / "reference"
        reference.mkdir(exist_ok=True)
        for filename in [f"ldblk_ukbb_chr{chrom}.hdf5" for chrom in range(1, 23)] + ["snpinfo_ukbb_hm3"]:
            (reference / filename).write_text("synthetic preflight placeholder\n")
        (self.base / "PRSCS.py").write_text("# synthetic executable placeholder\n")
        source = self.base / "input/height/meta_v2_nomcs.sumstats.gz"
        source.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(source, "wt") as handle:
            handle.write(f"SNP A1 A2 chromosome pos direct_Beta direct_{direct_suffix} direct_N "
                         f"population_Beta population_{population_suffix} population_N\n")
        self.raw["sumstats"]["height"] = str(source)
        self.save()
        return self.config()

    def test_preflight_accepts_native_and_historical_p_columns(self):
        for direct, population in (("P", "P"), ("pval", "pval"), ("P", "pval")):
            with self.subTest(direct=direct, population=population):
                config = self.weights_input(direct, population)
                result = pgi.validate_inputs(config, pgi.make_plan(config, "weights", ["height"]))
                self.assertEqual(result["validated_input_count"], 24)
                self.assertFalse((self.base / "run").exists())

    def test_preflight_requires_p_column_for_each_effect(self):
        for direct, population, missing in (("unsupported", "P", "direct"),
                                            ("P", "unsupported", "population")):
            with self.subTest(missing=missing):
                config = self.weights_input(direct, population)
                with self.assertRaisesRegex(ValueError, f"{missing}_P or {missing}_pval"):
                    pgi.execute(config, pgi.make_plan(config, "weights", ["height"]))
                self.assertFalse((self.base / "run").exists())

    def test_effective_n_is_read_from_the_generated_file(self):
        path = self.base / "direct_median_n.txt"
        path.write_text("12345")
        step = {"argv": ["PRSCS.py", pgi.MEDIAN_TOKEN], "median_n_file": str(path)}
        self.assertEqual(pgi.resolved_argv(step)[1], "--n_gwas=12345")
        path.write_text("0")
        with self.assertRaises(ValueError):
            pgi.resolved_argv(step)
        path.write_text("nan")
        with self.assertRaises(ValueError):
            pgi.resolved_argv(step)

    def test_concatenation_is_ordered_and_rejects_wrong_chromosome(self):
        files = []
        for chrom in range(1, 23):
            path = self.base / f"chr{chrom}.txt"
            path.write_text(f"{chrom} rs{chrom} {chrom * 10} A G 0.1\n")
            files.append(str(path))
        output = self.base / "weights.txt"
        pgi.concatenate_weights(files, output)
        rows = output.read_text().splitlines()
        self.assertEqual([int(x.split()[0]) for x in rows], list(range(1, 23)))
        output.unlink()
        Path(files[3]).write_text("5 rs4 40 A G 0.1\n")
        with self.assertRaisesRegex(ValueError, "chromosome 4"):
            pgi.concatenate_weights(files, output)
        self.assertFalse(output.exists())

    def test_exactly_twenty_two_nonempty_chromosome_files_required(self):
        with self.assertRaisesRegex(ValueError, "Exactly 22"):
            pgi.concatenate_weights([], self.base / "weights.txt")


if __name__ == "__main__":
    unittest.main()
