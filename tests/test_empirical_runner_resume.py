"""Exercise resume safety without using or storing real GWAS input data."""
import gzip
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / "scripts/analysis/run_snipar_coherent_empirical.py"
spec = importlib.util.spec_from_file_location("empirical_runner", RUNNER)
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)

FAKE_FIT = '''from pathlib import Path
import json, sys
counter = Path(__file__).with_name("calls.txt")
counter.write_text(str(int(counter.read_text()) + 1 if counter.exists() else 1))
prefix = sys.argv[2]
Path(prefix + "_diagnostics.json").write_text(json.dumps(dict(n_snps=22, boundary=False, jackknife_boundary_count=0, undefined_se_metrics=[])))
for suffix in ["_corrs.txt", "_covariance.tsv", "_delete.txt"]:
    Path(prefix + suffix).write_text("synthetic fit output\\n")
'''


class EmpiricalResumeTests(unittest.TestCase):
    def test_accepts_canonical_registry_and_rejects_duplicate_or_unknown_traits(self):
        codes = runner.load_trait_codes(ROOT / 'config/traits.json')
        self.assertEqual(len(codes), 32)
        self.assertIn('height', codes)
        self.assertIn('ea', codes)
        self.assertNotIn('cannabis', codes)
        self.assertNotIn('extraversion', codes)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'traits.json'
            path.write_text(json.dumps({'phenotypes': ['height', 'bmi']}))
            self.assertEqual(runner.load_trait_codes(path), ['height', 'bmi'])
            path.write_text(json.dumps({'phenotypes': ['height', 'height']}))
            with self.assertRaisesRegex(ValueError, 'duplicate'):
                runner.load_trait_codes(path)
            path.write_text(json.dumps({'phenotypes': [{'code': 'unsubmitted_trait'}]}))
            with self.assertRaisesRegex(ValueError, 'outside'):
                runner.load_trait_codes(path)
            path.write_text(json.dumps({'phenotypes': ['height', 'cannabis']}))
            with self.assertRaisesRegex(ValueError, 'No submitted covariance'):
                runner.load_trait_codes(path)
            path.write_text(json.dumps({'phenotypes': [{'code': 'extraversion'}]}))
            with self.assertRaisesRegex(ValueError, 'No submitted covariance'):
                runner.load_trait_codes(path)

    def test_external_inputs_missing_manifest_and_stale_resume(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            meta = base / "external inputs" / "height"
            meta.mkdir(parents=True)
            source = meta / "meta_v2_old_finn_ukb.sumstats.gz"
            with gzip.open(source, "wt") as handle:
                handle.write("synthetic input one")
            ld = base / "reference"
            ld.mkdir()
            for chromosome in range(1, 23):
                with gzip.open(ld / f"{chromosome}.l2.ldscore.gz", "wt") as handle:
                    handle.write(f"SNP L2\nrsSynthetic{chromosome} 1\n")
            code = base / "code"
            code.mkdir()
            (code / "correlate.py").write_text(FAKE_FIT)
            traits = base / "traits.json"
            traits.write_text(json.dumps({"phenotypes": ["height"]}))
            out = base / "output"
            command = [sys.executable, str(RUNNER), "--project-root", str(base),
                       "--meta-root", str(meta.parent), "--ld-dir", str(ld),
                       "--code", str(code), "--traits", str(traits),
                       "--output", str(out), "--workers", "1"]

            def execute(extra=()):
                result = subprocess.run(command + list(extra), text=True, capture_output=True)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                return json.loads((out / "phenotypes/height/run_status.json").read_text())

            first = execute()
            self.assertEqual(first["provenance_status"], "missing_manifest")
            self.assertIsNone(first["cohort_manifest_sha256"])
            second = execute(["--resume"])
            self.assertEqual((code / "calls.txt").read_text(), "1")
            self.assertEqual(second["reproduction_signature"], first["reproduction_signature"])
            with gzip.open(source, "wt") as handle:
                handle.write("synthetic input two")
            execute(["--resume"])
            self.assertEqual((code / "calls.txt").read_text(), "2")
            execute(["--resume", "--max-iter", "101"])
            self.assertEqual((code / "calls.txt").read_text(), "3")
            (out / "phenotypes/height/meta_v2_old_finn_ukb_corrs.txt").write_text("changed")
            execute(["--resume", "--max-iter", "101"])
            self.assertEqual((code / "calls.txt").read_text(), "4")
            manifests = base / "manifests"
            manifests.mkdir()
            manifest = manifests / "height_inputfiles_v2.json"
            manifest.write_text('{"synthetic_cohort": {"source": "external"}}')
            record = execute(["--resume", "--cohort-manifest-dir", str(manifests)])
            self.assertEqual(record["provenance_status"], "available")
            self.assertEqual(record["cohort_manifest_sha256"], runner.digest(manifest))

    def test_signature_includes_code_ld_manifest_and_arguments(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "input"
            source.write_text("synthetic")
            manifest = Path(directory) / "manifest.json"
            manifest.write_text("{}")
            base = [source, manifest, ["run", "--mode", "full"], {"code": "v1"}, {"ld": "v1"}, "canonical-v1"]
            original = runner.reproduction_inputs(*base)[1]
            for index, replacement in [(2, ["run", "--mode", "average"]), (3, {"code": "v2"}), (4, {"ld": "v2"}), (5, "canonical-v2")]:
                changed = list(base)
                changed[index] = replacement
                self.assertNotEqual(original, runner.reproduction_inputs(*changed)[1])
            manifest.write_text('{"changed": true}')
            self.assertNotEqual(original, runner.reproduction_inputs(*base)[1])


if __name__ == "__main__":
    unittest.main()
