import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class PairedRunnerPathTests(unittest.TestCase):
    def test_clean_checkout_plan_uses_bundled_comparator_and_configured_inputs(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory).resolve()
            out = base / "output"
            scores = base / "scores with spaces"
            phen = base / "participant inputs"
            command = [sys.executable, str(ROOT / "scripts/fpgs/run_mcs_paired_ratio_comparisons.py"),
                       "--dry-run", "--scores-root", str(scores), "--phenotype-root", str(phen),
                       "--output", str(out)]
            result = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            plan = json.loads(result.stdout)
            self.assertEqual(len(plan), 12)
            self.assertFalse(out.exists())
            for step in plan:
                argv = step["command"]
                self.assertEqual(argv[1], str(ROOT / "scripts/fpgs/compare_mcs_pgs_ratios.py"))
                self.assertEqual(argv[argv.index("--direct-pgs") + 1], str(scores / "direct" / (step["trait"] + ".pgs.txt")))
                self.assertEqual(argv[argv.index("--phenofile") + 1], str(phen / "phen/phenotypes.txt"))
                self.assertNotIn(step["trait"], {"cannabis", "extraversion"})


if __name__ == "__main__":
    unittest.main()
