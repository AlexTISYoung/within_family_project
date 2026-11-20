import importlib.util
import json
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("release_paths", ROOT / "config/paths.py")
paths = importlib.util.module_from_spec(spec)
spec.loader.exec_module(paths)


class ReleasePathTests(unittest.TestCase):
    def test_recursive_manifest_preserves_types_and_expands_spaces(self):
        value = {"cohort": {"path2file": "${WF_DATA_ROOT}/cohort/input.sumstats.gz", "n": 5}, "items": [True, None]}
        result = paths.expand_paths(value, {"WF_PROJECT_ROOT": "/tmp/project with spaces", "WF_DATA_ROOT": "${WF_PROJECT_ROOT}/inputs"})
        self.assertEqual(result["cohort"]["path2file"], "/tmp/project with spaces/inputs/cohort/input.sumstats.gz")
        self.assertEqual(result["cohort"]["n"], 5)
        self.assertEqual(result["items"], [True, None])

    def test_missing_and_cyclic_variables_fail(self):
        with self.assertRaisesRegex(ValueError, "MISSING_INPUT"):
            paths.expand_paths("${MISSING_INPUT}/file", {})
        with self.assertRaisesRegex(ValueError, "Cyclic"):
            paths.expand_paths("${ONE}", {"ONE": "${TWO}", "TWO": "${ONE}"})

    def test_manifest_reader_actually_resolves_placeholders(self):
        with tempfile.TemporaryDirectory() as directory:
            manifest = Path(directory) / "inputs.json"
            manifest.write_text(json.dumps({"x": {"path2file": "${WF_PROJECT_ROOT}/input"}}))
            self.assertEqual(paths.load_manifest(manifest)["x"]["path2file"], str(ROOT / "input"))

    def test_shell_defaults_and_overrides(self):
        script = 'source "$1"; printf "%s\\n%s" "$WF_DATA_ROOT" "$WF_RESULTS_ROOT"'
        result = subprocess.check_output(["bash", "-c", script, "bash", str(ROOT / "config/paths.sh")], env={"PATH": "/usr/bin:/bin", "WF_PROJECT_ROOT": "/tmp/a b", "WF_RESULTS_ROOT": "/tmp/custom"}, text=True)
        self.assertEqual(result, "/tmp/a b/data\n/tmp/custom")


if __name__ == "__main__":
    unittest.main()
