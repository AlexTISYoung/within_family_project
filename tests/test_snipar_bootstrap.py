import importlib.util
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("snipar_bootstrap", ROOT / "scripts/release/bootstrap_snipar.py")
bootstrap = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bootstrap)
PIN = "1" * 40


class BootstrapTests(unittest.TestCase):
    def fixture(self, root, existing=True):
        (root / "environments").mkdir()
        (root / "environments/dependencies.json").write_text(json.dumps({"external_tools": [
            {"name": "snipar", "commit": PIN, "checkout": "tools/snipar_latest", "repository": "https://github.com/example/source"}
        ]}))
        checkout = root / "tools/snipar_latest"
        if existing:
            (checkout / ".git").mkdir(parents=True)
        return checkout

    def mock_git(self, checkout, dirty="", observed=PIN):
        def run(command, **kwargs):
            if command[1:3] == ["clone", "--no-checkout"]:
                (checkout / ".git").mkdir(parents=True)
            text = ""
            if command[-1] == "--show-toplevel":
                text = str(checkout.resolve())
            elif command[-1] == "HEAD":
                text = observed
            elif "status" in command:
                text = dirty
            return subprocess.CompletedProcess(command, 0, stdout=text, stderr="")
        return run

    def test_default_verifies_without_clone_or_install(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            checkout = self.fixture(root)
            with patch.object(bootstrap.subprocess, "run", side_effect=self.mock_git(checkout)) as run:
                result = bootstrap.bootstrap(root)
            self.assertTrue(result["clean"])
            self.assertFalse(result["installed"])
            self.assertTrue(all(call.args[0][0] == "git" for call in run.call_args_list))
            self.assertFalse(any("clone" in call.args[0] or "checkout" in call.args[0] for call in run.call_args_list))

    def test_missing_and_dirty_checkouts_fail_without_installation(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            checkout = self.fixture(root, existing=False)
            with patch.object(bootstrap.subprocess, "run") as run:
                with self.assertRaisesRegex(bootstrap.BootstrapError, "missing"):
                    bootstrap.bootstrap(root)
                run.assert_not_called()
            (checkout / ".git").mkdir(parents=True)
            with patch.object(bootstrap.subprocess, "run", side_effect=self.mock_git(checkout, dirty=" M source.py")) as run:
                with self.assertRaisesRegex(bootstrap.BootstrapError, "modified"):
                    bootstrap.bootstrap(root, install=True)
                self.assertFalse(any("pip" in call.args[0] for call in run.call_args_list))

    def test_install_explicitly_checks_out_exact_pin(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            checkout = self.fixture(root, existing=False)
            with patch.object(bootstrap.subprocess, "run", side_effect=self.mock_git(checkout)) as run:
                result = bootstrap.bootstrap(root, install=True, python="chosen-python")
            commands = [call.args[0] for call in run.call_args_list]
            self.assertTrue(result["cloned"] and result["installed"])
            self.assertIn(["git", "-C", str(checkout.resolve()), "checkout", "--detach", PIN], commands)
            self.assertIn(["chosen-python", "-m", "pip", "install", "--no-deps", "--no-build-isolation", str(checkout.resolve())], commands)

    def test_wrong_commit_is_not_overwritten(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            checkout = self.fixture(root)
            with patch.object(bootstrap.subprocess, "run", side_effect=self.mock_git(checkout, observed="2" * 40)) as run:
                with self.assertRaisesRegex(bootstrap.BootstrapError, "commit mismatch"):
                    bootstrap.bootstrap(root, install=True)
                self.assertFalse(any("checkout" in call.args[0] or "pip" in call.args[0] for call in run.call_args_list))


if __name__ == "__main__":
    unittest.main()
