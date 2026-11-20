import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/release"))
import build_release as release


class ReleaseBuildTests(unittest.TestCase):
    def write(self, root, name, text="example"):
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    def test_deterministic_archive_excludes_working_data_and_has_valid_manifest(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            readme = self.write(root, "README.md", "Synthetic release test\n")
            self.write(root, "scripts/run.py", "print('synthetic')\n")
            self.write(root, "results/summary.tsv", "trait\tbeta\tse\nexample\t1\t0.1\n")
            for name in [".git/objects/internal", "data/cohort.sumstats.gz", "processed/raw.tsv",
                         "tools/snipar_latest/source.py", "scripts/__pycache__/run.pyc",
                         "results/old.zip", "simulation_correlate_mechanisms/pilot_results/raw.tsv"]:
                self.write(root, name)
            first = release.build(root, "test-release")
            archive = root / first["archive"]
            original = archive.read_bytes()
            os.utime(readme, (1800000000, 1800000000))
            second = release.build(root, "test-release")
            self.assertEqual(original, archive.read_bytes())
            self.assertEqual(first["sha256"], second["sha256"])
            with tarfile.open(archive) as bundle:
                members = bundle.getmembers()
                self.assertEqual(len(members), 6)
                self.assertTrue(all(item.isfile() and item.mtime == 0 and item.uid == 0 and item.gid == 0 for item in members))
                manifest = json.load(bundle.extractfile("test-release/_release/manifest.json"))
                for entry in manifest["files"]:
                    payload = bundle.extractfile("test-release/" + entry["path"]).read()
                    self.assertEqual(hashlib.sha256(payload).hexdigest(), entry["sha256"])
                    self.assertEqual(len(payload), entry["bytes"])
                self.assertEqual(json.load(bundle.extractfile("test-release/_release/audit.json"))["findings"], [])

    def test_rejects_variant_tables_and_unknown_files_before_creating_archive(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self.write(root, "README.md")
            unknown = self.write(root, "scripts/unclassified.bin")
            with self.assertRaisesRegex(release.ReleaseError, "Unclassified"):
                release.build(root)
            unknown.unlink()
            self.write(root, "results/renamed.tsv", "CHR\tBP\tBETA\tSE\n1\t1\t0.1\t0.01\n")
            with self.assertRaisesRegex(release.ReleaseError, "variant-level"):
                release.build(root)
            self.assertFalse(list((root / "dist").glob("*.tar.gz")))

    def test_rejects_symlink_in_allowed_source_tree(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self.write(root, "README.md")
            (root / "scripts").mkdir()
            (root / "scripts/link.py").symlink_to(root / "README.md")
            with self.assertRaisesRegex(release.ReleaseError, "Symlink"):
                release.build(root)

    def test_rejects_uninspectable_statistical_binary_formats(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self.write(root, "README.md")
            for suffix in (".npz", ".Rdata", ".pkl", ".pickle", ".rds"):
                with self.subTest(suffix=suffix):
                    path = self.write(root, "results/unknown" + suffix)
                    with self.assertRaisesRegex(release.ReleaseError, "Unclassified"):
                        release.build(root)
                    path.unlink()


if __name__ == "__main__":
    unittest.main()
