"""Synthetic checksum, alias and download failure checks; no network or GWAS data."""
import gzip
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch
from urllib.request import Request

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("additional_inputs", ROOT / "scripts/analysis/acquire_additional_meta_inputs.py")
helper = importlib.util.module_from_spec(spec)
spec.loader.exec_module(helper)


class AdditionalInputsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)
        self.directory, self.portal = self.base / "inputs", self.base / "portal"
        self.portal.mkdir()
        self.payload = gzip.compress(b"synthetic test content\n", mtime=1)
        self.text = b"synthetic alias content\n"
        files = [dict(variant=v, trait="height", path=f"{v}/height/meta_v2_{v}.sumstats.gz",
                      bytes=len(self.payload), sha256=hashlib.sha256(self.payload).hexdigest())
                 for v in helper.VARIANTS]
        aliases = [dict(variant=v, trait=t, path=f"{v}/{t}/meta_v2_{v}.sumstats.gz",
                        portal_filename=f"tan_2024_{t}.gz", uncompressed_bytes=len(self.text),
                        uncompressed_sha256=hashlib.sha256(self.text).hexdigest())
                   for v, t in (("nomcs", "ea"), ("old_finn_ukb", "adhd"))]
        self.data = dict(schema_version=1, additional_files=files, portal_aliases=aliases)
        self.manifest = self.base / "manifest.json"
        self.save_manifest()

    def tearDown(self):
        self.tmp.cleanup()

    def save_manifest(self):
        self.manifest.write_text(json.dumps(self.data))

    def existing_files(self):
        for entry in self.data["additional_files"]:
            target = self.directory / entry["path"]
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(self.payload)
        for entry in self.data["portal_aliases"]:
            (self.portal / entry["portal_filename"]).write_bytes(gzip.compress(self.text, mtime=99))

    def test_local_files_and_aliases_require_content_identity(self):
        self.existing_files()
        checked = helper.acquire(self.manifest, self.directory, portal_dir=self.portal, check_only=True)
        self.assertEqual(len(checked["verified_files"]), 4)
        alias = self.directory / self.data["portal_aliases"][0]["path"]
        self.assertFalse(alias.exists())
        installed = helper.acquire(self.manifest, self.directory, portal_dir=self.portal)
        self.assertEqual(installed["portal_aliases_linked"], 2)
        self.assertTrue(alias.is_symlink())
        self.assertEqual(gzip.decompress(alias.read_bytes()), self.text)
        self.assertEqual(len(helper.acquire(self.manifest, self.directory, check_only=True)["verified_files"]), 4)

    def test_differing_portal_download_never_becomes_alias(self):
        self.existing_files()
        entry = self.data["portal_aliases"][0]
        (self.portal / entry["portal_filename"]).write_bytes(gzip.compress(b"different payload\n"))
        with self.assertRaisesRegex(ValueError, "mismatch"):
            helper.acquire(self.manifest, self.directory, portal_dir=self.portal)
        self.assertFalse((self.directory / entry["path"]).exists())

    def test_existing_different_file_is_preserved_without_downloading(self):
        self.existing_files()
        target = self.directory / self.data["additional_files"][0]["path"]
        target.write_bytes(b"different")
        with patch.object(helper, "build_opener") as opener:
            with self.assertRaisesRegex(ValueError, "mismatch"):
                helper.acquire(self.manifest, self.directory, variant="old_finn_ukb", traits=["height"],
                               base_url="https://example.org/files")
            opener.assert_not_called()
        self.assertEqual(target.read_bytes(), b"different")

    def test_initial_cloud_materialization_mtime_change_is_accepted(self):
        self.existing_files()
        entry = dict(self.data["additional_files"][0], kind="additional_files")
        target = self.directory / entry["path"]
        real_open = open

        class MaterializingFile:
            def __enter__(self):
                self.handle = real_open(target, "rb")
                self.first = True
                return self

            def __exit__(self, *args):
                self.handle.close()

            def fileno(self):
                return self.handle.fileno()

            def read(self, size):
                data = self.handle.read(size)
                if self.first:
                    stat = target.stat()
                    os.utime(target, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000))
                    self.first = False
                return data

        with patch.object(helper, "open", create=True, return_value=MaterializingFile()):
            helper.verify(target, entry)

    def test_download_verifies_then_installs_and_reuses(self):
        opener = Mock()
        opener.open.return_value = io.BytesIO(self.payload)
        with patch.object(helper, "build_opener", return_value=opener):
            result = helper.acquire(self.manifest, self.directory, variant="old_finn_ukb", traits=["height"],
                                    base_url="https://example.org/files")
        self.assertEqual(len(result["verified_files"]), 1)
        request = opener.open.call_args.args[0]
        self.assertEqual(request.full_url, "https://example.org/files/old_finn_ukb/height/meta_v2_old_finn_ukb.sumstats.gz")
        target = self.directory / self.data["additional_files"][0]["path"]
        self.assertEqual(target.read_bytes(), self.payload)
        with patch.object(helper, "build_opener") as later:
            helper.acquire(self.manifest, self.directory, variant="old_finn_ukb", traits=["height"],
                           base_url="https://example.org/files")
            later.assert_not_called()

    def test_bad_download_is_not_installed_and_temp_file_is_removed(self):
        opener = Mock()
        opener.open.return_value = io.BytesIO(b"x" * len(self.payload))
        with patch.object(helper, "build_opener", return_value=opener):
            with self.assertRaisesRegex(ValueError, "mismatch"):
                helper.acquire(self.manifest, self.directory, variant="old_finn_ukb", traits=["height"],
                               base_url="https://example.org/files")
        self.assertFalse(any(path.is_file() for path in self.directory.rglob("*")))

    def test_part_download_reassembles_and_verifies_original(self):
        entry = self.data["additional_files"][0]
        entry["part_bytes"] = 10
        chunks = [self.payload[i:i + 10] for i in range(0, len(self.payload), 10)]
        entry["part_sha256"] = [hashlib.sha256(chunk).hexdigest() for chunk in chunks]
        self.save_manifest()
        class RangeResponse(io.BytesIO):
            status = 206
            def __init__(self, chunk):
                super().__init__(chunk)
                self.headers = {"Content-Range": f"bytes 0-{len(chunk) - 1}/{len(chunk)}"}
        opener = Mock()
        opener.open.side_effect = [RangeResponse(chunk) for chunk in chunks]
        with patch.object(helper, "build_opener", return_value=opener):
            helper.acquire(self.manifest, self.directory, variant="old_finn_ukb", traits=["height"],
                           base_url="https://example.org/files")
        target = self.directory / entry["path"]
        self.assertEqual(target.read_bytes(), self.payload)
        self.assertEqual(opener.open.call_count, len(chunks))
        self.assertEqual(opener.open.call_args.args[0].full_url,
                         "https://example.org/files/parts/old_finn_ukb/height/meta_v2_old_finn_ukb.sumstats.gz.part"
                         f"{len(chunks) - 1:05d}")
        self.assertEqual(opener.open.call_args.args[0].get_header("Range"), f"bytes=0-{len(chunks[-1]) - 1}")

    def test_short_part_cannot_install_download(self):
        entry = self.data["additional_files"][0]
        entry["part_bytes"] = 10
        chunks = [self.payload[i:i + 10] for i in range(0, len(self.payload), 10)]
        entry["part_sha256"] = [hashlib.sha256(chunk).hexdigest() for chunk in chunks]
        self.save_manifest()
        class RangeResponse(io.BytesIO):
            status = 206
            def __init__(self, chunk, expected):
                super().__init__(chunk)
                self.headers = {"Content-Range": f"bytes 0-{expected - 1}/{expected}"}
        opener = Mock()
        opener.open.side_effect = [RangeResponse(chunks[0], len(chunks[0])), RangeResponse(b"x", len(chunks[1]))]
        with patch.object(helper, "RANGE_RETRIES", 1), patch.object(helper, "build_opener", return_value=opener):
            with self.assertRaisesRegex(ValueError, "Short download range"):
                helper.acquire(self.manifest, self.directory, variant="old_finn_ukb", traits=["height"],
                               base_url="https://example.org/files")
        target = self.directory / entry["path"]
        self.assertFalse(target.exists())
        self.assertEqual(target.with_name("." + target.name + ".partial").read_bytes(), chunks[0])
        later = Mock()
        later.open.side_effect = [RangeResponse(chunk, len(chunk)) for chunk in chunks[1:]]
        with patch.object(helper, "build_opener", return_value=later):
            helper.acquire(self.manifest, self.directory, variant="old_finn_ukb", traits=["height"],
                           base_url="https://example.org/files")
        self.assertEqual(later.open.call_count, len(chunks) - 1)
        self.assertEqual(target.read_bytes(), self.payload)

    def test_ranged_single_object_download_verifies_full_file(self):
        entry = dict(self.data["additional_files"][0], kind="additional_files", range_bytes=10)
        chunks = [self.payload[i:i + 10] for i in range(0, len(self.payload), 10)]
        total = len(self.payload)
        class RangeResponse(io.BytesIO):
            status = 206
            def __init__(self, chunk, start):
                super().__init__(chunk)
                self.headers = {"Content-Range": f"bytes {start}-{start + len(chunk) - 1}/{total}"}
        opener = Mock()
        opener.open.side_effect = [RangeResponse(chunk, index * 10) for index, chunk in enumerate(chunks)]
        target = self.directory / entry["path"]
        with patch.object(helper, "build_opener", return_value=opener):
            helper.download(entry, target, "https://example.org/files/")
        self.assertEqual(target.read_bytes(), self.payload)
        self.assertEqual(opener.open.call_count, len(chunks))

    def test_check_only_missing_files_has_no_side_effects(self):
        with self.assertRaisesRegex(ValueError, "Missing input"):
            helper.acquire(self.manifest, self.directory, check_only=True)
        self.assertFalse(self.directory.exists())
        with self.assertRaisesRegex(ValueError, "does not download"):
            helper.acquire(self.manifest, self.directory, check_only=True, base_url="https://example.org/files")

    def test_cli_checks_selected_local_file(self):
        self.existing_files()
        completed = subprocess.run([sys.executable, str(ROOT / "scripts/analysis/acquire_additional_meta_inputs.py"),
                                    "--manifest", str(self.manifest), "--directory", str(self.directory),
                                    "--variant", "old_finn_ukb", "--traits", "height", "--check-only"],
                                   check=True, capture_output=True, text=True)
        result = json.loads(completed.stdout)
        self.assertTrue(result["check_only"])
        self.assertEqual(result["verified_files"], [self.data["additional_files"][0]["path"]])
        self.assertIn("Verifying old_finn_ukb/height", completed.stderr)

    def test_https_only_and_manifest_paths_are_enforced(self):
        for url in ("http://example.org/", "file:///tmp/", "https://user:password@example.org/", "https://example.org/?token=test"):
            with self.subTest(url=url), self.assertRaises(ValueError):
                helper.https_url(url)
        with self.assertRaisesRegex(ValueError, "non-HTTPS"):
            helper.HTTPSRedirects().redirect_request(Request("https://example.org/"), None, 302,
                                                    "Found", {}, "http://example.org/file")
        self.data["additional_files"][0]["path"] = "../../outside.gz"
        self.save_manifest()
        with self.assertRaisesRegex(ValueError, "manifest path"):
            helper.load_manifest(self.manifest)

    def test_public_manifest_scope_and_average_basis(self):
        data = json.loads(helper.DEFAULT_MANIFEST.read_text())
        entries = helper.load_manifest(helper.DEFAULT_MANIFEST)
        self.assertEqual(len(data["additional_files"]), 43)
        self.assertEqual(len(data["portal_aliases"]), 2)
        self.assertEqual(sum(e["bytes"] for e in data["additional_files"]), data["additional_total_bytes"])
        for entry in data["additional_files"]:
            self.assertEqual(entry["part_bytes"], 250_000_000)
            self.assertEqual(len(entry["part_sha256"]), (entry["bytes"] + 249_999_999) // 250_000_000)
        covariance = {e["trait"] for e in entries if e["variant"] == "old_finn_ukb"}
        self.assertEqual(covariance, set(data["covariance"]["traits"]))
        self.assertEqual(len(covariance), 32)
        self.assertEqual(data["covariance"]["average_basis_traits"], ["aud", "copd", "hypertension", "income"])
        self.assertFalse(covariance & {"cannabis", "extraversion"})
        pgi = json.loads((ROOT / "config/pgi.example.json").read_text())
        self.assertEqual({e["trait"] for e in entries if e["variant"] == "nomcs"}, set(pgi["sumstats"]))


if __name__ == "__main__":
    unittest.main()
