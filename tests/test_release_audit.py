import gzip
import importlib.util
import tempfile
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("release_audit", ROOT / "scripts/release/audit_release.py")
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


class ReleaseAuditTests(unittest.TestCase):
    def test_auditor_does_not_flag_its_own_rules(self):
        self.assertEqual(audit.inspect_file(ROOT / "scripts/release/audit_release.py", "scripts/release/audit_release.py"), [])

    def test_permits_aggregate_results_but_finds_renamed_variant_table(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "results.tsv"
            path.write_text("trait\tcohort\tbeta\tse\npilot\texample\t0.5\t0.1\n")
            self.assertEqual(audit.inspect_file(path, "results.tsv"), [])
            path.write_text("SNP\tA1\tBETA\tSE\nrsSynthetic\tA\t0.5\t0.1\n")
            self.assertTrue(any(x["kind"] == "variant-level association table" for x in audit.inspect_file(path, "results.tsv")))

    def test_compressed_statistics_and_binary_names(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "cohort.sumstats.hdf5"
            path.write_bytes(b"\0binary")
            self.assertTrue(audit.inspect_file(path, path.name))

    def test_chr_position_headers_and_late_compressed_paths(self):
        self.assertTrue(audit.variant_header(["CHR", "BP", "BETA", "SE"]))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "aggregate.tsv.gz"
            with gzip.open(path, "wt") as handle:
                handle.write("trait\testimate\n" + "example\t1\n" * 40000)
                handle.write("/disk/" + "genetics" + "2/private/file\n")
            self.assertTrue(any(item["kind"] == "machine-specific path in compressed content" for item in audit.inspect_file(path, path.name)))
            path = Path(directory) / "renamed.tsv.gz"
            with gzip.open(path, "wt") as handle:
                handle.write("SNP BETA SE\nrsSynthetic 0.5 0.1\n")
            self.assertTrue(audit.inspect_file(path, path.name))

    def test_office_hidden_content_and_variant_headers(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "results.xlsx"
            namespace = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
            cells = "".join(f'<c t="inlineStr"><is><t>{text}</t></is></c>' for text in ["SNP", "BETA", "SE"])
            with zipfile.ZipFile(path, "w") as archive:
                archive.writestr("xl/worksheets/sheet1.xml", f'<worksheet xmlns="{namespace}"><sheetData><row>{cells}</row></sheetData></worksheet>')
                archive.writestr("docProps/core.xml", "<creator>" + "/var/" + "genetics/private/input" + "</creator>")
            kinds = {item["kind"] for item in audit.inspect_file(path, path.name)}
            self.assertIn("variant-level association table", kinds)
            self.assertIn("machine-specific path in Office content", kinds)

    def test_source_may_reference_external_summary_statistic_inputs(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "run.py"
            path.write_text('input_name = "external/cohort.sumstats.gz"\n' +
                            '# source https://github.com/AlexTISYoung/SNIPar\n')
            self.assertEqual(audit.inspect_file(path, path.name), [])


if __name__ == "__main__":
    unittest.main()
