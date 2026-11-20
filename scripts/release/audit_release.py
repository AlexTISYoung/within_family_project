#!/usr/bin/env python3
"""Audit release files for machine paths and variant-level GWAS statistics.

Aggregate trait/cohort results, figures and simulation summaries are permitted.
The scanner inspects names, text, compressed tables and Office ZIP members. It
does not certify historical commits: pass a separately exported history tree
when auditing an old revision. Findings never print the matching file contents.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import re
import subprocess
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

# Split sensitive roots here so the checker does not flag its own rule source.
_FORBIDDEN = re.compile(
    r"/(?:var|disk)/" + r"genetics\d*(?:/|\b)|/ho" + r"mes/|"
    + r"[A-Za-z0-9_.-]+\." + "nber" + r"\.org\b|"
    + r"\bgen" + r"etics[0-9]+\b|"
    + r"/(?:Users|home)/[A-Za-z0-9_.-]+/",
    re.IGNORECASE,
)
_DATA_NAME = re.compile(
    r"(?:\.sumstats(?:\.[^.]+)*|(?:^|[_./])merged_sumstats\.(?:tsv|csv|txt)(?:\.gz)?|"
    r"\.snps\.(?:tsv|csv|txt)(?:\.gz)?)$", re.IGNORECASE,
)
_TEXT = {".py", ".r", ".sh", ".md", ".txt", ".json", ".yaml", ".yml", ".toml", ".csv", ".tsv", ".tex", ".env", ".ini", ".cfg"}
_OFFICE = {".xlsx", ".docx", ".pptx"}
_XMLNS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def variant_header(cells: list[str]) -> bool:
    names = {re.sub(r"[^a-z0-9]", "", str(cell).lower()) for cell in cells}
    variant = bool(names & {"snp", "rsid", "variantid", "markername", "snpid", "cptid"})
    variant |= bool(names & {"chr", "chrom", "chromosome"}) and bool(names & {"bp", "pos", "position", "basepair"})
    effect = bool(names & {"beta", "b", "or", "effect", "estimate", "directbeta", "populationbeta", "betadirect", "betapopulation", "z", "zscore"})
    uncertainty = bool(names & {"se", "stderr", "standarderror", "directse", "sedirect", "p", "pvalue", "pval"})
    return variant and effect and uncertainty


def text_has_variant_table(text: str) -> bool:
    # Limit to table-like first lines, not source code or prose mentioning columns.
    for line in text.splitlines()[:12]:
        if not line.strip() or line.startswith("##"):
            continue
        if "\t" in line:
            cells = next(csv.reader([line], delimiter="\t"))
        elif "," in line:
            cells = next(csv.reader([line]))
        else:
            cells = line.split()
        if variant_header(cells):
            return True
    return False


def office_variant_sheets(archive: zipfile.ZipFile) -> list[str]:
    shared = []
    if "xl/sharedStrings.xml" in archive.namelist():
        root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
        shared = ["".join(node.itertext()) for node in root]
    found = []
    for name in archive.namelist():
        if not re.fullmatch(r"xl/worksheets/sheet\d+\.xml", name):
            continue
        root = ET.fromstring(archive.read(name))
        for row in root.findall(".//s:row", _XMLNS)[:30]:
            cells = []
            for cell in row.findall("s:c", _XMLNS):
                value = cell.find("s:v", _XMLNS)
                if cell.get("t") == "s" and value is not None:
                    cells.append(shared[int(value.text)])
                elif cell.get("t") == "inlineStr":
                    cells.append("".join(cell.find("s:is", _XMLNS).itertext()))
                else:
                    cells.append(value.text if value is not None else "")
            if variant_header(cells):
                found.append(name)
                break
    return found


def inspect_file(path: Path, label: str | None = None) -> list[dict[str, str]]:
    label = label or str(path)
    findings = []

    def add(kind: str, location: str = label) -> None:
        finding = {"path": location, "kind": kind}
        if finding not in findings:
            findings.append(finding)

    if _FORBIDDEN.search(label):
        add("machine-specific path in filename")
    if _DATA_NAME.search(path.name):
        add("GWAS summary-statistic filename")
    if not path.is_file():
        return findings
    if path.suffix.lower() in _OFFICE:
        try:
            with zipfile.ZipFile(path) as archive:
                for name in archive.namelist():
                    if _FORBIDDEN.search(name):
                        add("machine-specific path in archive member", label + "::" + name)
                    if name.endswith((".xml", ".rels", ".txt")):
                        content = archive.read(name).decode("utf-8", errors="replace")
                        if _FORBIDDEN.search(content):
                            add("machine-specific path in Office content", label + "::" + name)
                if path.suffix.lower() == ".xlsx":
                    for name in office_variant_sheets(archive):
                        add("variant-level association table", label + "::" + name)
        except (OSError, zipfile.BadZipFile, ET.ParseError, IndexError) as error:
            add("unreadable Office file: " + type(error).__name__)
        return findings
    suffix = path.suffix.lower()
    if suffix == ".gz":
        try:
            with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
                content = handle.read(262144)
                if text_has_variant_table(content):
                    add("variant-level association table")
                while content:
                    if _FORBIDDEN.search(content):
                        add("machine-specific path in compressed content")
                    following = handle.read(1048576)
                    content = content[-512:] + following if following else ""
        except (OSError, EOFError):
            add("unreadable gzip file")
        return findings
    # Binary files are scanned for embedded plain-text paths as well as names.
    # Read bounded chunks with overlap so a path crossing the boundary is found.
    try:
        with path.open("rb") as handle:
            previous = b""
            while chunk := handle.read(1048576):
                if _FORBIDDEN.search((previous + chunk).decode("utf-8", errors="ignore")):
                    add("machine-specific path in file content")
                    break
                previous = chunk[-512:]
        if suffix in {".txt", ".tsv", ".csv"}:
            with path.open(encoding="utf-8", errors="replace") as handle:
                if text_has_variant_table(handle.read(262144)):
                    add("variant-level association table")
    except OSError as error:
        add("unreadable file: " + type(error).__name__)
    return findings


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--files-from", type=Path, help="Newline-separated repository-relative release file list")
    parser.add_argument("--json", type=Path, help="Write findings as JSON")
    args = parser.parse_args()
    root = args.root.resolve()
    if args.files_from:
        names = [line for line in args.files_from.read_text().splitlines() if line and not line.startswith("#")]
    else:
        names = subprocess.check_output(["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"], cwd=root).decode().split("\0")
    findings = []
    count = 0
    for name in sorted(set(names) - {""}):
        path = root / name
        if not path.exists():
            continue
        if not path.resolve().is_relative_to(root):
            findings.append({"path": name, "kind": "symlink leaves release tree"})
            continue
        count += 1
        findings.extend(inspect_file(path, name))
    report = {"files_checked": count, "findings": findings}
    if args.json:
        args.json.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main())
