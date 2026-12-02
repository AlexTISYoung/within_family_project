#!/usr/bin/env python3
"""Validate downloaded December 2026 SSGAC files and link main-meta analysis names.

No downloads, effect transformations or filtering are performed. Gzip integrity
is checked to EOF, including the CRC, before any output is installed. The local
receipt identifies downloaded inputs by basename and computed checksum; it is
not an assertion of agreement with publisher-supplied file checksums.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import zlib

ROOT = Path(__file__).resolve().parents[2]
MAPPING = ROOT / "config/ssgac_meta_v2_files.json"
REQUIRED_COLUMNS = frozenset((
    "SNP", "freq", "A1", "A2", "direct_N", "direct_Z", "direct_P",
    "population_N", "population_Z", "population_P",
))
CHUNK_SIZE = 1024 * 1024


def load_mapping():
    mapping = json.loads(MAPPING.read_text())
    registry = json.loads((ROOT / "config/traits.json").read_text())
    codes = {entry["code"] for entry in registry["phenotypes"]}
    entries = mapping["phenotypes"]
    if len(codes) != 34 or set(entries) != codes:
        raise ValueError("Portal mapping must match all 34 canonical phenotype codes")
    names = []
    for code, entry in entries.items():
        name = entry["portal_filename"]
        if Path(name).name != name or not name.startswith("tan_2024_") or not name.endswith(".gz"):
            raise ValueError("Invalid portal basename for " + code)
        if entry["analysis_filename"] != code + "_meta_v2.sumstats.gz":
            raise ValueError("Unexpected analysis filename for " + code)
        names.append(name)
    if len(set(names)) != 34:
        raise ValueError("Portal filenames must be unique")
    return mapping


def inspect_input(path):
    if not path.is_file():
        raise FileNotFoundError("Missing portal download: " + path.name)
    before = path.stat()
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(CHUNK_SIZE), b""):
            digest.update(chunk)
    try:
        with gzip.open(path, "rb") as handle:
            raw_header = handle.readline(CHUNK_SIZE + 1)
            if len(raw_header) > CHUNK_SIZE:
                raise ValueError("Unreasonably long header")
            header = raw_header.decode("utf-8").split()
            if len(set(header)) != len(header):
                raise ValueError("Duplicate header columns")
            missing = REQUIRED_COLUMNS - set(header)
            if missing:
                raise ValueError("Missing columns: " + ", ".join(sorted(missing)))
            has_data = False
            for chunk in iter(lambda: handle.read(CHUNK_SIZE), b""):
                has_data = has_data or bool(chunk.strip())
            if not has_data:
                raise ValueError("No variant rows after the header")
    except (OSError, EOFError, UnicodeError, ValueError, zlib.error) as error:
        raise ValueError("Invalid portal file " + path.name + ": " + str(error)) from error
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError("Input changed during validation: " + path.name)
    return dict(source_basename=path.name, sha256=digest.hexdigest(),
                size_bytes=after.st_size, header=header)


def require_fresh_output(output):
    if output.is_symlink() or (output.exists() and (not output.is_dir() or any(output.iterdir()))):
        raise ValueError("Output must be absent or an empty directory; refusing to mix cached files")


def prepare(source_dir, output_dir, phenotypes=None, check_only=False):
    mapping = load_mapping()
    selected = list(mapping["phenotypes"]) if phenotypes is None else list(phenotypes)
    if not selected or len(selected) != len(set(selected)) or set(selected) - set(mapping["phenotypes"]):
        raise ValueError("Select unique phenotype codes from the canonical 34-trait mapping")
    output = Path(output_dir).expanduser().absolute()
    if not check_only:
        require_fresh_output(output)
    output = output.resolve()
    source_dir = Path(source_dir).expanduser().resolve()
    sources, records = [], []
    # Finish every read and integrity check before creating output directories.
    for code in selected:
        entry = mapping["phenotypes"][code]
        source = source_dir / entry["portal_filename"]
        record = inspect_input(source)
        records.append(dict(phenotype=code, analysis_filename=entry["analysis_filename"], **record))
        sources.append(source.resolve())
    receipt = dict(schema_version=1, portal_url=mapping["portal_url"], release=mapping["release"],
                   input_variant=mapping["input_variant"],
                   mapping_sha256=hashlib.sha256(MAPPING.read_bytes()).hexdigest(), files=records)
    if check_only:
        return receipt
    output.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix="." + output.name + "-", dir=output.parent))
    try:
        for source, record in zip(sources, records):
            # Relative links keep local paths out of the JSON receipt.
            (stage / record["analysis_filename"]).symlink_to(os.path.relpath(source, output))
        (stage / "ssgac_meta_v2_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        require_fresh_output(output)
        os.replace(stage, output)
    finally:
        if stage.exists():
            shutil.rmtree(stage)
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True, help="Directory of downloaded tan_2024_*.gz files")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "data/meta_v2")
    parser.add_argument("--phenotypes", nargs="+", help="Canonical codes; default is all 34 phenotypes")
    parser.add_argument("--check-only", action="store_true", help="Validate inputs and compute hashes without writing files")
    args = parser.parse_args()
    try:
        receipt = prepare(args.source_dir, args.output_dir, args.phenotypes, args.check_only)
    except (OSError, ValueError) as error:
        parser.exit(1, str(error) + "\n")
    action = "Validated" if args.check_only else "Validated and linked"
    print(action + " " + str(len(receipt["files"])) + " December 2026 main-meta files.")


if __name__ == "__main__":
    main()
