#!/usr/bin/env python3
"""Verify additional manuscript meta-analysis inputs; optionally download missing files.

Uses only the Python standard library. SSGAC aliases are installed only after
matching the exact decompressed text checksum.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import http.client
import json
import os
from pathlib import Path
import re
import sys
import tempfile
import time
import zlib
from urllib.parse import quote, urlsplit
from urllib.request import build_opener, HTTPRedirectHandler, Request

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_MANIFEST = ROOT / "config/additional_meta_inputs.json"
VARIANTS = ("old_finn_ukb", "nomcs")
CHUNK = 8 * 1024 * 1024
RANGE_CHUNK = 16 * 1024 * 1024
RANGE_RETRIES = 4


def load_manifest(path):
    manifest = json.loads(Path(path).read_text())
    if manifest.get("schema_version") != 1:
        raise ValueError("Unsupported manifest schema_version")
    entries, names = [], set()
    for kind in ("additional_files", "portal_aliases"):
        for record in manifest[kind]:
            entry = dict(record, kind=kind)
            variant, trait = entry["variant"], entry["trait"]
            if variant not in VARIANTS or not re.fullmatch(r"[a-z][a-z0-9_]*", trait):
                raise ValueError("Invalid variant or trait in manifest")
            expected = f"{variant}/{trait}/meta_v2_{variant}.sumstats.gz"
            if entry["path"] != expected or expected in names:
                raise ValueError("Invalid or duplicate manifest path")
            names.add(expected)
            hash_key, size_key = (("sha256", "bytes") if kind == "additional_files" else
                                  ("uncompressed_sha256", "uncompressed_bytes"))
            if not re.fullmatch(r"[0-9a-f]{64}", entry[hash_key]):
                raise ValueError("Invalid SHA-256 in manifest")
            if type(entry[size_key]) is not int or entry[size_key] <= 0:
                raise ValueError("Invalid byte count in manifest")
            if kind == "additional_files" and "part_bytes" in entry:
                if type(entry["part_bytes"]) is not int or entry["part_bytes"] <= 0:
                    raise ValueError("Invalid part byte count in manifest")
                count = (entry["bytes"] + entry["part_bytes"] - 1) // entry["part_bytes"]
                hashes = entry.get("part_sha256")
                if not isinstance(hashes, list) or len(hashes) != count or any(
                        not isinstance(value, str) or not re.fullmatch(r"[0-9a-f]{64}", value)
                        for value in hashes):
                    raise ValueError("Invalid part hashes in manifest")
            if kind == "portal_aliases" and not re.fullmatch(r"tan_2024_[a-z0-9_]+\.gz", entry["portal_filename"]):
                raise ValueError("Invalid portal filename")
            entries.append(entry)
    if not entries:
        raise ValueError("Empty input manifest")
    return entries


def select_entries(entries, variant=None, traits=None):
    chosen = [entry for entry in entries if variant is None or entry["variant"] == variant]
    if traits is not None:
        if not traits or len(set(traits)) != len(traits) or set(traits) - {x["trait"] for x in chosen}:
            raise ValueError("Select unique traits available for the requested variant")
        chosen = [entry for entry in chosen if entry["trait"] in traits]
    return chosen


def verify(path, entry):
    """Stream a compressed file, or alias's decompressed text, without loading it."""
    alias = entry["kind"] == "portal_aliases"
    expected_size = entry["uncompressed_bytes" if alias else "bytes"]
    expected_hash = entry["uncompressed_sha256" if alias else "sha256"]
    digest, size = hashlib.sha256(), 0
    opener = gzip.open if alias else open
    with opener(path, "rb") as handle:
        # File Provider may restore the original mtime when an online-only file
        # materializes. Trigger its first read before recording descriptor state;
        # retain that block so all bytes are hashed exactly once.
        block = handle.read(CHUNK)
        before = os.fstat(handle.fileno())
        if not alias and before.st_size != expected_size:
            raise ValueError("Byte count mismatch: " + entry["path"])
        while block:
            size += len(block)
            if size > expected_size:
                raise ValueError("Byte count mismatch: " + entry["path"])
            digest.update(block)
            block = handle.read(CHUNK)
        after = os.fstat(handle.fileno())
    current = path.stat()
    if (after.st_dev, after.st_ino) != (current.st_dev, current.st_ino):
        raise ValueError("Input replaced during verification: " + entry["path"])
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError("Input changed during verification: " + entry["path"])
    if size != expected_size or digest.hexdigest() != expected_hash:
        raise ValueError("Checksum/byte count mismatch: " + entry["path"])


def https_url(value):
    parts = urlsplit(value)
    if parts.scheme != "https" or not parts.hostname or parts.username or parts.password or parts.query or parts.fragment:
        raise ValueError("Supply an HTTPS base URL without credentials, query or fragment")
    return value.rstrip("/") + "/"


class HTTPSRedirects(HTTPRedirectHandler):
    def redirect_request(self, request, fp, code, msg, headers, newurl):
        if urlsplit(newurl).scheme != "https":
            raise ValueError("Refusing a non-HTTPS download redirect")
        return super().redirect_request(request, fp, code, msg, headers, newurl)


def fetch_range(opener, url, start, end, total):
    request = Request(url, headers={
        "Accept-Encoding": "identity", "User-Agent": "within-family-reproduction/1.0",
        "Range": f"bytes={start}-{end}"})
    for attempt in range(RANGE_RETRIES):
        try:
            with opener.open(request, timeout=120) as response:
                content_range = f"bytes {start}-{end}/{total}"
                if response.status != 206 or response.headers.get("Content-Range") != content_range:
                    raise ValueError("Download range mismatch: " + url)
                block = response.read(end - start + 1)
                if len(block) != end - start + 1:
                    raise ValueError("Short download range: " + url)
            return block
        except (OSError, http.client.IncompleteRead, ValueError):
            if attempt == RANGE_RETRIES - 1:
                raise
            time.sleep(2 * (attempt + 1))


def download(entry, target, base_url):
    if "part_bytes" in entry:
        return download_parts(entry, target, base_url)
    if "range_bytes" in entry:
        return download_ranged_file(entry, target, base_url)
    target.parent.mkdir(parents=True, exist_ok=True)
    descriptor, name = tempfile.mkstemp(prefix=".meta-download-", dir=target.parent)
    temporary = Path(name)
    try:
        opener = build_opener(HTTPSRedirects())
        with os.fdopen(descriptor, "wb") as destination:
            request = Request(base_url + quote(entry["path"], safe="/"),
                              headers={"Accept-Encoding": "identity", "User-Agent": "within-family-reproduction/1.0"})
            size = 0
            with opener.open(request, timeout=120) as response:
                for block in iter(lambda: response.read(CHUNK), b""):
                    size += len(block)
                    if size > entry["bytes"]:
                        raise ValueError("Download exceeds expected size: " + entry["path"])
                    destination.write(block)
            if size != entry["bytes"]:
                raise ValueError("Download byte count mismatch: " + entry["path"])
        verify(temporary, entry)
        # Exclusive installation: never overwrite even if another process creates
        # the destination while the download is running. Temp file is same-device.
        os.link(temporary, target)
    finally:
        temporary.unlink(missing_ok=True)


def download_ranged_file(entry, target, base_url):
    target.parent.mkdir(parents=True, exist_ok=True)
    descriptor, name = tempfile.mkstemp(prefix=".input-download-", dir=target.parent)
    temporary = Path(name)
    try:
        opener = build_opener(HTTPSRedirects())
        url = base_url + quote(entry["path"], safe="/")
        with os.fdopen(descriptor, "wb") as destination:
            for start in range(0, entry["bytes"], entry["range_bytes"]):
                end = min(start + entry["range_bytes"], entry["bytes"]) - 1
                destination.write(fetch_range(opener, url, start, end, entry["bytes"]))
        verify(temporary, entry)
        os.link(temporary, target)
    finally:
        temporary.unlink(missing_ok=True)


def download_parts(entry, target, base_url):
    """Retain only complete checksum-verified parts across interrupted runs."""
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_name("." + target.name + ".partial")
    part_bytes = entry["part_bytes"]
    count = len(entry["part_sha256"])
    opener = build_opener(HTTPSRedirects())
    with temporary.open("a+b") as destination:
        destination.seek(0)
        completed = 0
        for part in range(count):
            expected = min(part_bytes, entry["bytes"] - part * part_bytes)
            if temporary.stat().st_size < destination.tell() + expected:
                break
            start = destination.tell()
            digest = hashlib.sha256(destination.read(expected)).hexdigest()
            if digest != entry["part_sha256"][part]:
                destination.seek(start)
                break
            completed += 1
        destination.truncate(destination.tell())
        destination.seek(0, os.SEEK_END)
        if completed:
            print(f"Reused {completed}/{count} verified parts: {entry['path']}", file=sys.stderr, flush=True)
        for part in range(completed, count):
            path = "parts/" + entry["path"] + f".part{part:05d}"
            expected = min(part_bytes, entry["bytes"] - part * part_bytes)
            start, size, digest = destination.tell(), 0, hashlib.sha256()
            try:
                for offset in range(0, expected, RANGE_CHUNK):
                    end = min(offset + RANGE_CHUNK, expected) - 1
                    block = fetch_range(opener, base_url + quote(path, safe="/"), offset, end, expected)
                    size += len(block)
                    digest.update(block)
                    destination.write(block)
                if size != expected or digest.hexdigest() != entry["part_sha256"][part]:
                    raise ValueError("Download part byte count/checksum mismatch: " + path)
                print(f"Verified part {part + 1}/{count}: {entry['path']}", file=sys.stderr, flush=True)
            except BaseException:
                destination.truncate(start)
                raise
    verify(temporary, entry)
    os.link(temporary, target)
    temporary.unlink()


def acquire(manifest, directory, variant=None, traits=None, base_url=None, portal_dir=None, check_only=False,
            progress=None):
    progress = progress or (lambda message: None)
    entries = select_entries(load_manifest(manifest), variant, traits)
    directory = Path(directory).expanduser().resolve()
    portal_dir = Path(portal_dir).expanduser().resolve() if portal_dir is not None else None
    if check_only and base_url is not None:
        raise ValueError("--check-only does not download; omit --base-url")
    base_url = https_url(base_url) if base_url else None
    pending, verified = [], []
    # Check all existing targets and portal sources before writing anything. A
    # differing existing file is an error, never a reason to replace it.
    for entry in entries:
        target = directory / entry["path"]
        if not target.parent.resolve().is_relative_to(directory):
            raise ValueError("Input parent directory leaves the selected directory")
        if target.exists() or target.is_symlink():
            progress("Verifying " + entry["path"])
            verify(target, entry)
            verified.append(entry["path"])
        elif entry["kind"] == "portal_aliases" and portal_dir is not None:
            source = portal_dir / entry["portal_filename"]
            progress("Checking portal content for " + entry["path"])
            verify(source, entry)
            pending.append((entry, target, source))
        elif check_only or base_url is None or entry["kind"] == "portal_aliases":
            raise ValueError("Missing input: " + entry["path"] +
                             ("; supply its SSGAC download with --portal-dir" if entry["kind"] == "portal_aliases" else ""))
        else:
            pending.append((entry, target, None))
    if not check_only:
        for entry, target, source in pending:
            if source is None:
                progress("Downloading and verifying " + entry["path"])
                download(entry, target, base_url)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                target.symlink_to(os.path.relpath(source, target.parent))
            verified.append(entry["path"])
    else:
        verified.extend(entry["path"] for entry, _, _ in pending)
    return {"verified_files": sorted(verified), "check_only": check_only,
            "portal_aliases_linked": 0 if check_only else sum(source is not None for _, _, source in pending)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--directory", type=Path, default=ROOT / "data/additional_meta",
                        help="Existing/download destination with variant/trait/file layout")
    parser.add_argument("--variant", choices=VARIANTS)
    parser.add_argument("--traits", nargs="+")
    parser.add_argument("--base-url", help="Confirmed HTTPS base URL; missing additional files only")
    parser.add_argument("--portal-dir", type=Path, help="Local SSGAC downloads for checksum-verified aliases")
    parser.add_argument("--check-only", action="store_true", help="Validate only; no downloads or links")
    args = parser.parse_args()
    try:
        result = acquire(args.manifest, args.directory, args.variant, args.traits,
                         args.base_url, args.portal_dir, args.check_only,
                         progress=lambda message: print(message, file=sys.stderr, flush=True))
    except (OSError, ValueError, KeyError, EOFError, zlib.error) as error:
        parser.exit(1, str(error) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
