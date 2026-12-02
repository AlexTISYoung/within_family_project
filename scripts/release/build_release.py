#!/usr/bin/env python3
"""Build a deterministic, audited manuscript archive without Git history or data.

This packages the curated working files, including uncommitted changes. It never
stages files, changes branches, rewrites history, or contacts a remote service.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import tarfile
import tempfile

from audit_release import inspect_file

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_NAME = "within-family-manuscript-2026-11-20"
ROOT_FILES = {"README.md", ".gitignore", ".gitattributes", "LICENSE", "LICENSE.md",
              "LICENSE.txt", "CITATION.cff", "Makefile", "pyproject.toml"}
EXCLUDED_ROOTS = {".git", "data", "external", "processed", "scratch", "dist", "manuscript",
                  "snipar_ldscores", ".venv", "venv", "bin", "lib", "lib64"}
EXCLUDED_PARTS = {".git", "__pycache__", ".pytest_cache", ".ipynb_checkpoints", "node_modules",
                  "easyqc_libraries"}
EXCLUDED_NAMES = {".DS_Store", "Rplots.pdf", "pyvenv.cfg", ".pversion"}
CACHE_SUFFIXES = {".pyc", ".pyo", ".nbc", ".nbi", ".log", ".lastlogin"}
ARCHIVE_SUFFIXES = (".zip", ".tar", ".tar.gz", ".tar.bz2", ".tar.xz", ".tgz", ".tbz2", ".txz", ".7z")
SOURCE_SUFFIXES = {".py", ".r", ".sh", ".md", ".json", ".txt"}
RESULT_SUFFIXES = {".json", ".csv", ".tsv", ".xlsx", ".png", ".pdf", ".svg", ".txt", ".md"}

# Root, permitted types, content class. Narrow special cases precede broad ones.
RULES = (
    ("config", {".json", ".py", ".r", ".sh", ".env"}, "configuration"),
    ("environments", {".json", ".txt", ".md"}, "dependency-record"),
    ("docs", {".md", ".svg", ".png", ".pdf"}, "documentation"),
    (".github/workflows", {".yml", ".yaml"}, "validation-workflow"),
    ("scripts", SOURCE_SUFFIXES, "analysis-source"),
    ("workflows", SOURCE_SUFFIXES, "workflow-source"),
    ("tests", SOURCE_SUFFIXES, "synthetic-validation-source"),
    ("gws_comparison", SOURCE_SUFFIXES, "gws-comparison-source"),
    ("simulation_correlate_mechanisms", SOURCE_SUFFIXES, "simulation-source"),
    ("tools/snipar_coherent", SOURCE_SUFFIXES, "coherent-estimator-source"),
    ("results", RESULT_SUFFIXES, "manuscript-result"),
)


class ReleaseError(ValueError):
    pass


def excluded(relative: Path) -> bool:
    parts = relative.parts
    if parts[0] in EXCLUDED_ROOTS or any(part in EXCLUDED_PARTS for part in parts):
        return True
    if relative.as_posix() == "tools/snipar_latest" or relative.as_posix().startswith("tools/snipar_latest/"):
        return True
    if parts[0] == "simulation_correlate_mechanisms" and len(parts) > 1 and parts[1].endswith("results"):
        return True
    if relative.name in EXCLUDED_NAMES or relative.suffix.lower() in CACHE_SUFFIXES:
        return True
    if relative.name.endswith("~") or relative.name.startswith(".nfs"):
        return True
    if relative.as_posix() == "config/paths.local.env" or (parts[0] == "config" and relative.name.endswith(".local.json")):
        return True
    return relative.name.lower().endswith(ARCHIVE_SUFFIXES)


def classify(relative: Path) -> str:
    name = relative.as_posix()
    if name == 'environments/ldsc_compat.patch':
        return 'dependency-compatibility-patch'
    if name in ROOT_FILES:
        return "repository-metadata"
    for prefix, suffixes, category in RULES:
        if name.startswith(prefix + "/"):
            compressed_table = category == "manuscript-result" and name.endswith((".tsv.gz", ".csv.gz"))
            if relative.suffix.lower() in suffixes or compressed_table:
                if category == "manuscript-result" and relative.suffix.lower() == ".md":
                    return "result-documentation"
                return category
            raise ReleaseError(f"Unclassified file type in release scope: {name}")
    raise ReleaseError(f"Unclassified release path: {name}")


def select_files(root: Path) -> list[tuple[str, str]]:
    """Walk explicit roots; never follow or package a symlink."""
    selected = []
    for directory, directories, filenames in os.walk(root, followlinks=False):
        parent = Path(directory)
        retained_directories = []
        for name in sorted(directories):
            path = parent / name
            relative = path.relative_to(root)
            if excluded(relative):
                continue
            if path.is_symlink():
                raise ReleaseError(f"Symlink is not permitted in the release: {relative.as_posix()}")
            retained_directories.append(name)
        directories[:] = retained_directories
        for name in sorted(filenames):
            path = parent / name
            relative = path.relative_to(root)
            if excluded(relative):
                continue
            if path.is_symlink():
                raise ReleaseError(f"Symlink is not permitted in the release: {relative.as_posix()}")
            if not path.is_file():
                raise ReleaseError(f"Nonregular file in release scope: {relative.as_posix()}")
            selected.append((relative.as_posix(), classify(relative)))
    return sorted(selected)


def checksum(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def deterministic_mode(name: str) -> int:
    return 0o755 if name.endswith((".py", ".sh")) else 0o644


def audit_snapshot(snapshot: Path, names: list[str]) -> list[dict[str, str]]:
    return [finding for name in names for finding in inspect_file(snapshot / name, name)]


def build(root: Path, name: str = DEFAULT_NAME, check_only: bool = False) -> dict:
    root = root.resolve()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", name):
        raise ReleaseError("Archive name must contain only letters, digits, dots, underscores and hyphens")
    selected = select_files(root)
    if not selected:
        raise ReleaseError("No classified release files found")
    destination = root / "dist"
    destination.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".release-stage-", dir=destination) as temporary:
        snapshot = Path(temporary)
        entries = []
        for relative, category in selected:
            source = root / relative
            target = snapshot / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target, follow_symlinks=False)
            if target.is_symlink():
                raise ReleaseError(f"Source changed to a symlink while taking the snapshot: {relative}")
            entries.append(dict(path=relative, category=category, bytes=target.stat().st_size,
                                sha256=checksum(target), mode=oct(deterministic_mode(relative))))
        names = [entry["path"] for entry in entries]
        findings = audit_snapshot(snapshot, names)
        if findings:
            raise ReleaseError("Release audit failed:\n" + json.dumps(findings, indent=2))
        metadata = snapshot / "_release"
        metadata.mkdir()
        manifest = {
            "schema_version": 1,
            "release": name,
            "source": "curated working tree; no Git history included",
            "file_count": len(entries),
            "files": entries,
        }
        (metadata / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        (snapshot / "SHA256SUMS").write_text("".join(f"{entry['sha256']}  {entry['path']}\n" for entry in entries))
        names += ["_release/manifest.json", "SHA256SUMS"]
        audit = {"files_checked": len(names) + 1, "findings": [],
                 "scope": "Every file in this archive, including generated metadata"}
        (metadata / "audit.json").write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
        names += ["_release/audit.json"]
        findings = audit_snapshot(snapshot, names)
        if findings:
            raise ReleaseError("Generated release metadata failed audit:\n" + json.dumps(findings, indent=2))
        if check_only:
            return {"release": name, "payload_files": len(entries), "archive_files": len(names), "audit": "passed", "built": False}
        archive = destination / (name + ".tar.gz")
        temporary_archive = snapshot / "archive.tmp"
        with temporary_archive.open("wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed:
                with tarfile.open(fileobj=compressed, mode="w", format=tarfile.USTAR_FORMAT) as bundle:
                    for relative in sorted(names):
                        path = snapshot / relative
                        info = tarfile.TarInfo(name + "/" + relative)
                        info.size = path.stat().st_size
                        info.mode = deterministic_mode(relative)
                        info.uid = info.gid = info.mtime = 0
                        info.uname = info.gname = ""
                        with path.open("rb") as handle:
                            bundle.addfile(info, handle)
        archive_sha = checksum(temporary_archive)
        temporary_archive.replace(archive)
        (destination / (archive.name + ".sha256")).write_text(f"{archive_sha}  {archive.name}\n")
        return {"release": name, "payload_files": len(entries), "archive_files": len(names),
                "audit": "passed", "built": True, "archive": "dist/" + archive.name,
                "sha256": archive_sha, "bytes": archive.stat().st_size}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--name", default=DEFAULT_NAME)
    parser.add_argument("--check", action="store_true", help="Classify and audit the staged snapshot without creating an archive")
    args = parser.parse_args()
    try:
        print(json.dumps(build(args.root, args.name, args.check), indent=2))
    except (ReleaseError, OSError, tarfile.TarError) as error:
        parser.exit(1, str(error) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
