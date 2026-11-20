#!/usr/bin/env python3
"""Verify the pinned SNIPar checkout; clone and install only with --install.

The default command is read-only and performs no network access. Install mode
uses the exact commit recorded in environments/dependencies.json. Install the
declared build dependencies into the chosen Python environment beforehand.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]


class BootstrapError(ValueError):
    pass


def dependency(root: Path) -> dict:
    path = root / "environments/dependencies.json"
    data = json.loads(path.read_text())
    matches = [item for item in data["external_tools"] if item["name"].lower() == "snipar"]
    if len(matches) != 1:
        raise BootstrapError("Expected exactly one SNIPar dependency record")
    record = matches[0]
    if not re.fullmatch(r"[0-9a-f]{40}", record.get("commit", "")):
        raise BootstrapError("SNIPar must be pinned to a complete lowercase 40-character commit ID")
    checkout = Path(record.get("checkout", ""))
    if not checkout.parts or checkout.is_absolute() or ".." in checkout.parts:
        raise BootstrapError("SNIPar checkout must be a repository-relative directory without '..'")
    if not isinstance(record.get("repository"), str) or not record["repository"].startswith("https://"):
        raise BootstrapError("SNIPar repository must be an explicit HTTPS URL")
    return record


def git_output(checkout: Path, *arguments: str) -> str:
    result = subprocess.run(["git", "-C", str(checkout), *arguments], check=True,
                            capture_output=True, text=True)
    return result.stdout.strip()


def verify_checkout(checkout: Path, commit: str) -> None:
    if checkout.is_symlink():
        raise BootstrapError("The SNIPar checkout must be a real directory, not a symlink")
    if not checkout.is_dir() or not (checkout / ".git").exists():
        raise BootstrapError("Pinned SNIPar checkout is missing; use --install to clone and install it")
    top = Path(git_output(checkout, "rev-parse", "--show-toplevel")).resolve()
    if top != checkout.resolve():
        raise BootstrapError("The configured path is not the root of a standalone SNIPar checkout")
    observed = git_output(checkout, "rev-parse", "HEAD")
    if observed != commit:
        raise BootstrapError(f"SNIPar commit mismatch: expected {commit}, observed {observed}; the existing checkout was not changed")
    dirty = git_output(checkout, "status", "--porcelain=v1", "--untracked-files=normal")
    if dirty:
        raise BootstrapError("SNIPar checkout has modified or untracked files; preserve them separately before installing")


def bootstrap(root: Path, install: bool = False, python: str = sys.executable) -> dict:
    root = root.resolve()
    record = dependency(root)
    checkout = root / record["checkout"]
    if not checkout.resolve().is_relative_to(root):
        raise BootstrapError("Configured SNIPar checkout resolves outside the repository")
    cloned = False
    if not checkout.exists():
        if not install:
            raise BootstrapError("Pinned SNIPar checkout is missing; default verification does not clone or install")
        checkout.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "clone", "--no-checkout", "--", record["repository"], str(checkout)], check=True)
        subprocess.run(["git", "-C", str(checkout), "checkout", "--detach", record["commit"]], check=True)
        cloned = True
    verify_checkout(checkout, record["commit"])
    if install:
        subprocess.run([python, "-m", "pip", "install", "--no-deps", "--no-build-isolation", str(checkout)], check=True)
        # Builds can leave untracked files. Never claim the source remains clean
        # unless the same check also passes after installation.
        verify_checkout(checkout, record["commit"])
    return {
        "dependency": "snipar", "repository": record["repository"],
        "commit": record["commit"], "checkout": record["checkout"],
        "clean": True, "cloned": cloned, "installed": install,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--install", action="store_true", help="Explicitly allow cloning the pinned source and installing it")
    parser.add_argument("--python", default=sys.executable, help="Python executable for explicit install mode")
    args = parser.parse_args()
    try:
        print(json.dumps(bootstrap(args.root, args.install, args.python), indent=2))
    except (BootstrapError, OSError, KeyError, json.JSONDecodeError, subprocess.CalledProcessError) as error:
        parser.exit(1, str(error) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
