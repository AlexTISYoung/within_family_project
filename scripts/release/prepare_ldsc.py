#!/usr/bin/env python3
"""Verify or explicitly apply the recorded LDSC compatibility patch.

Clone and check out the pinned public source first. This helper never downloads,
installs, resets, commits or publishes anything.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prepare(checkout, apply=False):
    checkout = Path(checkout).expanduser().resolve()
    manifest = json.loads((ROOT / 'environments/ldsc_compatibility.json').read_text())
    patch = ROOT / manifest['patch']
    if digest(patch) != manifest['patch_sha256']:
        raise ValueError('LDSC compatibility patch checksum differs from its manifest')
    git = lambda *args: subprocess.check_output(['git', '-C', str(checkout), *args], text=True).strip()
    if git('rev-parse', 'HEAD') != manifest['commit']:
        raise ValueError('LDSC checkout is not at the recorded commit')
    allowed = {entry['path'] for entry in manifest['files']}
    changed = set(git('diff', '--name-only', 'HEAD').splitlines())
    if changed - allowed or git('ls-files', '--others', '--exclude-standard'):
        raise ValueError('LDSC checkout contains unrelated local changes; nothing was changed')
    actual = {entry['path']: digest(checkout / entry['path']) for entry in manifest['files']}
    patched = all(actual[entry['path']] == entry['patched_sha256'] for entry in manifest['files'])
    if not patched:
        pristine = all(actual[entry['path']] == entry['upstream_sha256'] for entry in manifest['files'])
        if not pristine:
            raise ValueError('LDSC source differs from both the pinned upstream and recorded patched files')
        if not apply:
            raise ValueError('The pinned source is unpatched; rerun with --apply to apply the recorded patch')
        subprocess.run(['git', '-C', str(checkout), 'apply', '--check', str(patch)], check=True)
        subprocess.run(['git', '-C', str(checkout), 'apply', str(patch)], check=True)
    for entry in manifest['files']:
        if digest(checkout / entry['path']) != entry['patched_sha256']:
            raise ValueError('Patched LDSC source checksum mismatch: ' + entry['path'])
    return dict(repository=manifest['repository'], commit=manifest['commit'],
                patch_sha256=manifest['patch_sha256'], patched_files_verified=len(manifest['files']),
                patch_applied=bool(apply and not patched))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkout', type=Path)
    parser.add_argument('--apply', action='store_true', help='Apply only to a verified pristine pinned checkout')
    args = parser.parse_args()
    try:
        print(json.dumps(prepare(args.checkout, args.apply), indent=2))
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, str(error) + '\n')


if __name__ == '__main__':
    main()
