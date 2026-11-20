#!/usr/bin/env python3
"""Copy an Office file without Excel's machine-local absolute-folder metadata.

Only the absPath extension element is removed. All worksheet, drawing, style,
formula and other ZIP members are preserved byte for byte.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import zipfile
from pathlib import Path

ABS_PATH = re.compile(rb'<(?:[A-Za-z_][\w.-]*:)?absPath\b[^>]*(?:/>|>.*?</(?:[A-Za-z_][\w.-]*:)?absPath>)', re.DOTALL)


def sanitize(source: Path, destination: Path):
    if source.resolve() == destination.resolve():
        raise ValueError('Use a distinct destination; preserve the supplied original')
    changed = []
    with zipfile.ZipFile(source) as original, zipfile.ZipFile(destination, 'w') as output:
        for member in original.infolist():
            content = original.read(member.filename)
            cleaned = ABS_PATH.sub(b'', content) if member.filename == 'xl/workbook.xml' else content
            if cleaned != content:
                changed.append(member.filename)
            output.writestr(member, cleaned)
    with zipfile.ZipFile(source) as original, zipfile.ZipFile(destination) as output:
        assert original.namelist() == output.namelist()
        for name in original.namelist():
            if name not in changed:
                assert original.read(name) == output.read(name), name
    return dict(source_file=source.name, source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                release_file=destination.name, release_sha256=hashlib.sha256(destination.read_bytes()).hexdigest(),
                modified_members=changed, worksheet_and_style_members_unchanged=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('destination', type=Path)
    parser.add_argument('--receipt', type=Path)
    args = parser.parse_args()
    receipt = sanitize(args.source, args.destination)
    if args.receipt:
        args.receipt.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
