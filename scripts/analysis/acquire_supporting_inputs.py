#!/usr/bin/env python3
"""Download and verify the manuscript's BOLT, GWS and fixed reference files."""
import argparse
import json
from pathlib import Path
import sys

from acquire_additional_meta_inputs import RANGE_CHUNK, download, https_url, verify

ROOT = Path(__file__).resolve().parents[2]
BASE_URL = 'https://pub-41ed9b516d984b629d91877ed37bc766.r2.dev/'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, default=ROOT / 'data/bolt_gws')
    parser.add_argument('--base-url', default=BASE_URL)
    parser.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    base_url = https_url(args.base_url)
    entries = (json.loads((ROOT / 'config/bolt_gws_inputs.json').read_text())['files'] +
               json.loads((ROOT / 'config/supporting_inputs.json').read_text())['files'])
    directory = args.directory.expanduser().resolve()
    for entry in entries:
        relative = Path(entry['path'])
        if (relative.is_absolute() or '..' in relative.parts or
                relative.parts[0] not in ('bolt', 'gws', 'reference')):
            raise ValueError('Invalid input path: ' + entry['path'])
        target = directory / relative
        if not target.parent.resolve().is_relative_to(directory):
            raise ValueError('Input parent directory leaves the selected directory')
        checked = dict(entry, kind='additional_files')
        if checked['bytes'] > RANGE_CHUNK:
            checked['range_bytes'] = RANGE_CHUNK
        if target.exists():
            print('Verifying', relative, file=sys.stderr, flush=True)
            verify(target, checked)
        elif args.check_only:
            raise ValueError('Missing input: ' + entry['path'])
        else:
            print('Downloading and verifying', relative, file=sys.stderr, flush=True)
            download(checked, target, base_url)
    print(json.dumps({'verified_files': len(entries), 'directory': str(directory)}, indent=2))


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, KeyError) as error:
        sys.exit(str(error))
