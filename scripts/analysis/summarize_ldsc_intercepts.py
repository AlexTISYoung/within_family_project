#!/usr/bin/env python3
"""Reproduce the submitted one-sided LDSC intercept tests from Table S4."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import norm

from collect_empirical_results import bh

ROOT = Path(__file__).resolve().parents[2]


def summarize(workbook):
    book = load_workbook(workbook, read_only=True, data_only=True)
    sheet = book['Supplementary Table 4']
    if sheet['AC2'].value != 'Direct' or sheet['AG2'].value != 'Population':
        raise ValueError('Expected the submitted Table S4 intercept layout')
    rows = []
    for row in sheet.iter_rows(min_row=3, values_only=True):
        if not isinstance(row[2], (int, float)) or row[2] < 5000:
            continue
        for effect, j in [('direct', 28), ('population', 32)]:
            estimate, se = row[j:j+2]
            if not all(isinstance(x, (int, float)) and np.isfinite(x) for x in (estimate, se)) or se <= 0:
                raise ValueError(f'Invalid intercept for {row[0]} / {effect}')
            z = (estimate - 1) / se
            rows.append(dict(phenotype=row[0], effect=effect, intercept=estimate, se=se,
                             z=z, p=norm.sf(z)))
    book.close()
    frame = pd.DataFrame(rows)
    if frame.duplicated(['phenotype', 'effect']).any():
        raise ValueError('Duplicate phenotype/effect')
    summary = {}
    for effect in ('direct', 'population'):
        selected = frame.effect == effect
        if selected.sum() != 32:
            raise ValueError('Expected 32 eligible phenotypes per effect family')
        frame.loc[selected, 'q_bh'] = bh(frame.loc[selected, 'p'])
        summary[effect] = dict(n_tests=int(selected.sum()),
                               n_significant=int((frame.loc[selected, 'q_bh'] < .05).sum()))
    return frame, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workbook', type=Path, default=ROOT / 'results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    frame, summary = summarize(args.workbook)
    args.output.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.output / 'intercept_tests.tsv', sep='\t', index=False)
    (args.output / 'intercept_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary))


if __name__ == '__main__':
    main()
