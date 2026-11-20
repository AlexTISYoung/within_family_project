#!/usr/bin/env python3
"""List manuscript targets, redraw available aggregates, or run an analysis entry point."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
WORKBOOK = ROOT / 'results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx'
AGGREGATES = ROOT / 'results/manuscript'
FIGURES = ('figure_1', 'figure_3', 'figure_4', 'figure_5', 'supplementary_figure_4',
           'supplementary_figure_5', 'supplementary_figure_8', 'supplementary_figure_9')
ANALYSES = {
    'covariance': 'scripts/analysis/run_snipar_coherent_empirical.py',
    'collect-covariance': 'scripts/analysis/collect_empirical_results.py',
    'bolt': 'scripts/analysis/run_bolt_coherent.py',
    'gws': 'gws_comparison/run_gws_coherent.py',
    'compile-simulations': 'scripts/analysis/compile_all_mechanism_simulations.py',
    'pgi': 'workflows/pgi.py',
    'pgi-ratios': 'scripts/fpgs/run_mcs_direct_population_ratios.py',
    'pgi-paired': 'scripts/fpgs/run_mcs_paired_ratio_comparisons.py',
    'compile-pgi': 'scripts/fpgs/compile_mcs_v2_pgi_validation.py',
}


def run(command, environment=None):
    subprocess.run([str(x) for x in command], cwd=ROOT,
                   env=dict(os.environ, **(environment or {})), check=True)


def redraw(args):
    output = args.output.resolve()
    for target in args.targets:
        folder = output / target
        folder.mkdir(parents=True, exist_ok=True)
        env = {'WF_SUBMITTED_TABLES': str(WORKBOOK)}
        print('Regenerating ' + target, flush=True)
        if target == 'figure_1':
            run([sys.executable, ROOT / 'scripts/analysis/build_selected_coherent_figure.py', '--output', folder])
        elif target == 'figure_5':
            run([sys.executable, ROOT / 'scripts/plots/plot_mcs_v2_pgi_validation.py',
                 '--results', AGGREGATES / 'pgi/mcs_v2_pgi_validation_long.csv', '--output-dir', folder,
                 '--effective-n-metadata', WORKBOOK])
        elif target == 'supplementary_figure_4':
            for filename in ('primary_results.tsv', 'figure_selection.tsv'):
                shutil.copy2(AGGREGATES / 'simulations' / filename, folder / filename)
            run([args.rscript, ROOT / 'scripts/plots/plot_all_mechanism_simulations.R', folder])
        else:
            scripts = {
                'figure_3': ('make_h2_plot.R', 'WITHIN_FAMILY_FIGURE_OUT_DIR'),
                'figure_4': ('make_rg_plot.R', 'WITHIN_FAMILY_FIGURE_OUT_DIR'),
                'supplementary_figure_5': ('plot_ldsc_two_metric_correlations.R', 'LDSC_TWO_METRIC_OUT_DIR'),
                'supplementary_figure_8': ('rg_qqplot.R', 'RG_QQPLOT_OUTPUT_DIR'),
                'supplementary_figure_9': ('plot_aafb_bmi_cross_trait_rg_v2.R', 'WITHIN_FAMILY_FIGURE_OUT_DIR'),
            }
            script, variable = scripts[target]
            env[variable] = str(folder)
            env['LDSC_TWO_METRIC_INPUT_TSV'] = str(WORKBOOK)
            run([args.rscript, ROOT / 'scripts/plots' / script], env)
    print('Aggregate redraw complete. External-input figures are listed in config/manuscript_targets.json.')


def summaries(args):
    output = args.output.resolve()
    run([args.rscript, ROOT / 'scripts/analysis/compare_medical_nonbehavioral_traits.R', WORKBOOK, output / 'medical'])
    run([sys.executable, ROOT / 'scripts/analysis/summarize_ldsc_intercepts.py',
         '--workbook', WORKBOOK, '--output', output / 'ldsc_intercepts'])
    run([sys.executable, ROOT / 'scripts/fpgs/summarize_manuscript_pgi.py',
         '--workbook', WORKBOOK, '--output', output / 'pgi_tests'])


def tables(args):
    """Rebuild S3/S11 estimates from retained aggregates; use workbook styling/labels."""
    import pandas as pd
    from openpyxl import load_workbook
    sys.path.insert(0, str(ROOT / 'scripts/analysis'))
    from compile_all_mechanism_simulations import (
        registry, figure_registry, figure_table_data, make_figure_table,
    )

    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    design = registry()
    primary = pd.read_csv(AGGREGATES / 'simulations/primary_results.tsv', sep='\t')
    table = figure_table_data(design, figure_registry(design), primary)
    make_figure_table(output, table, WORKBOOK)
    # The compiler also emits effect audit tables and carries S10 metadata.
    # Keep this target focused on the two tables reconstructed from aggregates.
    with tempfile.TemporaryDirectory(prefix='pgi_table_', dir=output) as scratch:
        run([sys.executable, ROOT / 'scripts/fpgs/compile_mcs_v2_pgi_validation.py',
             '--source-workbook', WORKBOOK,
             '--long-results', AGGREGATES / 'pgi/mcs_v2_pgi_validation_long.csv',
             '--ratio-results', AGGREGATES / 'pgi/direct_population_ratios.tsv',
             '--paired-results', AGGREGATES / 'pgi/paired_ratio_comparisons.tsv',
             '--output-dir', scratch])
        workbook = load_workbook(Path(scratch) / 'Supplementary_Tables_10_11_MCS.xlsx')
        workbook.remove(workbook['Supplementary Table 10'])
        workbook.save(output / 'Supplementary_Table_11_MCS.xlsx')
        workbook.close()
    print('Rebuilt Supplementary Tables 3 and 11 from retained aggregate results.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    sub.add_parser('list', help='List all 43 manuscript targets and their current status')
    for name in ('redraw', 'summaries', 'tables'):
        command = sub.add_parser(name, help='Use the submitted workbook and validated aggregate snapshots')
        command.add_argument('--output', type=Path, default=ROOT / 'processed/reproduction_from_submitted')
        command.add_argument('--rscript', default=shutil.which('Rscript') or 'Rscript')
        if name == 'redraw':
            command.add_argument('--targets', nargs='+', choices=FIGURES, default=list(FIGURES))
    command = sub.add_parser('run', help='Run an external-input analysis; append its own options after --')
    command.add_argument('target', choices=sorted(ANALYSES))
    command.add_argument('arguments', nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if args.command == 'list':
        for target in json.loads((ROOT / 'config/manuscript_targets.json').read_text())['targets']:
            print('{:<31} {}'.format(target['id'], target['status']))
    elif args.command == 'redraw':
        redraw(args)
    elif args.command == 'summaries':
        summaries(args)
    elif args.command == 'tables':
        tables(args)
    else:
        arguments = args.arguments[1:] if args.arguments[:1] == ['--'] else args.arguments
        run([sys.executable, ROOT / ANALYSES[args.target], *arguments])


if __name__ == '__main__':
    main()
