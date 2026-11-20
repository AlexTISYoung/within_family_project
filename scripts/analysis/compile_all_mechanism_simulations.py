#!/usr/bin/env python3
"""Collate, audit and document all retained biological-mechanism simulations."""

import argparse
from copy import copy
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

from manuscript_helpers import excel, singular_dn
from run_joint_mechanism_simulations import PROFILES
from compile_structure_selection_ascertainment import LABELS as FACTORIAL_LABELS

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'processed/all_mechanism_simulations_20260908'
SIMPLE = ROOT / 'processed/snipar_coherent_old_finn_ukb_20260907/simulations'
JOINT = ROOT / 'processed/mechanism_plausibility_20260908'
PILOT = ROOT / 'processed/stratification_only_pilot_20260908'
FACTORIAL = ROOT / 'processed/structure_selection_ascertainment_20260908'
PRIMARY = ['r_direct_population', 'r_direct_avg_NTC', 'sqrt_var_ratio_population_direct']
# These identify saved submitted runs, not the code currently in this checkout.
# They are accepted only with --provenance-mode submitted-historical.
HISTORICAL_KERNEL_HASHES = {
    'A': 'bbc215e63fcdb7e2f7009d48a28f7dc0c521bf7d84ee5eea03ce31fa2ddb2c2e',
    'B': 'bbc215e63fcdb7e2f7009d48a28f7dc0c521bf7d84ee5eea03ce31fa2ddb2c2e',
    'C': 'bbc215e63fcdb7e2f7009d48a28f7dc0c521bf7d84ee5eea03ce31fa2ddb2c2e',
    'D': 'd08566d4c79620cef5fe105641fda11e41c37da7a61e341335b83098e9cb73e8',
}
GROUPS = {'A': 'Single-mechanism benchmarks', 'B': 'AM and selection sensitivities',
          'C': 'Stratification-only pilot', 'D': 'Stratification interaction experiment'}
TABLE_TEMPLATE = ROOT / 'results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx'
FIGURE_GROUPS = [
    ("A", "A  Initial scenarios", [f"A{i}" for i in range(1, 9)]),
    ("B", "B  Assortative mating and stabilizing selection", [f"B{i}" for i in range(1, 13)]),
    ("C", "C  Stratification pilot", ["C1", "C2"]),
    ("D", "D  Stratification selection and ascertainment", [f"D{i}" for i in range(1, 9)]),
]
FIGURE_OMISSIONS = {}


def mechanism_names(row):
    names = []
    if row.mating:
        names.append('AM')
    if row.fst:
        names.append('PS')
    if pd.notna(row.selection):
        names.append('SS')
    if row.ige:
        names.append('IGE')
    if row.ascertainment:
        names.append('Asc.')
    return names


def figure_registry(design):
    """Select display rows by design, never by their estimated results."""
    rows = []
    indexed = design.set_index('id', drop=False)
    for group, heading, ids in FIGURE_GROUPS:
        for sid in ids:
            row = indexed.loc[sid]
            names = mechanism_names(row)
            params = []
            if row.mating:
                params.append(f'r_AM = {row.mating:.2f}')
            if row.fst:
                params.extend([f'F_ST = {row.fst:g}', f'e0 = {row.environment_fraction:.2f}'])
            if pd.notna(row.selection):
                params.append(f'V_S = {row.selection:g}' + (' V_P,0' if row.group == 'D' else ''))
            if row.ige:
                params.extend([f'v_I = {row.ige:.2f}', f'r_I = {row.rho:+.2f}' if row.rho else 'r_I = 0'])
            if row.h2 != .5:
                params.append(f'h0\u00b2 = {row.h2:g}')
            prefix = row.label.replace("\n", " ") if not names else " + ".join(names)
            if row.ascertainment and not params:
                label = "Offspring phenotype > median"
            elif params:
                split = 2 if row.mating or row.fst else 1
                label = prefix + ": " + "; ".join(params[:split])
                if len(params) > split:
                    label += "\n" + "; ".join(params[split:])
            else:
                label = prefix
            rows.append(dict(id=sid, included=True, figure_order=len(rows)+1,
                             figure_group=group, figure_group_label=heading,
                             figure_label=label, mechanisms=' + '.join(names) or 'DGE only',
                             omission_reason=''))
    for sid, reason in FIGURE_OMISSIONS.items():
        rows.append(dict(id=sid, included=False, figure_order=np.nan, figure_group='',
                         figure_group_label='', figure_label='', mechanisms='', omission_reason=reason))
    result = pd.DataFrame(rows)
    assert result.id.is_unique and set(result.id) == set(design.id)
    return result


def table_description(row):
    params = [f'h2={row.h2:g}']
    if row.mating:
        params.append(f'target mate correlation={row.mating:g}')
    if pd.notna(row.selection):
        params.append(f'V_S={row.selection:g}' + (' x initial V_P' if row.group == 'D' else ' (nominal phenotype units)'))
    if row.ige:
        params.extend([f'combined parental IGE variance/DGE variance={row.ige:g}',
                       f'direct-indirect effect correlation={row.rho:g}'])
    if row.fst:
        params.extend([f'initial Fst={row.fst:g}', f'initial environmental fraction={row.environment_fraction:g}'])
    params.append('offspring above pooled median' if row.ascertainment else 'all offspring')
    return '; '.join(params)


def figure_table_data(design, selection, primary):
    rows = []
    included = selection[selection.included].merge(design, on='id', validate='one_to_one')
    values = primary.set_index(['id', 'metric'])
    for row in included.sort_values('figure_order').itertuples():
        result = dict(id=row.id, figure_order=int(row.figure_order), group=row.figure_group_label,
                      scenario=row.mechanisms, description=table_description(row), n_replicates=5)
        for metric in PRIMARY:
            value = values.loc[(row.id, metric)]
            assert value.n_finite == 5
            result[metric+'_mean'] = value.mean_estimate
            result[metric+'_mcse'] = value.monte_carlo_se
        rows.append(result)
    return pd.DataFrame(rows)


def make_figure_table(out, table, template):
    """Copy the supplied table's styles, not its estimates or obsolete notes."""
    from openpyxl import Workbook, load_workbook
    from openpyxl.comments import Comment
    from openpyxl.styles import Alignment
    from openpyxl.utils import get_column_letter

    source_hash = file_hash(template)
    source = load_workbook(template)
    original = source['Supplementary Table 3']
    if original['A2'].value != 'Scenario' or original['C2'].value != 'Mean estimate':
        raise ValueError('Expected submitted Supplementary Table 3 layout')
    workbook = Workbook()
    workbook.loaded_theme = source.loaded_theme
    sheet = workbook.active
    sheet.title = 'Supplementary Table 3'

    def cell(row, col, value, reference):
        target = sheet.cell(row, col, value)
        for attr in ('font', 'fill', 'border', 'alignment', 'protection', 'number_format'):
            setattr(target, attr, copy(getattr(original[reference], attr)))
        return target

    headings = ['Simulation parameters', 'Direct-population correlation',
                'Direct-average NTC correlation', 'RMS population/DGE magnitude ratio']
    for col, title in zip((1, 3, 5, 7), headings):
        cell(1, col, title, 'A1')
        sheet.merge_cells(start_row=1, start_column=col, end_row=1, end_column=col+1)
    for col, title in enumerate(['Scenario', 'Description'] + ['Mean estimate', 'Monte Carlo SE']*3, 1):
        cell(2, col, title, 'A2')
    sheet.row_dimensions[1].height = 33
    sheet.row_dimensions[2].height = 30
    current_group, line = None, 3
    for row in table.itertuples():
        if row.group != current_group:
            heading = cell(line, 1, row.group, 'A2')
            heading.alignment = Alignment(horizontal='left', vertical='center')
            sheet.merge_cells(start_row=line, start_column=1, end_row=line, end_column=8)
            sheet.row_dimensions[line].height = 24
            current_group = row.group
            line += 1
        scenario = 'Direct effects only' if row.scenario == 'DGE only' else row.scenario
        cell(line, 1, row.id + '. ' + scenario, 'A4')
        cell(line, 2, row.description, 'B4')
        for i, metric in enumerate(PRIMARY):
            for j, suffix in enumerate(('_mean', '_mcse')):
                value = getattr(row, metric+suffix)
                target = cell(line, 3+2*i+j, float(value) if np.isfinite(value) else 'NA', 'C4')
                target.alignment = Alignment(horizontal='center', vertical='center')
                target.number_format = '0.0000'
                if not np.isfinite(value):
                    target.comment = Comment('Undefined by the generating model: no systematic NTC variance '
                                             'in the neutral DGE-only condition.', 'Within-family GWAS project')
        sheet.row_dimensions[line].height = 16 * max(2, int(np.ceil(len(row.description)/66))) + 8
        line += 1
    note = ('Note. Simulations used SNIPar with extensions for structure and selection; non-sampling '
            'moments were estimated using the coherent sampling-error-corrected covariance estimator '
            '(Supplementary Note). Rows are ordered as in the simulation figure. '
            'DGE, direct genetic effect; NTC, non-transmitted coefficient; RMS, root mean-square; '
            'AM, assortative mating; PS, population stratification; SS, stabilizing selection; '
            'IGE, indirect genetic effect; Asc., above-median ascertainment. Population effects P=D+N, '
            'where N is the average of paternal and maternal NTCs. The RMS ratio is sqrt[Var(P)/Var(D)] '
            'using non-sampling variances. Estimates are arithmetic means of five replicate estimates; '
            'Monte Carlo SE is their empirical SD/sqrt(5), not a within-replicate jackknife SE. '
            'The figure shows mean +/-1.96 Monte Carlo SE. NA denotes an undefined DGE-NTC correlation '
            'under the neutral generating model. Each replicate began with 5,000 two-offspring families '
            'and 1,000 unlinked causal SNPs; ascertainment retained 5,000 of the 10,000 offspring. '
            'h2 is initial direct genetic variance on the nominal unit phenotype scale, not necessarily '
            'final heritability. V_S is the fixed Gaussian selection variance parameter; only D rows '
            'multiply it by realized initial phenotypic variance V_P. Fst measures population allele-frequency '
            'differentiation. Environmental fraction means Var(E_group)/Var(Y), not regression R-squared. '
            'Genetic and environmental coefficients stayed fixed during evolution. The Supplementary Note '
            'gives breeding populations and generations; IDs refer to its full design key.')
    footnote = cell(line, 1, note, 'A9')
    note_font = copy(original['A9'].font)
    note_font.sz = 11
    footnote.font = note_font
    sheet.merge_cells(start_row=line, start_column=1, end_row=line+5, end_column=8)
    for r in range(line, line+6):
        sheet.row_dimensions[r].height = 32
    sheet.column_dimensions['A'].width = 25
    sheet.column_dimensions['B'].width = 72
    for col in range(3, 9):
        sheet.column_dimensions[get_column_letter(col)].width = 17
    sheet.sheet_view.showGridLines = False
    sheet.sheet_view.zoomScale = 85
    sheet.freeze_panes = 'C3'
    sheet.print_title_rows = '1:2'
    sheet.print_area = f'A1:H{line+5}'
    sheet.page_setup.orientation = 'landscape'
    sheet.page_setup.paperSize = sheet.PAPERSIZE_A3
    sheet.page_setup.fitToWidth = 1
    sheet.page_setup.fitToHeight = 0
    sheet.sheet_properties.pageSetUpPr.fitToPage = True
    filename = out/'Supplementary_Table_3_simulations_updated.xlsx'
    workbook.save(filename)
    source.close()
    assert file_hash(template) == source_hash
    return dict(table_scenarios=len(table), table_statistics=3,
                table_template=Path(template).name, table_template_sha256=source_hash)


def registry():
    rows = []
    def add(group, scenario, label, **kwargs):
        number = 1 + sum(row['group'] == group for row in rows)
        row = dict(id=group+str(number), group=group, group_label=GROUPS[group], scenario=scenario,
                   label=label, h2=.5, mating=0., selection=None, selection_units='none',
                   ige=0., rho=None, fst=0., environment_fraction=0., ascertainment=False,
                   breeding_pairs=5000, generations='one-generation structure / native random-mating baseline',
                   n_offspring=10000, n_replicates=5, null_ntc=False)
        row.update(kwargs)
        if row['ascertainment']:
            row['n_offspring'] = 5000
        rows.append(row)
    add('A', 'direct_only', 'DGE-only control', null_ntc=True, generations='initial random mating + 1 random-mating generation')
    add('A', 'assortative_mating', 'AM (mate r = 0.50)', mating=.5, generations='initial random mating + 20 AM generations')
    add('A', 'ige_positive', 'IGE (v = 0.25, r = +0.50)', ige=.25, rho=.5)
    add('A', 'ige_negative', 'IGE (v = 0.25, r = -0.50)', ige=.25, rho=-.5)
    add('A', 'population_stratification', 'PS (Fst = 0.01; env. 30%)', fst=.01, environment_fraction=.30)
    add('A', 'above_median_ascertainment', 'Asc. + IGE (v = 0.10, r = 0)', ige=.10, rho=0., ascertainment=True)
    for row in rows:
        if row['scenario'] in ('ige_positive', 'ige_negative', 'above_median_ascertainment'):
            row['generations'] = 'initial random mating + 1 random-mating generation'
    add('A', 'stabilizing_selection', 'Strong SS (V_S = 0.25)', selection=.25,
        selection_units='fixed phenotype-variance units; initial nominal variance 1', breeding_pairs=20000, generations='20 selection generations')
    add('A', 'selection_neutral_control', 'Neutral control for strong SS', null_ntc=True,
        breeding_pairs=20000, generations='20 neutral generations')
    labels = ['Height: neutral control', 'Height: AM', 'Height: SS', 'Height: AM + SS',
              'EA: AM (mate r = 0.35)', 'EA: AM + SS', 'EA: AM + SS + positive IGE',
              'EA: AM + SS + uncorrelated IGE', 'EA: AM + SS + positive IGE\n+ ascertainment',
              'EA: stronger AM + SS\n+ positive IGE', 'BMI: AM + SS', 'SS (V_S = 20)\n+ uncorrelated IGE']
    for (scenario, cfg), label in zip(PROFILES.items(), labels):
        add('B', scenario, label, **{k:cfg[k] for k in ('h2', 'mating', 'selection', 'ige', 'rho')},
            selection_units='fixed phenotype-variance units; initial nominal variance 1' if cfg['selection'] else 'none',
            ascertainment=bool(cfg.get('ascertain')), null_ntc=scenario == 'height_neutral',
            breeding_pairs=20000, generations='random-mating warm-up + 20 generations')
    add('C', 'control', 'DGE-only pilot control', null_ntc=True, generations='single-generation structure generator')
    add('C', 'stratification', 'PS (Fst = 0.001; env. 20%)', fst=.001,
        environment_fraction=.20, generations='single-generation structure generator')
    for scenario, label in FACTORIAL_LABELS.items():
        p, s, a = [int(token[1]) for token in scenario.split('_')]
        short = {'p0_s0_a0':'DGE-only control', 'p1_s0_a0':'PS', 'p0_s1_a0':'SS',
                 'p1_s1_a0':'PS + SS', 'p0_s0_a1':'Ascertainment', 'p1_s0_a1':'PS + ascertainment',
                 'p0_s1_a1':'SS + ascertainment', 'p1_s1_a1':'PS + SS + ascertainment'}[scenario]
        add('D', scenario, short, selection=30. if s else None,
            selection_units='multiple of realized initial phenotypic variance' if s else 'none',
            fst=.001 if p else 0., environment_fraction=.20 if p else 0., ascertainment=bool(a),
            breeding_pairs=40000, generations='20 generations', null_ntc=scenario == 'p0_s0_a0')
    result = pd.DataFrame(rows)
    assert len(result) == 30 and result.id.is_unique
    return result


def source_roots(simple=SIMPLE, joint=JOINT, pilot=PILOT, factorial=FACTORIAL):
    return {'A':Path(simple), 'B':Path(joint)/'simulations',
            'C':Path(pilot), 'D':Path(factorial)/'analyses'}


def source_directory(row, replicate, roots=None):
    roots = source_roots() if roots is None else roots
    return roots[row.group] / row.scenario / f'replicate_{replicate:02d}'


def file_hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verify_kernel(hashes, group, mode='current'):
    recorded = [value for name, value in hashes.items() if Path(name).name == 'estimator.py']
    if len(recorded) != 1:
        raise ValueError('Expected exactly one recorded estimator.py SHA-256')
    if mode == 'current':
        expected = file_hash(ROOT/'tools/snipar_coherent/estimator.py')
        # Verify other recorded estimator components as well when present.
        for name, value in hashes.items():
            if Path(name).name in ('correlate.py', 'fast_kernels.py'):
                if file_hash(ROOT/'tools/snipar_coherent'/Path(name).name) != value:
                    raise ValueError('Recorded estimator component differs from checked-in code: ' + Path(name).name)
    elif mode == 'submitted-historical':
        expected = HISTORICAL_KERNEL_HASHES[group]
    else:
        raise ValueError('Unknown provenance mode: ' + mode)
    if recorded[0] != expected:
        raise ValueError('Recorded estimator.py SHA-256 does not match ' + mode + ' provenance')
    return recorded[0]


def resolve_ldscore(directory, recorded):
    """Prefer a portable sidecar, then an available recorded or rebased input."""
    recorded = Path(recorded)
    candidates = [directory/recorded.name, directory/recorded, recorded]
    # Older runs recorded absolute paths from a different checkout.
    for anchor in ('simulation_correlate_mechanisms', 'processed'):
        if anchor in recorded.parts:
            candidates.append(ROOT.joinpath(*recorded.parts[recorded.parts.index(anchor):]))
    for path in candidates:
        if path.is_file():
            return path
    raise FileNotFoundError('LD-score input unavailable; copy ' + recorded.name +
                            ' into the replicate output directory ' + str(directory))


def read_run(row, replicate, roots=None, provenance_mode='current'):
    directory = source_directory(row, replicate, roots)
    status = json.loads((directory / 'status.json').read_text())
    assert status['stage'] == 'complete'
    diag = json.loads((directory / 'coherent_diagnostics.json').read_text())
    point = pd.read_csv(directory / 'coherent_corrs.txt', sep='\t').set_index('correlation')
    delete = pd.read_csv(directory / 'coherent_delete.txt', sep='\t')[point.index]
    assert point.index.is_unique and len(point) == 14 and len(delete) == 100
    assert diag['converged'] and diag['jackknife'] == 'refit' and diag['n_blocks'] == 100
    assert diag['input']['mode'] == 'parental' and diag['input']['effect_scale'] == 'per-allele'
    assert diag['input']['ld_weight'] == 'inverse' and diag['input']['min_maf'] == .05
    assert diag['input']['corr_filter'] in (None, 6.)
    if row.group == 'A':
        manifest = json.loads((directory / 'run_manifest.json').read_text())
        hashes = manifest['estimator_sha256']
    elif row.group in ('B', 'C'):
        manifest = json.loads((directory / 'config.json').read_text())
        hashes = manifest['source_sha256']
    else:
        hashes = status['source_sha256']
    core_hash = verify_kernel(hashes, row.group, provenance_mode)
    if row.group == 'D' and provenance_mode == 'submitted-historical':
        assert diag['linear_algebra_backend'] == 'numpy'
    se = np.sqrt(.99 * np.sum((delete.to_numpy() - delete.to_numpy().mean(axis=0)) ** 2, axis=0))
    se[~np.isfinite(point.est)] = np.nan
    np.testing.assert_allclose(se, point.SE, atol=1e-11, rtol=1e-8, equal_nan=True)
    for data in (point.est, delete):
        np.testing.assert_allclose(data['var_population'], data['var_direct'] + data['var_avg_NTC']
                                   + 2 * data['cov_direct_avg_NTC'], rtol=1e-9, atol=1e-12)
        np.testing.assert_allclose(data['sqrt_var_ratio_population_direct'],
                                   np.sqrt(data['var_population']/data['var_direct']), rtol=1e-9, atol=1e-10)
    expanded = pd.read_csv(directory / 'coherent_covariance.tsv', sep='\t', index_col=0)
    full_dn_singular = singular_dn(expanded.loc[['direct','avg_NTC'],['direct','avg_NTC']].to_numpy())
    basis = pd.read_csv(directory / 'coherent_basis_covariance.tsv', sep='\t', index_col=0).to_numpy()
    eigenvalues = np.linalg.eigvalsh(basis)
    assert eigenvalues.min() >= -1e-10 * np.abs(eigenvalues).max()
    if len(diag['input']['ldscore_files']) != 1:
        raise ValueError('Expected one independent-SNP LD-score file per simulation')
    ld_path = resolve_ldscore(directory, diag['input']['ldscore_files'][0])
    ld = pd.read_csv(ld_path, sep=r'\s+')
    assert (ld.L2 == 1).all()
    audit = dict(id=row.id, group=row.group, scenario=row.scenario, replicate=replicate,
                 n_snps=diag['n_snps'], blocks=100, converged=True,
                 all_SEs_verified=True, covariance_identity_verified=True,
                 full_basis_boundary=diag['boundary'], full_dn_singular=full_dn_singular,
                 boundary_deletions=diag['jackknife_boundary_count'],
                 corr_filter_used=diag['input']['corr_filter'],
                 source_directory=str(Path(row.scenario)/directory.name),
                 provenance_mode=provenance_mode,
                 linear_algebra_backend=diag.get('linear_algebra_backend', 'not_recorded'),
                 ldscore_file=ld_path.name, ldscore_sha256=file_hash(ld_path),
                 point_sha256=file_hash(directory / 'coherent_corrs.txt'),
                 delete_sha256=file_hash(directory / 'coherent_delete.txt'), estimator_sha256=core_hash)
    return point, audit


def collect(design, roots=None, provenance_mode='current'):
    results, audits = [], []
    for row in design.itertuples():
        for replicate in range(1, 6):
            point, audit = read_run(row, replicate, roots, provenance_mode)
            audits.append(audit)
            for metric, values in point.iterrows():
                results.append(dict(id=row.id, group=row.group, scenario=row.scenario, replicate=replicate,
                                    metric=metric, estimate=values.est, jackknife_se=values.SE,
                                    full_dn_singular=audit['full_dn_singular'],
                                    undefined_by_model=row.null_ntc and metric == 'r_direct_avg_NTC'))
    replicates = pd.DataFrame(results)
    summaries = []
    for (sid, metric), group in replicates.groupby(['id', 'metric'], sort=False):
        finite = group.estimate[np.isfinite(group.estimate)]
        mcse = finite.std(ddof=1) / np.sqrt(len(finite))
        undefined = bool(group.undefined_by_model.iloc[0])
        summaries.append(dict(id=sid, metric=metric, mean_estimate=finite.mean(), monte_carlo_se=mcse,
                              ci_lower=finite.mean()-1.959963984540054*mcse,
                              ci_upper=finite.mean()+1.959963984540054*mcse,
                              n_finite=len(finite), n_replicates=len(group),
                              full_dn_singular_replicates=int(group.full_dn_singular.sum()),
                              n_finite_jackknife_se=int(np.isfinite(group.jackknife_se).sum()),
                              undefined_by_model=undefined))
    summary = design.merge(pd.DataFrame(summaries), on='id', validate='one_to_many')
    assert len(replicates) == 2100 and len(audits) == 150
    assert (summary.n_replicates_y == 5).all()
    summary = summary.drop(columns='n_replicates_x').rename(columns={'n_replicates_y':'n_replicates'})
    return replicates, summary, pd.DataFrame(audits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--table-template', type=Path, default=TABLE_TEMPLATE)
    parser.add_argument('--simple-root', type=Path, default=SIMPLE)
    parser.add_argument('--joint-root', type=Path, default=JOINT)
    parser.add_argument('--pilot-root', type=Path, default=PILOT)
    parser.add_argument('--factorial-root', type=Path, default=FACTORIAL)
    parser.add_argument('--provenance-mode', choices=('current', 'submitted-historical'), default='current',
                        help='Verify against checked-in estimator code, or explicitly audit the recorded submitted kernels.')
    parser.add_argument('--rscript', default='Rscript', help='Rscript executable on PATH or explicit executable path')
    parser.add_argument('--skip-plots', action='store_true', help='Compile and audit tables without rendering the figure')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    design = registry()
    roots = source_roots(args.simple_root, args.joint_root, args.pilot_root, args.factorial_root)
    replicate, summary, audit = collect(design, roots, args.provenance_mode)
    primary = summary[summary.metric.isin(PRIMARY)].copy()
    primary.loc[primary.undefined_by_model, ['mean_estimate','monte_carlo_se','ci_lower','ci_upper']] = np.nan
    selection = figure_registry(design)
    table = figure_table_data(design, selection, primary)
    for name, frame in [('scenario_design',design), ('replicate_results',replicate), ('summary_results',summary),
                        ('primary_results',primary), ('validation',audit),
                        ('figure_selection',selection), ('figure_table_data',table)]:
        frame.to_csv(args.output / (name+'.tsv'), sep='\t', index=False, na_rep='NA')
    excel(args.output/'All_simulation_scenarios.xlsx', {'Primary results':primary, 'Scenario design':design,
        'Figure results':table, 'Figure selection':selection,
        'All statistics':summary, 'Replicate estimates':replicate, 'Validation':audit})
    table_status = make_figure_table(args.output, table, args.table_template)
    plot = ROOT/'scripts/plots/plot_all_mechanism_simulations.R'
    if not args.skip_plots:
        subprocess.run([args.rscript,str(plot),str(args.output)], check=True)
    status = dict(complete=True, scenarios=30, analyses=150, jackknife_deletions=15000,
                  all_SEs_verified=True, covariance_identity_verified=True,
                  provenance_mode=args.provenance_mode,
                  checked_in_estimator_sha256=file_hash(ROOT/'tools/snipar_coherent/estimator.py'),
                  recorded_kernel_sha256=sorted(audit.estimator_sha256.unique()),
                  plots_rendered=not args.skip_plots,
                  figure_scenarios=len(table),
                  figure_omitted=list(FIGURE_OMISSIONS), **table_status)
    (args.output/'validation_summary.json').write_text(json.dumps(status,indent=2)+'\n')
    # Record hashes without copying obsolete code snapshots into release outputs.
    sources = [Path(__file__), plot, ROOT/'tools/snipar_coherent/estimator.py']
    (args.output/'compiler_source_manifest.json').write_text(json.dumps([
        dict(filename=path.name, sha256=file_hash(path)) for path in sources
    ], indent=2)+'\n')
    print(json.dumps(status,indent=2))


if __name__ == '__main__':
    main()
