import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/analysis'))
import compile_all_mechanism_simulations as report


def test_registry_preserves_different_ascertainment_designs():
    design = report.registry().set_index('id')
    assert len(design) == 30
    assert design.groupby('group').size().to_dict() == dict(A=8,B=12,C=2,D=8)
    assert design.loc['A6','ige'] == .1 and design.loc['A6','rho'] == 0
    assert design.loc['D5','ige'] == 0
    assert design.loc['A6','ascertainment'] and design.loc['D5','ascertainment']
    assert (design[design.ascertainment].n_offspring == 5000).all()
    assert (design[~design.ascertainment].n_offspring == 10000).all()
    assert design.loc['A5','fst'] == .01 and design.loc['C2','fst'] == .001
    assert design.loc['A7','selection'] == .25 and design.loc['D3','selection'] == 30
    assert set(design[design.null_ntc].index) == {'A1','A8','B1','C1','D1'}


def test_saved_summary_means_and_mcse_are_reconstructed():
    if not (report.OUT/'summary_results.tsv').exists():
        pytest.skip('Combined results not built')
    raw = pd.read_csv(report.OUT/'replicate_results.tsv',sep='\t')
    summary = pd.read_csv(report.OUT/'summary_results.tsv',sep='\t')
    assert len(raw) == 2100 and len(summary) == 420
    for row in summary.itertuples():
        values = raw[(raw.id==row.id)&(raw.metric==row.metric)].estimate
        values = values[np.isfinite(values)]
        np.testing.assert_allclose(row.mean_estimate,values.mean(),atol=1e-12)
        np.testing.assert_allclose(row.monte_carlo_se,values.std(ddof=1)/np.sqrt(len(values)),atol=1e-12)
        np.testing.assert_allclose(row.ci_lower,row.mean_estimate-1.959963984540054*row.monte_carlo_se,atol=1e-12)
    primary = pd.read_csv(report.OUT/'primary_results.tsv',sep='\t')
    assert len(primary) == 90
    assert primary[primary.undefined_by_model].mean_estimate.isna().all()
    assert primary[~primary.undefined_by_model].mean_estimate.notna().all()


def test_figure_selection_includes_all_submitted_conditions():
    design = report.registry()
    selected = report.figure_registry(design)
    assert len(selected) == 30 and selected.id.is_unique
    assert selected.included.all()
    assert selected.id.tolist() == design.id.tolist()
    assert selected.figure_order.tolist() == list(range(1,31))
    assert selected.groupby("figure_group").size().to_dict() == dict(A=8,B=12,C=2,D=8)
    assert set(selected.id) >= {"A1","A8","B1","C1","C2"}


def test_supplementary_table_contains_all_ordered_results(tmp_path):
    from openpyxl import load_workbook

    design = report.registry()
    selected = report.figure_registry(design)
    primary = pd.DataFrame([
        dict(id=row.id, metric=metric, n_finite=5,
             mean_estimate=np.nan if row.null_ntc and metric=="r_direct_avg_NTC" else (i+1)/100,
             monte_carlo_se=np.nan if row.null_ntc and metric=="r_direct_avg_NTC" else .001)
        for i,row in enumerate(design.itertuples()) for metric in report.PRIMARY
    ])
    table = report.figure_table_data(design,selected,primary)
    assert len(table)==30 and table.id.tolist()==design.id.tolist()
    report.make_figure_table(tmp_path,table,report.TABLE_TEMPLATE)
    sheet=load_workbook(tmp_path/"Supplementary_Table_3_simulations_updated.xlsx")["Supplementary Table 3"]
    data_rows=[r for r in range(3,sheet.max_row+1)
        if isinstance(sheet.cell(r,1).value,str) and sheet.cell(r,1).value.split(". ")[0] in set(table.id)]
    assert [sheet.cell(r,1).value.split(". ")[0] for r in data_rows]==design.id.tolist()
    for row,line in zip(table.itertuples(),data_rows):
        for i,metric in enumerate(report.PRIMARY):
            for j,suffix in enumerate(("_mean","_mcse")):
                expected=getattr(row,metric+suffix);actual=sheet.cell(line,3+2*i+j)
                if np.isfinite(expected):
                    np.testing.assert_allclose(expected,actual.value,atol=1e-14)
                    assert actual.number_format=="0.0000"
                else:
                    assert actual.value=="NA"
    # All five neutral conditions retain explicitly undefined NTC correlations.
    assert sum(sheet.cell(r,c).value=="NA" for r in data_rows for c in range(3,9))==10


@pytest.fixture
def fresh_estimator_output(tmp_path):
    """A small new covariance fit, independent of unpublished cached runs."""
    import importlib.util
    estimator_spec = importlib.util.spec_from_file_location('clean_estimator', ROOT/'tools/snipar_coherent/estimator.py')
    estimator = importlib.util.module_from_spec(estimator_spec)
    estimator_spec.loader.exec_module(estimator)
    cli_spec = importlib.util.spec_from_file_location('clean_correlate', ROOT/'tools/snipar_coherent/correlate.py')
    cli = importlib.util.module_from_spec(cli_spec)
    cli_spec.loader.exec_module(cli)
    rng = np.random.default_rng(314159)
    covariance = np.array([[.4,.04,.02],[.04,.2,.03],[.02,.03,.15]])
    sampling = np.broadcast_to(np.eye(3)*.01,(400,3,3)).copy()
    effects = rng.multivariate_normal(np.zeros(3),covariance+sampling[0],size=400)
    result = estimator.fit_coherent(effects,sampling,ldscores=np.ones(400),n_blocks=100,
        effect_names=['direct','paternal','maternal'],jackknife='refit')
    directory = tmp_path/'new_fit'
    directory.mkdir()
    ld = directory/'independent.l2.ldscore.gz'
    pd.DataFrame({'L2':np.ones(400)}).to_csv(ld,sep='\t',index=False)
    metadata = dict(mode='parental',effect_scale='per-allele',ld_weight='inverse',min_maf=.05,
                    corr_filter=None,ldscore_files=[str(ld)])
    cli.write_outputs(result,str(directory/'coherent'),metadata,save_delete=True)
    hashes = {str(p.relative_to(ROOT)): report.file_hash(p)
              for p in (ROOT/'tools/snipar_coherent').glob('*.py')
              if p.name in ('estimator.py','correlate.py','fast_kernels.py')}
    return directory, hashes


def test_fresh_current_code_outputs_compile_after_relocation(tmp_path, fresh_estimator_output):
    import shutil
    original, hashes = fresh_estimator_output
    moved = tmp_path/'relocated'
    roots = report.source_roots(moved/'simple',moved/'joint',moved/'pilot',moved/'factorial')
    design = report.registry()
    for row in design.itertuples():
        for replicate in range(1,6):
            directory = report.source_directory(row,replicate,roots)
            shutil.copytree(original,directory)
            (directory/'status.json').write_text(json.dumps(dict(stage='complete',source_sha256=hashes)))
            (directory/'config.json').write_text(json.dumps(dict(source_sha256=hashes)))
            (directory/'run_manifest.json').write_text(json.dumps(dict(estimator_sha256=hashes)))
    shutil.rmtree(original)  # Recorded absolute LD paths are now unavailable.
    raw, summary, audit = report.collect(design,roots,provenance_mode='current')
    assert len(raw)==2100 and len(summary)==420 and len(audit)==150
    assert audit.provenance_mode.eq('current').all()
    assert audit.estimator_sha256.eq(report.file_hash(ROOT/'tools/snipar_coherent/estimator.py')).all()
    assert audit.ldscore_file.eq('independent.l2.ldscore.gz').all()
    assert not audit.source_directory.str.startswith('/').any()
    assert summary.n_replicates.eq(5).all()


def test_kernel_provenance_rejects_unknown_or_implicit_historical_versions():
    unknown = {'estimator.py':'0'*64}
    for mode in ('current','submitted-historical'):
        with pytest.raises(ValueError,match='SHA-256'):
            report.verify_kernel(unknown,'A',mode)
    historical = {'estimator.py':report.HISTORICAL_KERNEL_HASHES['A']}
    with pytest.raises(ValueError,match='current'):
        report.verify_kernel(historical,'A')
    assert report.verify_kernel(historical,'A','submitted-historical')==historical['estimator.py']
