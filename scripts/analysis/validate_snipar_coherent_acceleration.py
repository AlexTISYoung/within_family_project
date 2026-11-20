#!/usr/bin/env python
"""Compare a numerical-only candidate with original full-fit and jackknife outputs."""
from pathlib import Path
import argparse, hashlib, importlib.util, json, sys, time
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'processed/snipar_coherent_old_finn_ukb_20260907'


def module(path,name):
    spec=importlib.util.spec_from_file_location(name,path)
    result=importlib.util.module_from_spec(spec);spec.loader.exec_module(result)
    return result


def comparison(old,new,label,scale=None):
    old,new=np.asarray(old,float),np.asarray(new,float)
    assert old.shape==new.shape,label
    assert np.array_equal(np.isfinite(old),np.isfinite(new)),(label,'nonfinite masks differ')
    finite=np.isfinite(old)
    if scale is None:scale=np.maximum(np.abs(old),1e-14*np.max(np.abs(old[finite])) if finite.any() else 1)
    scale=np.broadcast_to(scale,old.shape)
    discrepancy=float(np.max(np.abs(old[finite]-new[finite])/np.maximum(scale[finite],1e-30))) if finite.any() else 0
    assert discrepancy<2e-5,(label,discrepancy)
    return discrepancy


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--candidate',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    sys.path.insert(0,str(args.candidate))
    candidate=module(args.candidate/'estimator.py','candidate_estimator')
    baseline=module(OUT/'simulations/code_snapshot/estimator.py','baseline_estimator')
    cli=module(args.candidate/'correlate.py','candidate_cli')
    simulation=module(ROOT/'scripts/analysis/run_coherent_simulations.py','simulation_sources')
    report={'relative_tolerance':2e-5,'SE_comparison_scale_floor': '1e-3 times absolute point estimate: permits absolute SE error up to2e-8 times the estimate at an exact correlation boundary; never modifies reported outputs','baseline_estimator_sha256':hashlib.sha256((OUT/'simulations/code_snapshot/estimator.py').read_bytes()).hexdigest(),'candidate_sha256':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in args.candidate.glob('*.py') if not f.name.startswith('test_')},'empirical_subsets':[],'simulation_replicates':[]}
    for path in sorted((OUT/'reference/numerical_validation_inputs').glob('*.npz')):
        d=np.load(path);old=baseline.fit_coherent(d['y'],d['s'],d['ld'],n_blocks=20)
        new=candidate.fit_coherent(d['y'],d['s'],d['ld'],n_blocks=20)
        errors={}
        stable_se=np.maximum(old['se'],1e-3*np.abs(old['estimates']))
        stable_moment_se=np.maximum(old['moment_se'],1e-3*np.abs(old['moments']))
        for field in ['estimates','se','delete_values','moment_delete','moment_covariance','metric_covariance','covariance']:
            # Scale output discrepancies by the corresponding estimate or SE;
            # covariance comparison uses SD products to handle near-zero covariances.
            scale=None
            if field=='metric_covariance':scale=np.outer(stable_se,stable_se)
            if field=='moment_covariance':scale=np.outer(stable_moment_se,stable_moment_se)
            if field in ['estimates','delete_values']:scale=np.maximum(np.abs(old['estimates']),stable_se)
            if field=='se':scale=stable_se
            if field=='moment_delete':scale=np.maximum(np.abs(old['moments']),stable_moment_se)
            if field=='covariance':scale=np.maximum(np.abs(old[field]),1e-8*np.max(np.abs(old[field])))
            errors[field]=comparison(old[field],new[field],path.stem+' '+field,scale)
        assert old['diagnostics']['boundary']==new['diagnostics']['boundary']
        assert old['diagnostics']['jackknife_boundary_count']==new['diagnostics']['jackknife_boundary_count']
        row={'trait':path.stem,'rows':len(d['y']),'blocks':20,'errors':errors}
        report['empirical_subsets'].append(row);args.output.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(row),flush=True)
    for source in simulation.sources():
        args_cli=cli.build_parser().parse_args([source['sumstats'],'unused','--ldscores',source['ldscores'],'--corr_filter','6','--n_blocks','100'])
        y,s,ld,blocks,names,metadata=cli.prepare_inputs(args_cli)
        start=time.monotonic();new=candidate.fit_coherent(y,s,ld,n_blocks=100,blocks=blocks,effect_names=names)
        directory=OUT/'simulations'/source['scenario']/('replicate_%02d'%source['replicate'])
        manifest=json.loads((directory/'run_manifest.json').read_text())
        assert manifest['source']['sumstats_sha256']==source['sumstats_sha256']
        assert manifest['source']['ldscores_sha256']==source['ldscores_sha256']
        point=pd.read_csv(directory/'coherent_corrs.txt',sep='\t')
        deletion=pd.read_csv(directory/'coherent_delete.txt',sep='\t')
        moment_delete=pd.read_csv(directory/'coherent_moment_delete.tsv',sep='\t')
        moments=pd.read_csv(directory/'coherent_moments.tsv',sep='\t')
        scale=np.maximum(np.abs(point.est.to_numpy()),point.SE.to_numpy())
        errors={'estimates':comparison(point.est,new['estimates'],'simulation estimates',scale),
                'se':comparison(point.SE,new['se'],'simulation SE',np.maximum(point.SE,1e-3*np.abs(point.est))),
                'delete_values':comparison(deletion,new['delete_values'],'simulation deletes',scale),
                'moment_delete':comparison(moment_delete,new['moment_delete'],'simulation moment deletes',np.maximum(np.abs(moments.est),moments.SE))}
        row={'scenario':source['scenario'],'replicate':source['replicate'],'blocks':100,'seconds':time.monotonic()-start,'errors':errors}
        report['simulation_replicates'].append(row);args.output.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(row),flush=True)
    report['complete']=True
    report['max_scaled_error']=max(v for group in ['empirical_subsets','simulation_replicates'] for row in report[group] for v in row['errors'].values())
    args.output.write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':main()
