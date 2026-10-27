#!/usr/bin/env python3
"""Audit archived energy balances and predeclared window sensitivity."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np

def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(path):
    with path.open() as f:return np.array([[float(x) for x in row] for row in list(csv.reader(f))[1:]])
def audit(root):
    result=json.loads((root/'results.json').read_text());issues=[];records=[]
    if sha(root/'synthetic-shunt')!=result['binary_sha256']:issues.append('binary hash')
    for path,digest in result['source_sha256'].items():
        if sha(root/'sources'/path)!=digest:issues.append('source snapshot hash '+path)
    for row in result['runs']:
        scenario=row['scenario'];candidate=row['candidate'];n=8 if candidate=='closed' else 9;data={}
        for precision,run in row['runs'].items():
            name=f'{scenario}-{candidate}-{precision}'
            for ext,key in (('.csv','trajectory_sha256'),('.stdout','stdout_sha256'),('.stderr','stderr_sha256')):
                if sha(root/(name+ext))!=run[key]:issues.append('output hash '+name+ext)
            data[precision]=read(root/(name+'.csv'))
            if data[precision].shape!=(402,25+2*n) or not np.isfinite(data[precision]).all():issues.append('shape '+name)
        if len(data)!=2:continue
        maximum=0.; fraction=0.;min_diss=float('inf')
        for d in data.values():
            diss=np.sum(d[:,9+n:9+2*n],axis=1);work=np.sum(d[:,9+2*n:9+2*n+8],axis=1);stored=np.sum(d[:,9+2*n+8:],axis=1)
            du=np.diff(stored);dw=np.diff(work);dd=np.diff(diss);err=np.abs(du-dw+dd);tol=1e-9+1e-9*(np.abs(du)+np.abs(dw)+np.abs(dd))
            maximum=max(maximum,float(np.max(err)));fraction=max(fraction,float(np.max(err/tol)))
            min_diss=min(min_diss,float(np.min(np.diff(d[:,9+n:9+2*n],axis=0))))
        if (fraction<=1.)!=row['gates']['energy_balance']:issues.append('energy gate mismatch '+scenario+' '+candidate)
        if abs(maximum-row['metrics']['max_energy_balance_residual_j'])>2e-12:issues.append('residual metric mismatch '+scenario+' '+candidate)
        if (min_diss>=-1e-12)!=row['gates']['nonnegative_dissipation_increment']:issues.append('dissipation gate mismatch '+scenario+' '+candidate)
        refpath=root/f'{scenario}-{candidate}-reference.json'
        if sha(refpath)!=row['metrics']['reference_sha256']:issues.append('reference hash '+scenario+' '+candidate)
        refs=json.loads(refpath.read_text());r=np.array(refs['step_0_000125'])[:,8:];scale=1e-8+1e-4*np.max(np.abs(r),axis=0)
        fractions={}
        for mode,d in data.items():
            e=d[1:,9+n:9+2*n+8];e=e-e[0];fractions[mode]=float(np.max(np.abs(e-r)/scale))
            if (fractions[mode]<=1.)!=row['gates'][mode+'_reference']:issues.append('reference gate '+scenario+' '+candidate+' '+mode)
        records.append({'scenario':scenario,'candidate':candidate,'balance_residual_j':maximum,'balance_tolerance_fraction':fraction,'reference_tolerance_fractions':fractions})
    return result,issues,records

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--first',type=Path,required=True);p.add_argument('--second',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    first,issues1,rows1=audit(a.first);second,issues2,rows2=audit(a.second);issues=issues1+issues2
    if first['window_seconds']!=.05 or second['window_seconds']!=.025:issues.append('unexpected window')
    if len(rows1)!=9 or len(rows2)!=9:issues.append('incomplete campaign')
    sensitivity=[]
    for row in first['runs']:
        scenario=row['scenario'];candidate=row['candidate'];n=8 if candidate=='closed' else 9
        path=f'{scenario}-{candidate}-standard.csv';x=read(a.first/path);y=read(a.second/path)
        x_cycle=x[-1,9+n:9+2*n+8]-x[-201,9+n:9+2*n+8];y_cycle=y[-1,9+n:9+2*n+8]-y[-201,9+n:9+2*n+8]
        frac=float(np.max(np.abs(x_cycle-y_cycle)/(1e-8+1e-4*np.maximum(np.abs(x_cycle),np.abs(y_cycle)))))
        if frac>1.:issues.append('window sensitivity '+scenario+' '+candidate)
        sensitivity.append({'scenario':scenario,'candidate':candidate,'tolerance_fraction':frac})
    passed=not issues and first['passed'] and second['passed']
    report={'schema':'circuit-energy-window-audit-v1','passed':passed,'issues':issues,'first_results_sha256':sha(a.first/'results.json'),
      'second_results_sha256':sha(a.second/'results.json'),'script_sha256':sha(Path(__file__)),'first_runs':rows1,'second_runs':rows2,
      'window_sensitivity':sensitivity,'max_window_sensitivity_tolerance_fraction':max((r['tolerance_fraction'] for r in sensitivity),default=None)}
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({'passed':passed,'issues':issues,'max_window_sensitivity_tolerance_fraction':report['max_window_sensitivity_tolerance_fraction']}))
    raise SystemExit(0 if passed else 2)
