#!/usr/bin/env python3
"""Recompute comparison conservation and periodicity gates from archived traces."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np

def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def trace(path):
    with path.open() as f:return np.array([[float(x) for x in row] for row in list(csv.reader(f))[1:]])

def audit(root):
    result=json.loads((root/'results.json').read_text());folder=root/'comparison';issues=[];rows=[]
    if not result['passed'] or len(result['rows'])!=9:issues.append('campaign failed or incomplete')
    if sha(root/'synthetic-comparison')!=result['binary_sha256']:issues.append('binary hash')
    if sha(folder/'runs.csv')!=result['runs_csv_sha256'] or sha(folder/'summary.csv')!=result['summary_csv_sha256']:issues.append('summary hash')
    for path,digest in result['source_sha256'].items():
        if sha(root/'sources'/path)!=digest or sha(Path(path))!=digest:issues.append('source hash '+path)
    with (folder/'runs.csv').open() as f:meta={(r['scenario'],r['candidate']):r for r in csv.DictReader(f)}
    oldroot=Path('data/circuit-integrated-transfers-v1')
    for r in result['rows']:
        scenario=r['scenario'];candidate=r['candidate'];path=folder/f'{scenario}-{candidate}.csv'
        if sha(path)!=r['trace_sha256']:issues.append('trace hash '+str(path))
        if sha(oldroot/f'{scenario}-{candidate}-standard.csv')!=r['archived_trace_sha256']:issues.append('archived trace hash '+scenario+' '+candidate)
        values=trace(path);nedge=8 if candidate=='closed' else 9
        if values.shape!=(402,9+nedge) or not np.isfinite(values).all():issues.append('invalid trace '+scenario+' '+candidate);continue
        volumes=values[:,1:9];q=values[:,9:];drift=float(np.max(np.abs(volumes.sum(axis=1)/volumes[0].sum()-1.)))
        p0=volumes[1:202];p1=volumes[201:402]
        periodic=float(np.max(np.abs(p0-p1)/np.maximum(np.maximum(np.abs(p0),np.abs(p1)),1e-6)))
        edges=[(0,1),(1,2),(2,3),(3,4),(4,5),(5,6),(6,7),(7,0)]+([] if nedge==8 else [(0,4)])
        dq=np.diff(q,axis=0);dv=np.diff(volumes,axis=0);net=np.zeros_like(dv)
        for i,(a,b) in enumerate(edges):net[:,a]-=dq[:,i];net[:,b]+=dq[:,i]
        residual=np.abs(dv-net);tol=1e-13+1e-10*np.abs(dq).sum(axis=1);balance=float(np.max(residual/tol[:,None]))
        gates=bool(np.all(volumes>0) and drift<=1e-9 and periodic<=.005 and balance<=1.)
        observed=meta[scenario,candidate]
        if gates!=(observed['status']=='passed'):issues.append('gate mismatch '+scenario+' '+candidate)
        if abs(drift-float(observed['volume_drift']))>1e-12 or abs(periodic-float(observed['periodic_difference']))>1e-12 or abs(balance-float(observed['balance_fraction']))>1e-8:
            issues.append('diagnostic mismatch '+scenario+' '+candidate)
        rows.append({'scenario':scenario,'candidate':candidate,'gates_passed':gates,'relative_volume_drift':drift,'periodic_difference':periodic,'balance_tolerance_fraction':balance})
    return {'schema':'circuit-comparison-archive-audit-v1','passed':not issues and len(rows)==9,'issues':issues,'results_sha256':sha(root/'results.json'),
        'script_sha256':sha(Path(__file__)),'rows':rows}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    r=audit(a.input);a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps({'passed':r['passed'],'issues':r['issues'],'cases':len(r['rows'])}));raise SystemExit(0 if r['passed'] else 2)
