#!/usr/bin/env python3
"""Independently recompute archived transfer gates and node balances."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np

def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(path):
    with path.open() as f:return np.array([[float(x) for x in row] for row in list(csv.reader(f))[1:]])
def volume_error(a,b):
    return float(np.max(np.abs(a-b)/(.01+1e-4*np.maximum(np.abs(a),np.abs(b)))))
def transfer_error(a,b):
    return float(np.max(np.abs(a-b)/(.001+1e-4*np.max(np.abs(b),axis=0))))

def audit(root):
    result=json.loads((root/'results.json').read_text());oldroot=Path('data/synthetic-shunt-comparison-v1')
    issues=[];reports=[]
    if not result['passed'] or len(result['runs'])!=9:issues.append('campaign incomplete or failed')
    if sha(root/'synthetic-shunt')!=result['binary_sha256']:issues.append('binary hash')
    if sha(oldroot/'results.json')!=result['prior_results_sha256']:issues.append('prior campaign hash')
    for path,digest in result['source_sha256'].items():
        if sha(root/'sources'/path)!=digest or sha(Path(path))!=digest:issues.append('source hash '+path)
    for row in result['runs']:
        scenario=row['scenario'];candidate=row['candidate'];n=8 if candidate=='closed' else 9;data={}
        for precision,run in row['runs'].items():
            name=f'{scenario}-{candidate}-{precision}'
            for ext,key in (('.csv','trajectory_sha256'),('.stdout','stdout_sha256'),('.stderr','stderr_sha256')):
                if sha(root/(name+ext))!=run[key]:issues.append('run hash '+name+ext)
            data[precision]=read(root/(name+'.csv'))
            if data[precision].shape!=(402,9+n) or not np.isfinite(data[precision]).all():issues.append('shape '+name)
        if len(data)!=2:continue
        s=data['standard']; f=data['refined'];old=read(oldroot/f'{scenario}-{candidate}-standard.csv')
        reference=root/f'{scenario}-{candidate}-reference.json'
        if sha(reference)!=row['metrics']['reference_sha256']:issues.append('reference hash '+str(reference))
        r=json.loads(reference.read_text());r1=np.array(r['step_0_00025']);r2=np.array(r['step_0_000125'])
        q=(s[1:,9:]-s[1,9:])*1e6;fq=(f[1:,9:]-f[1,9:])*1e6
        errors={'archived_volume':volume_error(s[1:,1:9]*1e6,old[1:,1:9]*1e6),
          'volume_refinement':volume_error(s[1:,1:9]*1e6,f[1:,1:9]*1e6),
          'transfer_refinement':transfer_error(q,fq),'reference_refinement':transfer_error(r1[:,8:],r2[:,8:]),
          'reference_agreement':transfer_error(q,r2[:,8:])}
        if any(v>1 for v in errors.values()):issues.append('numerical gate '+scenario+' '+candidate)
        edges=[(0,1),(1,2),(2,3),(3,4),(4,5),(5,6),(6,7),(7,0)]+([(0,4)] if n==9 else [])
        delta_q=np.diff(s[:,9:],axis=0)*1e6;delta_v=np.diff(s[:,1:9],axis=0)*1e6
        expected=np.zeros_like(delta_v)
        for i,(a,b) in enumerate(edges):expected[:,a]-=delta_q[:,i];expected[:,b]+=delta_q[:,i]
        residual=np.abs(delta_v-expected);tol=1e-7+1e-10*np.sum(np.abs(delta_q),axis=1)
        node=float(np.max(residual/tol[:,None]));node_ml=float(np.max(residual))
        if node>1:issues.append('node balance '+scenario+' '+candidate)
        if not np.all(s[:,1:9]>0):issues.append('nonpositive volume '+scenario+' '+candidate)
        drift=float(np.max(np.abs(np.sum(s[:,1:9],axis=1)/np.sum(s[0,1:9])-1.)))
        if drift>1e-9:issues.append('total volume '+scenario+' '+candidate)
        for name,value in [('reference_agreement_tolerance_fraction',errors['reference_agreement']),('max_node_balance_residual_ml',node_ml)]:
            if abs(value-row['metrics'][name])>1e-10:issues.append('reported metric '+name+' '+scenario+' '+candidate)
        reports.append({'scenario':scenario,'candidate':candidate,'max_node_balance_residual_ml':node_ml,'max_node_balance_tolerance_fraction':node,'recomputed_tolerance_fractions':errors,'relative_total_volume_drift':drift})
    return {'schema':'circuit-integrated-transfer-archive-audit-v1','passed':not issues and len(reports)==9,'issues':issues,
      'results_sha256':sha(root/'results.json'),'script_sha256':sha(Path(__file__)),'runs':reports}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    report=audit(a.input);a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({'passed':report['passed'],'issues':report['issues'],'cases':len(report['runs'])}));raise SystemExit(0 if report['passed'] else 2)
