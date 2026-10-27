#!/usr/bin/env python3
"""Recheck archived shunt files and report a separate cycle flow balance."""
import argparse, csv, hashlib, json, math
from pathlib import Path
import numpy as np

def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def audit(root):
    result_path=root/'results.json'; result=json.loads(result_path.read_text())
    issues=[];balances=[]; initial=None
    if not result['passed'] or len(result['runs'])!=9:issues.append('incomplete campaign or failed gate')
    if sha(root/'synthetic-shunt')!=result['binary_sha256']:issues.append('binary hash')
    for path,digest in result['source_sha256'].items():
        if sha(root/'sources'/path)!=digest or sha(Path(path))!=digest:issues.append('source hash: '+path)
    for row in result['runs']:
        scenario=row['scenario'];candidate=row['candidate']; trajectories={}
        for precision,run in row['runs'].items():
            name=f'{scenario}-{candidate}-{precision}';path=root/(name+'.csv')
            for suffix,key in [('.csv','trajectory_sha256'),('.stdout','stdout_sha256'),('.stderr','stderr_sha256')]:
                if sha(root/(name+suffix))!=run[key]:issues.append('output hash: '+name+suffix)
            with path.open() as f: data=np.array([[float(x) for x in r] for r in list(csv.reader(f))[1:]])
            if data.shape!=(402,9) or not np.isfinite(data).all():issues.append('trajectory shape or finite: '+name);continue
            if initial is None:initial=data[0,1:].copy()
            if not np.array_equal(initial,data[0,1:]):issues.append('initial volumes: '+name)
            if data[0,0]!=0. or np.max(np.abs(data[1:,0]-(398.4+np.arange(401)*.004)))>1e-10:issues.append('sample times: '+name)
            trajectories[precision]=data
        reference=root/f'{scenario}-{candidate}-reference.json'
        if sha(reference)!=row['metrics']['reference_sha256']:issues.append('reference hash: '+str(reference))
        if 'standard' not in trajectories:continue
        data=trajectories['standard'][-201:]; t=data[:,0]; v=data[:,1:]*1e6
        phase=(t/.8)%1.; atrial=(t/.8-.75)%1.
        def e(p,active,lo,hi):return lo+(hi-lo)*np.where(p<active,np.sin(np.pi*p/active)**2,0.)
        p=np.column_stack((e(phase,.4,.06,2.)*(v[:,0]-10),(v[:,1]-700)/1.5,(v[:,2]-2500)/100,
           e(atrial,.2,.05,.25)*(v[:,3]-10),e(phase,.4,.03,.8)*(v[:,4]-10),(v[:,5]-100)/5,
           (v[:,6]-400)/25,e(atrial,.2,.05,.25)*(v[:,7]-10)))
        edges=[(0,1,.01,True),(1,2,{'low':.8,'nominal':1.,'high':1.2}[scenario],False),
               (2,3,.02,False),(3,4,.005,True),(4,5,.005,True),(5,6,.1,False),
               (6,7,.005,False),(7,0,.005,True)]
        if candidate!='closed':edges.append((0,4,.5 if candidate=='baseline' else 2.,False))
        flux=np.zeros_like(v); means=[]
        for a,b,r,valve in edges:
            d=p[:,a]-p[:,b];q=d/np.where((d<0)&valve,r*1e4,r)
            flux[:,a]-=q;flux[:,b]+=q
            means.append(float(np.sum((q[1:]+q[:-1])*.5*np.diff(t))/.8))
        integrated=np.sum((flux[1:]+flux[:-1])*.5*np.diff(t)[:,None],axis=0)
        residual=v[-1]-v[0]-integrated
        obs=row['metrics']['observables']; shunt=means[8] if len(means)>8 else 0.
        obs_error=max(abs(obs['systemic_mean_ml_s']-means[1]),abs(obs['pulmonary_mean_ml_s']-means[5]),abs(obs['shunt_net_mean_ml_s']-shunt))
        if obs_error>1e-8:issues.append('observable reconstruction: '+scenario+' '+candidate)
        balances.append({'scenario':scenario,'candidate':candidate,'max_node_balance_residual_ml':float(max(abs(residual))),
          'pulmonary_minus_systemic_minus_shunt_ml_s':float(means[5]-means[1]-shunt),'observable_reconstruction_max_error_ml_s':obs_error})
    return {'schema':'synthetic-shunt-archive-audit-v1','passed':not issues,'issues':issues,'results_sha256':sha(result_path),
       'audit_script_sha256':sha(Path(__file__)),'flow_balance_note':'Trapezoidal sampling residuals are reported, not retrospectively gated.',
       'balances':balances,'max_node_balance_residual_ml':max((r['max_node_balance_residual_ml'] for r in balances),default=None)}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=audit(a.input);a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps(result,indent=2));raise SystemExit(0 if result['passed'] else 2)
