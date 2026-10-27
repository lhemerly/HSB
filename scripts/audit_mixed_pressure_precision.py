#!/usr/bin/env python3
"""Independent moment, one-step, and trend audit of the mixed precision run."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import audit_mixed_flow_reference as sampling

OLD=Path('data/direct-flow-validation/mixed-lattice-v2')
REF=Path('data/direct-flow-validation/mixed-reference-v1/mixed-72-40')
STEPS=(164,328,656);N=24;H=.004;T=.04;RHO=1060.;NU=.004/RHO
C=[(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),
 (1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),
 (0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)]
W=[float(np.float32(1/3))]+[float(np.float32(1/18))]*6+[float(np.float32(1/36))]*12


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def stream_collision(seed,omega):
    stream=np.empty_like(seed,dtype='f8')
    for q,(x,y,z) in enumerate(C):stream[...,q]=np.roll(seed[...,q],(z,y,x),axis=(0,1,2))
    rho=np.zeros(seed.shape[:3]);mom=[np.zeros_like(rho) for _ in range(3)]
    for q,c in enumerate(C):
        rho+=stream[...,q]
        for i in range(3):mom[i]+=c[i]*stream[...,q]
    u=[x/rho for x in mom];speed=sum(x*x for x in u);out=np.empty_like(stream)
    for q,c in enumerate(C):
        dot=sum(c[i]*u[i] for i in range(3));eq=W[q]*rho*(1+3*dot+4.5*dot*dot-1.5*speed)
        out[...,q]=stream[...,q]+omega*(eq-stream[...,q])
    return out


def audit(root):
    report=json.loads((root/'results.json').read_text());contract=json.loads((root/'contract.json').read_text());issues=[];rows=[];fields={}
    if not report['completed'] or not report['checks_passed'] or report['contract_sha256']!=sha(root/'contract.json'):issues.append('campaign/contract')
    if contract['old_results_sha256']!=sha(OLD/'results.json'):issues.append('old result hash')
    for p,h in report['source_sha256'].items():
        if sha(root/'sources'/p)!=h or sha(Path(p))!=h:issues.append('source '+p)
    if sha(root/'f64-executable')!=contract['binary_sha256']:issues.append('f64 binary')
    refaudit=Path('data/direct-flow-validation/mixed-reference-audit-v2.json')
    oldaudit=Path('data/direct-flow-validation/mixed-lattice-audit-v2.json')
    if sha(refaudit)!=contract['reference_audit_sha256'] or sha(oldaudit)!=contract['old_audit_sha256']:issues.append('archive audits')
    refmeta=json.loads((REF/'report.json').read_text());rcheck=json.loads(refaudit.read_text())
    if not rcheck['passed'] or sha(REF/'report.json')!=rcheck['report_sha256']['mixed-72-40']:issues.append('reference report')
    for f,h in refmeta['output_sha256'].items():
        if sha(REF/f)!=h:issues.append('reference field '+f)
    p,_=sampling.sample_centers(np.fromfile(REF/'pressure.f64',dtype='<f8').reshape(72,72,72),N);pn=np.linalg.norm(p)
    for variant in ('equilibrium','corrected'):
        for steps in STEPS:
            label=f'{variant}-{steps}';seed_path=OLD/f'seed-24-{steps}'/(variant+'.f32')
            seed=np.fromfile(seed_path,dtype='<f4').reshape(N,N,N,19).astype('f8')
            one=next(x for x in report['runs'] if x['name']==label+'-one')
            full=next(x for x in report['runs'] if x['name']==label+'-full')
            for run in (one,full):
                if run['status']!='completed' or not run['resource_passed'] or run['initial_sha256']!=sha(seed_path):issues.append('run '+run['name'])
                for f,h in run['output_sha256'].items():
                    if sha(root/run['name']/f)!=h:issues.append('output '+run['name']+'/'+f)
            h=H/N;dt=T/steps;omega=float(np.float32(1/(.5+3*NU*dt/h**2)))
            actual=np.fromfile(root/one['name']/'trial.f64',dtype='<f8').reshape(N,N,N,19)
            one_err=float(np.max(np.abs(actual-stream_collision(seed,omega))))
            if one_err>1e-12:issues.append('one-step '+label)
            folder=root/full['name'];pop=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(N,N,N,19)
            density=np.fromfile(folder/'density.f64',dtype='<f8').reshape(N,N,N)
            velocity=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(N,N,N,3)
            rho=np.sum(pop,axis=-1);momentum=np.stack([sum(C[q][i]*pop[...,q] for q in range(19)) for i in range(3)],axis=-1)
            rhoerr=float(np.max(np.abs(density-rho*RHO)));verr=float(np.max(np.abs(velocity-momentum/rho[...,None]*(h/dt))))
            if rhoerr>1e-9 or verr>1e-12 or not(np.isfinite(pop).all() and np.min(rho)>0):issues.append('moment '+label)
            pressure=(h/dt)**2/3*(density-density.mean())
            reconstructed_pressure=(h/dt)**2/3*(rho*RHO-np.mean(rho*RHO))
            reconstruction_pressure_error=float(np.linalg.norm(reconstructed_pressure-pressure)/pn)
            if reconstruction_pressure_error>1e-9:issues.append('pressure reconstruction '+label)
            fields[label]=pressure
            for backend in ('cpu','vulkan'):
                path=OLD/variant/f'mixed-24-{steps}-{backend}'/'density.f64'
                r=np.fromfile(path,dtype='<f8').reshape(N,N,N);other=(h/dt)**2/3*(r-r.mean())
                diff=float(np.linalg.norm(other-pressure)/pn)
                if abs(diff-report['comparisons'][label+'-'+backend]['pressure_relative'])>1e-12:issues.append('comparison '+label+' '+backend)
            rows.append({'case':label,'one_step_max':one_err,'density_max':rhoerr,'velocity_max':verr,
                         'pressure_reconstruction_relative':reconstruction_pressure_error})
    trends={}
    for variant in ('equilibrium','corrected'):
        x=[fields[f'{variant}-{s}'] for s in STEPS];diff=[float(np.linalg.norm(x[i]-x[i+1])/pn) for i in (0,1)]
        saved=report['trends'][variant]['pressure_differences']
        if max(abs(a-b) for a,b in zip(diff,saved))>1e-12:issues.append('trend '+variant)
        trends[variant]={'pressure_differences':diff,'increase':diff[1]>diff[0]}
    return {'schema':'mixed-pressure-precision-audit-v1','passed':not issues and len(rows)==6,'issues':issues,
      'results_sha256':sha(root/'results.json'),'audit_script_sha256':sha(Path(__file__)),
      'cases':rows,'trends':trends,'original_beltrami_failed':True,'corrected_gate_still_failed':True}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    result=audit(a.input)
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues'],'trends':result['trends']}),flush=True)
    raise SystemExit(0 if result['passed'] else 2)
