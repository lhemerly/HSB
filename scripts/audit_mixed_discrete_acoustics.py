#!/usr/bin/env python3
"""Direct-DFT and independent matrix-power audit of mixed acoustic response."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import audit_mixed_flow_reference as sampling

N=24;H=.004;T=.04;RHO=1060.;STEPS=(164,328,656)
ROOT=Path('data/direct-flow-validation/mixed-pressure-precision-v1')
PREVIOUS=Path('data/direct-flow-validation/mixed-lattice-v2')
REF=Path('data/direct-flow-validation/mixed-reference-v1/mixed-72-40')
AUDIT=Path('data/direct-flow-validation/mixed-pressure-precision-audit-v2.json')
PA=Path('data/direct-flow-validation/mixed-lattice-audit-v2.json')
RA=Path('data/direct-flow-validation/mixed-reference-audit-v2.json')
C=[(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),
 (1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),
 (0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)]
W=[float(np.float32(1/3))]+[float(np.float32(1/18))]*6+[float(np.float32(1/36))]*12
WAVES=[(1,0,0),(0,2,0),(1,2,1),(3,-2,0),(0,0,5),(-1,-2,-1)]


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def matrix(k,omega):
    op=np.empty((19,19),dtype='c16')
    for i,ci in enumerate(C):
        for j,cj in enumerate(C):
            dot=sum(a*b for a,b in zip(ci,cj));phase=sum(a*b for a,b in zip(k,cj))*2*math.pi/N
            op[i,j]=((1-omega)*(i==j)+omega*W[i]*(1+3*dot))*complex(math.cos(phase),-math.sin(phase))
    return op


def audit(out):
    result=json.loads((out/'results.json').read_text());old=json.loads((ROOT/'results.json').read_text());issues=[];rows=[];pressure={};modeled={}
    archives=[('archive_results_sha256',ROOT/'results.json'),('archive_audit_sha256',AUDIT),('previous_results_sha256',PREVIOUS/'results.json'),
              ('previous_audit_sha256',PA),('reference_audit_sha256',RA)]
    for key,path in archives:
        if result[key]!=sha(path):issues.append('archive '+str(path))
    for p,h in result['source_sha256'].items():
        if sha(out/'sources'/p)!=h or sha(Path(p))!=h:issues.append('source '+p)
    for p,h in result['archive_seed_sha256'].items():
        if sha(Path(p))!=h:issues.append('seed '+p)
    for p,h in result['file_sha256'].items():
        if sha(Path(p))!=h:issues.append('file '+p)
    z,y,x=np.indices((N,N,N));phase=np.stack([np.exp(-2j*np.pi*(kx*x+ky*y+kz*z)/N) for kx,ky,kz in WAVES])
    for case in result['cases']:
        s=case['steps'];seeds=[];rhos=[];rows_run=[]
        for variant in ('equilibrium','corrected'):
            seed=PREVIOUS/f'seed-24-{s}'/(variant+'.f32');seeds.append(np.fromfile(seed,dtype='<f4').reshape(N,N,N,19).astype('f8'))
            run=next(r for r in old['runs'] if r['name']==f'{variant}-{s}-full');rows_run.append(run)
            rho=ROOT/run['name']/'density.f64'
            if sha(rho)!=run['output_sha256']['density.f64']:issues.append('density hash '+str(rho))
            rhos.append(np.fromfile(rho,dtype='<f8').reshape(N,N,N))
        delta=seeds[1]-seeds[0];direct=np.einsum('mzyx,zyxq->mq',phase,delta)/(N**3)
        omega=rows_run[0]['report']['omega_f32_widened'];cs2=(H/N/(T/s))**2/3
        expected=np.array([cs2*RHO*np.sum(np.linalg.matrix_power(matrix(k,omega),s)@direct[i]) for i,k in enumerate(WAVES)])
        saved=np.fromfile(out/f'predicted-{s}.f64',dtype='<f8').reshape(N,N,N)
        coefficients=np.einsum('mzyx,zyx->m',phase,saved)/(N**3)
        mode_error=float(np.max(np.abs(coefficients-expected)))
        if mode_error>1e-11:issues.append('direct mode reconstruction '+str(s))
        actual=[cs2*(rho-rho.mean()) for rho in rhos];difference=actual[1]-actual[0]
        observed=np.fromfile(out/f'observed-{s}.f64',dtype='<f8').reshape(N,N,N)
        obs_error=float(np.max(np.abs(observed-difference)))
        ratio=float(np.linalg.norm(saved-difference)/np.linalg.norm(difference))
        selected=np.fft.fftn(difference);mask=np.zeros((N,N,N),dtype=bool)
        for kz in range(-5,6):
            for ky in range(-5,6):
                for kx in range(-5,6):
                    if (kx,ky,kz)!=(0,0,0):mask[kz%N,ky%N,kx%N]=True
        outside=float(np.sum(np.abs(selected[~mask])**2)/np.sum(np.abs(selected)**2))
        if obs_error>1e-12 or abs(ratio-case['prediction_relative_error'])>1e-9 or abs(outside-case['outside_selected_energy_fraction'])>1e-12:issues.append('field statistics '+str(s))
        pressure[s]=actual;modeled[s]=saved
        rows.append({'steps':s,'direct_mode_max_error_pa':mode_error,'observed_max_error_pa':obs_error,'prediction_relative_error':ratio,'outside_selected_energy_fraction':outside})
    rp=np.fromfile(REF/'pressure.f64',dtype='<f8').reshape(72,72,72);reference,_=sampling.sample_centers(rp,N);normref=np.linalg.norm(reference);changes=[]
    for a,b in zip(STEPS,STEPS[1:]):
        obs=pressure[b][1]-pressure[a][1];pred=pressure[b][0]-pressure[a][0]+modeled[b]-modeled[a];norm=np.linalg.norm(obs)
        changes.append({'steps':[a,b],'actual_relative_to_reference':float(norm/normref),
                        'predicted_relative_to_reference':float(np.linalg.norm(pred)/normref),'prediction_relative_error':float(np.linalg.norm(pred-obs)/norm)})
    for row,oldrow in zip(changes,result['changes']):
        if any(abs(row[k]-oldrow[k])>1e-9 for k in ('actual_relative_to_reference','predicted_relative_to_reference','prediction_relative_error')):issues.append('change statistics')
    if len(rows)!=3 or len(changes)!=2 or not result['completed'] or not result['preflight_passed']:issues.append('incomplete')
    return {'schema':'mixed-discrete-acoustic-audit-v1','passed':not issues,'issues':issues,'results_sha256':sha(out/'results.json'),
        'audit_script_sha256':sha(Path(__file__)),'cases':rows,'changes':changes,'corrected_gate_still_failed':True,'original_beltrami_failed':True}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    result=audit(a.input)
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues'],'cases':result['cases']}),flush=True)
    raise SystemExit(0 if result['passed'] else 2)
