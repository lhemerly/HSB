#!/usr/bin/env python3
"""Recompute Taylor-Green initialization and output errors from saved arrays."""
import argparse
import hashlib
import json
import math
import resource
import time
from pathlib import Path

import numpy as np

ROOT = Path('data/direct-flow-validation/voxel-taylor-v1')
L = .004
RHO = 1060.
NU = .004/RHO
A = .004
T = .05
C = np.array([(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),
 (1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),
 (0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)])
W = np.asarray([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')


def sha(p):
    with open(p,'rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def reconstruction(n, steps):
    angles = (np.arange(n)+.5)*2*np.pi/n
    z,y,x = np.meshgrid(angles,angles,angles,indexing='ij')
    u = A*np.stack((np.sin(x)*np.cos(y),-np.cos(x)*np.sin(y),np.zeros_like(x)),axis=-1)
    wave = 2*np.pi/L
    p = RHO*A*A/4*(np.cos(2*x)+np.cos(2*y))
    pt = -4*NU*wave**2*p
    dt = T/steps
    cs2 = (L/n/dt)**2/3
    rho = 1+p/(RHO*cs2)
    k = 2*np.pi*np.fft.fftfreq(n,d=L/n)
    kz,ky,kx = np.meshgrid(k,k,k,indexing='ij')
    ks = (kx,ky,kz)
    # Separate analytical pressure/time derivative, Fourier divergence and Poisson solve.
    source_hat = np.fft.fftn(-pt/(RHO*cs2))
    for i in range(3):
        source_hat -= 1j*ks[i]*np.fft.fftn(rho*u[...,i])
    k2 = kx*kx+ky*ky+kz*kz
    phi_hat = np.zeros_like(source_hat)
    np.divide(-source_hat,k2,out=phi_hat,where=k2!=0)
    delta = np.stack([np.fft.ifftn(1j*q*phi_hat).real/rho for q in ks],axis=-1)
    old = np.fromfile(ROOT/f'equilibrium/seed-{n}-{steps}/initial.f32',dtype='<f4').reshape(n,n,n,19)
    inc = 3*W*rho[...,None]*(dt/(L/n))*np.einsum('qa,...a->...q',C,delta)
    return (old.astype('f8')+inc).astype('<f4')


def audit(root):
    start=time.monotonic();result=json.loads((root/'results.json').read_text());issues=[];rows=[]
    contract=json.loads((root/'contract.json').read_text());old=json.loads((ROOT/'results.json').read_text())
    if not result['completed'] or result['contract_sha256']!=sha(root/'contract.json'):issues.append('incomplete campaign or contract hash')
    if contract['old_results_sha256']!=sha(ROOT/'results.json') or contract['old_contract_sha256']!=sha(ROOT/'contract.json'):issues.append('archive hash')
    for p,h in result['source_sha256'].items():
        if sha(root/'sources'/p)!=h or sha(Path(p))!=h:issues.append('source hash '+p)
    for kind in ('voxel','f64'):
        if sha(root/(kind+'-executable'))!=contract['binary_sha256'][kind]:issues.append('binary hash '+kind)
    for n,steps in ((8,23),(16,91),(32,363)):
        original=ROOT/f'equilibrium/seed-{n}-{steps}/initial.f32'
        if sha(original)!=old['seeds'][f'equilibrium-{n}-{steps}']['sha256']:issues.append('archive seed '+str(n))
        seed=root/f'initial-{n}-{steps}.f32'
        if sha(seed)!=result['seeds'][str(n)]['sha256']:issues.append('seed hash '+str(n))
        actual=np.fromfile(seed,dtype='<f4').reshape(n,n,n,19);expected=reconstruction(n,steps)
        difference=float(np.max(np.abs(actual.astype('f8')-expected.astype('f8'))))
        if difference>6e-8:issues.append('seed reconstruction '+str(n))
        q=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(q,q,q,indexing='ij');k=2*np.pi/L
        decay=math.exp(-2*NU*k*k*T)
        vref=A*decay*np.stack((np.sin(x)*np.cos(y),-np.cos(x)*np.sin(y),np.zeros_like(x)),axis=-1)
        pref=RHO*A*A/4*decay**2*(np.cos(2*x)+np.cos(2*y));pref-=pref.mean()
        for kind in ('f64','cpu','vulkan'):
            run=next(r for r in result['runs'] if r['name']==f'taylor-{n}-{steps}-{kind}')
            if run['status']!='completed' or not run['resource_passed'] or run['initial_sha256']!=sha(seed):issues.append('run '+run['name'])
            directory=root/run['name']
            for name,digest in run['output_sha256'].items():
                if sha(directory/name)!=digest:issues.append('output hash '+run['name']+'/'+name)
            density=np.fromfile(directory/'density.f64',dtype='<f8').reshape(n,n,n)
            velocity=np.fromfile(directory/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
            pops=np.fromfile(directory/'trial.f64',dtype='<f8')
            p=(L/n/(T/steps))**2/3*(density-density.mean())
            ve=float(np.linalg.norm(velocity-vref)/np.linalg.norm(vref))
            pe=float(np.linalg.norm(p-pref)/np.linalg.norm(pref))
            saved=result['metrics'][f'{kind}-{n}']
            if not (np.isfinite(pops).all() and np.min(pops)>0 and np.isfinite(density).all() and np.min(density)>0):issues.append('nonpositive or nonfinite '+run['name'])
            if abs(ve-saved['velocity_relative_l2'])>1e-12 or abs(pe-saved['pressure_relative_l2'])>1e-12:issues.append('metric '+run['name'])
            rows.append({'n':n,'backend':kind,'velocity_error':ve,'pressure_error':pe,'minimum_population':float(np.min(pops)),'maximum_initial_population_difference':difference})
    elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return {'schema':'periodic-continuity-solver-audit-v1','passed':not issues and len(rows)==9 and elapsed<=120 and rss<=2*1024*1024,
            'issues':issues,'results_sha256':sha(root/'results.json'),'audit_script_sha256':sha(Path(__file__)),
            'cases':rows,'elapsed_s':elapsed,'peak_rss_kib':rss,'independent_acceptance':False,'original_beltrami_failed':True}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    result=audit(a.input)
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues']}))
    raise SystemExit(0 if result['passed'] else 2)
