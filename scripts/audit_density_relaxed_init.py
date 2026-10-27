#!/usr/bin/env python3
"""Independent moment, projection, convergence and field audit of saved seeds."""
import argparse
import hashlib
import json
import math
import resource
import time
from pathlib import Path

import numpy as np

OLD=Path('data/direct-flow-validation/beltrami-v1')
CASES=((8,23),(16,91),(32,363),(16,182),(16,364))
H=.004;T=.05;RHO=1060.;NU=.004/RHO;A=.005
C=[(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),
 (1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),
 (0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)]
W=[float(np.float32(1/3))]+[float(np.float32(1/18))]*6+[float(np.float32(1/36))]*12
WE=[1/3]+[1/18]*6+[1/36]*12


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def moments(a):
    rho=np.sum(a,axis=-1)
    mom=np.stack([sum(c[i]*a[...,q] for q,c in enumerate(C)) for i in range(3)],axis=-1)
    return rho,mom


def one_step(current,base,n,steps):
    target_rho,target_mom=moments(base);target_u=target_mom/target_rho[...,None]
    stream=np.empty_like(current)
    for q,(x,y,z) in enumerate(C):stream[...,q]=np.roll(current[...,q],(z,y,x),axis=(0,1,2))
    rho,mom=moments(stream);u=mom/rho[...,None];speed=np.sum(u*u,axis=-1)
    omega=float(np.float32(1/(.5+3*NU*(T/steps)/(H/n)**2)))
    for q,c in enumerate(C):
        dot=sum(c[i]*u[...,i] for i in range(3));eq=W[q]*rho*(1+3*dot+4.5*dot*dot-1.5*speed)
        stream[...,q]+=omega*(eq-stream[...,q])
    rho,mom=moments(stream);dr=float(np.mean(target_rho)-np.mean(rho));target=(rho+dr)[...,None]*target_u
    for q,c in enumerate(C):
        stream[...,q]+=WE[q]*(dr+3*sum(c[i]*(target[...,i]-mom[...,i]) for i in range(3)))
    return stream


def exact(n):
    q=(np.arange(n)+.5)*2*math.pi/n;z,y,x=np.meshgrid(q,q,q,indexing='ij')
    decay=math.exp(-NU*(2*math.pi/H)**2*T)
    v=A*decay*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)
    ss=np.sum(v*v,axis=-1);return v,-RHO/2*(ss-ss.mean())


def audit(root):
    started=time.monotonic();report=json.loads((root/'results.json').read_text());contract=json.loads((root/'contract.json').read_text());old=json.loads((OLD/'results.json').read_text());issues=[];rows=[];metrics={};arrays={};live_source_mismatches=[]
    if not report['completed'] or sha(root/'contract.json')!=report['contract_sha256']:issues.append('campaign or contract')
    if old['passed_all_declared_gates'] or sha(OLD/'results.json')!=contract['original_results_sha256']:issues.append('original status')
    for path,h in report['source_sha256'].items():
        if sha(root/'sources'/path)!=h:issues.append('source snapshot '+path)
        if not Path(path).is_file() or sha(Path(path))!=h:live_source_mismatches.append(path)
    for kind,h in contract['binary_sha256'].items():
        if sha(root/(kind+'-executable'))!=h:issues.append('binary '+kind)
    oldrows={r['name']:r for r in old['runs']}
    for n,s in CASES:
        label=f'{n}-{s}';info=report['seeds'][label];source=OLD/f'beltrami-{n}-{s}-cpu/initial.f32'
        if sha(source)!=oldrows[f'beltrami-{n}-{s}-cpu']['output_sha256']['initial.f32']:issues.append('original seed '+label)
        for kind in ('one','full'):
            folder=root/f'seed-{label}-{kind}';job=info['jobs'][kind]
            if job['exit_code']!=0 or not job['resource_passed']:issues.append('seed job '+label)
            for name,h in job['outputs'].items():
                if sha(folder/name)!=h:issues.append('seed file '+label+'/'+name)
        seed=np.fromfile(source,dtype='<f4').reshape(n,n,n,19).astype('f8')
        folder=root/f'seed-{label}-full';final=np.fromfile(folder/'final.f64',dtype='<f8').reshape(n,n,n,19)
        half=np.fromfile(folder/'halfway.f64',dtype='<f8').reshape(n,n,n,19)
        candidate=np.fromfile(folder/'initial.f32',dtype='<f4').reshape(n,n,n,19)
        one=np.fromfile(root/f'seed-{label}-one/final.f64',dtype='<f8').reshape(n,n,n,19)
        oneerr=float(np.max(np.abs(one-one_step(seed,seed,n,s))))
        fixederr=float(np.linalg.norm(one_step(final,seed,n,s)-final)/np.linalg.norm(final-seed))
        ratio=float(np.linalg.norm(final-half)/np.linalg.norm(final-seed))
        rho0,j0=moments(seed);r,j=moments(final);rr,jj=moments(candidate.astype('f8'));u0=j0/rho0[...,None]
        before=float(np.max(np.abs(j/r[...,None]-u0)));after=float(np.max(np.abs(jj/rr[...,None]-u0)))
        mass=float(abs(np.mean(r)/np.mean(rho0)-1.))
        rounded=bool(np.array_equal(final.astype('<f4'),candidate));saved=info['jobs']['full']['report']
        if oneerr>1e-12 or before>1e-12 or after>2e-7 or mass>1e-12 or ratio>.005 or not rounded:issues.append('seed checks '+label)
        if abs(ratio-saved['relative_half_to_full'])>1e-12:issues.append('halfway ratio '+label)
        vr,pr=exact(n)
        for kind in ('f64','cpu','vulkan'):
            run=next(r for r in report['runs'] if r['name']==f'taylor-{n}-{s}-{kind}');runfolder=root/run['name']
            if run['status']!='completed' or not run['resource_passed'] or run['initial_sha256']!=sha(folder/'initial.f32'):issues.append('run '+run['name'])
            for name,h in run['output_sha256'].items():
                if sha(runfolder/name)!=h:issues.append('output '+run['name']+'/'+name)
            density=np.fromfile(runfolder/'density.f64',dtype='<f8').reshape(n,n,n)
            velocity=np.fromfile(runfolder/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
            p=(H/n/(T/s))**2/3*(density-density.mean())
            ve=float(np.linalg.norm(velocity-vr)/np.linalg.norm(vr));pe=float(np.linalg.norm(p-pr)/np.linalg.norm(pr))
            m=report['metrics'][f'{n}-{s}-{kind}']
            if abs(ve-m['velocity_error'])>1e-12 or abs(pe-m['pressure_error'])>1e-12:issues.append('metrics '+run['name'])
            metrics[(n,s,kind)]=(ve,pe);arrays[(n,s,kind)]=(velocity,p)
        rows.append({'n':n,'steps':s,'one_step_max':oneerr,'fixed_point_residual_relative':fixederr,
                     'half_to_full_relative':ratio,'velocity_before':before,'velocity_after':after,'mass_relative':mass})
        print(json.dumps(rows[-1]),flush=True)
    refinement={}
    for kind in ('f64','cpu','vulkan'):
        pressure=[metrics[(n,s,kind)][1] for n,s in CASES[:3]];passed=pressure[0]>pressure[1]>pressure[2]
        if passed!=report['gates'][kind]['pressure_refinement']:issues.append('refinement '+kind)
        vref,pref=exact(16);timed=[arrays[(16,s,kind)] for s in (91,182,364)]
        dp=[float(np.linalg.norm(timed[i][1]-timed[i+1][1])/np.linalg.norm(pref)) for i in (0,1)]
        if max(abs(a-b) for a,b in zip(dp,report['summaries'][kind]['pressure_time_differences']))>1e-12:issues.append('sensitivity '+kind)
        refinement[kind]={'pressure_errors':pressure,'passed':passed,'pressure_time_differences':dp}
    elapsed=time.monotonic()-started;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return {'schema':'density-relaxed-init-audit-v1','passed':not issues and len(rows)==5 and elapsed<=120 and rss<=2*1024*1024,
       'issues':issues,'results_sha256':sha(root/'results.json'),'audit_script_sha256':sha(Path(__file__)),'cases':rows,
       'refinement':refinement,'elapsed_s':elapsed,'peak_rss_kib':rss,'live_source_mismatches':live_source_mismatches,
       'original_benchmark_still_failed':True,'independent_acceptance':False}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    result=audit(a.input)
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues'],'refinement':result['refinement']}),flush=True)
    raise SystemExit(0 if result['passed'] else 2)
