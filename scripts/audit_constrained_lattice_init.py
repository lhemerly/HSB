#!/usr/bin/env python3
"""Independent reconstruction of constrained seeds and saved solver metrics."""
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


def reconstruct(base,n,s):
    f=base.astype('f8');target_rho,target_mom=moments(f);half=None
    h=H/n;dt=T/s;omega=float(np.float32(1/(.5+3*NU*dt/(h*h))))
    for k in range(96):
        streamed=np.empty_like(f)
        for q,(x,y,z) in enumerate(C):streamed[...,q]=np.roll(f[...,q],(z,y,x),axis=(0,1,2))
        rho,mom=moments(streamed);u=mom/rho[...,None];speed=np.sum(u*u,axis=-1)
        for q,c in enumerate(C):
            dot=sum(c[i]*u[...,i] for i in range(3));eq=W[q]*rho*(1+3*dot+4.5*dot*dot-1.5*speed)
            streamed[...,q]=streamed[...,q]+omega*(eq-streamed[...,q])
        rr,jj=moments(streamed);dr=target_rho-rr;dj=target_mom-jj
        for q,c in enumerate(C):
            streamed[...,q]+=WE[q]*(dr+3*sum(c[i]*dj[...,i] for i in range(3)))
        f=streamed
        if k==63:half=f.copy()
    ratio=float(np.linalg.norm(f-half)/np.linalg.norm(f-base))
    return f.astype('<f4'),ratio


def exact(n):
    q=(np.arange(n)+.5)*2*math.pi/n;z,y,x=np.meshgrid(q,q,q,indexing='ij')
    decay=math.exp(-NU*(2*math.pi/H)**2*T)
    v=A*decay*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)
    s=np.sum(v*v,axis=-1);return v,-RHO/2*(s-s.mean())


def main(root):
    start=time.monotonic();report=json.loads((root/'results.json').read_text());contract=json.loads((root/'contract.json').read_text());old=json.loads((OLD/'results.json').read_text());issues=[];rows=[];metrics={}
    if not report['completed'] or report['contract_sha256']!=sha(root/'contract.json'):issues.append('campaign or contract')
    if old['passed_all_declared_gates'] or sha(OLD/'results.json')!=contract['original_results_sha256']:issues.append('original status')
    for p,h in report['source_sha256'].items():
        if sha(root/'sources'/p)!=h or sha(Path(p))!=h:issues.append('source '+p)
    for kind,h in contract['binary_sha256'].items():
        if sha(root/(kind+'-executable'))!=h:issues.append('binary '+kind)
    oldrows={r['name']:r for r in old['runs']}
    for n,s in CASES:
        source=OLD/f'beltrami-{n}-{s}-cpu/initial.f32';saved=root/f'initial-{n}-{s}.f32';seedinfo=report['seeds'][f'{n}-{s}']
        if sha(source)!=oldrows[f'beltrami-{n}-{s}-cpu']['output_sha256']['initial.f32'] or sha(saved)!=seedinfo['candidate_sha256']:issues.append('seed hash')
        base=np.fromfile(source,dtype='<f4').reshape(n,n,n,19);actual=np.fromfile(saved,dtype='<f4').reshape(n,n,n,19)
        reconstructed,ratio=reconstruct(base,n,s);seed_error=float(np.max(np.abs(reconstructed.astype('f8')-actual.astype('f8'))))
        if seed_error>6e-8 or abs(ratio-seedinfo['relative_64_to_96'])>1e-8:issues.append('seed reconstruction '+str(n)+'-'+str(s))
        rho,j=moments(actual.astype('f8'));oldrho,oldj=moments(base.astype('f8'))
        moment_error=max(float(np.max(np.abs(rho-oldrho))),float(np.max(np.abs(j-oldj))))
        if moment_error>2e-7:issues.append('seed moment '+str(n)+'-'+str(s))
        vr,pr=exact(n)
        for kind in ('f64','cpu','vulkan'):
            run=next(r for r in report['runs'] if r['name']==f'taylor-{n}-{s}-{kind}')
            folder=root/run['name']
            if run['status']!='completed' or not run['resource_passed'] or run['initial_sha256']!=sha(saved):issues.append('run '+run['name'])
            for file,digest in run['output_sha256'].items():
                if sha(folder/file)!=digest:issues.append('output '+run['name']+'/'+file)
            density=np.fromfile(folder/'density.f64',dtype='<f8').reshape(n,n,n)
            velocity=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
            pressure=(H/n/(T/s))**2/3*(density-density.mean())
            verror=float(np.linalg.norm(velocity-vr)/np.linalg.norm(vr));perror=float(np.linalg.norm(pressure-pr)/np.linalg.norm(pr))
            expected=report['metrics'][f'{n}-{s}-{kind}']
            if abs(verror-expected['velocity_error'])>1e-12 or abs(perror-expected['pressure_error'])>1e-12:issues.append('metric '+run['name'])
            metrics[(n,s,kind)]=(verror,perror)
        rows.append({'n':n,'steps':s,'seed_maximum_difference':seed_error,'relative_64_to_96':ratio,'post_round_moment_error':moment_error})
        print(json.dumps(rows[-1]),flush=True)
    refinement={}
    for kind in ('f64','cpu','vulkan'):
        vals=[metrics[(n,s,kind)][1] for n,s in CASES[:3]]
        passed=vals[0]>vals[1]>vals[2];refinement[kind]={'pressure_errors':vals,'passed':passed}
        if passed!=report['gates'][kind]['pressure_refinement']:issues.append('refinement gate '+kind)
    elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return {'schema':'constrained-lattice-init-audit-v1','passed':not issues and len(rows)==5 and elapsed<=120 and rss<=2*1024*1024,
        'issues':issues,'results_sha256':sha(root/'results.json'),'audit_script_sha256':sha(Path(__file__)),'cases':rows,
        'pressure_refinement':refinement,'elapsed_s':elapsed,'peak_rss_kib':rss,'original_benchmark_still_failed':True,'independent_acceptance':False}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    result=main(a.input)
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues'],'pressure_refinement':result['pressure_refinement']}),flush=True)
    raise SystemExit(0 if result['passed'] else 2)
