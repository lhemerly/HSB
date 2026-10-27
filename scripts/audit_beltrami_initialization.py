#!/usr/bin/env python3
"""Independent audit of the exploratory CPU Beltrami initialization experiment."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT=Path('data/direct-flow-validation/initialization-experiment-v2')
OLD=Path('data/direct-flow-validation/beltrami-v1')
H=.004; A=.005; RHO=1060.; NU=.004/RHO
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],
 [0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
W=np.asarray([1/3]+[1/18]*6+[1/36]*12,dtype=np.float32).astype('f8')


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def velocity(x,y,z,t=0.):
    decay=np.exp(-NU*(2*np.pi/H)**2*t)
    return A*decay*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)


def audit():
    summary=json.loads((ROOT/'summary.json').read_text());contract=json.loads((ROOT/'contract.json').read_text())
    assert summary['complete'] and not summary['original_benchmark_passed'] and not summary['acceptance_claim']
    assert sha(ROOT/'contract.json')==summary['contract_sha256']
    assert sha(OLD/'results.json')==contract['failed_results_sha256']
    for file,digest in summary['output_sha256'].items():assert sha(ROOT/file)==digest,file
    assert len(summary['runs'])==12
    checks=[]; max_increment_error=0.; max_pressure_error=0.; max_velocity_error=0.
    for n,steps in [(8,23),(16,91),(32,363)]:
        t0=(np.arange(n)+.5)*2*np.pi/n; z,y,x=np.meshgrid(t0,t0,t0,indexing='ij'); points=[x,y,z]
        v=velocity(*points); delta=1e-6
        grads=[]
        for j in range(3):
            plus=points.copy(); minus=points.copy();plus[j]=points[j]+delta;minus[j]=points[j]-delta
            grads.append((velocity(*plus)-velocity(*minus))/(2*delta)*(2*np.pi/H))
        grad=np.stack(grads,axis=-1)
        dt=.05/steps;h=H/n; tau=.5+3*NU*dt/h**2
        dens=1-1.5*(dt/h)**2*(np.sum(v*v,axis=-1)-3*A*A)
        grad_rho=-3*(dt/h)**2*np.sum(v[..., :,None]*grad,axis=-2)
        dv=-NU*grad_rho/dens[...,None]
        # Independent explicit sum over all lattice directions and tensor axes.
        stress=np.zeros((n,n,n,19)); continuity=np.zeros_like(stress)
        for q,c in enumerate(C):
            for a in range(3):
                continuity[...,q]+=3*W[q]*dens*(dt/h)*c[a]*dv[...,a]
                for b in range(3):
                    stress[...,q]+=-3*(tau-1)*W[q]*dens*dt*c[a]*c[b]*grad[...,a,b]
        base=np.fromfile(OLD/f'beltrami-{n}-{steps}-cpu/initial.f32',dtype='<f4').reshape(n,n,n,19)
        for variant in ['control','stress','continuity','combined']:
            row=next(r for r in summary['runs'] if r['n']==n and r['variant']==variant)
            work=ROOT/f'{variant}-{n}'; candidate=np.fromfile(work/'initial.f32',dtype='<f4').reshape(base.shape)
            increment={'control':0.,'stress':stress,'continuity':continuity,'combined':stress+continuity}[variant]
            # Independent finite-difference derivative produces differences well below one f32 ULP.
            ideal=base.astype('f8')+increment
            rounding=np.abs(candidate.astype('f8')-ideal)
            allowance=np.spacing(candidate).astype('f8')*.501 + 1e-12
            assert np.all(rounding<=allowance),(n,variant,float(np.max(rounding-allowance)))
            max_increment_error=max(max_increment_error,float(np.max(rounding)))
            trace=json.loads((work/'trace/trace.json').read_text())
            assert len(trace['frames'])==len(row['frames'])
            for frame,measurement in zip(trace['frames'],row['frames']):
                dens_final=np.fromfile(work/'trace'/frame['density'],dtype='<f8').reshape(n,n,n)
                u=np.fromfile(work/'trace'/frame['velocity'],dtype='<f8').reshape(n,n,n,3)
                vref=velocity(x,y,z,frame['time_s']); speed2=np.sum(vref*vref,axis=-1)
                pref=-RHO/2*(speed2-np.mean(speed2))
                p=(h/dt)**2/3*(dens_final-np.mean(dens_final))
                pe=float(np.linalg.norm(p-pref)/np.linalg.norm(pref));ve=float(np.linalg.norm(u-vref)/np.linalg.norm(vref))
                max_pressure_error=max(max_pressure_error,abs(pe-measurement['pressure_relative_l2']))
                max_velocity_error=max(max_velocity_error,abs(ve-measurement['velocity_relative_l2']))
                assert abs(pe-measurement['pressure_relative_l2'])<1e-12 and abs(ve-measurement['velocity_relative_l2'])<1e-12
            if variant=='control':
                for old,new in [('initial.f32',work/'initial.f32'),('velocity.f64',work/'trace'/trace['frames'][-1]['velocity']),('density.f64',work/'trace'/trace['frames'][-1]['density'])]:
                    assert sha(new)==sha(OLD/f'beltrami-{n}-{steps}-cpu'/old)
            checks.append({'n':n,'variant':variant,'frames':len(trace['frames']),'passed':True})
    return {'schema':'hemo-beltrami-initialization-independent-audit-v1','passed':True,
      'script_sha256':sha(__file__),'summary_sha256':sha(ROOT/'summary.json'),'checks':checks,'output_files_verified':len(summary['output_sha256']),
      'max_independent_increment_rounding_error':max_increment_error,
      'max_pressure_error_discrepancy':max_pressure_error,'max_velocity_error_discrepancy':max_velocity_error,
      'method':'finite-difference derivatives, explicit lattice sum and independent frame-by-frame reference',
      'original_benchmark_failed':True,'independent_acceptance':False,'clinical_acceptance':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=audit()
    with a.output.open('x') as f: json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps(result))
