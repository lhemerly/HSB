#!/usr/bin/env python3
"""Independent reconstruction and fixed-gate audit of the new-grid holdout."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT=Path('data/direct-flow-validation/continuity-holdout-v1')
H=.004;RHO=1060.;NU=.004/1060.;A=.006;T=.04
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],
 [0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
W=np.asarray([1/3]+[1/18]*6+[1/36]*12,dtype=np.float32).astype('f8')


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def u(x,y,z,t):
    return A*np.exp(-NU*(2*np.pi/H)**2*t)*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)


def audit():
    result=json.loads((ROOT/'results.json').read_text());contract=json.loads((ROOT/'contract.json').read_text())
    assert sha(ROOT/'contract.json')==result['contract_sha256'] and sha(ROOT/'direct_flow_benchmark')==result['binary_sha256']
    for p,digest in result['source_sha256'].items():assert sha(ROOT/'sources'/p)==digest,p
    assert len(result['runs'])==20
    metrics={}; errors={'density_kg_m3':0.,'velocity_m_s':0.,'initial_population':0.,'metric':0.}
    files=0; parity_pressure={}
    for row in result['runs']:
        assert row['status']=='completed' and all(row['resource_gates'].values())
        name=row['name'];path=ROOT/name;r=row['report'];n=r['dimensions'][0];dt=r['timestep_s'];h=r['spacing_m']
        for f,digest in row['output_sha256'].items():assert sha(path/f)==digest,(name,f);files+=1
        pop=np.fromfile(path/'trial.f32',dtype='<f4').astype('f8').reshape(-1,19)
        assert np.isfinite(pop).all()
        density=pop.sum(axis=1);momentum=pop@C
        reconstructed_v=(momentum/density[:,None])*(h/dt); reconstructed_density=density*RHO
        reported_v=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(-1,3)
        reported_density=np.fromfile(path/'density.f64',dtype='<f8')
        errd=float(np.max(np.abs(reconstructed_density-reported_density)))
        errv=float(np.max(np.abs(reconstructed_v-reported_v)))
        errors['density_kg_m3']=max(errors['density_kg_m3'],errd);errors['velocity_m_s']=max(errors['velocity_m_s'],errv)
        assert errd<.002 and errv<3e-8
        phase=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(phase,phase,phase,indexing='ij')
        ref=u(x,y,z,T).reshape(-1,3);refp=-RHO/2*(np.sum(ref**2,axis=-1)-np.mean(np.sum(ref**2,axis=-1)))
        pressure=(h/dt)**2/3*(reported_density-reported_density.mean())
        verror=float(np.linalg.norm(reported_v-ref)/np.linalg.norm(ref))
        perror=float(np.linalg.norm(pressure-refp)/np.linalg.norm(refp))
        prior=result['metrics'][name]
        errors['metric']=max(errors['metric'],abs(verror-prior['velocity_relative_l2']),abs(perror-prior['pressure_relative_l2']))
        assert abs(verror-prior['velocity_relative_l2'])<1e-12 and abs(perror-prior['pressure_relative_l2'])<1e-12
        grid=reported_v.reshape(n,n,n,3)
        divergence=sum((np.roll(grid[...,j],-1,axis=2-j)-np.roll(grid[...,j],1,axis=2-j))/(2*h) for j in range(3))
        dimensionless=float(H*np.sqrt(np.mean(divergence*divergence))/np.sqrt(np.mean(np.sum(grid*grid,axis=-1))))
        assert abs(dimensionless-prior['normalized_discrete_divergence'])<1e-12
        assert r['diagnostics']['maximum_mach']<=.15 and r['diagnostics']['relative_mass_drift']<=.002
        assert np.all(reported_density>0) and np.isfinite(reported_v).all()
        metrics[name]={'v':verror,'p':perror,'pressure':pressure,'velocity':reported_v,'divergence':dimensionless}
        if r['case']=='holdout-continuity' and name.endswith('-cpu'):
            control=ROOT/name.replace('holdout-continuity','holdout-control')/'initial.f32'
            base=np.fromfile(control,dtype='<f4').reshape(n,n,n,19);actual=np.fromfile(path/'initial.f32',dtype='<f4').reshape(base.shape)
            v0=u(x,y,z,0.);points=[x,y,z];eps=1e-6;grad=[]
            for j in range(3):
                pp=points.copy();mm=points.copy();pp[j]=points[j]+eps;mm[j]=points[j]-eps
                grad.append((u(*pp,0.)-u(*mm,0.))/(2*eps)*(2*np.pi/H))
            grad=np.stack(grad,axis=-1);dens=1-1.5*(dt/h)**2*(np.sum(v0*v0,axis=-1)-3*A*A)
            grad_rho=-3*(dt/h)**2*np.sum(v0[..., :,None]*grad,axis=-2);dv=-NU*grad_rho/dens[...,None]
            delta=np.zeros_like(base,dtype='f8')
            for q,c in enumerate(C):
                for axis in range(3):delta[...,q]+=3*W[q]*dens*(dt/h)*c[axis]*dv[...,axis]
            residual=np.abs(actual.astype('f8')-base.astype('f8')-delta)
            assert np.all(residual<=np.spacing(actual).astype('f8')*.501+1e-12)
            errors['initial_population']=max(errors['initial_population'],float(residual.max()))
    for case in ['holdout-control','holdout-continuity']:
        for n,s in [(12,41),(24,164),(48,653),(24,328),(24,656)]:
            cpu=f'{case}-{n}-{s}-cpu';gpu=f'{case}-{n}-{s}-vulkan'
            assert sha(ROOT/cpu/'initial.f32')==sha(ROOT/gpu/'initial.f32')
            cp=metrics[cpu]['pressure'];gp=metrics[gpu]['pressure']
            parity_pressure[f'{case}-{n}-{s}']=float(np.linalg.norm(cp-gp)/np.linalg.norm(cp))
            cv=metrics[cpu]['velocity'];gv=metrics[gpu]['velocity']
            assert np.linalg.norm(cv-gv)/np.linalg.norm(cv)<=.005 and np.max(np.abs(cv-gv))<=1e-4
        for b in ['cpu','vulkan']:
            names=[f'{case}-{n}-{s}-{b}' for n,s in [(12,41),(24,164),(48,653)]]
            v=[metrics[n]['v'] for n in names];p=[metrics[n]['p'] for n in names]
            assert v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25
            assert p[0]>p[1]>p[2] and v[-1]<=.05 and p[-1]<=.2 and metrics[names[-1]]['divergence']<=.05
            names=[f'{case}-24-{s}-{b}' for s in (164,328,656)]
            phase=(np.arange(24)+.5)*2*np.pi/24;zz,yy,xx=np.meshgrid(phase,phase,phase,indexing='ij')
            norm=np.linalg.norm(u(xx,yy,zz,T))
            differences=[np.linalg.norm(metrics[names[i]]['velocity']-metrics[names[i+1]]['velocity'])/norm for i in (0,1)]
            assert differences[1]<=.02 and differences[1]<=differences[0]
    assert result['candidate_passed'] and result['control_passed'] and all(result['gates'].values())
    return {'schema':'hemo-beltrami-continuity-holdout-independent-audit-v1','passed':True,
      'script_sha256':sha(__file__),'results_sha256':sha(ROOT/'results.json'),'run_count':20,'output_files_verified':files,'maximum_reconstruction_discrepancy':errors,
      'pressure_cpu_gpu_relative_differences':parity_pressure,
      'candidate_and_control_passed_prespecified_holdout':True,'causal_fix_established':False,
      'general_3d_acceptance':False,'clinical_acceptance':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=audit()
    with a.output.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(r))
