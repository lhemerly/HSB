#!/usr/bin/env python3
"""Reconstruct and independently audit the f64 evolution diagnostic."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import numpy as np

ROOT=Path('data/direct-flow-validation/f64-evolution-v1')
OLD=Path('data/direct-flow-validation/beltrami-v1')
HOLD=Path('data/direct-flow-validation/continuity-holdout-v1')
H=.004;RHO=1060.;NU=.004/RHO
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],
 [0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def audit():
    d=json.loads((ROOT/'results.json').read_text());c=json.loads((ROOT/'contract.json').read_text())
    assert d['completed'] and len(d['runs'])==18 and not d['original_benchmark_passed']
    assert sha(ROOT/'contract.json')==d['contract_sha256'] and sha(ROOT/'precision_reference')==d['binary_sha256']
    assert sha(ROOT/'one-step-verification.json')==d['one_step_verification_sha256']
    for p,h in d['source_sha256'].items():assert sha(ROOT/'sources'/p)==h,p
    one=json.loads((ROOT/'one-step-verification.json').read_text());assert one['passed']
    # Independent scalar stream/collision calculation at three chosen cells and
    # all directions for both modes, using only the original f32 populations.
    initial=np.fromfile(OLD/'beltrami-16-91-cpu/initial.f32',dtype='<f4').reshape(16,16,16,19).astype('f8')
    one_step_max=0.
    for row in one['runs']:
        mode=row['report']['mode'];w=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4' if mode=='rounded' else 'f8').astype('f8')
        after=np.fromfile(ROOT/row['name']/'trial.f64',dtype='<f8').reshape(16,16,16,19)
        for z,y,x in [(0,0,0),(7,8,9),(15,15,15)]:
            f=np.array([initial[(z-int(c[2]))%16,(y-int(c[1]))%16,(x-int(c[0]))%16,q] for q,c in enumerate(C)])
            rho=math.fsum(f);mom=[math.fsum(f[q]*int(C[q,j]) for q in range(19)) for j in range(3)]
            vel=[m/rho for m in mom];v2=sum(v*v for v in vel)
            for q in range(19):
                dot=sum(int(C[q,j])*vel[j] for j in range(3));eq=w[q]*rho*(1+3*dot+4.5*dot*dot-1.5*v2)
                val=f[q]-row['report']['omega_f32_widened']*(f[q]-eq)
                one_step_max=max(one_step_max,abs(val-after[z,y,x,q]))
    assert one_step_max<2e-14
    pressure={};max_dens=0.;max_velocity=0.;max_metric=0.;mass_drifts={};count=0
    for row in d['runs']:
        assert row['passed_runtime'] and row['maximum_rss_kib']<=2*1024*1024
        name=row['name'];folder=ROOT/name;r=row['report'];n=r['n'];total=r['total_steps'];dt=r['timestep_s'];h=r['spacing_m']
        for f,digest in row['output_sha256'].items():assert sha(folder/f)==digest,(name,f);count+=1
        src=OLD if name.startswith('original-') else HOLD
        case='beltrami' if name.startswith('original-') else 'holdout-control' if 'holdout-control' in name else 'holdout-continuity'
        amp=.005 if case=='beltrami' else .006;original=src/f'{case}-{n}-{total}-cpu'
        assert sha(original/'initial.f32')==row['initial_sha256']
        f=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(-1,19);assert np.isfinite(f).all()
        rho=f.sum(axis=1);momentum=f@C;v=(momentum/rho[:,None])*(h/dt)
        reported_rho=np.fromfile(folder/'density.f64',dtype='<f8');reported_v=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(-1,3)
        max_dens=max(max_dens,float(np.max(np.abs(rho*RHO-reported_rho))))
        max_velocity=max(max_velocity,float(np.max(np.abs(v-reported_v))))
        assert np.max(np.abs(rho*RHO-reported_rho))<2e-12 and np.max(np.abs(v-reported_v))<1e-14
        assert abs(float(np.sum(rho))-r['final_mass_lattice'])<1e-8
        mass_drifts[name]=r['relative_mass_drift']
        if r['mode']=='exact':assert r['relative_mass_drift']<1e-10
        a=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(a,a,a,indexing='ij')
        ref=amp*np.exp(-NU*(2*np.pi/H)**2*r['duration_s'])*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1).reshape(-1,3)
        v2=np.sum(ref*ref,axis=-1);pref=-RHO/2*(v2-v2.mean());p=(h/dt)**2/3*(reported_rho-reported_rho.mean())
        v_error=float(np.linalg.norm(reported_v-ref)/np.linalg.norm(ref));p_error=float(np.linalg.norm(p-pref)/np.linalg.norm(pref))
        m=d['metrics'][name];max_metric=max(max_metric,abs(v_error-m['velocity_relative_l2']),abs(p_error-m['pressure_relative_l2']))
        assert abs(v_error-m['velocity_relative_l2'])<1e-12 and abs(p_error-m['pressure_relative_l2'])<1e-12
        pressure[(case,total,r['mode'])]=p
    for campaign,case,n,base,amp,t in [('original','beltrami',16,91,.005,.05),('holdout','holdout-control',24,164,.006,.04),('holdout','holdout-continuity',24,164,.006,.04)]:
        a=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(a,a,a,indexing='ij')
        v=amp*np.exp(-NU*(2*np.pi/H)**2*t)*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)
        v2=np.sum(v*v,axis=-1);norm=np.linalg.norm(-RHO/2*(v2-v2.mean()))
        for mode in ['rounded','exact']:
            arrays=[pressure[(case,base*k,mode)] for k in (1,2,4)]
            actual=[float(np.linalg.norm(arrays[i]-arrays[i+1])/norm) for i in (0,1)]
            expected=d['comparisons'][f'{campaign}_{case}_{mode}_pressure_time']
            assert np.max(np.abs(np.array(actual)-expected))<1e-12
    return {'schema':'hemo-f64-evolution-independent-audit-v1','passed':True,'script_sha256':sha(__file__),
      'results_sha256':sha(ROOT/'results.json'),'runs':18,'output_files_verified':count,
      'one_step_scalar_max_abs_error':one_step_max,'max_density_reconstruction_kg_m3':max_dens,
      'max_velocity_reconstruction_m_s':max_velocity,'max_metric_discrepancy':max_metric,
      'mass_drifts':mass_drifts,'original_benchmark_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args();d=audit()
    with a.output.open('x') as f:json.dump(d,f,indent=2);f.write('\n')
    print(json.dumps(d))
