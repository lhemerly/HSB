#!/usr/bin/env python3
"""Independently verify the centered-f32 experiment and fixed gates."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np

ROOT=Path('data/direct-flow-validation/shifted-precision-v1');REFERENCE=Path('data/direct-flow-validation/f64-evolution-v1')
H=.004;RHO=1060.;NU=.004/1060.
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],
 [0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def audit():
    d=json.loads((ROOT/'results.json').read_text());c=json.loads((ROOT/'contract.json').read_text())
    assert d['completed'] and len(d['runs'])==9 and sha(ROOT/'contract.json')==d['contract_sha256']
    assert sha(ROOT/'shifted_precision')==d['binary_sha256'] and sha(REFERENCE/'results.json')==c['reference_results_sha256']
    assert sha(ROOT/'one-step-verification.json')==d['one_step_verification_sha256']
    for path,digest in d['source_sha256'].items():assert sha(ROOT/'sources'/path)==digest,path
    one=json.loads((ROOT/'one-step-verification.json').read_text());assert one['passed']
    a=np.fromfile(ROOT/'one-step/trial.f64',dtype='<f8');b=np.fromfile(REFERENCE/'one-step-rounded/trial.f64',dtype='<f8')
    one_error=float(np.max(np.abs(a-b)));assert one_error<=2e-7 and one_error==one['max_absolute_population_difference']
    count=0;md=mv=mm=0.;gates={};details={}
    for row in d['runs']:
        assert row['runtime_passed'];name=row['name'];folder=ROOT/name;r=row['report'];n=r['n'];dt=r['timestep_s'];h=r['spacing_m']
        for file,digest in row['output_sha256'].items():assert sha(folder/file)==digest,(name,file);count+=1
        g=np.fromfile(folder/'shifted.f32',dtype='<f4').reshape(-1,19).astype('f8');pop=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(-1,19)
        assert np.array_equal(g+W,pop) and np.isfinite(pop).all()
        rho=pop.sum(axis=1);mom=pop@C;v=mom/rho[:,None]*(h/dt)
        reportedrho=np.fromfile(folder/'density.f64',dtype='<f8');reportedv=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(-1,3)
        md=max(md,float(np.max(np.abs(rho*RHO-reportedrho))));mv=max(mv,float(np.max(np.abs(v-reportedv))))
        assert np.max(np.abs(rho*RHO-reportedrho))<2e-12 and np.max(np.abs(v-reportedv))<1e-14
        reference=REFERENCE/(name+'-rounded');rrho=np.fromfile(reference/'density.f64',dtype='<f8');rv=np.fromfile(reference/'velocity.f64',dtype='<f8').reshape(-1,3)
        amplitude=.005 if name.startswith('original-') else .006;t=r['duration_s']
        phase=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(phase,phase,phase,indexing='ij')
        exact=amplitude*np.exp(-NU*(2*np.pi/H)**2*t)*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1).reshape(-1,3)
        speed=np.sum(exact*exact,axis=-1);ep=-RHO/2*(speed-speed.mean());factor=(h/dt)**2/3
        p=factor*(reportedrho-reportedrho.mean());rp=factor*(rrho-rrho.mean());pn=np.linalg.norm(ep);vn=np.linalg.norm(exact)
        dp=float(np.linalg.norm(p-rp)/pn);dv=float(np.linalg.norm(reportedv-rv)/vn)
        pe=float(np.linalg.norm(p-ep)/pn);ve=float(np.linalg.norm(reportedv-exact)/vn);m=d['metrics'][name]
        mm=max(mm,abs(dp-m['pressure_difference_to_f64_relative_reference']),abs(dv-m['velocity_difference_to_f64_relative_reference']),abs(pe-m['pressure_relative_l2']),abs(ve-m['velocity_relative_l2']))
        assert mm<1e-12
        passed=dp<=.01 and dv<=.005 and r['maximum_mach']<=.15 and r['relative_mass_drift']<=.002 and np.all(reportedrho>0) and np.isfinite(reportedv).all()
        assert passed==d['gates'][name];gates[name]=bool(passed)
        details[name]={'pressure_difference_to_f64_relative_reference':dp,'velocity_difference_to_f64_relative_reference':dv}
    assert all(gates.values())==d['passed_all_declared_gates']
    return {'schema':'hemo-shifted-precision-independent-audit-v1','passed':True,'script_sha256':sha(__file__),
      'results_sha256':sha(ROOT/'results.json'),'runs':len(gates),'output_files_verified':count,'one_step_max_absolute_difference':one_error,
      'max_density_reconstruction_kg_m3':md,'max_velocity_reconstruction_m_s':mv,'max_metric_discrepancy':mm,'gates':gates,
      'max_pressure_difference_to_f64_relative_reference':max(v['pressure_difference_to_f64_relative_reference'] for v in details.values()),
      'cpu_only':True,'original_benchmark_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();d=audit()
    with a.output.open('x') as f:json.dump(d,f,indent=2);f.write('\n')
    print(json.dumps(d))
