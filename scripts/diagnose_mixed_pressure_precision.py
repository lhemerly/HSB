#!/usr/bin/env python3
"""Compare saved centered mixed-flow results to f64 population evolution."""
import argparse
import json
import shutil
import time
from pathlib import Path

import numpy as np
import audit_mixed_flow_reference as sampling
import benchmark_centered_vulkan as runner
import benchmark_direct_flow as common
import benchmark_voxel_adapter as voxel

PLAN=Path('docs/mixed-pressure-precision-plan.md')
OLD=Path('data/direct-flow-validation/mixed-lattice-v2')
OLD_AUDIT=Path('data/direct-flow-validation/mixed-lattice-audit-v2.json')
REFERENCE=Path('data/direct-flow-validation/mixed-reference-v1/mixed-72-40')
REFERENCE_AUDIT=Path('data/direct-flow-validation/mixed-reference-audit-v2.json')
F64=Path('data/direct-flow-validation/centered-tube-v1')
F64_AUDIT=Path('data/direct-flow-validation/centered-tube-audit-v1.json')
RHO=1060.;H=.004;T=.04;N=24;NU=.004/RHO
STEPS=(164,328,656)


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    old=json.loads((OLD/'results.json').read_text());oa=json.loads(OLD_AUDIT.read_text())
    refa=json.loads(REFERENCE_AUDIT.read_text());refr=json.loads((REFERENCE/'report.json').read_text())
    fc=json.loads((F64/'contract.json').read_text());fa=json.loads(F64_AUDIT.read_text())
    assert oa['passed'] and oa['results_sha256']==common.sha(OLD/'results.json')
    assert refa['passed'] and refa['report_sha256']['mixed-72-40']==common.sha(REFERENCE/'report.json')
    assert fa['passed'] and fa['results_sha256']==common.sha(F64/'results.json')
    assert common.sha(F64/'contract.json')==json.loads((F64/'results.json').read_text())['contract_sha256']
    assert common.sha(F64/'f64-executable')==fc['binary_sha256']['f64']
    for filename,digest in refr['output_sha256'].items():assert common.sha(REFERENCE/filename)==digest
    for variant in ('equilibrium','corrected'):
        for s in STEPS:
            seed=OLD/f'seed-24-{s}'/(variant+'.f32')
            assert common.sha(seed)==old['seedrows'][f'24-{s}'][variant+'_sha256']
            for backend in ('cpu','vulkan'):
                row=next(r for r in old['runs'] if r['variant']==variant and r['name']==f'mixed-24-{s}-{backend}')
                for name,digest in row['output_sha256'].items():assert common.sha(OLD/variant/row['name']/name)==digest
    paths=[PLAN,Path('scripts/diagnose_mixed_pressure_precision.py'),Path('scripts/benchmark_centered_vulkan.py'),
           Path('scripts/benchmark_voxel_adapter.py'),Path('scripts/benchmark_direct_flow.py'),Path('scripts/audit_mixed_flow_reference.py')]
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    exe=out/'f64-executable';shutil.copy2(F64/'f64-executable',exe)
    common.save(out/'contract.json',{'schema':'mixed-pressure-precision-contract-v1','source_sha256':hashes,
      'binary_sha256':common.sha(exe),'old_results_sha256':common.sha(OLD/'results.json'),
      'old_audit_sha256':common.sha(OLD_AUDIT),'reference_audit_sha256':common.sha(REFERENCE_AUDIT),
      'f64_contract_sha256':common.sha(F64/'contract.json'),'f64_audit_sha256':common.sha(F64_AUDIT),
      'steps':STEPS,'variants':['equilibrium','corrected']})
    v0=np.fromfile(REFERENCE/'velocity.f64',dtype='<f8').reshape(72,72,72,3)
    p0=np.fromfile(REFERENCE/'pressure.f64',dtype='<f8').reshape(72,72,72)
    vr,vi=sampling.sample_centers(v0,N);pr,pi=sampling.sample_centers(p0,N);assert max(vi,pi)<1e-10
    pn=np.linalg.norm(pr);vn=np.linalg.norm(vr);mask=np.ones((N,N,N),dtype=bool)
    runs=[];one_step={};metrics={};comparison={};fields={};gates={}
    for variant in ('equilibrium','corrected'):
        for s in STEPS:
            seed=OLD/f'seed-24-{s}'/(variant+'.f32');label=f'{variant}-{s}'
            one=runner.execute(out,exe,label+'-one',seed,N,s,1,T,'f64',None,start);runs.append(one)
            if one['status']!='completed' or not one['resource_passed']:
                gates[label+'-one']=False;continue
            h=H/N;dt=T/s;omega=float(np.float32(1/(.5+3*NU*dt/h**2)))
            expected,_,_,_,_=voxel.one_step(np.fromfile(seed,dtype='<f4'),mask,omega,0.)
            actual=np.fromfile(out/one['name']/'trial.f64',dtype='<f8').reshape(N,N,N,19)
            error=float(np.max(np.abs(actual-expected)))
            one_step[label]={'maximum_absolute_population_error':error,'omega_f32_widened':omega}
            gates[label+'-one']=error<=1e-12
            full=runner.execute(out,exe,label+'-full',seed,N,s,s,T,'f64',None,start);runs.append(full)
            if full['status']!='completed' or not full['resource_passed']:
                gates[label+'-full']=False;continue
            folder=out/full['name'];pops=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(N,N,N,19)
            density=np.fromfile(folder/'density.f64',dtype='<f8').reshape(N,N,N)
            velocity=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(N,N,N,3)
            rho=np.sum(pops,axis=-1);mom=np.einsum('...q,qa->...a',pops,voxel.C)
            reconstructed_v=mom/rho[...,None]*(h/dt)
            rhoerr=float(np.max(np.abs(density-rho*RHO)));verr=float(np.max(np.abs(velocity-reconstructed_v)))
            pressure=(h/dt)**2/3*(density-density.mean());fields[label]=(velocity,pressure)
            diag=full['report'];finite=bool(np.isfinite(pops).all() and np.isfinite(density).all() and np.isfinite(velocity).all() and np.min(density)>0)
            gates[label+'-full']=finite and diag['maximum_mach']<=.15 and rhoerr<=1e-9 and verr<=1e-12
            metrics[label]={'pressure_error':float(np.linalg.norm(pressure-pr)/pn),'velocity_error':float(np.linalg.norm(velocity-vr)/vn),
               'mass_drift':diag['relative_mass_drift'],'maximum_mach':diag['maximum_mach'],'finite_positive_density':finite,
               'density_reconstruction_max_kg_m3':rhoerr,'velocity_reconstruction_max_m_s':verr}
            for backend in ('cpu','vulkan'):
                directory=OLD/variant/f'mixed-24-{s}-{backend}'
                fd=np.fromfile(directory/'density.f64',dtype='<f8').reshape(N,N,N)
                fv=np.fromfile(directory/'velocity.f64',dtype='<f8').reshape(N,N,N,3)
                fp=(h/dt)**2/3*(fd-fd.mean())
                comparison[label+'-'+backend]={'pressure_relative':float(np.linalg.norm(fp-pressure)/pn),
                    'velocity_relative':float(np.linalg.norm(fv-velocity)/vn)}
    trends={}
    for variant in ('equilibrium','corrected'):
        keys=[f'{variant}-{s}' for s in STEPS]
        if not all(k in fields for k in keys):continue
        x=[fields[k] for k in keys]
        p=[float(np.linalg.norm(x[i][1]-x[i+1][1])/pn) for i in (0,1)]
        v=[float(np.linalg.norm(x[i][0]-x[i+1][0])/vn) for i in (0,1)]
        maxcpu=max(comparison[k+'-cpu']['pressure_relative'] for k in keys)
        trends[variant]={'pressure_differences':p,'velocity_differences':v,'f64_pressure_increases':p[1]>p[0],
                         'max_f64_cpu_pressure_difference':maxcpu,'persistent_increase_supported':p[1]>p[0] and maxcpu<=.005}
    elapsed=time.monotonic()-start
    complete=len(runs)==12 and len(metrics)==6 and len(trends)==2
    gates['resource_limits']=complete and elapsed<=1800 and common.disk_bytes(out)<=1024**3 and all(r['resource_passed'] for r in runs)
    result={'schema':'mixed-pressure-precision-v1','completed':complete,'checks_passed':complete and all(gates.values()),
      'source_sha256':hashes,'contract_sha256':common.sha(out/'contract.json'),'runs':runs,'one_step':one_step,
      'metrics':metrics,'comparisons':comparison,'trends':trends,'gates':gates,'wall_s':elapsed,
      'corrected_original_gate_still_failed':True,'original_beltrami_failed':True,'clinical_acceptance':False}
    common.save(out/'results.json',result)
    print(json.dumps({'completed':complete,'checks_passed':result['checks_passed'],'trends':trends,'gates':gates}),flush=True)
    return result['checks_passed']


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
