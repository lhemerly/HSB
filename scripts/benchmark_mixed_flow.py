#!/usr/bin/env python3
"""Frozen mixed periodic flow comparison with an incompressible reference."""
import argparse
import json
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import audit_mixed_flow_reference as sampling
import benchmark_beltrami_flow as beltrami
import benchmark_direct_flow as common
import benchmark_voxel_adapter as voxel
import check_periodic_continuity_initializer as formula
import mixed_flow_spectral_reference as spectral

PLAN=Path('docs/mixed-flow-lattice-plan.md')
REF=Path('data/direct-flow-validation/mixed-reference-v1')
AUDIT=Path('data/direct-flow-validation/mixed-reference-audit-v2.json')
CASES=((12,41),(24,164),(48,653),(24,328),(24,656))


def fields(n,steps):
    grid=formula.Periodic(n);u=formula.fields(n,'mixed');jac=grid.jacobian(u);p,_=grid.pressure(u)
    acc=(-np.einsum('...j,...ij->...i',u,jac)-grid.gradient(p)/formula.RHO
         +formula.NU*np.stack([grid.laplacian(u[...,i]) for i in range(3)],axis=-1))
    pt=grid.poisson(-2*formula.RHO*np.einsum('...ij,...ji->...',jac,grid.jacobian(acc)))
    h=formula.L/n;dt=spectral.T/steps;cs2=(h/dt)**2/3
    rho=1+p/(formula.RHO*cs2);rt=pt/(formula.RHO*cs2);adv=grid.divergence(rho[...,None]*u)
    delta=grid.gradient(grid.poisson(-rt-adv))/rho[...,None]
    return np.concatenate((rho[...,None],u,delta),axis=-1),float(np.max(np.linalg.norm(delta,axis=-1)))


def main(root,voxel_binary,seed_binary):
    start=time.monotonic();root.mkdir(parents=True,exist_ok=False)
    reference_audit=json.loads(AUDIT.read_text());assert reference_audit['passed']
    assert reference_audit['source_sha256']['solver']==common.sha(Path(spectral.__file__))
    assert reference_audit['source_sha256']['audit']==common.sha(Path(sampling.__file__))
    for name,digest in reference_audit['report_sha256'].items():
        assert common.sha(REF/name/'report.json')==digest
        report=json.loads((REF/name/'report.json').read_text())
        for filename,digest in report['output_sha256'].items():assert common.sha(REF/name/filename)==digest
    paths=[PLAN,Path('docs/mixed-flow-reference-plan.md'),Path('docs/periodic-continuity-initializer-plan.md'),
           Path('scripts/benchmark_mixed_flow.py'),Path('scripts/audit_mixed_flow_reference.py'),
           Path('scripts/mixed_flow_spectral_reference.py'),Path('scripts/check_periodic_continuity_initializer.py'),
           Path('scripts/benchmark_beltrami_flow.py'),Path('scripts/benchmark_voxel_adapter.py'),Path('scripts/benchmark_direct_flow.py'),
           Path('Cargo.toml'),Path('Cargo.lock')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        target=root/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    bins={}
    for label,source in [('voxel',voxel_binary),('seed',seed_binary)]:
        bins[label]=root/(label+'-executable');shutil.copy2(source,bins[label])
    common.save(root/'contract.json',{'schema':'mixed-flow-lattice-contract-v1','source_sha256':hashes,
       'reference_audit_sha256':common.sha(AUDIT),'binary_sha256':{k:common.sha(v) for k,v in bins.items()},
       'build_command':'cargo +1.99.0 build --release -p hemo-solver-3d --features gpu --example voxel_benchmark --example mixed_seed --locked --offline',
       'cases':CASES,'variants':['equilibrium','corrected']})
    refarrays={}
    for n in (12,24,48):
        d=REF/'mixed-72-40';v=np.fromfile(d/'velocity.f64',dtype='<f8').reshape(72,72,72,3);p=np.fromfile(d/'pressure.f64',dtype='<f8').reshape(72,72,72)
        vr,vi=sampling.sample_centers(v,n);pr,pi=sampling.sample_centers(p,n)
        assert max(vi,pi)<1e-10;refarrays[n]=(vr,pr)
    card=common.card_counters();runs=[];metrics={};arrays={};seedrows={};parity={}
    for n,steps in CASES:
        seedfields,maxdelta=fields(n,steps);source=root/f'fields-{n}-{steps}.f64';seedfields.astype('<f8').tofile(source)
        seedpath=root/f'seed-{n}-{steps}';cmd=[str(bins['seed']),str(n),str(steps),str(source),str(seedpath)]
        t0=time.monotonic();proc=subprocess.run(cmd,capture_output=True,timeout=120,check=False)
        (root/f'seed-{n}-{steps}.stdout').write_bytes(proc.stdout);(root/f'seed-{n}-{steps}.stderr').write_bytes(proc.stderr)
        seedrows[f'{n}-{steps}']={'command':cmd,'exit_code':proc.returncode,'wall_s':time.monotonic()-t0,
          'fields_sha256':common.sha(source),'max_correction_m_s':maxdelta}
        if proc.returncode:break
        for variant in ('equilibrium','corrected'):
            folder=root/variant;folder.mkdir(exist_ok=True);initial=seedpath/(variant+'.f32')
            seedrows[f'{n}-{steps}'][variant+'_sha256']=common.sha(initial)
            local={}
            for backend in ('cpu','vulkan'):
                if time.monotonic()-start>1800 or common.disk_bytes(root)>1024**3:break
                row=voxel.execute(folder,bins['voxel'],'mixed',initial,n,steps,backend,card,start);row['variant']=variant;runs.append(row);local[backend]=row
            if len(local)!=2 or any(r['status']!='completed' or not r['resource_passed'] for r in local.values()):continue
            vr,pr=refarrays[n];vv={};pp={}
            for backend,row in local.items():
                path=folder/row['name'];density=np.fromfile(path/'density.f64',dtype='<f8').reshape(n,n,n)
                vv[backend]=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
                pop=np.fromfile(path/'trial.f64',dtype='<f8');pp[backend]=(spectral.L/n/(spectral.T/steps))**2/3*(density-density.mean())
                diag=row['report']['diagnostics'];key=f'{variant}-{n}-{steps}-{backend}'
                metrics[key]={'velocity_error':float(np.linalg.norm(vv[backend]-vr)/np.linalg.norm(vr)),
                  'pressure_error':float(np.linalg.norm(pp[backend]-pr)/np.linalg.norm(pr)),
                  'divergence':beltrami.divergence(vv[backend]),'maximum_mach':diag['maximum_mach'],'relative_mass_drift':diag['relative_mass_drift'],
                  'finite_positive':bool(np.isfinite(pop).all() and np.min(pop)>0 and np.isfinite(density).all() and np.min(density)>0 and np.isfinite(vv[backend]).all())}
                arrays[key]=(vv[backend],pp[backend])
            parity[f'{variant}-{n}-{steps}']={'same_input':local['cpu']['initial_sha256']==local['vulkan']['initial_sha256'],
               'velocity_relative':float(np.linalg.norm(vv['cpu']-vv['vulkan'])/np.linalg.norm(vr)),
               'velocity_max_m_s':float(np.max(np.abs(vv['cpu']-vv['vulkan']))),
               'pressure_relative':float(np.linalg.norm(pp['cpu']-pp['vulkan'])/np.linalg.norm(pr))}
    complete=len(metrics)==20 and len(parity)==10 and len(runs)==20
    gates={};comparisons={}
    for variant in ('equilibrium','corrected'):
        for backend in ('cpu','vulkan'):
            key=f'{variant}-{backend}'
            if not complete:gates[key]={'completed':False};continue
            grid=[metrics[f'{variant}-{n}-{s}-{backend}'] for n,s in CASES[:3]]
            vs=[m['velocity_error'] for m in grid];ps=[m['pressure_error'] for m in grid]
            timed=[arrays[f'{variant}-24-{s}-{backend}'] for s in (164,328,656)]
            rv,rp=refarrays[24]
            dv=[float(np.linalg.norm(timed[i][0]-timed[i+1][0])/np.linalg.norm(rv)) for i in (0,1)]
            dp=[float(np.linalg.norm(timed[i][1]-timed[i+1][1])/np.linalg.norm(rp)) for i in (0,1)]
            allm=[metrics[f'{variant}-{n}-{s}-{backend}'] for n,s in CASES]
            checks={'finite_mass_mach':all(m['finite_positive'] and m['maximum_mach']<=.15 and m['relative_mass_drift']<=.002 for m in allm),
               'fine_accuracy':vs[-1]<=.05 and ps[-1]<=.2 and grid[-1]['divergence']<=.05,
               'velocity_refinement':vs[0]>vs[1]>vs[2] and vs[0]/vs[1]>=1.25 and vs[1]/vs[2]>=1.25,
               'pressure_refinement':ps[0]>ps[1]>ps[2],
               'velocity_time_sensitivity':dv[1]<=.02 and dv[1]<=dv[0],
               'pressure_time_sensitivity':dp[1]<=.05 and dp[1]<=dp[0]}
            if variant=='corrected':checks['fine_pressure_improved']=ps[-1]<=metrics[f'equilibrium-48-653-{backend}']['pressure_error']
            gates[key]=checks;comparisons[key]={'velocity_errors':vs,'pressure_errors':ps,'velocity_time_differences':dv,'pressure_time_differences':dp}
    gates['parity']=complete and all(x['same_input'] and x['velocity_relative']<=.005 and x['velocity_max_m_s']<=1e-4 and x['pressure_relative']<=.01 for x in parity.values())
    gates['resources']=complete and all(r['resource_passed'] for r in runs) and time.monotonic()-start<=1800 and common.disk_bytes(root)<=1024**3
    variant_passed={v:complete and gates['parity'] and gates['resources'] and all(all(gates[f'{v}-{b}'].values()) for b in ('cpu','vulkan')) for v in ('equilibrium','corrected')}
    result={'schema':'mixed-flow-lattice-v1','completed':complete,'variant_passed':variant_passed,
      'contract_sha256':common.sha(root/'contract.json'),'source_sha256':hashes,'seedrows':seedrows,'runs':runs,'metrics':metrics,
      'comparisons':comparisons,'parity':parity,'gates':gates,'wall_s':time.monotonic()-start,
      'original_beltrami_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}
    common.save(root/'results.json',result)
    print(json.dumps({'complete':complete,'variant_passed':variant_passed,'gates':gates,'comparisons':comparisons}),flush=True)
    return complete and all(variant_passed.values())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);p.add_argument('--voxel',required=True,type=Path);p.add_argument('--seed',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output,a.voxel,a.seed) else 2)
