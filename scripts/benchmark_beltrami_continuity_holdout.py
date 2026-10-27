#!/usr/bin/env python3
"""Predeclared new-grid CPU/Vulkan continuity-initialization test."""
import argparse
import json
import math
from pathlib import Path
import shutil
import sys
import time
import numpy as np
import benchmark_direct_flow as common
import benchmark_beltrami_flow as previous

PLAN=Path('docs/direct-flow-continuity-holdout-plan.md')
H=.004; NU=.004/1060.; RHO=1060.; A=.006; T=.04


def reference(n):
    x=(np.arange(n)+.5)*2*np.pi/n; z,y,x=np.meshgrid(x,x,x,indexing='ij')
    velocity=A*np.exp(-NU*(2*np.pi/H)**2*T)*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)
    v2=np.sum(velocity**2,axis=-1)
    return velocity,-RHO/2*(v2-v2.mean())


def main(out,binary):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    paths=[PLAN,Path('docs/direct-flow-initialization-experiment-plan.md'),Path('docs/direct-flow-beltrami-plan.md'),
      Path('scripts/benchmark_direct_flow.py'),Path('scripts/benchmark_beltrami_flow.py'),
      Path(__file__).resolve().relative_to(Path.cwd().resolve()),Path('Cargo.toml'),Path('Cargo.lock'),
      Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    source_hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    exe=out/'direct_flow_benchmark';shutil.copy2(binary,exe)
    steps={n:math.ceil(T*NU/((H/n)**2/30)) for n in [12,24,48]}
    cases=[(n,steps[n]) for n in [12,24,48]]+[(24,steps[24]*2),(24,steps[24]*4)]
    commands=[(case,n,s,b) for case in ['holdout-control','holdout-continuity'] for n,s in cases for b in ['cpu','vulkan']]
    common.save(out/'contract.json',{'schema':'hemo-beltrami-continuity-holdout-contract-v1',
      'plan_sha256':common.sha(PLAN),'source_sha256':source_hashes,'binary_sha256':common.sha(exe),
      'build_command':'cargo +1.99.0 build --release -p hemo-solver-3d --features gpu --example direct_flow_benchmark --locked --offline',
      'commands':commands,'candidate_was_selected_after_original_case_observed':True,'patient_data':False})
    card=common.card_counters();runs=[]
    for case,n,s,b in commands:
        if time.monotonic()-start>1800 or common.disk_bytes(out)>1024**3:break
        runs.append(common.run_one(out,exe,case,n,s,b,card,start))
    rows={r['name']:r for r in runs}; metrics={};comparison={};gates={}
    completed=len(runs)==len(commands) and all(r['status']=='completed' for r in runs)
    for row in runs:
        if row['status']!='completed':continue
        n=row['report']['dimensions'][0]; files=out/row['name']
        v=np.fromfile(files/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        density=np.fromfile(files/'density.f64',dtype='<f8').reshape(n,n,n)
        pops=np.fromfile(files/'trial.f32',dtype='<f4')
        vref,pref=reference(n);p=(row['report']['spacing_m']/row['report']['timestep_s'])**2/3*(density-density.mean())
        diag=row['report']['diagnostics'];finite=bool(np.isfinite(v).all() and np.isfinite(density).all() and np.isfinite(pops).all())
        metrics[row['name']]={'velocity_relative_l2':float(np.linalg.norm(v-vref)/np.linalg.norm(vref)),
          'pressure_relative_l2':float(np.linalg.norm(p-pref)/np.linalg.norm(pref)),
          'normalized_discrete_divergence':previous.divergence(v),'finite':finite,'positive_density':bool(np.all(density>0)),
          'maximum_mach':diag['maximum_mach'],'relative_mass_drift':diag['relative_mass_drift']}
    for case in ['holdout-control','holdout-continuity']:
        prefix=case.removeprefix('holdout-'); r=[row for row in runs if row['name'].startswith(case+'-')]
        gates[prefix+'_all_runs_completed']=len(r)==10 and all(row['status']=='completed' for row in r)
        gates[prefix+'_resource_limits']=gates[prefix+'_all_runs_completed'] and all(all(row['resource_gates'].values()) for row in r)
        gates[prefix+'_finite_density_mass_mach']=gates[prefix+'_all_runs_completed'] and all(
          metrics[row['name']]['finite'] and metrics[row['name']]['positive_density'] and
          metrics[row['name']]['maximum_mach']<=.15 and metrics[row['name']]['relative_mass_drift']<=.002 for row in r)
        for backend in ['cpu','vulkan']:
            names=[f'{case}-{n}-{steps[n]}-{backend}' for n in [12,24,48]]
            if not all(n in metrics for n in names):
                gates[prefix+'_'+backend+'_refinement']=False;gates[prefix+'_'+backend+'_fine']=False;continue
            v=[metrics[n]['velocity_relative_l2'] for n in names];p=[metrics[n]['pressure_relative_l2'] for n in names]
            comparison[prefix+'_'+backend+'_refinement']={'velocity_errors':v,'pressure_errors':p}
            gates[prefix+'_'+backend+'_refinement']=v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25 and p[0]>p[1]>p[2]
            gates[prefix+'_'+backend+'_fine']=v[2]<=.05 and p[2]<=.2 and metrics[names[-1]]['normalized_discrete_divergence']<=.05
            names=[f'{case}-24-{steps[24]*k}-{backend}' for k in [1,2,4]]
            if not all(n in metrics for n in names):gates[prefix+'_'+backend+'_time_sensitivity']=False;continue
            velocities=[np.fromfile(out/n/'velocity.f64',dtype='<f8') for n in names]
            densities=[np.fromfile(out/n/'density.f64',dtype='<f8') for n in names]
            vref,pref=reference(24);denom=np.linalg.norm(vref)
            vd=[float(np.linalg.norm(velocities[i]-velocities[i+1])/denom) for i in [0,1]]
            pfields=[(rows[n]['report']['spacing_m']/rows[n]['report']['timestep_s'])**2/3*(d-d.mean()) for n,d in zip(names,densities)]
            pd=[float(np.linalg.norm(pfields[i]-pfields[i+1])/np.linalg.norm(pref)) for i in [0,1]]
            comparison[prefix+'_'+backend+'_time']={'velocity_differences':vd,'pressure_differences':pd}
            gates[prefix+'_'+backend+'_time_sensitivity']=vd[1]<=.02 and vd[1]<=vd[0]
        for n,s in cases:
            c=f'{case}-{n}-{s}-cpu';g=f'{case}-{n}-{s}-vulkan';key=prefix+f'_parity_{n}_{s}'
            if c not in metrics or g not in metrics:gates[key]=False;continue
            cv=np.fromfile(out/c/'velocity.f64',dtype='<f8');gv=np.fromfile(out/g/'velocity.f64',dtype='<f8')
            relative=float(np.linalg.norm(cv-gv)/np.linalg.norm(cv));maximum=float(np.max(np.abs(cv-gv)))
            same=rows[c]['output_sha256']['initial.f32']==rows[g]['output_sha256']['initial.f32']
            comparison[key]={'initial_equal':same,'velocity_relative':relative,'velocity_maximum_m_s':maximum}
            gates[key]=same and relative<=.005 and maximum<=1e-4
    campaign_ok=time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3
    gates['campaign_resources']=campaign_ok
    candidate=all(v for k,v in gates.items() if k.startswith('continuity_')) and campaign_ok
    assert all(common.sha(p)==digest for p,digest in source_hashes.items())
    result={'schema':'hemo-beltrami-continuity-holdout-v1','contract_sha256':common.sha(out/'contract.json'),
      'source_sha256':source_hashes,'binary_sha256':common.sha(exe),'runs':runs,'metrics':metrics,
      'comparisons':comparison,'gates':gates,'candidate_passed':candidate,
      'failed_candidate_gates':[k for k,v in gates.items() if k.startswith('continuity_') and not v],
      'control_passed':all(v for k,v in gates.items() if k.startswith('control_')) and campaign_ok,
      'general_3d_acceptance':False,'clinical_acceptance':False,'wall_seconds':time.monotonic()-start}
    common.save(out/'results.json',result);print(json.dumps({'candidate_passed':candidate,'failed_candidate_gates':result['failed_candidate_gates'],'control_passed':result['control_passed']}),flush=True)
    return candidate

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);p.add_argument('--binary',required=True,type=Path);a=p.parse_args()
    sys.exit(0 if main(a.output,a.binary) else 2)
