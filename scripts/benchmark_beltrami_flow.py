#!/usr/bin/env python3
"""Run the predeclared local three-component Beltrami/relative-pressure check."""
import argparse
import json
import math
from pathlib import Path
import platform
import shutil
import time

import numpy as np
import benchmark_direct_flow as common

PLAN = Path('docs/direct-flow-beltrami-plan.md')
PLAN_SHA = '3678926a00d287ec00388d56e3aacd3eb7f5262c08123867068b593d2bfe6acb'
OLD = Path('data/direct-flow-validation/campaign-v2')
OLD_AUDIT = Path('data/direct-flow-validation/audit-v1/audit.json')
H, RHO, NU, A = .004, 1060., .004/1060., .005


def exact(n,t):
    x = (np.arange(n)+.5)*2*np.pi/n
    z,y,x = np.meshgrid(x,x,x,indexing='ij')
    v = A*np.exp(-NU*(2*np.pi/H)**2*t)*np.stack([
        np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)],axis=-1)
    speed2 = np.sum(v*v,axis=-1)
    p = -.5*RHO*(speed2-np.mean(speed2))
    return v,p


def pressure(rho,report):
    cs2 = (report['spacing_m']/report['timestep_s'])**2/3
    return cs2*(rho-np.mean(rho))


def divergence(v):
    n = v.shape[0]; dx = H/n
    div = sum((np.roll(v[...,axis],-1,axis=2-axis)-np.roll(v[...,axis],1,axis=2-axis))/(2*dx)
              for axis in range(3))
    return float(H*np.sqrt(np.mean(div*div))/np.sqrt(np.mean(np.sum(v*v,axis=-1))))


def main(out,binary,source_contract):
    assert common.sha(PLAN)==PLAN_SHA, 'predeclared Beltrami plan changed'
    assert common.sha(common.PLAN)==common.PLAN_SHA256 and common.sha(common.ADDENDUM)==common.ADDENDUM_SHA256
    out.mkdir(parents=True,exist_ok=False); started=time.monotonic()
    binding=common.binary_source_binding(source_contract,binary)
    old = json.loads((OLD/'results.json').read_text()); old_audit = json.loads(OLD_AUDIT.read_text())
    assert old['passed_all_declared_gates'] and old_audit['passed']
    assert old_audit['benchmark_results_sha256']==common.sha(OLD/'results.json')
    # Earlier source files are audited from their frozen snapshot; the extended
    # example intentionally differs from the previously tested one.
    for p,digest in old['source_sha256'].items(): assert common.sha(OLD/'sources'/p)==digest
    assert common.sha(OLD/'direct_flow_benchmark')==old['binary_sha256']
    paths=[Path(__file__).resolve().relative_to(Path.cwd().resolve()),PLAN,common.PLAN,common.ADDENDUM,
           Path('scripts/benchmark_direct_flow.py'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),
           Path('Cargo.toml'),Path('Cargo.lock')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    sources={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    exe=out/'direct_flow_benchmark';shutil.copy2(binary,exe); binary_sha=common.sha(exe)
    case_steps={n:math.ceil(.05*NU/((H/n)**2/30)) for n in [8,16,32]}
    original_steps=math.ceil(.2*NU/((H/16)**2/30))
    cases=[('channel',16,original_steps)]+[('beltrami',n,case_steps[n]) for n in [8,16,32]]
    cases += [('beltrami',16,case_steps[16]*2),('beltrami',16,case_steps[16]*4)]
    commands=[[case,n,steps,backend] for case,n,steps in cases for backend in ['cpu','vulkan']]
    common.save(out/'contract.json',{'schema':'hemo-beltrami-benchmark-contract-v1',
        'plan_sha256':PLAN_SHA,'initial_plan_sha256':common.PLAN_SHA256,
        'measurement_addendum_sha256':common.ADDENDUM_SHA256,'source_sha256':sources,
        'previous_results_sha256':common.sha(OLD/'results.json'),'previous_audit_sha256':common.sha(OLD_AUDIT),
        'binary_sha256':binary_sha,'binary_source_binding':binding,'commands':commands,'python':platform.python_version(),'numpy':np.__version__,
        'started_unix_ns':time.time_ns(),'clinical_acceptance':False,'upload_or_publication':False})
    card=common.card_counters(); runs=[]
    for case,n,steps,backend in commands:
        if time.monotonic()-started>common.CAMPAIGN_LIMIT_S or common.disk_bytes(out)>common.DISK_LIMIT:
            print('Campaign resource budget reached; remaining runs not started',flush=True);break
        runs.append(common.run_one(out,exe,case,n,steps,backend,card,started))
    completed=len(runs)==len(commands) and all(r['status']=='completed' for r in runs)
    rows={r['name']:r for r in runs}; metrics={}; comparisons={}
    gates={'all_declared_runs_completed':completed,
           'all_resource_limits':completed and all(all(r.get('resource_gates',{}).values()) and bool(r.get('resource_gates')) for r in runs)}
    for row in runs:
        if row['status']!='completed':continue
        r=row['report'];name=row['name'];n=r['dimensions'][0];directory=out/name
        velocity=np.fromfile(directory/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        density=np.fromfile(directory/'density.f64',dtype='<f8').reshape(n,n,n)
        d=r['diagnostics']
        m={'finite_fields':bool(np.isfinite(velocity).all() and np.isfinite(density).all()),
           'positive_density':bool(np.all(density>0)), 'maximum_mach':d['maximum_mach'],
           'relative_mass_drift':d['relative_mass_drift'],
           'final_maximum_density_departure':float(np.max(np.abs(density/RHO-1)))}
        m['basic_gate']=m['finite_fields'] and m['positive_density'] and m['maximum_mach']<=.15 and m['relative_mass_drift']<=.002
        if r['case']=='beltrami':
            velocity_ref,pressure_ref=exact(n,r['physical_time_s']); p=pressure(density,r)
            m['velocity_relative_l2']=float(np.linalg.norm(velocity-velocity_ref)/np.linalg.norm(velocity_ref))
            m['relative_pressure_l2']=float(np.linalg.norm(p-pressure_ref)/np.linalg.norm(pressure_ref))
            m['normalized_discrete_divergence']=divergence(velocity)
        metrics[name]=m
    gates['finite_positive_mass_mach_all']=completed and all(metrics[r['name']]['basic_gate'] for r in runs)
    for backend in ['cpu','vulkan']:
        names=[f'beltrami-{n}-{case_steps[n]}-{backend}' for n in [8,16,32]]
        if not all(name in metrics for name in names):
            gates[f'{backend}_fine_velocity_pressure_divergence']=False
            gates[f'{backend}_velocity_pressure_refinement']=False
        else:
            v=[metrics[name]['velocity_relative_l2'] for name in names]
            p=[metrics[name]['relative_pressure_l2'] for name in names]
            ratios=[v[0]/v[1] if v[1] else None,v[1]/v[2] if v[2] else None]
            comparisons[backend+'_refinement']={'velocity_errors':v,'velocity_ratios':ratios,'relative_pressure_errors':p}
            gates[f'{backend}_fine_velocity_pressure_divergence']=(v[2]<=.05 and p[2]<=.20 and metrics[names[2]]['normalized_discrete_divergence']<=.05)
            gates[f'{backend}_velocity_pressure_refinement']=(v[0]>v[1]>v[2] and all(x is not None and x>=1.25 for x in ratios) and p[0]>p[1]>p[2])
        names=[f'beltrami-16-{case_steps[16]*k}-{backend}' for k in [1,2,4]]
        if not all(name in metrics for name in names):gates[f'{backend}_time_sensitivity']=False;continue
        values=[np.fromfile(out/name/'velocity.f64',dtype='<f8') for name in names]
        densities=[np.fromfile(out/name/'density.f64',dtype='<f8') for name in names]
        vref,pref=exact(16,.05)
        dv=[float(np.linalg.norm(values[i]-values[i+1])/np.linalg.norm(vref)) for i in [0,1]]
        pfields=[pressure(densities[i],rows[name]['report']) for i,name in enumerate(names)]
        dp=[float(np.linalg.norm(pfields[i]-pfields[i+1])/np.linalg.norm(pref)) for i in [0,1]]
        comparisons[backend+'_time_sensitivity']={'velocity_differences':dv,'relative_pressure_differences':dp}
        gates[f'{backend}_time_sensitivity']=dv[1]<=.02 and dv[1]<=dv[0]
    for row in runs:
        name=row['name']
        if not name.endswith('-cpu'):continue
        peer=name[:-3]+'vulkan'
        if name not in metrics or peer not in metrics:gates['parity_'+name]=False;continue
        same_input=row['output_sha256']['initial.f32']==rows[peer]['output_sha256']['initial.f32']
        a=np.fromfile(out/name/'velocity.f64',dtype='<f8');b=np.fromfile(out/peer/'velocity.f64',dtype='<f8')
        denom=np.linalg.norm(a);relative=float(np.linalg.norm(a-b)/denom) if denom>0 else None
        maximum=float(np.max(np.abs(a-b)))
        comparisons['parity_'+name]={'same_initial_state':same_input,'relative_l2':relative,'maximum_absolute_m_s':maximum}
        gates['parity_'+name]=same_input and relative is not None and relative<=.005 and maximum<=1e-4
    for backend in ['cpu','vulkan']:
        name=f'channel-16-{original_steps}-{backend}'
        if name not in metrics: gates['original_channel_replayed_'+backend]=False;continue
        previous=next(r for r in old['runs'] if r['name']==name)
        current=rows[name]
        for file,digest in previous['output_sha256'].items():assert common.sha(OLD/name/file)==digest
        checks={file:previous['output_sha256'][file]==current['output_sha256'][file] for file in ['initial.f32','trial.f32','velocity.f64','density.f64']}
        a=np.fromfile(OLD/name/'velocity.f64',dtype='<f8');b=np.fromfile(out/name/'velocity.f64',dtype='<f8')
        comparisons['original_channel_replay_'+backend]={'bytewise_equal':checks,'velocity_relative_difference':float(np.linalg.norm(a-b)/np.linalg.norm(a))}
        gates['original_channel_replayed_'+backend]=True
    gates['campaign_time_and_disk']=time.monotonic()-started<=common.CAMPAIGN_LIMIT_S and common.disk_bytes(out)<=common.DISK_LIMIT
    assert all(common.sha(p)==h for p,h in sources.items()) and common.sha(exe)==binary_sha
    result={'schema':'hemo-beltrami-benchmark-results-v1','plan_sha256':PLAN_SHA,
        'contract_sha256':common.sha(out/'contract.json'),'source_sha256':sources,'binary_sha256':binary_sha,
        'runs':runs,'metrics':metrics,'comparisons':comparisons,'gates':gates,
        'passed_all_declared_gates':all(gates.values()),'failed_gates':[k for k,v in gates.items() if not v],
        'wall_seconds':time.monotonic()-started,'clinical_acceptance':False,
        'general_3d_flow_acceptance':False,'patient_data_loaded':False,'upload_or_publication':False}
    common.save(out/'results.json',result)
    print(json.dumps({'event':'complete','passed':result['passed_all_declared_gates'],
                      'failed_gates':result['failed_gates'],'wall_seconds':result['wall_seconds']}),flush=True)
    return result['passed_all_declared_gates']


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--binary',type=Path,required=True);parser.add_argument('--binary-source-contract',type=Path)
    args=parser.parse_args()
    raise SystemExit(0 if main(args.output,args.binary,args.binary_source_contract) else 2)
