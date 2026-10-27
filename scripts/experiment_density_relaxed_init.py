#!/usr/bin/env python3
"""Bounded density-relaxed initialization and observed-case solver experiment."""
import argparse
import json
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import benchmark_beltrami_flow as beltrami
import benchmark_centered_vulkan as f64runner
import benchmark_direct_flow as common
import benchmark_voxel_adapter as voxel
import validate_synthetic_shunt as run_bounded

PLAN=Path('docs/density-relaxed-lattice-initializer-plan.md')
OLD=Path('data/direct-flow-validation/beltrami-v1')
OLD_AUDIT=Path('data/direct-flow-validation/beltrami-audit-v2/audit.json')
ENGINE=Path('data/direct-flow-validation/voxel-taylor-v1')
ENGINE_AUDIT=Path('data/direct-flow-validation/voxel-taylor-audit-v1.json')
CASES=((8,23),(16,91),(32,363),(16,182),(16,364))
RHO=1060.;H=.004;T=.05;NU=.004/RHO
W_EXACT=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f8')


def moments(a):return np.sum(a,axis=-1),np.einsum('...q,qa->...a',a,voxel.C)


def independent_one(base,n,s):
    seed=base.astype('f8');r0,j0=moments(seed);u0=j0/r0[...,None]
    omega=float(np.float32(1/(.5+3*NU*(T/s)/(H/n)**2)))
    trial,_,_,_,_=voxel.one_step(seed,np.ones((n,n,n),dtype=bool),omega,0.)
    rho,mom=moments(trial);dr=float(np.mean(r0)-np.mean(rho));target=rho+dr
    return trial+W_EXACT*(dr+3*np.einsum('...a,qa->...q',target[...,None]*u0-mom,voxel.C))


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    old=json.loads((OLD/'results.json').read_text());oa=json.loads(OLD_AUDIT.read_text())
    engine=json.loads((ENGINE/'results.json').read_text());ec=json.loads((ENGINE/'contract.json').read_text());ea=json.loads(ENGINE_AUDIT.read_text())
    if old['passed_all_declared_gates'] or not oa['audit_passed'] or oa['benchmark_passed'] or oa['results_sha256']!=common.sha(OLD/'results.json'):raise RuntimeError('original failure audit')
    if not engine['completed'] or not ea['passed'] or ea['results_sha256']!=common.sha(ENGINE/'results.json') or engine['contract_sha256']!=common.sha(ENGINE/'contract.json'):raise RuntimeError('engine audit')
    for kind in ('voxel','f64'):
        if common.sha(ENGINE/(kind+'-executable'))!=ec['binary_sha256'][kind]:raise RuntimeError('engine hash')
    paths=[PLAN,Path('scripts/experiment_density_relaxed_init.py'),Path('scripts/benchmark_voxel_adapter.py'),
           Path('scripts/benchmark_centered_vulkan.py'),Path('scripts/benchmark_beltrami_flow.py'),Path('scripts/benchmark_direct_flow.py'),
           Path('scripts/validate_synthetic_shunt.py'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','density_relaxed_seed','--locked','--offline']
    proc=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=120,check=False)
    (out/'build.stdout').write_bytes(proc.stdout);(out/'build.stderr').write_bytes(proc.stderr)
    if proc.returncode:raise RuntimeError('seed build failed')
    bins={}
    for kind,source in [('seed',Path('target/release/examples/density_relaxed_seed')),('voxel',ENGINE/'voxel-executable'),('f64',ENGINE/'f64-executable')]:
        bins[kind]=out/(kind+'-executable');shutil.copy2(source,bins[kind])
    common.save(out/'contract.json',{'schema':'density-relaxed-init-contract-v1','source_sha256':hashes,'build_command':build,
        'original_results_sha256':common.sha(OLD/'results.json'),'original_audit_sha256':common.sha(OLD_AUDIT),
        'engine_results_sha256':common.sha(ENGINE/'results.json'),'engine_audit_sha256':common.sha(ENGINE_AUDIT),
        'binary_sha256':{k:common.sha(v) for k,v in bins.items()},'cases':CASES,'iterations':'2*N*N','already_observed_cases':True})
    oldrows={r['name']:r for r in old['runs']};runs=[];seeds={};metrics={};arrays={};parity={};card=common.card_counters()
    for n,s in CASES:
        label=f'{n}-{s}';source=OLD/f'beltrami-{n}-{s}-cpu/initial.f32';row=oldrows[f'beltrami-{n}-{s}-cpu']
        if common.sha(source)!=row['output_sha256']['initial.f32']:raise RuntimeError('original seed hash')
        base=np.fromfile(source,dtype='<f4').reshape(n,n,n,19);jobs={}
        for kind,iterations in [('one',1),('full',2*n*n)]:
            name=f'seed-{label}-{kind}';target=out/name
            command=[str(bins['seed']),str(source),str(n),str(s),str(iterations),str(target)]
            run=run_bounded.execute(command,out/(name+'.stdout'),out/(name+'.stderr'),start+1800)
            run['report']=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None
            run['outputs']={p.name:common.sha(p) for p in target.iterdir() if p.is_file()} if target.exists() else {}
            jobs[kind]=run
            if run['exit_code']!=0 or not run['resource_passed'] or run['report'] is None:break
        if len(jobs)!=2 or any(j['exit_code']!=0 or not j['resource_passed'] or j['report'] is None for j in jobs.values()):
            seeds[label]={'passed':False,'jobs':jobs};continue
        one=np.fromfile(out/f'seed-{label}-one/final.f64',dtype='<f8').reshape(n,n,n,19)
        one_error=float(np.max(np.abs(one-independent_one(base,n,s))));full=jobs['full']['report'];initial=out/f'seed-{label}-full/initial.f32'
        candidate=np.fromfile(initial,dtype='<f4').reshape(n,n,n,19);rho0,_=moments(base.astype('f8'));rho1,_=moments(candidate.astype('f8'))
        cs2=(H/n/(T/s))**2/3;refp=beltrami.exact(n,0.)[1]
        density_pressure_change=float(np.linalg.norm(cs2*RHO*((rho1-rho1.mean())-(rho0-rho0.mean())))/np.linalg.norm(refp))
        checks={'one_step':one_error<=1e-12,'positive_finite':bool(np.isfinite(candidate).all() and np.min(candidate)>0),
            'velocity_pre_round':full['max_velocity_error_before_round']<=1e-12,'velocity_post_round':full['max_velocity_error_after_round']<=2e-7,
            'mean_mass':full['relative_mean_mass_error']<=1e-12,'iteration_convergence':full['relative_half_to_full'] is not None and full['relative_half_to_full']<=.005}
        seeds[label]={'passed':all(checks.values()),'checks':checks,'one_step_max_error':one_error,'initial_pressure_change_relative':density_pressure_change,
                      'original_sha256':common.sha(source),'candidate_sha256':common.sha(initial),'jobs':jobs}
        print(json.dumps({'seed':label,'passed':seeds[label]['passed'],'checks':checks,'convergence':full['relative_half_to_full'],'initial_pressure_change_relative':density_pressure_change}),flush=True)
        if not seeds[label]['passed']:continue
        local={}
        for backend in ('f64','cpu','vulkan'):
            if time.monotonic()-start>1800 or common.disk_bytes(out)>1024**3:break
            if backend=='f64':run=f64runner.execute(out,bins['f64'],f'taylor-{n}-{s}-f64',initial,n,s,s,T,backend,card,start)
            else:run=voxel.execute(out,bins['voxel'],'taylor',initial,n,s,backend,card,start)
            local[backend]=run;runs.append(run)
        if len(local)!=3 or any(r['status']!='completed' or not r['resource_passed'] for r in local.values()):continue
        vr,pr=beltrami.exact(n,T);vnorm=np.linalg.norm(vr);pnorm=np.linalg.norm(pr);vv={};pp={}
        for backend,run in local.items():
            folder=out/run['name'];d=np.fromfile(folder/'density.f64',dtype='<f8').reshape(n,n,n)
            vv[backend]=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
            pop=np.fromfile(folder/'trial.f64',dtype='<f8');pp[backend]=(H/n/(T/s))**2/3*(d-d.mean())
            diag=run['report'] if backend=='f64' else run['report']['diagnostics'];key=f'{n}-{s}-{backend}'
            metrics[key]={'velocity_error':float(np.linalg.norm(vv[backend]-vr)/vnorm),'pressure_error':float(np.linalg.norm(pp[backend]-pr)/pnorm),
                'divergence':beltrami.divergence(vv[backend]),'maximum_mach':diag['maximum_mach'],'mass_drift':diag['relative_mass_drift'],
                'finite_positive':bool(np.isfinite(pop).all() and np.min(pop)>0 and np.isfinite(d).all() and np.min(d)>0 and np.isfinite(vv[backend]).all())}
            arrays[key]=(vv[backend],pp[backend])
        parity[label]={'same_input':len({r['initial_sha256'] for r in local.values()})==1,
           'velocity_relative':float(np.linalg.norm(vv['cpu']-vv['vulkan'])/vnorm),
           'velocity_max_m_s':float(np.max(np.abs(vv['cpu']-vv['vulkan']))),
           'pressure_relative':float(np.linalg.norm(pp['cpu']-pp['vulkan'])/pnorm)}
    complete=len(seeds)==5 and len(runs)==15 and len(metrics)==15;gates={};summaries={}
    for backend in ('f64','cpu','vulkan'):
        if not complete:gates[backend]={'complete':False};continue
        grid=[metrics[f'{n}-{s}-{backend}'] for n,s in CASES[:3]];v=[m['velocity_error'] for m in grid];p=[m['pressure_error'] for m in grid]
        check=[metrics[f'{n}-{s}-{backend}'] for n,s in CASES];vr,pr=beltrami.exact(16,T);timed=[arrays[f'16-{s}-{backend}'] for s in (91,182,364)]
        vd=[float(np.linalg.norm(timed[i][0]-timed[i+1][0])/np.linalg.norm(vr)) for i in (0,1)]
        pd=[float(np.linalg.norm(timed[i][1]-timed[i+1][1])/np.linalg.norm(pr)) for i in (0,1)]
        gates[backend]={'finite_mass_mach':all(x['finite_positive'] and x['maximum_mach']<=.15 and x['mass_drift']<=.002 for x in check),
          'fine_accuracy':v[2]<=.05 and p[2]<=.2 and grid[2]['divergence']<=.05,
          'velocity_refinement':v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25,
          'pressure_refinement':p[0]>p[1]>p[2],'velocity_time_sensitivity':vd[1]<=.02 and vd[1]<=vd[0]}
        summaries[backend]={'velocity_errors':v,'pressure_errors':p,'velocity_time_differences':vd,'pressure_time_differences':pd}
    gates['parity']=complete and all(x['same_input'] and x['velocity_relative']<=.005 and x['velocity_max_m_s']<=1e-4 for x in parity.values())
    gates['resources']=complete and all(r['resource_passed'] for r in runs) and all(j['resource_passed'] for x in seeds.values() for j in x['jobs'].values()) and time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3
    passed=complete and gates['parity'] and gates['resources'] and all(all(gates[b].values()) for b in ('cpu','vulkan','f64'))
    assert all(common.sha(p)==h for p,h in hashes.items())
    result={'schema':'density-relaxed-initializer-experiment-v1','completed':complete,'candidate_passed_exploratory_checks':passed,
        'contract_sha256':common.sha(out/'contract.json'),'source_sha256':hashes,'seeds':seeds,'runs':runs,'metrics':metrics,'parity':parity,
        'summaries':summaries,'gates':gates,'wall_s':time.monotonic()-start,'original_benchmark_still_failed':True,
        'independent_acceptance':False,'clinical_acceptance':False}
    common.save(out/'results.json',result)
    print(json.dumps({'completed':complete,'exploratory_checks_passed':passed,'gates':gates,'summaries':summaries}),flush=True)
    return complete


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
