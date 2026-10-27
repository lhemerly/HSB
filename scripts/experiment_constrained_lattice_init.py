#!/usr/bin/env python3
"""Exploratory moment-constrained lattice initialization on archived cases."""
import argparse
import json
import resource
import shutil
import time
from pathlib import Path

import numpy as np
import benchmark_beltrami_flow as beltrami
import benchmark_centered_vulkan as f64runner
import benchmark_direct_flow as common
import benchmark_voxel_adapter as voxel

PLAN=Path('docs/constrained-lattice-initializer-plan.md')
OLD=Path('data/direct-flow-validation/beltrami-v1')
OLD_AUDIT=Path('data/direct-flow-validation/beltrami-audit-v2/audit.json')
ENGINE=Path('data/direct-flow-validation/voxel-taylor-v1')
ENGINE_AUDIT=Path('data/direct-flow-validation/voxel-taylor-audit-v1.json')
CASES=((8,23),(16,91),(32,363),(16,182),(16,364))
RHO=1060.;H=.004;T=.05;NU=.004/RHO
W_EXACT=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f8')


def moments(f):
    return np.sum(f,axis=-1),np.einsum('...q,qa->...a',f,voxel.C)


def initialize(seed,n,steps):
    current=seed.astype('f8');rho_target,mom_target=moments(current);mask=np.ones((n,n,n),dtype=bool)
    h=H/n;dt=T/steps;omega=float(np.float32(1/(.5+3*NU*dt/h**2)));half=None
    max_pre=0.
    for i in range(96):
        trial,_,_,_,_=voxel.one_step(current,mask,omega,0.)
        rho,mom=moments(trial)
        correction=W_EXACT*((rho_target-rho)[...,None]+3*np.einsum('...a,qa->...q',mom_target-mom,voxel.C))
        current=trial+correction
        if not np.isfinite(current).all() or np.min(current)<=0:
            return None,{'checks':{'finite_positive':False},'passed':False,'failed_iteration':i+1,'omega':omega}
        r,j=moments(current);max_pre=max(max_pre,float(np.max(np.abs(r-rho_target))),float(np.max(np.abs(j-mom_target))))
        if i==63:half=current.copy()
    change=float(np.linalg.norm(current-seed));delta=float(np.linalg.norm(current-half))
    relative=delta/change if change>1e-15 else None
    candidate=current.astype('<f4');r,j=moments(candidate.astype('f8'))
    after=max(float(np.max(np.abs(r-rho_target))),float(np.max(np.abs(j-mom_target))))
    checks={'finite_positive':bool(np.isfinite(candidate).all() and np.min(candidate)>0),
            'pre_round_moments':max_pre<=1e-12,'post_round_moments':after<=2e-7,
            'iteration_convergence':relative is not None and relative<=.005}
    return candidate,{'checks':checks,'passed':all(checks.values()),'relative_64_to_96':relative,
        'change_l2':change,'pre_round_max_moment_error':max_pre,'post_round_max_moment_error':after,
        'minimum_population':float(np.min(candidate)),'omega':omega}


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    old=json.loads((OLD/'results.json').read_text());oa=json.loads(OLD_AUDIT.read_text())
    engine=json.loads((ENGINE/'results.json').read_text());ec=json.loads((ENGINE/'contract.json').read_text());ea=json.loads(ENGINE_AUDIT.read_text())
    if old['passed_all_declared_gates'] or not oa['audit_passed'] or oa['benchmark_passed'] or oa['results_sha256']!=common.sha(OLD/'results.json'):raise RuntimeError('original failure audit')
    if not engine['completed'] or not ea['passed'] or ea['results_sha256']!=common.sha(ENGINE/'results.json') or engine['contract_sha256']!=common.sha(ENGINE/'contract.json'):raise RuntimeError('engine audit')
    for kind in ('voxel','f64'):
        if common.sha(ENGINE/(kind+'-executable'))!=ec['binary_sha256'][kind]:raise RuntimeError('engine hash')
    paths=[PLAN,Path('scripts/experiment_constrained_lattice_init.py'),Path('scripts/benchmark_voxel_adapter.py'),
           Path('scripts/benchmark_centered_vulkan.py'),Path('scripts/benchmark_beltrami_flow.py'),Path('scripts/benchmark_direct_flow.py'),
           Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    bins={}
    for kind in ('voxel','f64'):
        bins[kind]=out/(kind+'-executable');shutil.copy2(ENGINE/(kind+'-executable'),bins[kind])
    common.save(out/'contract.json',{'schema':'constrained-lattice-init-contract-v1','source_sha256':hashes,
        'original_results_sha256':common.sha(OLD/'results.json'),'original_audit_sha256':common.sha(OLD_AUDIT),
        'engine_results_sha256':common.sha(ENGINE/'results.json'),'engine_audit_sha256':common.sha(ENGINE_AUDIT),
        'binary_sha256':{k:common.sha(v) for k,v in bins.items()},'cases':CASES,'iterations':96,'already_observed_cases':True})
    oldrows={r['name']:r for r in old['runs']};runs=[];seeds={};metrics={};arrays={};parity={};card=common.card_counters()
    for n,s in CASES:
        name=f'beltrami-{n}-{s}-cpu';source=OLD/name/'initial.f32';row=oldrows[name]
        if common.sha(source)!=row['output_sha256']['initial.f32']:raise RuntimeError('original seed hash')
        base=np.fromfile(source,dtype='<f4').reshape(n,n,n,19);candidate,preflight=initialize(base,n,s)
        initial=out/f'initial-{n}-{s}.f32'
        if candidate is not None:candidate.tofile(initial)
        preflight.update({'original_sha256':common.sha(source),'candidate_sha256':common.sha(initial) if candidate is not None else None})
        seeds[f'{n}-{s}']=preflight
        print(json.dumps({'seed':f'{n}-{s}','preflight':preflight}),flush=True)
        if not preflight['passed']:continue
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
            diag=run['report'] if backend=='f64' else run['report']['diagnostics']
            key=f'{n}-{s}-{backend}'
            metrics[key]={'velocity_error':float(np.linalg.norm(vv[backend]-vr)/vnorm),'pressure_error':float(np.linalg.norm(pp[backend]-pr)/pnorm),
                'divergence':beltrami.divergence(vv[backend]),'maximum_mach':diag['maximum_mach'],'mass_drift':diag['relative_mass_drift'],
                'finite_positive':bool(np.isfinite(pop).all() and np.min(pop)>0 and np.isfinite(d).all() and np.min(d)>0 and np.isfinite(vv[backend]).all())}
            arrays[key]=(vv[backend],pp[backend])
        parity[f'{n}-{s}']={'same_input':len({r['initial_sha256'] for r in local.values()})==1,
           'velocity_relative':float(np.linalg.norm(vv['cpu']-vv['vulkan'])/vnorm),
           'velocity_max_m_s':float(np.max(np.abs(vv['cpu']-vv['vulkan']))),
           'pressure_relative':float(np.linalg.norm(pp['cpu']-pp['vulkan'])/pnorm)}
    complete=len(runs)==15 and len(metrics)==15;gates={};summaries={}
    for backend in ('f64','cpu','vulkan'):
        if not complete:gates[backend]={'complete':False};continue
        grid=[metrics[f'{n}-{s}-{backend}'] for n,s in CASES[:3]];v=[m['velocity_error'] for m in grid];p=[m['pressure_error'] for m in grid]
        check=[metrics[f'{n}-{s}-{backend}'] for n,s in CASES];vr,pr=beltrami.exact(16,T)
        timed=[arrays[f'16-{s}-{backend}'] for s in (91,182,364)]
        vd=[float(np.linalg.norm(timed[i][0]-timed[i+1][0])/np.linalg.norm(vr)) for i in (0,1)]
        pd=[float(np.linalg.norm(timed[i][1]-timed[i+1][1])/np.linalg.norm(pr)) for i in (0,1)]
        gates[backend]={'finite_mass_mach':all(x['finite_positive'] and x['maximum_mach']<=.15 and x['mass_drift']<=.002 for x in check),
          'fine_accuracy':v[2]<=.05 and p[2]<=.2 and grid[2]['divergence']<=.05,
          'velocity_refinement':v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25,
          'pressure_refinement':p[0]>p[1]>p[2], 'velocity_time_sensitivity':vd[1]<=.02 and vd[1]<=vd[0]}
        summaries[backend]={'velocity_errors':v,'pressure_errors':p,'velocity_time_differences':vd,'pressure_time_differences':pd}
    gates['parity']=complete and all(x['same_input'] and x['velocity_relative']<=.005 and x['velocity_max_m_s']<=1e-4 for x in parity.values())
    peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    gates['resources']=complete and all(r['resource_passed'] for r in runs) and time.monotonic()-start<=120 and peak_rss<=2*1024*1024 and common.disk_bytes(out)<=1024**3
    passed=complete and gates['parity'] and gates['resources'] and all(all(gates[b].values()) for b in ('cpu','vulkan','f64'))
    assert all(common.sha(p)==h for p,h in hashes.items())
    result={'schema':'constrained-lattice-initializer-experiment-v1','completed':complete,'candidate_passed_exploratory_checks':passed,
        'contract_sha256':common.sha(out/'contract.json'),'source_sha256':hashes,'seeds':seeds,'runs':runs,'metrics':metrics,'parity':parity,
        'summaries':summaries,'gates':gates,'wall_s':time.monotonic()-start,'peak_rss_kib':peak_rss,'original_benchmark_still_failed':True,
        'independent_acceptance':False,'clinical_acceptance':False}
    common.save(out/'results.json',result)
    print(json.dumps({'completed':complete,'exploratory_checks_passed':passed,'gates':gates,'summaries':summaries}),flush=True)
    return complete


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
