#!/usr/bin/env python3
"""Frozen held-out mixed-field test of density-relaxed lattice initialization."""
import argparse
import json
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import audit_density_relaxed_init as independent
import audit_mixed_flow_reference as sampling
import benchmark_beltrami_flow as beltrami
import benchmark_centered_vulkan as f64runner
import benchmark_direct_flow as common
import benchmark_voxel_adapter as voxel
import check_periodic_continuity_initializer as formula
import holdout_flow_reference as reference
import validate_synthetic_shunt as bounded

PLAN=Path('docs/density-relaxed-holdout-plan.md')
REF=Path('data/direct-flow-validation/density-holdout-reference-v1')
PREVIOUS=Path('data/direct-flow-validation/density-relaxed-init-v2')
PREVIOUS_AUDIT=Path('data/direct-flow-validation/density-relaxed-init-audit-v2.json')
ENGINE=Path('data/direct-flow-validation/mixed-lattice-v2')
ENGINE_AUDIT=Path('data/direct-flow-validation/mixed-lattice-audit-v2.json')
CASES=((12,41),(24,164),(48,653),(24,328),(24,656))
H=.004;T=.04;RHO=1060.


def make_fields(n,s):
    grid=formula.Periodic(n);u=reference.initial(n);p,_=grid.pressure(u)
    cs2=(H/n/(T/s))**2/3;rho=1+p/(RHO*cs2)
    return np.concatenate((rho[...,None],u,np.zeros_like(u)),axis=-1)


def job(out,name,cmd,start):
    result=bounded.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800)
    target=out/name;result['report']=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None
    result['output_sha256']={p.name:common.sha(p) for p in sorted(target.iterdir()) if p.is_file()} if target.exists() else {}
    return result


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    ref=json.loads((REF/'results.json').read_text());prev=json.loads((PREVIOUS/'results.json').read_text());pa=json.loads(PREVIOUS_AUDIT.read_text());engine=json.loads((ENGINE/'results.json').read_text());ea=json.loads(ENGINE_AUDIT.read_text());ec=json.loads((ENGINE/'contract.json').read_text())
    if not ref['passed'] or not prev['completed'] or not prev['candidate_passed_exploratory_checks'] or not pa['passed'] or pa['results_sha256']!=common.sha(PREVIOUS/'results.json'):raise RuntimeError('reference or previous audit')
    if not ea['passed'] or ea['results_sha256']!=common.sha(ENGINE/'results.json') or engine['contract_sha256']!=common.sha(ENGINE/'contract.json'):raise RuntimeError('engine audit')
    for kind in ('voxel','seed'):
        if common.sha(ENGINE/(kind+'-executable'))!=ec['binary_sha256'][kind]:raise RuntimeError('engine binary '+kind)
    oldf64=Path('data/direct-flow-validation/voxel-taylor-v1/f64-executable')
    oldcontract=json.loads(Path('data/direct-flow-validation/voxel-taylor-v1/contract.json').read_text())
    if common.sha(oldf64)!=oldcontract['binary_sha256']['f64']:raise RuntimeError('f64 binary')
    for row in ref['runs']:
        if row['exit_code']!=0 or not row['resource_passed']:raise RuntimeError('reference run')
        name=f"ref-{row['report']['n']}-{row['report']['steps']}"
        for file,h in row['report']['output_sha256'].items():
            if common.sha(REF/name/file)!=h:raise RuntimeError('reference output')
    paths=[PLAN,Path('docs/density-relaxed-lattice-initializer-plan.md'),Path('scripts/benchmark_density_relaxed_holdout.py'),
           Path('scripts/holdout_flow_reference.py'),Path('scripts/mixed_flow_spectral_reference.py'),Path('scripts/audit_mixed_flow_reference.py'),
           Path('scripts/audit_density_relaxed_init.py'),Path('scripts/check_periodic_continuity_initializer.py'),Path('scripts/benchmark_beltrami_flow.py'),
           Path('scripts/benchmark_centered_vulkan.py'),Path('scripts/benchmark_voxel_adapter.py'),Path('scripts/benchmark_direct_flow.py'),
           Path('scripts/validate_synthetic_shunt.py'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','density_relaxed_seed','--locked','--offline']
    proc=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=120,check=False)
    (out/'build.stdout').write_bytes(proc.stdout);(out/'build.stderr').write_bytes(proc.stderr)
    if proc.returncode:raise RuntimeError('build failed')
    bins={}
    for kind,src in [('relax',Path('target/release/examples/density_relaxed_seed')),('voxel',ENGINE/'voxel-executable'),('seed',ENGINE/'seed-executable'),('f64',oldf64)]:
        bins[kind]=out/(kind+'-executable');shutil.copy2(src,bins[kind])
    common.save(out/'contract.json',{'schema':'density-relaxed-holdout-contract-v1','source_sha256':hashes,'build_command':build,
        'reference_results_sha256':common.sha(REF/'results.json'),'previous_results_sha256':common.sha(PREVIOUS/'results.json'),
        'previous_audit_sha256':common.sha(PREVIOUS_AUDIT),'engine_results_sha256':common.sha(ENGINE/'results.json'),
        'engine_audit_sha256':common.sha(ENGINE_AUDIT),'binary_sha256':{k:common.sha(v) for k,v in bins.items()},'cases':CASES})
    rawv=np.fromfile(REF/'ref-72-40/velocity.f64',dtype='<f8').reshape(72,72,72,3)
    rawp=np.fromfile(REF/'ref-72-40/pressure.f64',dtype='<f8').reshape(72,72,72);refs={}
    for n in (12,24,48):
        v,iv=sampling.sample_centers(rawv,n);p,ip=sampling.sample_centers(rawp,n)
        if max(iv,ip)>1e-10:raise RuntimeError('reference sampling')
        refs[n]=(v,p)
    card=common.card_counters();seeds={};runs=[];metrics={};arrays={};parity={};independent.T=T
    for n,s in CASES:
        label=f'{n}-{s}';fields=out/f'fields-{label}.f64';make_fields(n,s).astype('<f8').tofile(fields)
        name=f'standard-{label}';std=job(out,name,[str(bins['seed']),str(n),str(s),str(fields),str(out/name)],start)
        if std['exit_code']!=0 or not std['resource_passed'] or std['report'] is None:
            seeds[label]={'passed':False,'standard':std};continue
        original=out/name/'equilibrium.f32';base=np.fromfile(original,dtype='<f4').reshape(n,n,n,19).astype('f8');jobs={}
        for kind,iters in [('one',1),('full',2*n*n)]:
            jname=f'relaxed-{label}-{kind}';cmd=[str(bins['relax']),str(original),str(n),str(s),str(iters),str(out/jname),'0.04']
            jobs[kind]=job(out,jname,cmd,start)
            if jobs[kind]['exit_code']!=0 or not jobs[kind]['resource_passed'] or jobs[kind]['report'] is None:break
        if len(jobs)!=2 or any(j['exit_code']!=0 or not j['resource_passed'] or j['report'] is None for j in jobs.values()):
            seeds[label]={'passed':False,'standard':std,'jobs':jobs};continue
        one=np.fromfile(out/f'relaxed-{label}-one/final.f64',dtype='<f8').reshape(n,n,n,19);oneerr=float(np.max(np.abs(one-independent.one_step(base,base,n,s))))
        r=jobs['full']['report'];candidate=out/f'relaxed-{label}-full/initial.f32';values=np.fromfile(candidate,dtype='<f4')
        checks={'one_step':oneerr<=1e-12,'positive_finite':bool(np.isfinite(values).all() and np.min(values)>0),
          'velocity_pre_round':r['max_velocity_error_before_round']<=1e-12,'velocity_post_round':r['max_velocity_error_after_round']<=2e-7,
          'mean_mass':r['relative_mean_mass_error']<=1e-12,'iteration_convergence':r['relative_half_to_full'] is not None and r['relative_half_to_full']<=.005}
        seeds[label]={'passed':all(checks.values()),'checks':checks,'one_step_max_error':oneerr,'fields_sha256':common.sha(fields),
                      'original_sha256':common.sha(original),'candidate_sha256':common.sha(candidate),'standard':std,'jobs':jobs}
        print(json.dumps({'seed':label,'passed':seeds[label]['passed'],'checks':checks}),flush=True)
        if not seeds[label]['passed']:continue
        for variant,input_path in [('equilibrium',original),('relaxed',candidate)]:
            folder=out/variant;folder.mkdir(exist_ok=True);local={}
            for backend in ('f64','cpu','vulkan'):
                if time.monotonic()-start>1800 or common.disk_bytes(out)>1024**3:break
                if backend=='f64':run=f64runner.execute(folder,bins['f64'],f'mixed-{n}-{s}-f64',input_path,n,s,s,T,backend,card,start)
                else:run=voxel.execute(folder,bins['voxel'],'mixed',input_path,n,s,backend,card,start)
                run['variant']=variant;local[backend]=run;runs.append(run)
            if len(local)!=3 or any(r['status']!='completed' or not r['resource_passed'] for r in local.values()):continue
            vr,pr=refs[n];vn=np.linalg.norm(vr);pn=np.linalg.norm(pr);vv={};pp={}
            for backend,run in local.items():
                path=folder/run['name'];d=np.fromfile(path/'density.f64',dtype='<f8').reshape(n,n,n)
                vv[backend]=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
                pop=np.fromfile(path/'trial.f64',dtype='<f8');pp[backend]=(H/n/(T/s))**2/3*(d-d.mean())
                diag=run['report'] if backend=='f64' else run['report']['diagnostics'];key=f'{variant}-{n}-{s}-{backend}'
                metrics[key]={'velocity_error':float(np.linalg.norm(vv[backend]-vr)/vn),'pressure_error':float(np.linalg.norm(pp[backend]-pr)/pn),
                    'divergence':beltrami.divergence(vv[backend]),'maximum_mach':diag['maximum_mach'],'mass_drift':diag['relative_mass_drift'],
                    'finite_positive':bool(np.isfinite(pop).all() and np.min(pop)>0 and np.isfinite(d).all() and np.min(d)>0 and np.isfinite(vv[backend]).all())}
                arrays[key]=(vv[backend],pp[backend])
            parity[f'{variant}-{label}']={'same_input':len({r['initial_sha256'] for r in local.values()})==1,
              'velocity_relative':float(np.linalg.norm(vv['cpu']-vv['vulkan'])/vn),'velocity_max_m_s':float(np.max(np.abs(vv['cpu']-vv['vulkan']))),
              'pressure_relative':float(np.linalg.norm(pp['cpu']-pp['vulkan'])/pn)}
    complete=len(seeds)==5 and len(runs)==30 and len(metrics)==30;gates={};summaries={}
    for variant in ('equilibrium','relaxed'):
        for backend in ('f64','cpu','vulkan'):
            key=f'{variant}-{backend}'
            if not complete:gates[key]={'complete':False};continue
            grid=[metrics[f'{variant}-{n}-{s}-{backend}'] for n,s in CASES[:3]];v=[m['velocity_error'] for m in grid];p=[m['pressure_error'] for m in grid]
            allm=[metrics[f'{variant}-{n}-{s}-{backend}'] for n,s in CASES];vr,pr=refs[24]
            timed=[arrays[f'{variant}-24-{s}-{backend}'] for s in (164,328,656)]
            vd=[float(np.linalg.norm(timed[i][0]-timed[i+1][0])/np.linalg.norm(vr)) for i in (0,1)]
            pd=[float(np.linalg.norm(timed[i][1]-timed[i+1][1])/np.linalg.norm(pr)) for i in (0,1)]
            checks={'finite_mass_mach':all(x['finite_positive'] and x['maximum_mach']<=.15 and x['mass_drift']<=.002 for x in allm),
               'fine_accuracy':v[2]<=.05 and p[2]<=.2 and grid[2]['divergence']<=.05,
               'velocity_refinement':v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25,
               'pressure_refinement':p[0]>p[1]>p[2],
               'velocity_sensitivity':vd[1]<=.02 and vd[1]<=vd[0],
               'pressure_sensitivity':pd[1]<=.05 and pd[1]<=pd[0]}
            if variant=='relaxed':checks['fine_pressure_no_worse_than_control']=p[-1]<=metrics[f'equilibrium-48-653-{backend}']['pressure_error']
            gates[key]=checks;summaries[key]={'velocity_errors':v,'pressure_errors':p,'velocity_time_differences':vd,'pressure_time_differences':pd}
    gates['parity']=complete and all(x['same_input'] and x['velocity_relative']<=.005 and x['velocity_max_m_s']<=1e-4 and x['pressure_relative']<=.01 for x in parity.values())
    gates['resources']=complete and all(r['resource_passed'] for r in runs) and all(x['standard']['resource_passed'] and all(j['resource_passed'] for j in x['jobs'].values()) for x in seeds.values()) and time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3
    passed={v:complete and gates['parity'] and gates['resources'] and all(all(gates[f'{v}-{b}'].values()) for b in ('f64','cpu','vulkan')) for v in ('equilibrium','relaxed')}
    assert all(common.sha(p)==h for p,h in hashes.items())
    result={'schema':'density-relaxed-holdout-v1','completed':complete,'variant_passed':passed,'contract_sha256':common.sha(out/'contract.json'),
        'source_sha256':hashes,'seeds':seeds,'runs':runs,'metrics':metrics,'parity':parity,'summaries':summaries,'gates':gates,
        'wall_s':time.monotonic()-start,'original_beltrami_still_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}
    common.save(out/'results.json',result)
    print(json.dumps({'completed':complete,'variant_passed':passed,'gates':gates,'summaries':summaries}),flush=True)
    return complete


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
