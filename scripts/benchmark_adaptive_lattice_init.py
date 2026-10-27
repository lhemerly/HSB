#!/usr/bin/env python3
"""Compare bounded adaptive initialization with archived fixed iterations."""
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
import validate_synthetic_shunt as bounded

PLAN=Path('docs/adaptive-lattice-initializer-plan.md')
HELD=Path('data/direct-flow-validation/density-relaxed-holdout-v1')
HELD_AUDIT=Path('data/direct-flow-validation/density-relaxed-holdout-audit-v3.json')
ORIG=Path('data/direct-flow-validation/density-relaxed-init-v2')
ORIG_AUDIT=Path('data/direct-flow-validation/density-relaxed-init-audit-v2.json')
BASE=Path('data/direct-flow-validation/beltrami-v1')
REF=Path('data/direct-flow-validation/density-holdout-reference-v1')
HELD_CASES=((12,41),(24,164),(48,653),(24,328),(24,656))
ORIG_CASES=((8,23),(16,91),(32,363))
H=.004


def validate_checkpoint(seed,folder,n,iterations,report):
    shape=(n,n,n,19);initial=np.fromfile(seed,dtype='<f4').reshape(shape).astype('f8')
    last=np.fromfile(folder/'final.f64',dtype='<f8').reshape(shape)
    previous=np.fromfile(folder/'checkpoint.f64',dtype='<f8').reshape(shape)
    before=np.fromfile(folder/'previous-checkpoint.f64',dtype='<f8').reshape(shape)
    saved=np.fromfile(folder/'initial.f32',dtype='<f4').reshape(shape)
    x=float(np.linalg.norm(last-previous)/np.linalg.norm(last-initial))
    y=float(np.linalg.norm(previous-before)/np.linalg.norm(previous-initial))
    records=report['checkpoint_ratios'];completed=report['iterations_completed'];reason=report['stop_reason']
    numbers=[r['ratio'] for r in records]
    first_pair=next((i for i in range(1,len(numbers)) if numbers[i] is not None and numbers[i-1] is not None and max(numbers[i],numbers[i-1])<=1e-5),None)
    agrees=(len(records)>=2 and all(row['iteration']==32*(i+1) for i,row in enumerate(records)) and
            abs(x-numbers[-1])<=1e-12 and abs(y-numbers[-2])<=1e-12 and records[-1]['iteration']==completed and
            ((reason=='converged' and first_pair==len(records)-1) or (reason=='fixed_fallback' and completed==iterations and first_pair is None)))
    return {'passed':agrees and np.array_equal(last.astype('<f4'),saved) and np.isfinite(last).all() and np.min(last)>0 and
            report['max_velocity_error_before_round']<=1e-12 and report['max_velocity_error_after_round']<=2e-7 and report['relative_mean_mass_error']<=1e-12,
            'last_ratio':x,'previous_ratio':y,'reason':reason,'iterations':completed,'cap':iterations}


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    held=json.loads((HELD/'results.json').read_text());ha=json.loads(HELD_AUDIT.read_text());original=json.loads((ORIG/'results.json').read_text());oa=json.loads(ORIG_AUDIT.read_text());refmeta=json.loads((REF/'results.json').read_text())
    if not held['completed'] or not held['variant_passed']['relaxed'] or not ha['passed'] or ha['results_sha256']!=common.sha(HELD/'results.json'):raise RuntimeError('holdout audit')
    if not original['completed'] or not original['candidate_passed_exploratory_checks'] or not oa['passed'] or oa['results_sha256']!=common.sha(ORIG/'results.json'):raise RuntimeError('original audit')
    if not refmeta['passed']:raise RuntimeError('holdout reference')
    hc=json.loads((HELD/'contract.json').read_text());oc=json.loads((ORIG/'contract.json').read_text())
    if common.sha(HELD/'contract.json')!=held['contract_sha256'] or common.sha(ORIG/'contract.json')!=original['contract_sha256']:raise RuntimeError('archive contract')
    for root,c in [(HELD,hc),(ORIG,oc)]:
        if common.sha(root/'voxel-executable')!=c['binary_sha256']['voxel']:raise RuntimeError('voxel executable')
    for rr in refmeta['runs']:
        target=REF/f"ref-{rr['report']['n']}-{rr['report']['steps']}"
        for name,h in rr['report']['output_sha256'].items():
            if common.sha(target/name)!=h:raise RuntimeError('reference hash')
    paths=[PLAN,Path('scripts/benchmark_adaptive_lattice_init.py'),Path('scripts/audit_mixed_flow_reference.py'),Path('scripts/benchmark_beltrami_flow.py'),
           Path('scripts/benchmark_voxel_adapter.py'),Path('scripts/benchmark_direct_flow.py'),Path('scripts/validate_synthetic_shunt.py'),
           Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','density_relaxed_seed','--locked','--offline']
    proc=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=120,check=False)
    (out/'build.stdout').write_bytes(proc.stdout);(out/'build.stderr').write_bytes(proc.stderr)
    if proc.returncode:raise RuntimeError('build failed')
    exe=out/'seed-executable';shutil.copy2('target/release/examples/density_relaxed_seed',exe)
    engines={}
    for name,root in [('holdout',HELD),('beltrami',ORIG)]:
        engines[name]=out/(name+'-voxel-executable');shutil.copy2(root/'voxel-executable',engines[name])
    common.save(out/'contract.json',{'schema':'adaptive-lattice-init-contract-v1','source_sha256':hashes,'build_command':build,
       'holdout_results_sha256':common.sha(HELD/'results.json'),'holdout_audit_sha256':common.sha(HELD_AUDIT),
       'original_results_sha256':common.sha(ORIG/'results.json'),'original_audit_sha256':common.sha(ORIG_AUDIT),
       'reference_results_sha256':common.sha(REF/'results.json'),'seed_binary_sha256':common.sha(exe),
       'engine_sha256':{k:common.sha(v) for k,v in engines.items()},'holdout_cases':HELD_CASES,'original_cases':ORIG_CASES})
    rawv=np.fromfile(REF/'ref-72-40/velocity.f64',dtype='<f8').reshape(72,72,72,3)
    rawp=np.fromfile(REF/'ref-72-40/pressure.f64',dtype='<f8').reshape(72,72,72);refs={}
    for n in (12,24,48):
        v,iv=sampling.sample_centers(rawv,n);p,ip=sampling.sample_centers(rawp,n)
        if max(iv,ip)>1e-10:raise RuntimeError('reference sampling')
        refs[('holdout',n)]=(v,p)
    for n in (8,16,32):refs[('beltrami',n)]=beltrami.exact(n,.05)
    card=common.card_counters();seeds={};runs=[];metrics={};arrays={};parity={};cases=[('holdout',n,s) for n,s in HELD_CASES]+[('beltrami',n,s) for n,s in ORIG_CASES]
    for family,n,s in cases:
        label=f'{family}-{n}-{s}';duration=.04 if family=='holdout' else .05
        if family=='holdout':
            seed=HELD/f'standard-{n}-{s}/equilibrium.f32';oldinfo=held['seeds'][f'{n}-{s}'];fixed_seed=HELD/f'relaxed-{n}-{s}-full/initial.f32'
            expected=oldinfo['original_sha256'];fixed_hash=oldinfo['candidate_sha256'];fixed_root=HELD/'relaxed';oldcase='mixed'
        else:
            seed=BASE/f'beltrami-{n}-{s}-cpu/initial.f32';oldinfo=original['seeds'][f'{n}-{s}'];fixed_seed=ORIG/f'seed-{n}-{s}-full/initial.f32'
            expected=oldinfo['original_sha256'];fixed_hash=oldinfo['candidate_sha256'];fixed_root=ORIG;oldcase='taylor'
        if common.sha(seed)!=expected or common.sha(fixed_seed)!=fixed_hash:raise RuntimeError('seed hash '+label)
        name='seed-'+label;target=out/name;cmd=[str(exe),str(seed),str(n),str(s),str(2*n*n),str(target),str(duration),'adaptive']
        job=bounded.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800)
        result=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None
        job['report']=result;job['output_sha256']={p.name:common.sha(p) for p in target.iterdir() if p.is_file()} if target.exists() else {}
        if job['exit_code']!=0 or not job['resource_passed'] or result is None:
            seeds[label]={'passed':False,'job':job};continue
        check=validate_checkpoint(seed,target,n,2*n*n,result)
        seeds[label]={'passed':check['passed'],'check':check,'job':job,'input_sha256':common.sha(seed),'fixed_seed_sha256':fixed_hash}
        print(json.dumps({'seed':label,'passed':check['passed'],'iterations':check['iterations'],'cap':check['cap'],'reason':check['reason'],'wall_s':job['wall_s']}),flush=True)
        if not check['passed']:continue
        initial=target/'initial.f32';local={}
        for backend in ('cpu','vulkan'):
            if time.monotonic()-start>1800 or common.disk_bytes(out)>1024**3:break
            folder=out/family;folder.mkdir(exist_ok=True)
            run=voxel.execute(folder,engines[family],oldcase,initial,n,s,backend,card,start);run['family']=family;runs.append(run);local[backend]=run
        if len(local)!=2 or any(r['status']!='completed' or not r['resource_passed'] for r in local.values()):continue
        vr,pr=refs[(family,n)];vn=np.linalg.norm(vr);pn=np.linalg.norm(pr);vs={};ps={}
        for backend,run in local.items():
            path=out/family/run['name'];d=np.fromfile(path/'density.f64',dtype='<f8').reshape(n,n,n)
            vs[backend]=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(n,n,n,3);pp=(H/n/(duration/s))**2/3;ps[backend]=pp*(d-d.mean())
            fixed_run=next(r for r in (held['runs'] if family=='holdout' else original['runs']) if r['name']==f'{oldcase}-{n}-{s}-{backend}' and (family!='holdout' or r['variant']=='relaxed'))
            fixed_dir=fixed_root/fixed_run['name']
            for name,digest in fixed_run['output_sha256'].items():
                if common.sha(fixed_dir/name)!=digest:raise RuntimeError('fixed output hash '+label)
            fd=np.fromfile(fixed_dir/'density.f64',dtype='<f8').reshape(n,n,n);fv=np.fromfile(fixed_dir/'velocity.f64',dtype='<f8').reshape(n,n,n,3);fp=pp*(fd-fd.mean());pop=np.fromfile(path/'trial.f64',dtype='<f8');diag=run['report']['diagnostics']
            key=label+'-'+backend
            metrics[key]={'velocity_error':float(np.linalg.norm(vs[backend]-vr)/vn),'pressure_error':float(np.linalg.norm(ps[backend]-pr)/pn),
                'velocity_vs_fixed':float(np.linalg.norm(vs[backend]-fv)/vn),'pressure_vs_fixed':float(np.linalg.norm(ps[backend]-fp)/pn),
                'divergence':beltrami.divergence(vs[backend]),'maximum_mach':diag['maximum_mach'],'mass_drift':diag['relative_mass_drift'],
                'finite_positive':bool(np.isfinite(pop).all() and np.min(pop)>0 and np.isfinite(d).all() and np.min(d)>0 and np.isfinite(vs[backend]).all())}
            arrays[key]=(vs[backend],ps[backend])
        parity[label]={'same_input':len({r['initial_sha256'] for r in local.values()})==1,
          'velocity_relative':float(np.linalg.norm(vs['cpu']-vs['vulkan'])/vn),'velocity_max_m_s':float(np.max(np.abs(vs['cpu']-vs['vulkan']))),
          'pressure_relative':float(np.linalg.norm(ps['cpu']-ps['vulkan'])/pn)}
    speed_seed=HELD/'standard-48-653/equilibrium.f32';name='matched-fixed-48';fixed_job=bounded.execute([str(exe),str(speed_seed),'48','653','4608',str(out/name),'0.04'],out/(name+'.stdout'),out/(name+'.stderr'),start+1800)
    fixed_report=json.loads((out/name/'report.json').read_text()) if (out/name/'report.json').exists() else None
    fixed_job['report']=fixed_report
    fixed_job['arrays_equal']={file:common.sha(out/name/file)==common.sha(HELD/'relaxed-48-653-full'/file) for file in ('initial.f32','final.f64','halfway.f64')} if fixed_report else {}
    complete=len(seeds)==8 and all(x['passed'] for x in seeds.values()) and len(runs)==16 and len(metrics)==16 and len(parity)==8
    gates={};summaries={}
    for family,cases_for_grid in [('holdout',HELD_CASES[:3]),('beltrami',ORIG_CASES)]:
        for backend in ('cpu','vulkan'):
            key=family+'-'+backend
            if not complete:gates[key]={'complete':False};continue
            grid=[metrics[f'{family}-{n}-{s}-{backend}'] for n,s in cases_for_grid];v=[m['velocity_error'] for m in grid];p=[m['pressure_error'] for m in grid]
            allm=[metrics[f'{fam}-{n}-{s}-{backend}'] for fam,n,s in cases if fam==family]
            checks={'finite_mass_mach':all(m['finite_positive'] and m['maximum_mach']<=.15 and m['mass_drift']<=.002 for m in allm),
                'match_fixed':all(m['velocity_vs_fixed']<=.001 and m['pressure_vs_fixed']<=.005 for m in allm),
                'fine_accuracy':v[-1]<=.05 and p[-1]<=.2 and grid[-1]['divergence']<=.05,
                'velocity_refinement':v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25,'pressure_refinement':p[0]>p[1]>p[2]}
            if family=='holdout':
                vr,pr=refs[(family,24)];timed=[arrays[f'{family}-24-{s}-{backend}'] for s in (164,328,656)]
                vd=[float(np.linalg.norm(timed[i][0]-timed[i+1][0])/np.linalg.norm(vr)) for i in (0,1)]
                pd=[float(np.linalg.norm(timed[i][1]-timed[i+1][1])/np.linalg.norm(pr)) for i in (0,1)]
                checks['velocity_sensitivity']=vd[1]<=.02 and vd[1]<=vd[0];checks['pressure_sensitivity']=pd[1]<=.05 and pd[1]<=pd[0]
                checks['fine_pressure_no_worse_than_control']=p[-1]<=held['metrics'][f'equilibrium-48-653-{backend}']['pressure_error']
                summaries[key]={'velocity_errors':v,'pressure_errors':p,'velocity_time_differences':vd,'pressure_time_differences':pd}
            else:summaries[key]={'velocity_errors':v,'pressure_errors':p}
            gates[key]=checks
    gates['parity']=complete and all(x['same_input'] and x['velocity_relative']<=.005 and x['velocity_max_m_s']<=1e-4 and (k.startswith('beltrami-') or x['pressure_relative']<=.01) for k,x in parity.items())
    gates['resources']=complete and all(r['resource_passed'] for r in runs) and all(x['job']['resource_passed'] for x in seeds.values()) and fixed_job['exit_code']==0 and fixed_job['resource_passed'] and all(fixed_job['arrays_equal'].values()) and time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3
    physics=complete and gates['parity'] and gates['resources'] and all(all(gates[k].values()) for k in ('holdout-cpu','holdout-vulkan','beltrami-cpu','beltrami-vulkan'))
    ratio=fixed_job['wall_s']/seeds['holdout-48-653']['job']['wall_s'] if complete and fixed_job['exit_code']==0 else None
    result={'schema':'adaptive-lattice-initializer-v1','completed':complete,'physics_checks_passed':physics,'speed_goal_met':bool(physics and ratio is not None and ratio>=1.5),
        'speed_ratio_48':ratio,'fixed_job':fixed_job,'contract_sha256':common.sha(out/'contract.json'),'source_sha256':hashes,'seeds':seeds,'runs':runs,
        'metrics':metrics,'parity':parity,'summaries':summaries,'gates':gates,'wall_s':time.monotonic()-start,
        'original_beltrami_still_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}
    assert all(common.sha(p)==h for p,h in hashes.items())
    common.save(out/'results.json',result)
    print(json.dumps({'completed':complete,'physics_checks_passed':physics,'speed_goal_met':result['speed_goal_met'],'speed_ratio_48':ratio,'gates':gates}),flush=True)
    return complete


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
