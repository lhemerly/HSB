#!/usr/bin/env python3
"""Replay frozen pressure-channel cases and independently check SI ledgers."""
import argparse
import json
import shutil
import time
from pathlib import Path

import numpy as np
import benchmark_pressure_boundary as prior
import validate_synthetic_shunt as bounded

STEADY=Path('data/direct-flow-validation/pressure-boundary-v2')
PULSE=Path('data/direct-flow-validation/pulsatile-pressure-v2')
SA=Path('data/direct-flow-validation/pressure-boundary-audit-v2.json')
PA=Path('data/direct-flow-validation/pulsatile-pressure-audit-v2.json')


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    a=json.loads((STEADY/'results.json').read_text());b=json.loads((PULSE/'results.json').read_text())
    aa=json.loads(SA.read_text());ba=json.loads(PA.read_text())
    if not all((a['passed'],b['passed'],aa['passed'],ba['passed'])) or aa['results_sha256']!=bounded.sha(STEADY/'results.json') or ba['results_sha256']!=bounded.sha(PULSE/'results.json'):
        raise RuntimeError('archived numerical audits')
    paths=[Path(p) for p in ('docs/pressure-channel-adapter-plan.md','HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock',
       'scripts/validate_pressure_channel.py','scripts/benchmark_pressure_boundary.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py')]
    for crate in ('hemo-core','hemo-solver-3d'):paths.extend(p for p in (Path('crates')/crate).rglob('*') if p.is_file())
    hashes={str(p):bounded.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','pressure_channel_replay','--locked','--offline']
    compiled=bounded.execute(build,out/'build.stdout',out/'build.stderr',start+1800)
    if compiled['exit_code'] or not compiled['resource_passed']:raise RuntimeError('build failed')
    exe=out/'pressure-channel';shutil.copy2('target/release/examples/pressure_channel_replay',exe)
    cases=[]
    for old in a['runs'][:3]:
        name=old['name'];r=old['report'];n=r['n'];s=r['steps'];sched=out/(name+'-schedule.f32')
        np.full(s,r['boundary_density_delta_f32'],dtype='<f4').tofile(sched)
        cases.append(('steady-'+name,STEADY/name,sched,n,s,s,old))
    for old in b['runs']:
        if not old['name'].startswith('cpu-'):continue
        name=old['name'];r=old['report'];n=r['n'];total=r['total_steps'];s=r['steps']
        cases.append(('pulse-'+name,PULSE/name,PULSE/name/'pressure_schedule.f32',n,total,s,old))
    pre=b['preflight']['cpu'];cases.insert(0,('preflight',PULSE/'preflight-cpu',PULSE/'preflight-cpu/pressure_schedule.f32',8,91,1,pre))
    rows=[];issues=[]
    for name,source,schedule,n,total,steps,old in cases:
        for filename in ('initial.f32','final.f32'):
            if bounded.sha(source/filename)!=old['files'][filename]:raise RuntimeError('archive hash '+name+' '+filename)
        target=out/name;cmd=[str(exe),str(source/'initial.f32'),str(schedule),str(n),str(total),str(steps),str(target)]
        r=bounded.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);r['name']=name
        if r['exit_code'] or not r['resource_passed'] or not (target/'report.json').exists():
            r['passed']=False;rows.append(r);issues.append('execution '+name);continue
        data=json.loads((target/'report.json').read_text());initial=prior.load(target/'initial.f32',n)+prior.W;final=prior.load(target/'final.f32',n)+prior.W
        mass_scale=1060.*(0.004/n)**3;mass0=float(initial[:,:,1:-1].sum()*mass_scale);mass1=float(final[:,:,1:-1].sum()*mass_scale)
        x=data['exchanges'];net=sum(e['inlet_outward_mass_kg']+e['outlet_outward_mass_kg']-e['collision_mass_change_kg'] for e in x)
        residual=mass1-mass0+net;oldr=old['report'];oldnet=np.array([-oldr['inward_left_total_lattice']*mass_scale,
            -oldr['inward_right_total_lattice']*mass_scale,oldr['collision_change_total_lattice']*mass_scale])
        newnet=np.array([sum(e['inlet_outward_mass_kg'] for e in x),sum(e['outlet_outward_mass_kg'] for e in x),
            sum(e['collision_mass_change_kg'] for e in x)])
        checks={'initial':bounded.sha(target/'initial.f32')==bounded.sha(source/'initial.f32'),
          'schedule':bounded.sha(target/'pressure_schedule.f32')==bounded.sha(schedule),'final_exact':bounded.sha(target/'final.f32')==bounded.sha(source/'final.f32'),
          'steps':data['steps']==steps and len(x)==steps and abs(data['time_s']-steps*.2/total)<=1e-14,
          'mass':abs(mass0-data['initial_interior_mass_kg'])<=1e-12 and abs(mass1-data['final_interior_mass_kg'])<=1e-12,
          'ledger':abs(residual)/mass0<=1e-8 and abs(residual-data['mass_balance_residual_kg'])<=1e-12,
          'prior_exchange':bool(np.max(abs(newnet-oldnet))<=1e-12),
          'step_times':all(abs(e['end_time_s']-(k+1)*.2/total)<=1e-14 for k,e in enumerate(x))}
        if name=='preflight':
            orig=prior.load(target/'initial.f32',n);final_g=prior.load(target/'final.f32',n);delta=float(np.fromfile(schedule,dtype='<f4')[0]);
            expected,_,_,_=prior.one_step(orig,n,oldr['omega_f32'],delta);checks['independent_population']=float(np.max(abs(final_g-expected)))<=2e-7
        r['checks']=checks;r['passed']=all(checks.values());r['max_prior_exchange_error_kg']=float(np.max(abs(newnet-oldnet)))
        r['mass_balance_relative']=float(abs(residual)/mass0);r['report_sha256']=bounded.sha(target/'report.json');r['final_sha256']=bounded.sha(target/'final.f32')
        rows.append(r);print(json.dumps({'case':name,'passed':r['passed'],'checks':checks}),flush=True)
        if not r['passed']:issues.append('verification '+name)
    checks={'preflight':len(rows)>0 and rows[0]['passed'],'case_count':len(rows)==24,
       'all_cases':len(rows)==24 and all(r['passed'] for r in rows),'source_unchanged':all(bounded.sha(p)==h for p,h in hashes.items()),
       'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
    result={'schema':'pressure-channel-adapter-validation-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'cases':rows,
       'source_sha256':hashes,'binary_sha256':bounded.sha(exe),'build':compiled,'steady_results_sha256':bounded.sha(STEADY/'results.json'),
       'pulsatile_results_sha256':bounded.sha(PULSE/'results.json'),'wall_s':time.monotonic()-start,'gpu_adapter_tested':False,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues}),flush=True)
    return result['passed']


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
