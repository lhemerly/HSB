#!/usr/bin/env python3
"""Predeclared pulsatile aligned pressure-plane CPU/Vulkan campaign."""
import argparse
import json
import math
import shutil
import time
from pathlib import Path

import numpy as np
import benchmark_direct_flow as common
import benchmark_pressure_boundary as steady
import benchmark_pressure_boundary_vulkan as gpu
import validate_synthetic_shunt as bounded

CPU=Path('data/direct-flow-validation/pressure-boundary-v2')
GPU=Path('data/direct-flow-validation/pressure-boundary-vulkan-v3')
PLAN=Path('docs/direct-flow-pulsatile-pressure-plan.md')
CASES=((8,91),(16,363),(32,1450),(16,726),(16,1452))
H=.004;NU=.004/1060.;ACC=100./1060.;OMEGA=2*math.pi/.16


def steps_for(total):return [math.floor(total*k/4+.5) for k in (1,2,3,4)]


def analytical(n,t):
    y=(np.arange(n)+.5)*H/n;odd=np.arange(1,4000,2,dtype='f8');lam=NU*(odd*np.pi/H)**2
    coeff=(4*ACC/(odd*np.pi))*(lam*np.cos(OMEGA*t)+OMEGA*np.sin(OMEGA*t)-lam*np.exp(-lam*t))/(lam**2+OMEGA**2)
    profile=np.sum(coeff[:,None]*np.sin(odd[:,None]*np.pi*y/H),axis=0)
    flow=H*H*np.sum(coeff*2/(odd*np.pi))
    return profile,float(flow)


def references(n,total):
    dt=.2/total;phases=steps_for(total);profiles=[];flows=[];pressure=[]
    for step in phases:
        p,_=analytical(n,step*dt);_,f=analytical(n,(step-.5)*dt);profiles.append(p);flows.append(f)
        pressure.append(50*(n-1-2*np.arange(1,n-1))*H/n*math.cos(OMEGA*step*dt))
    vscale=max(float(np.linalg.norm(p)*math.sqrt(n*(n-2))) for p in profiles)
    pscale=max(float(np.linalg.norm(p)*n) for p in pressure)
    qscale=max(abs(f) for f in flows)
    return phases,profiles,flows,pressure,vscale,pscale,qscale


def cpu_run(out,exe,name,initial,n,total,steps,start):
    target=out/name;cmd=[str(exe),str(initial),str(n),str(total),str(steps),str(target)]
    row=bounded.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);row['name']=name;row['initial_sha256']=common.sha(initial)
    row['status']='completed' if row['exit_code']==0 and (target/'report.json').exists() else 'failed'
    row['report']=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None
    row['files']={p.name:common.sha(p) for p in target.iterdir() if p.is_file()} if target.exists() else {}
    print(json.dumps({'name':name,'status':row['status'],'wall_s':row['wall_s']}),flush=True);return row


def ledger(out,name,row,backend):
    r=row['report']
    if backend=='cpu':
        return (np.array([r['inward_left_total_lattice'],r['inward_right_total_lattice'],r['collision_change_total_lattice']]),
            np.array([r['inward_left_last_lattice'],r['inward_right_last_lattice']]),r['interior_initial_mass_lattice'],r['interior_final_mass_lattice'])
    data=np.fromfile(out/name/'ledger.f32',dtype='<f4').astype('f8').reshape(r['steps'],r['groups_per_step'],4)
    return data[:,:,:3].sum(axis=(0,1)),data[-1,:,:2].sum(axis=0),r['initial_interior_mass_lattice'],r['final_interior_mass_lattice']


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    prev=json.loads((CPU/'results.json').read_text());prev_gpu=json.loads((GPU/'results.json').read_text())
    if not prev['passed'] or not prev_gpu['passed'] or prev_gpu['cpu_results_sha256']!=common.sha(CPU/'results.json'):raise RuntimeError('previous pressure cases')
    cpu_audit=Path('data/direct-flow-validation/pressure-boundary-audit-v2.json');gpu_audit=Path('data/direct-flow-validation/pressure-boundary-vulkan-audit-v2.json')
    if not json.loads(cpu_audit.read_text())['passed'] or not json.loads(gpu_audit.read_text())['passed']:raise RuntimeError('previous audits')
    for row in [prev['preflight'],*prev['runs']]:
        for name,digest in row['files'].items():
            if common.sha(CPU/row['name']/name)!=digest:raise RuntimeError('saved CPU data')
    paths=[PLAN,Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock'),
        Path('scripts/benchmark_pulsatile_pressure.py'),Path('scripts/benchmark_pressure_boundary.py'),Path('scripts/benchmark_pressure_boundary_vulkan.py'),
        Path('scripts/benchmark_direct_flow.py'),Path('scripts/validate_synthetic_shunt.py')]
    for crate in ('hemo-core','hemo-solver-3d'):paths.extend(p for p in (Path('crates')/crate).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--features','gpu','--example','pulsatile_pressure_cpu','--example','pulsatile_pressure_vulkan','--locked','--offline']
    b=bounded.execute(build,out/'build.stdout',out/'build.stderr',start+1800)
    if b['exit_code'] or not b['resource_passed']:raise RuntimeError('build failed')
    bins={}
    for kind in ('cpu','vulkan'):
        bins[kind]=out/('pulsatile-'+kind);shutil.copy2('target/release/examples/pulsatile_pressure_'+kind,bins[kind])
    card=common.card_counters();pre={};prechecks={};issues=[];runs=[];metrics={};arrays={};groups={}
    original=CPU/'preflight/initial.f32'
    pre['cpu']=cpu_run(out,bins['cpu'],'preflight-cpu',original,8,91,1,start)
    pre['vulkan']=gpu.execute(out,bins['vulkan'],'preflight-vulkan',original,8,91,1,card,start)
    if all(row['status']=='completed' and row['resource_passed'] for row in pre.values()):
        a=steady.load(original,8);rc=pre['cpu']['report'];target=rc['final_boundary_density_delta_f32']
        expected,streamed,left,right=steady.one_step(a,8,rc['omega_f32'],target)
        for kind,row in pre.items():
            path=out/('preflight-'+kind);arr=steady.load(path/'final.f32',8);coll=float(np.sum((arr-streamed)[:,:,1:-1]))
            full,last,_,_=ledger(out,'preflight-'+kind,row,kind)
            prechecks[kind]={'population':float(np.max(abs(arr-expected)))<=2e-7,'left':abs(float(full[0]-left))<=1e-5,
                'right':abs(float(full[1]-right))<=1e-5,'collision':abs(float(full[2]-coll))<=1e-5}
        prechecks['same_input']=common.sha(out/'preflight-cpu/initial.f32')==common.sha(out/'preflight-vulkan/initial.f32')==common.sha(original)
        prechecks['same_schedule']=common.sha(out/'preflight-cpu/pressure_schedule.f32')==common.sha(out/'preflight-vulkan/pressure_schedule.f32')
    if not prechecks or not prechecks.get('same_input') or not prechecks.get('same_schedule') or any(not all(prechecks.get(k,{}).values()) for k in ('cpu','vulkan')):issues.append('preflight')
    if not issues:
        for n,total in CASES:
            phases,profiles,flows,pressures,vscale,pscale,qscale=references(n,total);initial=CPU/f'channel-{n}-{total}/initial.f32'
            expected_schedule=np.array([(float(prev['runs'][list(CASES).index((n,total))]['report']['boundary_density_delta_f32'])*math.cos(2*math.pi*(k+1)*(.2/total)/.16)) for k in range(total)],dtype='<f4')
            for j,step in enumerate(phases):
                pair={}
                for backend in ('cpu','vulkan'):
                    name=f'{backend}-{n}-{total}-{step}'
                    row=cpu_run(out,bins['cpu'],name,initial,n,total,step,start) if backend=='cpu' else gpu.execute(out,bins['vulkan'],name,initial,n,total,step,card,start)
                    runs.append(row);pair[backend]=row
                    if row['status']!='completed' or not row['resource_passed']:issues.append('run '+name);continue
                    r=row['report'];g=steady.load(out/name/'final.f32',n);rho,u=steady.moments(g);u=u[:,:,1:-1]*(r['spacing_m']/r['timestep_s'])
                    target=np.zeros_like(u);target[...,0]=profiles[j][None,:,None];pres=1060.*(r['spacing_m']/r['timestep_s'])**2/3*(rho[:,:,1:-1]-1.)
                    full,last,m0,m1=ledger(out,name,row,backend);balance=abs(m1-m0-full.sum())/m0;scale=r['spacing_m']**3/r['timestep_s'];qin=last[0]*scale;qout=-last[1]*scale
                    schedule=np.fromfile(out/name/'pressure_schedule.f32',dtype='<f4')
                    m={'velocity_error':float(np.linalg.norm(u-target)/vscale),'pressure_error':float(np.linalg.norm(pres-pressures[j][None,None,:])/pscale),
                       'transverse_error':float(np.linalg.norm(u[...,1:])/vscale),'flow_in_error':float(abs(qin-flows[j])/qscale),
                       'flow_out_error':float(abs(qout-flows[j])/qscale),'flow_in_m3_s':float(qin),'flow_out_m3_s':float(qout),'reference_flow_m3_s':flows[j],
                       'mass_balance_relative':float(balance),'mach':r['maximum_mach'],
                       'finite_positive':bool(np.isfinite(g).all() and np.min(g+steady.W)>0 and np.min(rho)>0),
                       'schedule_matches':bool(np.array_equal(schedule,expected_schedule[:step])),
                       'same_input':common.sha(out/name/'initial.f32')==common.sha(initial)}
                    metrics[name]=m;arrays[name]=(u,pres);print(json.dumps({'case':name,'metrics':m}),flush=True)
                if len(pair)==2 and all(row['status']=='completed' and row['resource_passed'] for row in pair.values()):
                    ca=f'cpu-{n}-{total}-{step}';ga=f'vulkan-{n}-{total}-{step}'
                    uc,pc=arrays[ca];ug,pg=arrays[ga];mc=metrics[ca];mg=metrics[ga]
                    groups[f'{n}-{total}-{step}']={'velocity':float(np.linalg.norm(ug-uc)/vscale),'velocity_max_m_s':float(np.max(abs(ug-uc))),
                       'pressure':float(np.linalg.norm(pg-pc)/pscale),'flow_in':float(abs(mg['flow_in_m3_s']-mc['flow_in_m3_s'])/qscale),
                       'flow_out':float(abs(mg['flow_out_m3_s']-mc['flow_out_m3_s'])/qscale),
                       'same_input':mc['same_input'] and mg['same_input'],
                       'same_schedule':common.sha(out/ca/'pressure_schedule.f32')==common.sha(out/ga/'pressure_schedule.f32')}
    complete=len(metrics)==40 and len(groups)==20;gates={};summary={}
    if complete:
        for backend in ('cpu','vulkan'):
            grids=[]
            for n,total in CASES[:3]:
                refs=references(n,total);series=[metrics[f'{backend}-{n}-{total}-{s}'] for s in refs[0]]
                signs=[m['reference_flow_m3_s'] for m in series if abs(m['reference_flow_m3_s'])>=.1*refs[-1]]
                sign_ok=all(math.copysign(1,m['flow_in_m3_s'])==math.copysign(1,m['reference_flow_m3_s'])==math.copysign(1,m['flow_out_m3_s']) for m in series if abs(m['reference_flow_m3_s'])>=.1*refs[-1]) and min(signs)<0<max(signs)
                grids.append({'velocity':max(m['velocity_error'] for m in series),'pressure':max(m['pressure_error'] for m in series),
                   'flow':max(max(m['flow_in_error'],m['flow_out_error']) for m in series),'transverse':max(m['transverse_error'] for m in series),'signs':sign_ok})
            v=[g['velocity'] for g in grids];p=[g['pressure'] for g in grids]
            r=references(16,363);vscale=r[4];d=[]
            for a,b in ((363,726),(726,1452)):
                ua=arrays[f'{backend}-16-{a}-{a}'][0];ub=arrays[f'{backend}-16-{b}-{b}'][0];d.append(float(np.linalg.norm(ua-ub)/vscale))
            relevant=[m for name,m in metrics.items() if name.startswith(backend+'-')]
            gates[backend]={'finite_mass_mach':all(m['finite_positive'] and m['mach']<=.15 and m['mass_balance_relative']<=1e-8 and m['schedule_matches'] and m['same_input'] for m in relevant),
               'fine_accuracy':v[-1]<=.2 and p[-1]<=.25 and grids[-1]['flow']<=.2 and grids[-1]['transverse']<=.02,
               'velocity_refinement':v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25,'pressure_refinement':p[0]>p[1]>p[2],
               'time_sensitivity':d[1]<=.02 and d[1]<=d[0],'flow_signs':all(g['signs'] for g in grids)}
            summary[backend]={'grids':grids,'time_differences':d}
        gates['parity']=all(x['same_input'] and x['same_schedule'] and x['velocity']<=.005 and x['velocity_max_m_s']<=1e-4 and x['pressure']<=.01
            and x['flow_in']<=.005 and x['flow_out']<=.005 for x in groups.values())
    else:gates={'complete':False}
    gate_pass=all(all(v.values()) if isinstance(v,dict) else v for v in gates.values())
    checks={'preflight':not issues or (bool(prechecks) and prechecks.get('same_input',False) and prechecks.get('same_schedule',False) and all(all(prechecks[k].values()) for k in ('cpu','vulkan'))),
      'complete':complete,'gates':gate_pass,'source_unchanged':all(common.sha(p)==h for p,h in hashes.items()),
      'resources':time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3}
    result={'schema':'pulsatile-pressure-campaign-v1','passed':all(checks.values()),'checks':checks,'gates':gates,'summary':summary,'issues':issues,
       'preflight':pre,'preflight_checks':prechecks,'runs':runs,'metrics':metrics,'parity':groups,'source_sha256':hashes,
       'binary_sha256':{k:common.sha(v) for k,v in bins.items()},'build':b,'cpu_previous_sha256':common.sha(CPU/'results.json'),
       'gpu_previous_sha256':common.sha(GPU/'results.json'),'wall_s':time.monotonic()-start,'original_beltrami_still_failed':True,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'summary':summary,'issues':issues}),flush=True)
    return result['passed']


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
