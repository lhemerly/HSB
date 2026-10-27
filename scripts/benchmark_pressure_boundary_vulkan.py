#!/usr/bin/env python3
"""Fixed GPU pressure-plane parity campaign against archived CPU results."""
import argparse
import json
import os
import shutil
import signal
import subprocess
import time
from pathlib import Path

import numpy as np
import benchmark_direct_flow as common
import benchmark_pressure_boundary as cpu
import validate_synthetic_shunt as bounded

OLD=Path('data/direct-flow-validation/pressure-boundary-v2')
AUDIT=Path('data/direct-flow-validation/pressure-boundary-audit-v2.json')
PLAN=Path('docs/direct-flow-pressure-boundary-vulkan-plan.md')


def execute(out,exe,name,initial,n,total,steps,card,start):
    target=out/name;stdout=out/(name+'.stdout');stderr=out/(name+'.stderr')
    before=common.used_bytes(card) if card else None;vram=int((card/'mem_info_vram_total').read_text()) if card else None
    if before is None or vram is None or vram-before<common.GPU_HEADROOM:
        return {'name':name,'status':'not_started_vram_headroom','resource_passed':False}
    args=[str(exe),str(initial),str(n),str(total),str(steps),str(target)]
    begin=time.monotonic();peak=before;samples=0;timed_out=False
    with stdout.open('x') as o,stderr.open('x') as e:
        proc=subprocess.Popen(args,stdout=o,stderr=e,start_new_session=True)
        while True:
            pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
            if pid:code=os.waitstatus_to_exitcode(status);proc.returncode=code;break
            current=common.used_bytes(card)
            if current is not None:peak=max(peak,current);samples+=1
            if time.monotonic()-begin>120 or time.monotonic()-start>1800:
                timed_out=True
                try:os.killpg(proc.pid,signal.SIGKILL)
                except ProcessLookupError:pass
            time.sleep(.01)
    report=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None
    files={p.name:common.sha(p) for p in target.iterdir() if p.is_file()} if target.exists() else {}
    wall=time.monotonic()-begin;gpu_ok=report is not None and report['timing']['allocated_gpu_buffer_bytes']<=common.GPU_BUFFER_BUDGET and samples>0 and vram-peak>=common.GPU_HEADROOM
    row={'name':name,'command':args,'status':'completed' if code==0 and report is not None and not timed_out else 'failed',
        'exit_code':code,'timed_out':timed_out,'wall_s':wall,'maximum_rss_kib':usage.ru_maxrss,'initial_vram_bytes':before,
        'peak_sampled_device_wide_vram_bytes':peak,'total_vram_bytes':vram,'vram_samples':samples,'initial_sha256':common.sha(initial),
        'stdout_sha256':common.sha(stdout),'stderr_sha256':common.sha(stderr),'files':files,'report':report,
        'resource_passed':not timed_out and wall<=120 and usage.ru_maxrss<=common.CPU_RSS_BUDGET_KIB and gpu_ok}
    print(json.dumps({'name':name,'status':row['status'],'wall_s':wall}),flush=True);return row


def analyze(root,name,row,old):
    r=row['report'];n=r['n'];steps=r['steps'];folder=root/name;g=cpu.load(folder/'final.f32',n);rho,u=cpu.moments(g)
    u=u*(r['spacing_m']/r['timestep_s']);ref,flow=common.analytical('channel',n,.2);u=u[:,:,1:-1];ref=ref[:,:,1:-1];un=np.linalg.norm(ref)
    pressure=1060.*(r['spacing_m']/r['timestep_s'])**2/3*(rho-1.);pressure=pressure[:,:,1:-1]
    exact=(50.*(n-1-2*np.arange(n))*r['spacing_m'])[None,None,1:-1];pn=np.linalg.norm(np.broadcast_to(exact,pressure.shape))
    ledger=np.fromfile(folder/'ledger.f32',dtype='<f4').astype('f8').reshape(steps,r['groups_per_step'],4)
    total=ledger[:,:,:3].sum(axis=(0,1));last=ledger[-1,:,:3].sum(axis=0);scale=r['spacing_m']**3/r['timestep_s']
    qin=last[0]*scale;qout=-last[1]*scale;residual=r['final_interior_mass_lattice']-r['initial_interior_mass_lattice']-total.sum()
    cpu_g=cpu.load(OLD/old['name']/'final.f32',n);cpu_rho,cpu_u=cpu.moments(cpu_g);cpu_u=cpu_u*(r['spacing_m']/r['timestep_s']);cpu_u=cpu_u[:,:,1:-1]
    cpu_p=1060.*(r['spacing_m']/r['timestep_s'])**2/3*(cpu_rho[:,:,1:-1]-1.)
    metrics={'velocity_l2':float(np.linalg.norm(u-ref)/un),'pressure_l2':float(np.linalg.norm(pressure-exact)/pn),
       'transverse_l2':float(np.linalg.norm(u[...,1:])/un),'inlet_flow_m3_s':float(qin),'outlet_flow_m3_s':float(qout),
       'inlet_flow_relative_error':float(abs(qin-flow)/flow),'outlet_flow_relative_error':float(abs(qout-flow)/flow),
       'mass_balance_relative':float(abs(residual)/r['initial_interior_mass_lattice']),
       'finite_positive':bool(np.isfinite(g).all() and np.min(g+cpu.W)>0 and np.min(rho)>0 and np.isfinite(ledger).all()),'mach':r['maximum_mach'],
       'velocity_vs_cpu':float(np.linalg.norm(u-cpu_u)/un),'velocity_max_vs_cpu_m_s':float(np.max(abs(u-cpu_u))),
       'pressure_vs_cpu':float(np.linalg.norm(pressure-cpu_p)/pn),
       'inlet_vs_cpu':float(abs(qin-old['metrics']['inlet_flow_m3_s'])/flow),
       'outlet_vs_cpu':float(abs(qout-old['metrics']['outlet_flow_m3_s'])/flow),
       'same_input':common.sha(folder/'initial.f32')==old['files']['initial.f32']}
    return metrics,u


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    previous=json.loads((OLD/'results.json').read_text());audit=json.loads(AUDIT.read_text())
    if not previous['passed'] or not audit['passed'] or audit['results_sha256']!=common.sha(OLD/'results.json'):raise RuntimeError('CPU audit')
    if common.sha(OLD/'pressure-boundary')!=previous['binary_sha256']:raise RuntimeError('CPU executable hash')
    for path,digest in previous['source_sha256'].items():
        if common.sha(OLD/'sources'/path)!=digest:raise RuntimeError('CPU source snapshot')
    for row in [previous['preflight'],*previous['runs']]:
        for name,digest in row['files'].items():
            if common.sha(OLD/row['name']/name)!=digest:raise RuntimeError('CPU file hash')
    paths=[PLAN,Path('docs/direct-flow-pressure-boundary-plan.md'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock'),
       Path('scripts/benchmark_pressure_boundary_vulkan.py'),Path('scripts/benchmark_pressure_boundary.py'),Path('scripts/benchmark_direct_flow.py'),Path('scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-3d'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--features','gpu','--example','pressure_boundary_vulkan','--locked','--offline']
    b=bounded.execute(build,out/'build.stdout',out/'build.stderr',start+1800)
    if b['exit_code'] or not b['resource_passed']:raise RuntimeError('build failed')
    exe=out/'pressure-boundary-vulkan';shutil.copy2('target/release/examples/pressure_boundary_vulkan',exe);card=common.card_counters()
    original=OLD/'preflight/initial.f32';pre=execute(out,exe,'preflight',original,8,91,1,card,start);prechecks={};issues=[];runs=[];metrics={};arrays={}
    if pre['status']=='completed' and pre['resource_passed']:
        r=pre['report'];old=cpu.load(original,8);got=cpu.load(out/'preflight/final.f32',8)
        expected,streamed,left,right=cpu.one_step(old,8,r['omega_f32'],r['boundary_density_delta_f32'])
        led=np.fromfile(out/'preflight/ledger.f32',dtype='<f4').astype('f8').reshape(1,r['groups_per_step'],4).sum(axis=(0,1))
        collision=float(np.sum((got-streamed)[:,:,1:-1]));maxerr=float(np.max(abs(got-expected)))
        prechecks={'population':maxerr<=2e-7,'left':abs(led[0]-left)<=1e-5,'right':abs(led[1]-right)<=1e-5,
            'collision':abs(led[2]-collision)<=1e-5,'same_input':pre['initial_sha256']==common.sha(out/'preflight/initial.f32')}
        prechecks={k:bool(v) for k,v in prechecks.items()};pre['audit']={'checks':prechecks,'max_population_error':maxerr,
           'left_error':float(led[0]-left),'right_error':float(led[1]-right),'collision_error':float(led[2]-collision)}
    if not prechecks or not all(prechecks.values()):issues.append('GPU preflight')
    if not issues:
        for old in previous['runs']:
            n=old['report']['n'];steps=old['report']['steps'];name=f'channel-{n}-{steps}'
            row=execute(out,exe,name,OLD/name/'initial.f32',n,steps,steps,card,start);runs.append(row)
            if row['status']!='completed' or not row['resource_passed']:issues.append('run '+name);continue
            m,u=analyze(out,name,row,old);metrics[name]=m;arrays[(n,steps)]=u
            print(json.dumps({'case':name,'metrics':m}),flush=True)
    gates={};differences=[]
    if len(metrics)==5:
        grid=[metrics[f'channel-{n}-{s}'] for n,s in cpu.CASES[:3]];v=[m['velocity_l2'] for m in grid];p=[m['pressure_l2'] for m in grid]
        ref,_=common.analytical('channel',16,.2);den=np.linalg.norm(ref[:,:,1:-1])
        differences=[float(np.linalg.norm(arrays[(16,a)]-arrays[(16,b)])/den) for a,b in ((363,726),(726,1452))]
        gates={'finite_mass_mach':all(m['finite_positive'] and m['mach']<=.15 and m['mass_balance_relative']<=1e-8 for m in metrics.values()),
          'fine_accuracy':v[-1]<=.05 and p[-1]<=.1 and grid[-1]['transverse_l2']<=.01 and grid[-1]['inlet_flow_relative_error']<=.1 and grid[-1]['outlet_flow_relative_error']<=.1,
          'velocity_refinement':v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25,'pressure_refinement':p[0]>p[1]>p[2],
          'time_sensitivity':differences[1]<=.02 and differences[1]<=differences[0],
          'cpu_gpu_parity':all(m['same_input'] and m['velocity_vs_cpu']<=.005 and m['velocity_max_vs_cpu_m_s']<=1e-4 and m['pressure_vs_cpu']<=.01
               and m['inlet_vs_cpu']<=.005 and m['outlet_vs_cpu']<=.005 for m in metrics.values())}
    else:gates={'complete':False}
    checks={'preflight':bool(prechecks) and all(prechecks.values()),'runs_complete':len(metrics)==5,'declared_gates':all(gates.values()),
       'source_unchanged':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3}
    result={'schema':'pressure-boundary-vulkan-campaign-v1','passed':all(checks.values()),'checks':checks,'gates':gates,'issues':issues,
       'preflight':pre,'runs':runs,'metrics':metrics,'time_differences':differences,'source_sha256':hashes,'binary_sha256':common.sha(exe),
       'build':b,'cpu_results_sha256':common.sha(OLD/'results.json'),'cpu_audit_sha256':common.sha(AUDIT),'wall_s':time.monotonic()-start,
       'original_beltrami_still_failed':True,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'issues':issues,'time_differences':differences}),flush=True)
    return result['passed']


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    raise SystemExit(0 if main(args.output) else 2)
