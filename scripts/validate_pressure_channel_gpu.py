#!/usr/bin/env python3
"""Replay archived GPU/CPU channels and audit noncubic asymmetric boundaries."""
import argparse
import json
import os
import shutil
import signal
import subprocess
import time
from pathlib import Path

import numpy as np
import benchmark_direct_flow as base
import benchmark_pressure_boundary as steady
import benchmark_pulsatile_pressure as pulse
import validate_synthetic_shunt as bounded

ADAPTER=Path('data/direct-flow-validation/pressure-channel-adapter-v2')
ADAPTER_AUDIT=Path('data/direct-flow-validation/pressure-channel-audit-v2.json')
GPU_STEADY=Path('data/direct-flow-validation/pressure-boundary-vulkan-v3')
GPU_PULSE=Path('data/direct-flow-validation/pulsatile-pressure-v2')
PLAN=Path('docs/pressure-channel-vulkan-adapter-plan.md')


def execute(out,exe,name,initial,schedule,dims,dt,steps,backend,card,start):
    folder=out/name;stdout=out/(name+'.stdout');stderr=out/(name+'.stderr')
    before=base.used_bytes(card) if backend=='vulkan' and card else None
    vram=int((card/'mem_info_vram_total').read_text()) if backend=='vulkan' and card else None
    if backend=='vulkan' and (before is None or vram is None or vram-before<base.GPU_HEADROOM):return {'name':name,'status':'not_started_headroom','resource_passed':False}
    cmd=[str(exe),str(initial),str(schedule),*map(str,dims),str(dt),str(steps),backend,str(folder)]
    begin=time.monotonic();peak=before;samples=0;timeout=False
    with stdout.open('x') as o,stderr.open('x') as e:
        process=subprocess.Popen(cmd,stdout=o,stderr=e,start_new_session=True)
        while True:
            pid,status,usage=os.wait4(process.pid,os.WNOHANG)
            if pid:code=os.waitstatus_to_exitcode(status);process.returncode=code;break
            if backend=='vulkan':
                current=base.used_bytes(card)
                if current is not None:peak=max(peak,current);samples+=1
            if time.monotonic()-begin>120 or time.monotonic()-start>1800:
                timeout=True
                try:os.killpg(process.pid,signal.SIGKILL)
                except ProcessLookupError:pass
            time.sleep(.01)
    report=json.loads((folder/'report.json').read_text()) if (folder/'report.json').exists() else None
    wall=time.monotonic()-begin;gpu_ok=backend!='vulkan' or (report is not None and report['timing']['allocated_gpu_buffer_bytes']<=128*1024**2 and samples>0 and vram-peak>=1024**3)
    files={p.name:bounded.sha(p) for p in folder.iterdir() if p.is_file()} if folder.exists() else {}
    row={'name':name,'backend':backend,'command':cmd,'status':'completed' if code==0 and report is not None and not timeout else 'failed',
      'exit_code':code,'timed_out':timeout,'wall_s':wall,'peak_rss_kib':usage.ru_maxrss,'initial_vram_bytes':before,'peak_device_wide_vram_bytes':peak,
      'total_vram_bytes':vram,'vram_samples':samples,'stdout_sha256':bounded.sha(stdout),'stderr_sha256':bounded.sha(stderr),
      'report':report,'files':files,'resource_passed':not timeout and wall<=120 and usage.ru_maxrss<=2*1024**2 and gpu_ok}
    print(json.dumps({'name':name,'status':row['status'],'wall_s':wall}),flush=True);return row


def read(path,dims):
    nx,ny,nz=dims;return np.fromfile(path,dtype='<f4').astype('f8').reshape(nz,ny,nx,19)


def reference_step(g,dims,omega,delta):
    nx,ny,nz=dims;old=g+steady.W;stream=np.zeros_like(old);left=right=0.
    for z in range(nz):
        for y in range(ny):
            for x in range(1,nx-1):
                for q,(cx,cy,cz) in enumerate(steady.C):
                    sy=y-cy;blocked=sy<0 or sy>=ny
                    f=old[z,y,x,steady.OPP[q]] if blocked else old[(z-cz)%nz,sy,x-cx,q]
                    stream[z,y,x,q]=f
                    if not blocked and x==1 and cx==1:left+=f
                    if not blocked and x==nx-2 and cx==-1:right+=f
                    if 0<=y+cy<ny and x==1 and cx==-1:left-=old[z,y,x,q]
                    if 0<=y+cy<ny and x==nx-2 and cx==1:right-=old[z,y,x,q]
    def moments(f):
        rho=f.sum(axis=-1);v=np.einsum('...q,qa->...a',f,steady.C)/rho[...,None];return rho,v
    def eq(rho,u):
        cu=np.einsum('...a,qa->...q',u,steady.C);speed=np.sum(u*u,axis=-1)
        return rho[...,None]*steady.W*(1+3*cu+4.5*cu**2-1.5*speed[...,None])
    middle=stream[:,:,1:-1];rho,u=moments(middle);nxt=np.zeros_like(old);nxt[:,:,1:-1]=middle-omega*(middle-eq(rho,u))
    for at,near,d in ((0,1,delta[0]),(nx-1,nx-2,delta[1])):
        adjacent=nxt[:,:,near];rho,u=moments(adjacent);nxt[:,:,at]=eq(np.full_like(rho,1+d),u)+adjacent-eq(rho,u)
    return nxt-steady.W,stream-steady.W,float(left),float(right)


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    ar=json.loads((ADAPTER/'results.json').read_text());aa=json.loads(ADAPTER_AUDIT.read_text());gs=json.loads((GPU_STEADY/'results.json').read_text());gp=json.loads((GPU_PULSE/'results.json').read_text())
    if not(ar['passed'] and aa['passed'] and gs['passed'] and gp['passed'] and aa['results_sha256']==bounded.sha(ADAPTER/'results.json')):raise RuntimeError('previous evidence')
    paths=[PLAN,Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock'),
       Path('scripts/validate_pressure_channel_gpu.py'),Path('scripts/benchmark_direct_flow.py'),Path('scripts/benchmark_pressure_boundary.py'),
       Path('scripts/benchmark_pulsatile_pressure.py'),Path('scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-3d'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):bounded.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--features','gpu','--example','pressure_channel_gpu_replay','--locked','--offline']
    compiled=bounded.execute(build,out/'build.stdout',out/'build.stderr',start+1800)
    if compiled['exit_code'] or not compiled['resource_passed']:raise RuntimeError('build failed')
    exe=out/'pressure-channel-gpu';shutil.copy2('target/release/examples/pressure_channel_gpu_replay',exe);card=base.card_counters()
    generated=bounded.execute([str(exe),'generate',str(out/'noncubic-input')],out/'generate.stdout',out/'generate.stderr',start+1800)
    if generated['exit_code'] or not generated['resource_passed']:raise RuntimeError('fixture generation')
    rows=[];issues=[];summary=[];run_rows={x['name']:x for x in ar['cases']}
    steady_rows={x['name']:x for x in gs['runs']};pulse_rows={x['name']:x for x in gp['runs']}
    for source_row in ar['cases']:
        name=source_row['name'];source=ADAPTER/name;r=json.loads((source/'report.json').read_text());n=r['n'];total=r['total_steps'];steps=r['steps'];dt=r['timestep_s']
        if bounded.sha(source/'report.json')!=source_row['report_sha256'] or bounded.sha(source/'final.f32')!=source_row['final_sha256']:raise RuntimeError('CPU archive hash '+name)
        single=np.fromfile(source/'pressure_schedule.f32',dtype='<f4');pairs=np.column_stack((single,-single)).astype('<f4');schedule=out/(name+'-schedule.f32');pairs.tofile(schedule)
        record=execute(out,exe,name,source/'initial.f32',schedule,[n,n,n],dt,steps,'vulkan',card,start);rows.append(record)
        if record['status']!='completed' or not record['resource_passed']:issues.append('run '+name);continue
        report=record['report'];g=read(out/name/'final.f32',[n,n,n]);cpu=read(source/'final.f32',[n,n,n]);rho,u=steady.moments(g);cr,cu=steady.moments(cpu)
        u=u[:,:,1:-1]*(r['spacing_m']/dt);cu=cu[:,:,1:-1]*(r['spacing_m']/dt);p=1060*(r['spacing_m']/dt)**2/3*(rho[:,:,1:-1]-1);cp=1060*(r['spacing_m']/dt)**2/3*(cr[:,:,1:-1]-1)
        if name=='preflight':oldgpu=GPU_PULSE/'preflight-vulkan';oldgpu_record=gp['preflight']['vulkan'];vscale=1.;pscale=1.;qscale=1.
        elif name.startswith('steady-'):
            oldgpu=GPU_STEADY/name[len('steady-'):];oldgpu_record=steady_rows[name[len('steady-'):]];vref,qref=base.analytical('channel',n,.2);vscale=np.linalg.norm(vref[:,:,1:-1]);
            expected=50*(n-1-2*np.arange(1,n-1))*r['spacing_m'];pscale=np.linalg.norm(expected)*n;qscale=abs(qref)
        else:
            key=name[len('pulse-cpu-'):];oldgpu=GPU_PULSE/('vulkan-'+key);oldgpu_record=pulse_rows['vulkan-'+key];_,_,_,_,vscale,pscale,qscale=pulse.references(n,total)
        if bounded.sha(oldgpu/'final.f32')!=oldgpu_record['files']['final.f32']:raise RuntimeError('GPU archive hash '+name)
        oldg=read(oldgpu/'final.f32',[n,n,n]);rr,uv=steady.moments(oldg);uv=uv[:,:,1:-1]*(r['spacing_m']/dt);pp=1060*(r['spacing_m']/dt)**2/3*(rr[:,:,1:-1]-1)
        x=report['exchanges'];cx=r['exchanges'];mass0=report['initial_interior_mass_kg'];mass1=report['final_interior_mass_kg'];balance=(mass1-mass0+sum(e['inlet_outward_mass_kg']+e['outlet_outward_mass_kg']-e['collision_mass_change_kg'] for e in x))/mass0
        signed=max(abs(x[-1]['inlet_outward_nominal_m3_s']-cx[-1]['inlet_outward_nominal_m3_s']),abs(x[-1]['outlet_outward_nominal_m3_s']-cx[-1]['outlet_outward_nominal_m3_s']))/qscale
        ledger_max=max(max(abs(e[k]-c[k]) for k in ('inlet_outward_mass_kg','outlet_outward_mass_kg','collision_mass_change_kg')) for e,c in zip(x,cx))
        checks={'same_input':bounded.sha(out/name/'initial.f32')==bounded.sha(source/'initial.f32'),
          'schedule':bounded.sha(out/name/'schedule.f32')==bounded.sha(schedule),'positive':bool(np.isfinite(g).all() and np.min(g+steady.W)>0 and np.min(rho)>0),
          'mach':report['maximum_mach']<=.15,'ledger':abs(balance)<=1e-8 and ledger_max<=1e-11 and len(x)==steps,
          'cpu_velocity':float(np.linalg.norm(u-cu)/vscale)<=.005 and float(np.max(abs(u-cu)))<=1e-4,
          'cpu_pressure':float(np.linalg.norm(p-cp)/pscale)<=.01,'gpu_velocity':float(np.linalg.norm(u-uv)/vscale)<=.005 and float(np.max(abs(u-uv)))<=1e-4,
          'gpu_pressure':float(np.linalg.norm(p-pp)/pscale)<=.01,'flow':float(signed)<=.005}
        if name=='preflight':
            old=read(source/'initial.f32',[n,n,n]);delta=float(single[0]);expect,stream,left,right=steady.one_step(old,n,oldgpu_record['report']['omega_f32'],delta)
            ex=x[0];mass=1060*r['spacing_m']**3;collision=float(np.sum((g-stream)[:,:,1:-1]))
            checks['independent_population']=float(np.max(abs(g-expect)))<=2e-7
            checks['independent_ledger']=max(abs(-ex['inlet_outward_mass_kg']/mass-left),abs(-ex['outlet_outward_mass_kg']/mass-right),abs(ex['collision_mass_change_kg']/mass-collision))<=1e-5
        checks={k:bool(v) for k,v in checks.items()};summary.append({'name':name,'checks':checks,'mass_balance_relative':abs(float(balance)),
           'cpu_velocity':float(np.linalg.norm(u-cu)/vscale),'cpu_pressure':float(np.linalg.norm(p-cp)/pscale),'max_ledger_error_kg':float(ledger_max)})
        if not all(checks.values()):issues.append('checks '+name)
    input_dir=out/'noncubic-input';pairs=np.fromfile(input_dir/'schedule.f32',dtype='<f4').reshape(-1,2);np.asarray(pairs[:1],dtype='<f4').tofile(out/'noncubic-one.f32')
    noncube={};dims=[8,6,5];dt=.2/91
    for steps,sched in ((1,out/'noncubic-one.f32'),(70,input_dir/'schedule.f32')):
        for backend in ('cpu','vulkan'):
            name=f'noncubic-{backend}-{steps}';row=execute(out,exe,name,input_dir/'initial.f32',sched,dims,dt,steps,backend,card,start);rows.append(row);noncube[name]=row
            if row['status']!='completed' or not row['resource_passed']:issues.append('run '+name)
    noncube_checks={}
    if all(r['status']=='completed' and r['resource_passed'] for r in noncube.values()):
        old=read(input_dir/'initial.f32',dims);one=read(out/'noncubic-vulkan-1/final.f32',dims);gcpu=read(out/'noncubic-cpu-1/final.f32',dims)
        h=.0005;omega=np.float32(1/(.5+3*(.004/1060)*dt/h**2));expected,stream,left,right=reference_step(old,dims,float(omega),pairs[0]);
        mass=1060*h**3;ex=noncube['noncubic-vulkan-1']['report']['exchanges'][0];collision=float(np.sum((one-stream)[:,:,1:-1]))
        g=read(out/'noncubic-vulkan-70/final.f32',dims);c=read(out/'noncubic-cpu-70/final.f32',dims);rho,u=steady.moments(g);cr,cu=steady.moments(c)
        maxvel=float(np.max(abs(u-cu))*h/dt);maxpressure=float(np.max(abs(rho-cr))*1060*(h/dt)**2/3)
        x=noncube['noncubic-vulkan-70']['report']['exchanges'];cx=noncube['noncubic-cpu-70']['report']['exchanges'];
        totals=lambda a:[sum(e[k] for e in a) for k in ('inlet_outward_mass_kg','outlet_outward_mass_kg','collision_mass_change_kg')]
        exchange_error=float(np.max(abs(np.array(totals(x))-np.array(totals(cx)))));prescale=1060*(h/dt)**2/3
        target_error=float(max(np.max(abs((rho[:,:,0]-1)*prescale-float(pairs[-1,0])*prescale)),np.max(abs((rho[:,:,-1]-1)*prescale-float(pairs[-1,1])*prescale))))
        noncube_checks={'one_gpu':float(np.max(abs(one-expected)))<=2e-7,'one_cpu':float(np.max(abs(gcpu-expected)))<=2e-7,
           'one_ledger':max(abs(-ex['inlet_outward_mass_kg']/mass-left),abs(-ex['outlet_outward_mass_kg']/mass-right),abs(ex['collision_mass_change_kg']/mass-collision))<=1e-5,
           'velocity':maxvel<=1e-4,'pressure':maxpressure<=.001,'exchange':exchange_error<=1e-11,'boundary_targets':target_error<=1e-5,
           'same_input':bounded.sha(out/'noncubic-cpu-70/initial.f32')==bounded.sha(out/'noncubic-vulkan-70/initial.f32'),
           'same_schedule':bounded.sha(out/'noncubic-cpu-70/schedule.f32')==bounded.sha(out/'noncubic-vulkan-70/schedule.f32')}
        noncube_checks={k:bool(v) for k,v in noncube_checks.items()};noncube_metrics={'max_velocity_difference_m_s':maxvel,'max_pressure_difference_pa':maxpressure,
           'max_total_exchange_difference_kg':exchange_error,'max_boundary_target_error_pa':target_error,'max_one_step_gpu_population_error':float(np.max(abs(one-expected)))}
    else:noncube_metrics={}
    checks={'archived_cases':len(summary)==24 and all(all(s['checks'].values()) for s in summary),'noncubic':bool(noncube_checks) and all(noncube_checks.values()),
       'all_resources':len(rows)==28 and all(r['status']=='completed' and r['resource_passed'] for r in rows),
       'source_unchanged':all(bounded.sha(p)==h for p,h in hashes.items()),'campaign_resources':time.monotonic()-start<=1800 and base.disk_bytes(out)<=1024**3}
    result={'schema':'pressure-channel-gpu-validation-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'summary':summary,
        'noncubic_checks':noncube_checks,'noncubic_metrics':noncube_metrics,'runs':rows,'generate':generated,'build':compiled,'source_sha256':hashes,
        'binary_sha256':bounded.sha(exe),'adapter_results_sha256':bounded.sha(ADAPTER/'results.json'),'prior_gpu_steady_sha256':bounded.sha(GPU_STEADY/'results.json'),
        'prior_gpu_pulse_sha256':bounded.sha(GPU_PULSE/'results.json'),'wall_s':time.monotonic()-start,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues,'noncubic':noncube_metrics}),flush=True)
    return result['passed']


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
