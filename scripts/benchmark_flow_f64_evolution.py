#!/usr/bin/env python3
"""Bounded f64 evolution of frozen periodic Beltrami initial states."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import signal
import subprocess
import time
import numpy as np
import benchmark_direct_flow as common

PLAN=Path('docs/direct-flow-f64-evolution-plan.md')
ORIGINAL=Path('data/direct-flow-validation/beltrami-v1')
HOLDOUT=Path('data/direct-flow-validation/continuity-holdout-v1')
H=.004;RHO=1060.;NU=.004/1060.
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],
 [0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])


def reference(n,amp,t):
    phase=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(phase,phase,phase,indexing='ij')
    v=amp*np.exp(-NU*(2*np.pi/H)**2*t)*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)
    speed2=np.sum(v*v,axis=-1);return v,-RHO/2*(speed2-speed2.mean())


def independent_one_step(pop,n,omega,mode):
    old=pop.astype('f8').reshape(n,n,n,19);stream=np.empty_like(old)
    for q,(cx,cy,cz) in enumerate(C):stream[...,q]=np.roll(old[...,q],(cz,cy,cx),axis=(0,1,2))
    rho=stream.sum(axis=-1);mom=np.einsum('...q,qa->...a',stream,C);v=mom/rho[...,None]
    dot=np.einsum('...a,qa->...q',v,C);speed2=np.sum(v*v,axis=-1)
    w=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4' if mode=='rounded' else 'f8').astype('f8')
    equilibrium=w*rho[...,None]*(1+3*dot+4.5*dot**2-1.5*speed2[...,None])
    return stream-omega*(stream-equilibrium)


def run_one(out,exe,name,initial,n,total,steps,duration,mode,start):
    target=out/name;cmd=[str(exe),str(initial),str(n),str(total),str(steps),str(duration),mode,str(target)]
    stdout=out/(name+'.stdout');stderr=out/(name+'.stderr');begin=time.monotonic();timedout=False
    with stdout.open('x') as o,stderr.open('x') as e:
        proc=subprocess.Popen(cmd,stdout=o,stderr=e,start_new_session=True)
        while True:
            pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
            if pid:code=os.waitstatus_to_exitcode(status);proc.returncode=code;break
            if time.monotonic()-begin>120 or time.monotonic()-start>1800:
                timedout=True
                try:os.killpg(proc.pid,signal.SIGKILL)
                except ProcessLookupError:pass
            time.sleep(.01)
    report=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None
    files={p.name:common.sha(p) for p in sorted(target.iterdir()) if p.is_file()} if target.exists() else {}
    row={'name':name,'command':cmd,'initial_sha256':common.sha(initial),'exit_code':code,'timed_out':timedout,
      'wall_seconds':time.monotonic()-begin,'maximum_rss_kib':usage.ru_maxrss,'stdout_sha256':common.sha(stdout),'stderr_sha256':common.sha(stderr),
      'output_sha256':files,'report':report,'passed_runtime':code==0 and not timedout and usage.ru_maxrss<=2*1024*1024 and report is not None}
    common.save(out/(name+'.run.json'),row);print(json.dumps({'name':name,'exit':code,'wall_s':row['wall_seconds']}),flush=True)
    return row


def main(out,binary):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    sources=[PLAN,script,Path('scripts/benchmark_direct_flow.py'),Path('Cargo.toml'),Path('Cargo.lock'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    sources += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    source_hashes={str(p):common.sha(p) for p in sorted(sources)}
    for p in sources:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    exe=out/'precision_reference';shutil.copy2(binary,exe)
    old=json.loads((ORIGINAL/'results.json').read_text());held=json.loads((HOLDOUT/'results.json').read_text())
    for root,result in [(ORIGINAL,old),(HOLDOUT,held)]:
        assert common.sha(root/'contract.json')==result['contract_sha256']
        for p,digest in result['source_sha256'].items():assert common.sha(root/'sources'/p)==digest
    rows_old={r['name']:r for r in old['runs']};rows_held={r['name']:r for r in held['runs']}
    cases=[]
    for total in (91,182,364):cases.append(('original','beltrami',16,total,.05,.005,ORIGINAL,rows_old))
    for case in ('holdout-control','holdout-continuity'):
        for total in (164,328,656):cases.append(('holdout',case,24,total,.04,.006,HOLDOUT,rows_held))
    commands=[]
    for campaign,case,n,total,t,amp,root,rows in cases:
        name=f'{case}-{n}-{total}-cpu';assert common.sha(root/name/'initial.f32')==rows[name]['output_sha256']['initial.f32']
        for mode in ('rounded','exact'):commands.append([campaign,case,n,total,t,amp,mode])
    common.save(out/'contract.json',{'schema':'hemo-f64-evolution-contract-v1','plan_sha256':common.sha(PLAN),
      'source_sha256':source_hashes,'binary_sha256':common.sha(exe),'source_results':{'original':common.sha(ORIGINAL/'results.json'),
      'holdout':common.sha(HOLDOUT/'results.json')},'commands':commands,'one_step_absolute_tolerance':2e-14,
      'build_command':'cargo +1.99.0 build --release -p hemo-solver-3d --example precision_reference --locked --offline'})
    initial=ORIGINAL/'beltrami-16-91-cpu/initial.f32';preflight=[]
    for mode in ('rounded','exact'):
        row=run_one(out,exe,'one-step-'+mode,initial,16,91,1,.05,mode,start);preflight.append(row)
        if not row['passed_runtime']:raise RuntimeError('one-step executable failed; no campaign started')
        actual=np.fromfile(out/row['name']/'trial.f64',dtype='<f8').reshape(16,16,16,19)
        expected=independent_one_step(np.fromfile(initial,dtype='<f4'),16,row['report']['omega_f32_widened'],mode)
        err=float(np.max(np.abs(actual-expected)));row['independent_max_abs_error']=err
        if not np.isfinite(err) or err>2e-14:raise RuntimeError('one-step independent reference mismatch; campaign not started')
    common.save(out/'one-step-verification.json',{'passed':True,'runs':preflight,'tolerance':2e-14})
    runs=[];metrics={};pressure={}
    for campaign,case,n,total,t,amp,root,prior in cases:
        name=f'{case}-{n}-{total}-cpu'; initial=root/name/'initial.f32'
        for mode in ('rounded','exact'):
            if time.monotonic()-start>1800 or common.disk_bytes(out)>1024**3:break
            key=f'{campaign}-{case}-{n}-{total}-{mode}'
            row=run_one(out,exe,key,initial,n,total,total,t,mode,start);runs.append(row)
            if not row['passed_runtime']:continue
            f=out/key;rho=np.fromfile(f/'density.f64',dtype='<f8').reshape(n,n,n)
            v=np.fromfile(f/'velocity.f64',dtype='<f8').reshape(n,n,n,3);ref_v,ref_p=reference(n,amp,t)
            p=(H/n/(t/total))**2/3*(rho-rho.mean());pressure[(campaign,case,total,mode)]=p
            oldrho=np.fromfile(root/name/'density.f64',dtype='<f8').reshape(n,n,n)
            oldp=(H/n/(t/total))**2/3*(oldrho-oldrho.mean());oldv=np.fromfile(root/name/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
            metrics[key]={'pressure_relative_l2':float(np.linalg.norm(p-ref_p)/np.linalg.norm(ref_p)),
              'velocity_relative_l2':float(np.linalg.norm(v-ref_v)/np.linalg.norm(ref_v)),
              'pressure_difference_to_f32_relative_reference':float(np.linalg.norm(p-oldp)/np.linalg.norm(ref_p)),
              'velocity_difference_to_f32_relative_reference':float(np.linalg.norm(v-oldv)/np.linalg.norm(ref_v)),
              'relative_mass_drift':row['report']['relative_mass_drift'],'maximum_mach':row['report']['maximum_mach']}
    comparisons={}
    for campaign,case,n,base,t,amp in [('original','beltrami',16,91,.05,.005),('holdout','holdout-control',24,164,.04,.006),('holdout','holdout-continuity',24,164,.04,.006)]:
        _,p=reference(n,amp,t);norm=np.linalg.norm(p)
        for mode in ('rounded','exact'):
            keys=[(campaign,case,base*k,mode) for k in (1,2,4)]
            if all(k in pressure for k in keys):
                arrays=[pressure[k] for k in keys];comparisons[f'{campaign}_{case}_{mode}_pressure_time']=[float(np.linalg.norm(arrays[i]-arrays[i+1])/norm) for i in (0,1)]
    completed=len(runs)==18 and all(r['passed_runtime'] for r in runs) and time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3
    assert all(common.sha(p)==h for p,h in source_hashes.items())
    result={'schema':'hemo-f64-evolution-diagnostic-v1','completed':completed,'one_step_verification_sha256':common.sha(out/'one-step-verification.json'),
      'contract_sha256':common.sha(out/'contract.json'),'source_sha256':source_hashes,'binary_sha256':common.sha(exe),
      'runs':runs,'metrics':metrics,'comparisons':comparisons,'elapsed_s':time.monotonic()-start,
      'original_benchmark_passed':False,'general_3d_acceptance':False,'clinical_acceptance':False}
    common.save(out/'results.json',result);print(json.dumps({'completed':completed,'comparisons':comparisons}),flush=True)
    return completed

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);p.add_argument('--binary',required=True,type=Path);args=p.parse_args()
    raise SystemExit(0 if main(args.output,args.binary) else 2)
