#!/usr/bin/env python3
"""Predeclared centered f32 Vulkan, CPU and f64 periodic grid comparison."""
import argparse,json,os,signal,subprocess,time
from pathlib import Path
import shutil
import numpy as np
import benchmark_direct_flow as common
import benchmark_flow_f64_evolution as flow

PLAN=Path('docs/direct-flow-centered-vulkan-plan.md')
OLD=Path('data/direct-flow-validation/beltrami-v1')
HELD=Path('data/direct-flow-validation/continuity-holdout-v1')
H=.004;RHO=1060.


def execute(root,exe,key,initial,n,total,steps,duration,kind,card,start):
    target=root/key
    args=[str(exe),str(initial),str(n),str(total),str(steps),str(duration)]
    if kind=='f64':args.append('rounded')
    args.append(str(target));out=root/(key+'.stdout');err=root/(key+'.stderr')
    initial_vram=common.used_bytes(card) if kind=='vulkan' and card else None
    total_vram=int((card/'mem_info_vram_total').read_text()) if kind=='vulkan' and card else None
    if kind=='vulkan' and (initial_vram is None or total_vram is None or total_vram-initial_vram<common.GPU_HEADROOM):
        return {'name':key,'status':'not_started_vram_headroom','initial_vram_bytes':initial_vram,'total_vram_bytes':total_vram}
    start_run=time.monotonic();peak=initial_vram;samples=0;timeout=False
    with out.open('x') as o,err.open('x') as e:
        process=subprocess.Popen(args,stdout=o,stderr=e,start_new_session=True)
        while True:
            pid,status,usage=os.wait4(process.pid,os.WNOHANG)
            if pid:exit_code=os.waitstatus_to_exitcode(status);process.returncode=exit_code;break
            if kind=='vulkan':
                current=common.used_bytes(card)
                if current is not None:peak=max(peak,current);samples+=1
            if time.monotonic()-start_run>120 or time.monotonic()-start>1800:
                timeout=True
                try:os.killpg(process.pid,signal.SIGKILL)
                except ProcessLookupError:pass
            time.sleep(.01)
    report=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None
    outputs={p.name:common.sha(p) for p in sorted(target.iterdir()) if p.is_file()} if target.exists() else {}
    wall=time.monotonic()-start_run;gpu_ok=kind!='vulkan' or (report is not None and report['timing']['allocated_gpu_buffer_bytes']<=common.GPU_BUFFER_BUDGET and samples>0 and total_vram-peak>=common.GPU_HEADROOM)
    row={'name':key,'kind':kind,'command':args,'initial_sha256':common.sha(initial),'exit_code':exit_code,'timed_out':timeout,
      'wall_s':wall,'maximum_rss_kib':usage.ru_maxrss,'initial_vram_bytes':initial_vram,'peak_sampled_device_wide_vram_bytes':peak,
      'total_vram_bytes':total_vram,'vram_samples':samples,'stdout_sha256':common.sha(out),'stderr_sha256':common.sha(err),
      'output_sha256':outputs,'report':report,'status':'completed' if exit_code==0 and not timeout and report else 'failed',
      'resource_passed':not timeout and wall<=120 and usage.ru_maxrss<=common.CPU_RSS_BUDGET_KIB and gpu_ok}
    common.save(root/(key+'.run.json'),row);print(json.dumps({'name':key,'status':row['status'],'wall_s':wall}),flush=True);return row


def main(root,cpu,gpu,f64):
    root.mkdir(parents=True,exist_ok=False);start=time.monotonic();paths=[PLAN,Path('scripts/benchmark_direct_flow.py'),
      Path('scripts/benchmark_flow_f64_evolution.py'),Path(__file__).resolve().relative_to(Path.cwd().resolve()),
      Path('Cargo.toml'),Path('Cargo.lock'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        target=root/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    bins={}
    for kind,path in [('cpu',cpu),('vulkan',gpu),('f64',f64)]:
        dst=root/(kind+'-executable');shutil.copy2(path,dst);bins[kind]=dst
    original=json.loads((OLD/'results.json').read_text());held=json.loads((HELD/'results.json').read_text())
    for base,result in [(OLD,original),(HELD,held)]:
        assert common.sha(base/'contract.json')==result['contract_sha256']
        for p,h in result['source_sha256'].items():assert common.sha(base/'sources'/p)==h
    oldrows={r['name']:r for r in original['runs']};heldrows={r['name']:r for r in held['runs']}
    cases=[]
    for n,s in [(8,23),(16,91),(32,363),(16,182),(16,364)]:cases.append(('original','beltrami',n,s,.05,.005,OLD,oldrows))
    for case in ['holdout-control','holdout-continuity']:
        for n,s in [(12,41),(24,164),(48,653),(24,328),(24,656)]:cases.append(('holdout',case,n,s,.04,.006,HELD,heldrows))
    for camp,case,n,s,t,amp,base,rows in cases:
        c=f'{case}-{n}-{s}-cpu';g=f'{case}-{n}-{s}-vulkan'
        assert common.sha(base/c/'initial.f32')==rows[c]['output_sha256']['initial.f32']==rows[g]['output_sha256']['initial.f32']
    common.save(root/'contract.json',{'schema':'hemo-centered-vulkan-contract-v1','plan_sha256':common.sha(PLAN),'source_sha256':hashes,
      'binary_sha256':{k:common.sha(v) for k,v in bins.items()},'baseline_results_sha256':{'original':common.sha(OLD/'results.json'),'holdout':common.sha(HELD/'results.json')},
      'cases':[[a,b,c,d,e] for a,b,c,d,e,_,_,_ in cases],
      'one_step_absolute_population_limit':2e-7,'precision_pressure_limit':.01,'precision_velocity_limit':.005,
      'parity_pressure_limit':.005,'parity_velocity_limit':.005,'build_command':'cargo +1.99.0 build --release -p hemo-solver-3d --features gpu --examples --locked --offline'})
    card=common.card_counters();initial=OLD/'beltrami-16-91-cpu/initial.f32';pre=[]
    for kind in ['f64','cpu','vulkan']:
        pre.append(execute(root,bins[kind],'one-step-'+kind,initial,16,91,1,.05,kind,card,start))
        if pre[-1]['status']!='completed' or not pre[-1]['resource_passed']:raise RuntimeError('one-step process failed; campaign not started')
    precise=np.fromfile(root/'one-step-f64/trial.f64',dtype='<f8');errors={}
    for kind in ['cpu','vulkan']:
        p=np.fromfile(root/('one-step-'+kind)/'trial.f64',dtype='<f8');errors[kind]=float(np.max(np.abs(p-precise)))
    passed=all(x<=2e-7 for x in errors.values())
    common.save(root/'one-step-verification.json',{'passed':passed,'max_absolute_population_difference':errors,'runs':pre})
    if not passed:raise RuntimeError('one-step parity failed; campaign not started')
    runs=[];metrics={};gates={};comparisons={}
    for camp,case,n,s,t,amp,base,rows in cases:
        initial=base/f'{case}-{n}-{s}-cpu/initial.f32';prefix=f'{camp}-{case}-{n}-{s}'
        local={}
        for kind in ['f64','cpu','vulkan']:
            if time.monotonic()-start>1800 or common.disk_bytes(root)>1024**3:break
            row=execute(root,bins[kind],prefix+'-'+kind,initial,n,s,s,t,kind,card,start);runs.append(row);local[kind]=row
        if len(local)!=3 or any(row['status']!='completed' or not row['resource_passed'] for row in local.values()):gates[prefix]=False;continue
        vref,pref=flow.reference(n,amp,t);pn=np.linalg.norm(pref);vn=np.linalg.norm(vref);velocity={};pressure={};valid=True
        for kind,row in local.items():
            folder=root/row['name'];rho=np.fromfile(folder/'density.f64',dtype='<f8').reshape(n,n,n);v=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
            pop=np.fromfile(folder/'trial.f64',dtype='<f8');factor=(H/n/(t/s))**2/3
            pressure[kind]=factor*(rho-rho.mean());velocity[kind]=v;r=row['report']
            ok=bool(np.isfinite(rho).all() and np.isfinite(v).all() and np.isfinite(pop).all() and np.all(rho>0) and r['maximum_mach']<=.15 and r['relative_mass_drift']<=.002)
            valid=valid and ok
            metrics[row['name']]={'valid':ok,'pressure_relative_l2':float(np.linalg.norm(pressure[kind]-pref)/pn),
              'velocity_relative_l2':float(np.linalg.norm(v-vref)/vn),'maximum_mach':r['maximum_mach'],'relative_mass_drift':r['relative_mass_drift']}
        detail={}
        for kind in ['cpu','vulkan']:
            detail[kind+'_pressure_vs_f64']=float(np.linalg.norm(pressure[kind]-pressure['f64'])/pn)
            detail[kind+'_velocity_vs_f64']=float(np.linalg.norm(velocity[kind]-velocity['f64'])/vn)
        detail['cpu_gpu_pressure']=float(np.linalg.norm(pressure['cpu']-pressure['vulkan'])/pn)
        detail['cpu_gpu_velocity']=float(np.linalg.norm(velocity['cpu']-velocity['vulkan'])/vn)
        detail['cpu_gpu_velocity_max_m_s']=float(np.max(np.abs(velocity['cpu']-velocity['vulkan'])))
        detail['same_input']=len({local[k]['initial_sha256'] for k in local})==1
        comparisons[prefix]=detail
        gates[prefix]=valid and all(detail[k+'_pressure_vs_f64']<=.01 and detail[k+'_velocity_vs_f64']<=.005 for k in ['cpu','vulkan']) and detail['cpu_gpu_pressure']<=.005 and detail['cpu_gpu_velocity']<=.005 and detail['cpu_gpu_velocity_max_m_s']<=1e-4 and detail['same_input']
    refinement={}
    for camp,case,grids in [('original','beltrami',[(8,23),(16,91),(32,363)]),('holdout','holdout-control',[(12,41),(24,164),(48,653)]),('holdout','holdout-continuity',[(12,41),(24,164),(48,653)])]:
        for kind in ['f64','cpu','vulkan']:
            names=[f'{camp}-{case}-{n}-{s}-{kind}' for n,s in grids]
            if not all(name in metrics for name in names):continue
            v=[metrics[name]['velocity_relative_l2'] for name in names];p=[metrics[name]['pressure_relative_l2'] for name in names]
            refinement[f'{camp}-{case}-{kind}']={'velocity_errors':v,'pressure_errors':p,'pressure_monotone':p[0]>p[1]>p[2],
              'velocity_monotone_ratio':v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25,'fine_accuracy':v[-1]<=.05 and p[-1]<=.2}
    full=len(runs)==45 and len(gates)==15;resources=time.monotonic()-start<=1800 and common.disk_bytes(root)<=1024**3
    assert all(common.sha(p)==h for p,h in hashes.items())
    result={'schema':'hemo-centered-vulkan-benchmark-v1','completed':full,'precision_parity_passed':full and resources and all(gates.values()),
      'failed_gates':[k for k,v in gates.items() if not v],'contract_sha256':common.sha(root/'contract.json'),
      'one_step_sha256':common.sha(root/'one-step-verification.json'),'source_sha256':hashes,'runs':runs,'metrics':metrics,
      'comparisons':comparisons,'gates':gates,'refinement':refinement,'wall_s':time.monotonic()-start,
      'original_frozen_benchmark_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}
    common.save(root/'results.json',result);print(json.dumps({'completed':full,'precision_parity_passed':result['precision_parity_passed'],'failed_gates':result['failed_gates'],'refinement':refinement}),flush=True)
    return result['precision_parity_passed']

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);p.add_argument('--cpu',required=True,type=Path);p.add_argument('--gpu',required=True,type=Path);p.add_argument('--f64',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output,a.cpu,a.gpu,a.f64) else 2)
