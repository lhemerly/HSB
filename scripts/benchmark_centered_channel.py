#!/usr/bin/env python3
"""Predeclared centered f32 forced channel CPU/Vulkan/f64 comparison."""
import argparse,json,time
from pathlib import Path
import shutil
import numpy as np
import benchmark_direct_flow as common
import benchmark_centered_vulkan as runner

PLAN=Path('docs/direct-flow-centered-forced-channel-plan.md');OLD=Path('data/direct-flow-validation/campaign-v2')
PERIODIC=Path('data/direct-flow-validation/centered-vulkan-v1');BELTRAMI=Path('data/direct-flow-validation/beltrami-v1')
H=.004


def main(out,cpu,gpu,f64):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic();script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[PLAN,Path('docs/direct-flow-benchmark-plan.md'),Path('docs/direct-flow-benchmark-measurement-addendum.md'),
      Path('scripts/benchmark_direct_flow.py'),Path('scripts/benchmark_centered_vulkan.py'),script,Path('Cargo.toml'),Path('Cargo.lock'),
      Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    bins={}
    for k,p in [('cpu',cpu),('vulkan',gpu),('f64',f64)]:
        target=out/(k+'-executable');shutil.copy2(p,target);bins[k]=target
    old=json.loads((OLD/'results.json').read_text());periodic=json.loads((PERIODIC/'results.json').read_text())
    assert old['passed_all_declared_gates'] and periodic['precision_parity_passed']
    for base,result in [(OLD,old),(PERIODIC,periodic)]:
        assert common.sha(base/'contract.json')==result['contract_sha256']
        for p,h in result['source_sha256'].items():assert common.sha(base/'sources'/p)==h
    oldrows={r['name']:r for r in old['runs']};periodrows={r['name']:r for r in periodic['runs']}
    cases=[(8,91),(16,363),(32,1450),(16,726),(16,1452)]
    for n,s in cases:
        name=f'channel-{n}-{s}-cpu';peer=f'channel-{n}-{s}-vulkan'
        assert common.sha(OLD/name/'initial.f32')==oldrows[name]['output_sha256']['initial.f32']==oldrows[peer]['output_sha256']['initial.f32']
    non=OLD/'nonuniform-8-1-cpu/initial.f32';assert common.sha(non)==oldrows['nonuniform-8-1-cpu']['output_sha256']['initial.f32']
    period=BELTRAMI/'beltrami-16-91-cpu/initial.f32'
    assert common.sha(period)==periodrows['original-beltrami-16-91-cpu']['initial_sha256']
    common.save(out/'contract.json',{'schema':'hemo-centered-channel-contract-v1','plan_sha256':common.sha(PLAN),
      'source_sha256':hashes,'binary_sha256':{k:common.sha(v) for k,v in bins.items()},
      'baseline_channel_sha256':common.sha(OLD/'results.json'),'baseline_periodic_sha256':common.sha(PERIODIC/'results.json'),
      'cases':cases,'one_step_f64_abs_tolerance':2e-14,'one_step_centered_abs_tolerance':2e-7,
      'velocity_relative_tolerance':.005,'velocity_max_abs_m_s':1e-4,
      'build_command':'cargo +1.99.0 build --release -p hemo-solver-3d --features gpu --examples --locked --offline'})
    card=common.card_counters();preflight=[];one={};replay={}
    for kind in ['f64','cpu','vulkan']:
        row=runner.execute(out,bins[kind],'one-step-'+kind,non,8,91,1,.2,kind,card,start);preflight.append(row)
        if row['status']!='completed' or not row['resource_passed']:raise RuntimeError('one-step runner failed')
    expected=common.independent_one_step(np.fromfile(non,dtype='<f4'),8,oldrows['nonuniform-8-1-cpu']['report']).reshape(-1)
    for k in ['f64','cpu','vulkan']:
        actual=np.fromfile(out/('one-step-'+k)/'trial.f64',dtype='<f8');one[k]=float(np.max(np.abs(actual-expected)))
    for kind in ['f64','cpu','vulkan']:
        row=runner.execute(out,bins[kind],'periodic-'+kind,period,16,91,91,.05,kind,card,start);preflight.append(row)
        if row['status']!='completed' or not row['resource_passed']:raise RuntimeError('periodic runner failed')
        oldname='original-beltrami-16-91-'+kind
        files=['trial.f64','velocity.f64','density.f64']+([] if kind=='f64' else ['shifted.f32'])
        replay[kind]={f:common.sha(out/('periodic-'+kind)/f)==periodrows[oldname]['output_sha256'][f] for f in files}
    prepassed=one['f64']<=2e-14 and one['cpu']<=2e-7 and one['vulkan']<=2e-7 and all(all(v.values()) for v in replay.values())
    common.save(out/'preflight.json',{'passed':prepassed,'one_step_max_abs':one,'periodic_exact_replay':replay,'runs':preflight})
    if not prepassed:raise RuntimeError('predeclared preflight failed; campaign not started')
    runs=[];metrics={};comparisons={};gates={};fields={}
    for n,s in cases:
        initial=OLD/f'channel-{n}-{s}-cpu/initial.f32';local={}
        for kind in ['f64','cpu','vulkan']:
            if time.monotonic()-start>1800 or common.disk_bytes(out)>1024**3:break
            row=runner.execute(out,bins[kind],f'channel-{n}-{s}-{kind}',initial,n,s,s,.2,kind,card,start);runs.append(row);local[kind]=row
        if len(local)!=3 or any(r['status']!='completed' or not r['resource_passed'] for r in local.values()):gates[f'{n}-{s}']=False;continue
        ref_v,ref_q=common.analytical('channel',n,.2);vn=np.linalg.norm(ref_v);values={};valid=True
        for kind,row in local.items():
            path=out/row['name'];rho=np.fromfile(path/'density.f64',dtype='<f8').reshape(n,n,n);v=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
            f=np.fromfile(path/'trial.f64',dtype='<f8');r=row['report'];q=float(np.mean(v[...,0])*H**2)
            good=bool(np.isfinite(rho).all() and np.isfinite(v).all() and np.isfinite(f).all() and np.all(rho>0) and r['maximum_mach']<=.15 and r['relative_mass_drift']<=.002);valid=valid and good
            inlet=-float(np.mean(v[:,:,0,0])*H**2);outlet=float(np.mean(v[:,:,-1,0])*H**2)
            metrics[row['name']]={'valid':good,'velocity_relative_l2':float(np.linalg.norm(v-ref_v)/vn),'flow_relative_error':abs(q-ref_q)/abs(ref_q),
              'transverse_relative_l2':float(np.linalg.norm(v[...,1:])/np.linalg.norm(v[...,0])),
              'flow_m3_s':q,'outward_inlet_m3_s':inlet,'outward_outlet_m3_s':outlet,'outward_net_m3_s':inlet+outlet,
              'maximum_mach':r['maximum_mach'],'relative_mass_drift':r['relative_mass_drift']}
            values[kind]=v;fields[(n,s,kind)]=v
        detail={}
        for k in ['cpu','vulkan']:
            detail[k+'_velocity_vs_f64']=float(np.linalg.norm(values[k]-values['f64'])/vn)
            detail[k+'_velocity_max_vs_f64_m_s']=float(np.max(np.abs(values[k]-values['f64'])))
        detail['cpu_gpu_velocity']=float(np.linalg.norm(values['cpu']-values['vulkan'])/vn)
        detail['cpu_gpu_velocity_max_m_s']=float(np.max(np.abs(values['cpu']-values['vulkan'])))
        detail['same_input']=len({r['initial_sha256'] for r in local.values()})==1
        comparisons[f'{n}-{s}']=detail
        gates[f'{n}-{s}']=valid and all(detail[k+'_velocity_vs_f64']<=.005 and detail[k+'_velocity_max_vs_f64_m_s']<=1e-4 for k in ['cpu','vulkan']) and detail['cpu_gpu_velocity']<=.005 and detail['cpu_gpu_velocity_max_m_s']<=1e-4 and detail['same_input']
    analytic={};refinement={};time_sensitivity={}
    for kind in ['f64','cpu','vulkan']:
        names=[f'channel-{n}-{s}-{kind}' for n,s in [(8,91),(16,363),(32,1450)]]
        if not all(n in metrics for n in names):analytic[kind]=False;continue
        v=[metrics[n]['velocity_relative_l2'] for n in names];q=[metrics[n]['flow_relative_error'] for n in names]
        transverse=all(metrics[n]['transverse_relative_l2']<=.01 for n in names)
        refine=v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25 and q[0]>q[1]>q[2]
        fine=v[-1]<=.05 and q[-1]<=.05
        keys=[(16,s,kind) for s in [363,726,1452]]
        if not all(k in fields for k in keys):analytic[kind]=False;continue
        vref,_=common.analytical('channel',16,.2);norm=np.linalg.norm(vref);a=[fields[k] for k in keys]
        difference=[float(np.linalg.norm(a[i]-a[i+1])/norm) for i in [0,1]]
        tv=difference[1]<=.02 and difference[1]<=difference[0]
        refinement[kind]={'velocity_errors':v,'flow_errors':q,'fine':fine,'refinement':refine,'transverse':transverse}
        time_sensitivity[kind]={'velocity_differences':difference,'gate':tv};analytic[kind]=fine and refine and transverse and tv
    complete=len(runs)==15 and len(gates)==5 and len(analytic)==3;resources=time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3
    assert all(common.sha(p)==h for p,h in hashes.items())
    result={'schema':'hemo-centered-channel-benchmark-v1','completed':complete,'comparison_gates_passed':complete and resources and all(gates.values()),
      'analytical_gates_passed':complete and all(analytic.values()),'failed_comparison_gates':[k for k,v in gates.items() if not v],
      'contract_sha256':common.sha(out/'contract.json'),'preflight_sha256':common.sha(out/'preflight.json'),'source_sha256':hashes,
      'runs':runs,'metrics':metrics,'comparisons':comparisons,'gates':gates,'analytic_gates':analytic,
      'refinement':refinement,'time_sensitivity':time_sensitivity,'wall_s':time.monotonic()-start,
      'original_frozen_beltrami_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}
    common.save(out/'results.json',result);print(json.dumps({'completed':complete,'comparison':result['comparison_gates_passed'],'analytic':result['analytical_gates_passed'],'refinement':refinement,'time':time_sensitivity}),flush=True)
    return result['comparison_gates_passed'] and result['analytical_gates_passed']

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);p.add_argument('--cpu',required=True,type=Path);p.add_argument('--gpu',required=True,type=Path);p.add_argument('--f64',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output,a.cpu,a.gpu,a.f64) else 2)
