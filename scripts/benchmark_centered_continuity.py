#!/usr/bin/env python3
"""Predeclared exploratory continuity initialization with centered CPU/Vulkan."""
import argparse,json,time
from pathlib import Path
import shutil
import numpy as np
import benchmark_direct_flow as common
import benchmark_beltrami_flow as analytical
import benchmark_centered_vulkan as base
import experiment_beltrami_initialization as initializer

PLAN=Path('docs/direct-flow-centered-continuity-original-plan.md')
ORIGINAL=Path('data/direct-flow-validation/beltrami-v1')
CENTERED=Path('data/direct-flow-validation/centered-vulkan-v1')
EXPLORATORY=Path('data/direct-flow-validation/initialization-experiment-v2')


def main(out):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    prior=json.loads((CENTERED/'results.json').read_text());contract=json.loads((CENTERED/'contract.json').read_text())
    assert prior['precision_parity_passed'] and common.sha(CENTERED/'contract.json')==prior['contract_sha256']
    assert common.sha(ORIGINAL/'results.json')==contract['baseline_results_sha256']['original']
    for p,h in prior['source_sha256'].items():assert common.sha(CENTERED/'sources'/p)==h
    paths=[PLAN,Path('docs/direct-flow-initialization-experiment-plan.md'),Path('scripts/experiment_beltrami_initialization.py'),
      Path('scripts/benchmark_direct_flow.py'),Path('scripts/benchmark_beltrami_flow.py'),Path('scripts/benchmark_centered_vulkan.py'),
      Path(__file__).resolve().relative_to(Path.cwd().resolve())]
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    bins={}
    for kind,digest in contract['binary_sha256'].items():
        src=CENTERED/(kind+'-executable');assert common.sha(src)==digest
        dst=out/(kind+'-executable');shutil.copy2(src,dst);bins[kind]=dst
    rows={r['name']:r for r in json.loads((ORIGINAL/'results.json').read_text())['runs']}
    inputs={};cases=[(8,23),(16,91),(32,363),(16,182),(16,364)]
    for n,s in cases:
        case=f'beltrami-{n}-{s}-cpu';source=ORIGINAL/case/'initial.f32'
        assert common.sha(source)==rows[case]['output_sha256']['initial.f32']
        original=np.fromfile(source,dtype='<f4').reshape(n,n,n,19)
        _,increment,delta_v,tau=initializer.build_increments(n,s)
        corrected=(original.astype('f8')+increment).astype('<f4');assert np.isfinite(corrected).all() and np.min(corrected)>0
        target=out/f'initial-{n}-{s}.f32';corrected.tofile(target);match=None
        if (n,s) in [(8,23),(16,91),(32,363)]:
            match=common.sha(target)==common.sha(EXPLORATORY/f'continuity-{n}/initial.f32');assert match
        inputs[f'{n}-{s}']={'path':str(target),'sha256':common.sha(target),'unmodified_sha256':common.sha(source),
          'matches_prior_nominal_experiment':match,'maximum_delta_velocity_m_s':delta_v,'relaxation_time':tau}
    common.save(out/'contract.json',{'schema':'hemo-centered-continuity-original-contract-v1','plan_sha256':common.sha(PLAN),
      'source_sha256':hashes,'baseline_results_sha256':common.sha(ORIGINAL/'results.json'),
      'centered_contract_sha256':common.sha(CENTERED/'contract.json'),'centered_results_sha256':common.sha(CENTERED/'results.json'),
      'binary_sha256':contract['binary_sha256'],'inputs':inputs,'cases':cases})
    card=common.card_counters();runs=[];metrics={};comparisons={};gates={};arrays={}
    for n,s in cases:
        name=f'{n}-{s}';initial=Path(inputs[name]['path']);local={}
        for kind in ['f64','cpu','vulkan']:
            if time.monotonic()-start>1800 or common.disk_bytes(out)>1024**3:break
            row=base.execute(out,bins[kind],name+'-'+kind,initial,n,s,s,.05,kind,card,start);runs.append(row);local[kind]=row
        if len(local)!=3 or any(row['status']!='completed' or not row['resource_passed'] for row in local.values()):gates[name]=False;continue
        ref_v,ref_p=analytical.exact(n,.05);pn=np.linalg.norm(ref_p);vn=np.linalg.norm(ref_v);pressure={};velocity={};valid=True
        for kind,row in local.items():
            folder=out/row['name'];rho=np.fromfile(folder/'density.f64',dtype='<f8').reshape(n,n,n);v=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
            pop=np.fromfile(folder/'trial.f64',dtype='<f8');pressure[kind]=((.004/n)/(.05/s))**2/3*(rho-rho.mean());velocity[kind]=v;r=row['report']
            good=bool(np.isfinite(rho).all() and np.isfinite(v).all() and np.isfinite(pop).all() and np.all(rho>0) and r['maximum_mach']<=.15 and r['relative_mass_drift']<=.002);valid=valid and good
            metrics[row['name']]={'valid':good,'pressure_relative_l2':float(np.linalg.norm(pressure[kind]-ref_p)/pn),
              'velocity_relative_l2':float(np.linalg.norm(v-ref_v)/vn),'normalized_discrete_divergence':analytical.divergence(v),
              'maximum_mach':r['maximum_mach'],'relative_mass_drift':r['relative_mass_drift']}
            arrays[(n,s,kind)]={'p':pressure[kind],'v':v,'pn':pn,'vn':vn}
        detail={}
        for kind in ['cpu','vulkan']:
            detail[kind+'_pressure_vs_f64']=float(np.linalg.norm(pressure[kind]-pressure['f64'])/pn)
            detail[kind+'_velocity_vs_f64']=float(np.linalg.norm(velocity[kind]-velocity['f64'])/vn)
        detail['cpu_gpu_pressure']=float(np.linalg.norm(pressure['cpu']-pressure['vulkan'])/pn)
        detail['cpu_gpu_velocity']=float(np.linalg.norm(velocity['cpu']-velocity['vulkan'])/vn)
        detail['cpu_gpu_velocity_max_m_s']=float(np.max(np.abs(velocity['cpu']-velocity['vulkan'])))
        detail['same_input']=len({row['initial_sha256'] for row in local.values()})==1
        comparisons[name]=detail;gates[name]=valid and all(detail[k+'_pressure_vs_f64']<=.01 and detail[k+'_velocity_vs_f64']<=.005 for k in ['cpu','vulkan']) and detail['cpu_gpu_pressure']<=.005 and detail['cpu_gpu_velocity']<=.005 and detail['cpu_gpu_velocity_max_m_s']<=1e-4 and detail['same_input']
    refinement={};time_sensitivity={};analytic_gates={}
    for kind in ['f64','cpu','vulkan']:
        names=[f'{n}-{s}-{kind}' for n,s in [(8,23),(16,91),(32,363)]]
        if not all(k in metrics for k in names):analytic_gates[kind]=False;continue
        v=[metrics[k]['velocity_relative_l2'] for k in names];p=[metrics[k]['pressure_relative_l2'] for k in names]
        refine=v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25 and p[0]>p[1]>p[2]
        fine=v[-1]<=.05 and p[-1]<=.20 and metrics[names[-1]]['normalized_discrete_divergence']<=.05
        key=[(16,s,kind) for s in [91,182,364]]
        if not all(k in arrays for k in key):analytic_gates[kind]=False;continue
        a=[arrays[k] for k in key];vd=[float(np.linalg.norm(a[i]['v']-a[i+1]['v'])/a[i]['vn']) for i in [0,1]]
        pd=[float(np.linalg.norm(a[i]['p']-a[i+1]['p'])/a[i]['pn']) for i in [0,1]]
        tv=vd[1]<=.02 and vd[1]<=vd[0]
        refinement[kind]={'velocity_errors':v,'pressure_errors':p,'refinement':refine,'fine':fine}
        time_sensitivity[kind]={'velocity_differences':vd,'pressure_differences':pd,'velocity_gate':tv}
        analytic_gates[kind]=refine and fine and tv
    complete=len(runs)==15 and len(gates)==5 and len(analytic_gates)==3
    resources=time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3
    assert all(common.sha(p)==h for p,h in hashes.items())
    result={'schema':'hemo-centered-continuity-original-v1','completed':complete,
      'comparison_gates_passed':complete and resources and all(gates.values()),'analytical_gates_passed':complete and all(analytic_gates.values()),
      'failed_comparison_gates':[k for k,v in gates.items() if not v],'analytical_gates':analytic_gates,
      'contract_sha256':common.sha(out/'contract.json'),'source_sha256':hashes,'runs':runs,'metrics':metrics,'comparisons':comparisons,'gates':gates,
      'refinement':refinement,'time_sensitivity':time_sensitivity,'wall_s':time.monotonic()-start,
      'original_frozen_benchmark_failed':True,'initial_conditions_altered':True,'independent_acceptance':False,'clinical_acceptance':False}
    common.save(out/'results.json',result);print(json.dumps({'completed':complete,'comparison_passed':result['comparison_gates_passed'],
      'analytical_passed':result['analytical_gates_passed'],'refinement':refinement,'time':time_sensitivity}),flush=True)
    return result['comparison_gates_passed'] and result['analytical_gates_passed']

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
