#!/usr/bin/env python3
"""Predeclared independent Taylor-Green CPU/Vulkan/f64 verification."""
import argparse,json,math,subprocess,time
from pathlib import Path
import shutil
import numpy as np
import benchmark_direct_flow as common
import benchmark_voxel_adapter as voxel
import benchmark_centered_vulkan as f64runner
import benchmark_beltrami_flow as beltrami

PLAN=Path('docs/voxel-taylor-green-plan.md');VOXEL=Path('data/direct-flow-validation/voxel-adapter-v2')
F64=Path('data/direct-flow-validation/centered-tube-v1');H=.004;RHO=1060.;NU=.004/RHO;A=.004;T=.05;K=2*np.pi/H


def exact(n,t):
    c=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(c,c,c,indexing='ij');decay=np.exp(-2*NU*K*K*t)
    v=A*decay*np.stack([np.sin(x)*np.cos(y),-np.cos(x)*np.sin(y),np.zeros_like(x)],axis=-1)
    p=RHO*A*A/4*np.exp(-4*NU*K*K*t)*(np.cos(2*x)+np.cos(2*y));p-=p.mean()
    return v,p


def analytic_check():
    def f(x,y,t):
        decay=math.exp(-2*NU*K*K*t);u=A*math.sin(K*x)*math.cos(K*y)*decay;v=-A*math.cos(K*x)*math.sin(K*y)*decay
        p=RHO*A*A/4*(math.cos(2*K*x)+math.cos(2*K*y))*decay**2;return np.array([u,v,p])
    dx=H*1e-4;dt=T*1e-4;max_div=0.;max_momentum=0.
    for x,y in [(0.17*H,0.31*H),(0.43*H,0.11*H),(0.72*H,0.62*H)]:
        t=.017;v=f(x,y,t);px=f(x+dx,y,t);mx=f(x-dx,y,t);py=f(x,y+dx,t);my=f(x,y-dx,t)
        dxv=(px-mx)/(2*dx);dyv=(py-my)/(2*dx);lap=(px+mx+py+my-4*v)/dx**2;ut=(f(x,y,t+dt)-f(x,y,t-dt))/(2*dt)
        div=abs(dxv[0]+dyv[1])/(A*K);momentum=np.array([ut[0]+v[0]*dxv[0]+v[1]*dyv[0]+dxv[2]/RHO-NU*lap[0],
          ut[1]+v[0]*dxv[1]+v[1]*dyv[1]+dyv[2]/RHO-NU*lap[1]])
        max_div=max(max_div,float(div));max_momentum=max(max_momentum,float(np.linalg.norm(momentum)/(A*A*K)))
    assert max_div<1e-5 and max_momentum<1e-4
    return {'finite_difference_points':3,'normalized_divergence_max':max_div,'normalized_momentum_residual_max':max_momentum,
      'spacing_m':dx,'time_spacing_s':dt,'pressure_sign':'positive coefficient for sin(x) cos(y) orientation'}


def main(out,voxel_binary,seed_binary):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic();script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[PLAN,script,Path('scripts/benchmark_direct_flow.py'),Path('scripts/benchmark_voxel_adapter.py'),Path('scripts/benchmark_centered_vulkan.py'),
      Path('scripts/benchmark_beltrami_flow.py'),Path('Cargo.toml'),Path('Cargo.lock'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    bins={}
    for k,source in [('voxel',voxel_binary),('seed',seed_binary),('f64',F64/'f64-executable')]:
        dst=out/(k+'-executable');shutil.copy2(source,dst);bins[k]=dst
    old=json.loads((VOXEL/'results.json').read_text());previous_f64=json.loads((F64/'contract.json').read_text())
    assert old['comparison_gates_passed'] and old['analytical_gates_passed'] and common.sha(F64/'f64-executable')==previous_f64['binary_sha256']['f64']
    for p,h in old['source_sha256'].items():assert common.sha(VOXEL/'sources'/p)==h
    for p,h in previous_f64['source_sha256'].items():assert common.sha(F64/'sources'/p)==h
    cases=[(8,23),(16,91),(32,363),(16,182),(16,364)]
    common.save(out/'contract.json',{'schema':'hemo-voxel-taylor-green-contract-v1','plan_sha256':common.sha(PLAN),'source_sha256':hashes,
      'binary_sha256':{k:common.sha(v) for k,v in bins.items()},'f64_source_contract_sha256':common.sha(F64/'contract.json'),
      'prior_voxel_results_sha256':common.sha(VOXEL/'results.json'),'cases':cases,'variants':['equilibrium','continuity'],
      'build_command':'cargo +1.99.0 build --release -p hemo-solver-3d --features gpu --example voxel_benchmark --example taylor_seed --locked --offline'})
    check=analytic_check();common.save(out/'analytical-check.json',check);print(json.dumps({'analytical_equations':check}),flush=True)
    card=common.card_counters();pre=[];seed=F64/'seed-rest-12/initial.f32';replay={}
    for backend in ['cpu','vulkan']:
        row=voxel.execute(out,bins['voxel'],'tube',seed,12,62,backend,card,start);pre.append(row)
        if row['status']!='completed' or not row['resource_passed']:raise RuntimeError('frozen tube replay failed')
        name=f'tube-12-62-{backend}';replay[backend]={file:common.sha(out/name/file)==common.sha(VOXEL/name/file) for file in ['shifted.f32','trial.f64','density.f64','velocity.f64','mask.u8']}
    passed=all(all(v.values()) for v in replay.values());common.save(out/'preflight.json',{'passed':passed,'tube_exact_replay':replay,'runs':pre})
    if not passed:raise RuntimeError('frozen tube replay mismatched')
    runs=[];metrics={};comparisons={};gates={};arrays={};seeds={}
    for variant in ['equilibrium','continuity']:
        folder=out/variant;folder.mkdir()
        for n,s in cases:
            target=folder/f'seed-{n}-{s}';cmd=[str(bins['seed']),str(n),str(s),variant,str(target)]
            process=subprocess.run(cmd,capture_output=True,timeout=120);(folder/f'seed-{n}-{s}.stdout').write_bytes(process.stdout);(folder/f'seed-{n}-{s}.stderr').write_bytes(process.stderr)
            if process.returncode:raise RuntimeError(f'seed failed: {variant} {n} {s}')
            initial=target/'initial.f32';report=json.loads((target/'report.json').read_text());seeds[f'{variant}-{n}-{s}']={'sha256':common.sha(initial),'report':report,'command':cmd}
            local={}
            for kind in ['f64','cpu','vulkan']:
                if time.monotonic()-start>1800 or common.disk_bytes(out)>1024**3:break
                if kind=='f64':row=f64runner.execute(folder,bins[kind],f'taylor-{n}-{s}-f64',initial,n,s,s,T,kind,card,start)
                else:row=voxel.execute(folder,bins['voxel'],'taylor',initial,n,s,kind,card,start)
                row['variant']=variant;runs.append(row);local[kind]=row
            key=f'{variant}-{n}-{s}'
            if len(local)!=3 or any(row['status']!='completed' or not row['resource_passed'] for row in local.values()):gates[key]=False;continue
            ref_v,ref_p=exact(n,T);vn=np.linalg.norm(ref_v);pn=np.linalg.norm(ref_p);values={};pressure={};valid=True
            for kind,row in local.items():
                path=folder/row['name'];r=row['report'];rho=np.fromfile(path/'density.f64',dtype='<f8').reshape(n,n,n);v=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
                pop=np.fromfile(path/'trial.f64',dtype='<f8');p=(H/n/(T/s))**2/3*(rho-rho.mean());diag=r['diagnostics'] if kind!='f64' else r
                finite=bool(np.isfinite(pop).all() and np.isfinite(v).all() and np.isfinite(rho).all() and np.all(rho>0));good=finite and diag['maximum_mach']<=.15 and diag['relative_mass_drift']<=.002;valid=valid and good
                name=f'{key}-{kind}';metrics[name]={'valid':good,'velocity_relative_l2':float(np.linalg.norm(v-ref_v)/vn),
                  'pressure_relative_l2':float(np.linalg.norm(p-ref_p)/pn),'normalized_discrete_divergence':beltrami.divergence(v),
                  'maximum_mach':diag['maximum_mach'],'relative_mass_drift':diag['relative_mass_drift']}
                values[kind]=v;pressure[kind]=p;arrays[(variant,n,s,kind)]={'v':v,'p':p,'vn':vn,'pn':pn}
            detail={'cpu_gpu_velocity':float(np.linalg.norm(values['cpu']-values['vulkan'])/vn),
              'cpu_gpu_velocity_max_m_s':float(np.max(np.abs(values['cpu']-values['vulkan']))),
              'cpu_gpu_pressure':float(np.linalg.norm(pressure['cpu']-pressure['vulkan'])/pn),
              'same_input':len({row['initial_sha256'] for row in local.values()})==1}
            for kind in ['cpu','vulkan']:
                detail[kind+'_velocity_vs_f64']=float(np.linalg.norm(values[kind]-values['f64'])/vn)
                detail[kind+'_pressure_vs_f64']=float(np.linalg.norm(pressure[kind]-pressure['f64'])/pn)
            comparisons[key]=detail;gates[key]=valid and detail['same_input'] and detail['cpu_gpu_velocity']<=.005 and detail['cpu_gpu_velocity_max_m_s']<=1e-4
    analytical={};refinement={};sensitivity={}
    for variant in ['equilibrium','continuity']:
        for kind in ['f64','cpu','vulkan']:
            names=[f'{variant}-{n}-{s}-{kind}' for n,s in [(8,23),(16,91),(32,363)]];label=f'{variant}-{kind}'
            if not all(x in metrics for x in names):analytical[label]=False;continue
            v=[metrics[x]['velocity_relative_l2'] for x in names];p=[metrics[x]['pressure_relative_l2'] for x in names]
            fine=v[-1]<=.05 and p[-1]<=.2 and metrics[names[-1]]['normalized_discrete_divergence']<=.05
            refine=v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25 and p[0]>p[1]>p[2]
            keys=[(variant,16,s,kind) for s in [91,182,364]]
            if not all(k in arrays for k in keys):analytical[label]=False;continue
            a=[arrays[k] for k in keys];dv=[float(np.linalg.norm(a[i]['v']-a[i+1]['v'])/a[i]['vn']) for i in [0,1]];dp=[float(np.linalg.norm(a[i]['p']-a[i+1]['p'])/a[i]['pn']) for i in [0,1]]
            tv=dv[1]<=.02 and dv[1]<=dv[0];refinement[label]={'velocity_errors':v,'pressure_errors':p,'fine':fine,'refinement':refine}
            sensitivity[label]={'velocity_differences':dv,'pressure_differences':dp,'velocity_gate':tv};analytical[label]=fine and refine and tv
    complete=len(runs)==30 and len(gates)==10 and len(analytical)==6;resources=time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3
    assert all(common.sha(p)==h for p,h in hashes.items())
    variants={v:complete and resources and all(gates[k] for k in gates if k.startswith(v+'-')) and all(analytical[v+'-'+b] for b in ['cpu','vulkan','f64']) for v in ['equilibrium','continuity']}
    result={'schema':'hemo-voxel-taylor-green-benchmark-v1','completed':complete,'variant_passed':variants,
      'contract_sha256':common.sha(out/'contract.json'),'preflight_sha256':common.sha(out/'preflight.json'),'analytical_check_sha256':common.sha(out/'analytical-check.json'),
      'source_sha256':hashes,'seeds':seeds,'runs':runs,'metrics':metrics,'comparisons':comparisons,'gates':gates,'analytical_gates':analytical,
      'refinement':refinement,'sensitivity':sensitivity,'wall_s':time.monotonic()-start,'original_beltrami_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}
    common.save(out/'results.json',result);print(json.dumps({'completed':complete,'variant_passed':variants,'refinement':refinement}),flush=True)
    return complete and all(variants.values())

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);p.add_argument('--voxel',required=True,type=Path);p.add_argument('--seed',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output,a.voxel,a.seed) else 2)
