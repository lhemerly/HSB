#!/usr/bin/env python3
"""Frozen circular-tube analytical benchmark on CPU, Vulkan and f64 CPU."""
import argparse,ctypes,json,math,platform,subprocess,time
from pathlib import Path
import shutil
import numpy as np
import benchmark_direct_flow as common
import benchmark_centered_vulkan as runner

PLAN=Path('docs/direct-flow-circular-tube-plan.md');PRIOR=Path('data/direct-flow-validation/centered-channel-v2')
H=.004;R=.001;NU=.004/1060.;RHO=1060.;A=100/1060.;T=.06
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
OP=[0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')
lib=ctypes.CDLL('libm.so.6');lib.j0.argtypes=[ctypes.c_double];lib.j0.restype=ctypes.c_double;lib.j1.argtypes=[ctypes.c_double];lib.j1.restype=ctypes.c_double


def roots():
    result=[]
    for lo,hi in [(2.,3.),(5.,6.),(8.,9.),(11.,12.),(14.,16.)]:
        fa=lib.j0(lo);assert fa*lib.j0(hi)<0
        for _ in range(60):
            mid=(lo+hi)/2;fm=lib.j0(mid)
            if fa*fm>0:lo=mid;fa=fm
            else:hi=mid
        result.append((lo+hi)/2)
    return result


def profile(r,t,zeros):
    return A*R**2/NU*((1-(r/R)**2)/4-sum(2*lib.j0(j*r/R)*math.exp(-NU*j*j*t/R**2)/(j**3*lib.j1(j)) for j in zeros))


def flow(t,zeros):
    return math.pi*R**2*A*R**2/NU*(1/8-sum(4*math.exp(-NU*j*j*t/R**2)/j**4 for j in zeros))


def reference_check(zeros):
    assert max(abs(lib.j0(j)) for j in zeros)<1e-14
    tails=[abs(profile(R*f,T,zeros)-profile(R*f,T,zeros[:4])) for f in (0.,.25,.5,.75,1.)]
    tail=max(tails);boundary=abs(profile(R,T,zeros));assert tail<1e-12 and boundary<1e-12
    max_residual=0.;dr=R*1e-3;dt=T*1e-4
    for f in (.1,.25,.5,.75,.9):
        r=f*R;u=profile(r,T,zeros);ur=(profile(r+dr,T,zeros)-profile(r-dr,T,zeros))/(2*dr)
        urr=(profile(r+dr,T,zeros)-2*u+profile(r-dr,T,zeros))/dr**2
        ut=(profile(r,T+dt,zeros)-profile(r,T-dt,zeros))/(2*dt)
        residual=abs(ut-NU*(urr+ur/r)-A)/A;max_residual=max(max_residual,residual)
    assert max_residual<1e-5
    n=8000;dr=R/n;integral=sum(2*math.pi*((i+.5)*dr)*profile((i+.5)*dr,T,zeros)*dr for i in range(n))
    q=flow(T,zeros);area_error=abs(integral-q)/abs(q);assert area_error<1e-6
    return {'zeros':zeros,'max_abs_j0_at_roots':max(abs(lib.j0(j)) for j in zeros),'fifth_mode_max_m_s':tail,
      'boundary_speed_m_s':boundary,'max_dimensionless_pde_residual':max_residual,'flow_integral_relative_error':area_error,
      'reference_flow_m3_s':q,'libc':platform.libc_ver()}


def mask2(n):
    a=2*np.arange(n)+1-n;z,y=np.meshgrid(a,a,indexing='ij');return y*y+z*z<(n//2)**2


def independent_step(initial,n,omega,acceleration):
    old=initial.astype('f8').reshape(n,n,n,19);fluid2=mask2(n);fluid=np.broadcast_to(fluid2[:,:,None],(n,n,n))
    stream=np.empty_like(old);reflections=0;max_bounce_effect=0.
    for q,(cx,cy,cz) in enumerate(C):
        source=np.roll(old[...,q],(int(cz),int(cy),int(cx)),axis=(0,1,2))
        source_fluid=np.roll(fluid,(int(cz),int(cy),int(cx)),axis=(0,1,2));blocked=fluid & ~source_fluid
        reflections+=int(blocked.sum());max_bounce_effect=max(max_bounce_effect,float(np.max(np.abs(source[blocked]-old[...,OP[q]][blocked]))) if blocked.any() else 0.)
        stream[...,q]=np.where(blocked,old[...,OP[q]],source)
    rho=stream.sum(axis=-1);momentum=np.einsum('...q,qa->...a',stream,C);u=momentum/rho[...,None];u[...,0]+=.5*acceleration
    dot=np.einsum('...a,qa->...q',u,C);speed=np.sum(u*u,axis=-1)
    eq=W*rho[...,None]*(1+3*dot+4.5*dot**2-1.5*speed[...,None])
    force=W*(1-.5*omega)*rho[...,None]*acceleration*(3*(C[:,0]-u[...,0,None])+9*dot*C[:,0])
    return np.where(fluid[...,None],stream-omega*(stream-eq)+force,old),reflections,max_bounce_effect


def main(out,cpu,gpu,f64,seed):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic();script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[PLAN,Path('docs/direct-flow-centered-forced-channel-plan.md'),Path('scripts/benchmark_direct_flow.py'),
      Path('scripts/benchmark_centered_vulkan.py'),script,Path('Cargo.toml'),Path('Cargo.lock'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    bins={}
    for k,p in [('cpu',cpu),('vulkan',gpu),('f64',f64),('seed',seed)]:
        target=out/(k+'-executable');shutil.copy2(p,target);bins[k]=target
    old=json.loads((PRIOR/'results.json').read_text());assert old['analytical_gates_passed'] and old['comparison_gates_passed']
    assert common.sha(PRIOR/'contract.json')==old['contract_sha256']
    for p,h in old['source_sha256'].items():assert common.sha(PRIOR/'sources'/p)==h
    common.save(out/'contract.json',{'schema':'hemo-centered-tube-contract-v1','plan_sha256':common.sha(PLAN),'source_sha256':hashes,
      'binary_sha256':{k:common.sha(v) for k,v in bins.items()},'planar_results_sha256':common.sha(PRIOR/'results.json'),
      'cases':[(12,62),(24,245),(48,979)],'velocity_relative_error_limit':.10,'flow_relative_error_limit':.10,
      'one_step_f64_abs_tolerance':2e-14,'one_step_centered_abs_tolerance':2e-7,'build_command':'cargo +1.99.0 build --release -p hemo-solver-3d --features gpu --examples --locked --offline'})
    check=reference_check(roots());common.save(out/'analytical-check.json',check);print(json.dumps({'analytical_reference':check}),flush=True)
    for n,s,kind in [(12,62,'nonuniform'),(12,62,'rest'),(24,245,'rest'),(48,979,'rest')]:
        name=f'seed-{kind}-{n}';target=out/name;cmd=[str(bins['seed']),str(n),str(s),kind,str(target)]
        p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=120);(out/(name+'.stdout')).write_bytes(p.stdout);(out/(name+'.stderr')).write_bytes(p.stderr)
        if p.returncode:raise RuntimeError(f'seed {name} failed')
    card=common.card_counters();pre=[];initial=out/'seed-nonuniform-12/initial.f32'
    for kind in ['f64','cpu','vulkan']:
        row=runner.execute(out,bins[kind],'one-step-'+kind,initial,12,62,1,T,kind,card,start);pre.append(row)
        if row['status']!='completed' or not row['resource_passed']:raise RuntimeError('one-step runner failed')
    expected,reflections,effect=independent_step(np.fromfile(initial,dtype='<f4'),12,pre[0]['report']['omega_f32_widened'],pre[0]['report']['acceleration_f32_widened']);expected=expected.reshape(-1)
    one={k:float(np.max(np.abs(np.fromfile(out/('one-step-'+k)/'trial.f64',dtype='<f8')-expected))) for k in ['f64','cpu','vulkan']}
    replay={}
    for prefix,source,n,s,t in [('planar',Path('data/direct-flow-validation/campaign-v2/channel-16-363-cpu/initial.f32'),16,363,.2),('periodic',Path('data/direct-flow-validation/beltrami-v1/beltrami-16-91-cpu/initial.f32'),16,91,.05)]:
        for kind in ['f64','cpu','vulkan']:
            row=runner.execute(out,bins[kind],prefix+'-'+kind,source,n,s,s,t,kind,card,start);pre.append(row)
            if row['status']!='completed' or not row['resource_passed']:raise RuntimeError('replay runner failed')
            oldname=('channel-16-363-' if prefix=='planar' else 'periodic-')+kind
            files=['trial.f64','velocity.f64','density.f64']+([] if kind=='f64' else ['shifted.f32'])
            replay[prefix+'-'+kind]={f:common.sha(out/(prefix+'-'+kind)/f)==common.sha(PRIOR/oldname/f) for f in files}
    passed=one['f64']<=2e-14 and one['cpu']<=2e-7 and one['vulkan']<=2e-7 and reflections>0 and effect>0 and all(all(v.values()) for v in replay.values())
    common.save(out/'preflight.json',{'passed':passed,'one_step_max_abs':one,'reflected_links':reflections,'maximum_reflection_effect':effect,'exact_replays':replay,'runs':pre})
    if not passed:raise RuntimeError('predeclared preflight failed; no tube campaign started')
    runs=[];metrics={};comparisons={};gates={};grids=[(12,62),(24,245),(48,979)]
    for n,s in grids:
        initial=out/f'seed-rest-{n}/initial.f32';local={}
        for kind in ['f64','cpu','vulkan']:
            if time.monotonic()-start>1800 or common.disk_bytes(out)>1024**3:break
            row=runner.execute(out,bins[kind],f'tube-{n}-{s}-{kind}',initial,n,s,s,T,kind,card,start);runs.append(row);local[kind]=row
        if len(local)!=3 or any(r['status']!='completed' or not r['resource_passed'] for r in local.values()):gates[str(n)]=False;continue
        h=H/n;mask=mask2(n);fluid=np.broadcast_to(mask[:,:,None],(n,n,n));area=float(mask.sum()*h*h)
        yz=(np.arange(n)+.5)*h-H/2;z,y=np.meshgrid(yz,yz,indexing='ij');radius=np.sqrt(y*y+z*z)
        ref=np.zeros((n,n,n,3));ref2=np.zeros((n,n))
        for iz,iy in zip(*np.where(mask)):ref2[iz,iy]=profile(float(radius[iz,iy]),T,check['zeros'])
        ref[...,0]=ref2[:,:,None];norm=np.linalg.norm(ref[fluid]);qref=check['reference_flow_m3_s'];values={};valid=True
        seed=np.fromfile(initial,dtype='<f4').reshape(n,n,n,19).astype('f8')
        for kind,row in local.items():
            folder=out/row['name'];r=row['report'];rho=np.fromfile(folder/'density.f64',dtype='<f8').reshape(n,n,n);v=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(n,n,n,3);pop=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(n,n,n,19)
            q=float(np.sum(np.mean(v[...,0],axis=2)[mask])*h*h);trans=float(np.linalg.norm(v[fluid,1:])/np.linalg.norm(v[fluid,0]))
            solids_unchanged=bool(np.array_equal(pop[~fluid],seed[~fluid]));good=bool(np.isfinite(pop).all() and np.isfinite(v[fluid]).all() and np.isfinite(rho[fluid]).all() and np.all(rho[fluid]>0) and solids_unchanged and r['maximum_mach']<=.15 and r['relative_mass_drift']<=.002);valid=valid and good
            metrics[row['name']]={'valid':good,'solids_unchanged':solids_unchanged,'fluid_nodes':int(fluid.sum()),'fluid_area_m2':area,'area_relative_error':abs(area-math.pi*R*R)/(math.pi*R*R),
              'velocity_relative_l2':float(np.linalg.norm((v-ref)[fluid])/norm),'flow_m3_s':q,'flow_relative_error':abs(q-qref)/abs(qref),
              'transverse_relative_l2':trans,'maximum_mach':r['maximum_mach'],'relative_mass_drift':r['relative_mass_drift']}
            values[kind]=v
        detail={}
        for kind in ['cpu','vulkan']:
            detail[kind+'_velocity_vs_f64']=float(np.linalg.norm((values[kind]-values['f64'])[fluid])/norm)
            detail[kind+'_velocity_max_vs_f64_m_s']=float(np.max(np.abs((values[kind]-values['f64'])[fluid])))
        detail['cpu_gpu_velocity']=float(np.linalg.norm((values['cpu']-values['vulkan'])[fluid])/norm)
        detail['cpu_gpu_velocity_max_m_s']=float(np.max(np.abs((values['cpu']-values['vulkan'])[fluid])))
        detail['same_input']=len({r['initial_sha256'] for r in local.values()})==1
        comparisons[str(n)]=detail;gates[str(n)]=valid and all(detail[k+'_velocity_vs_f64']<=.005 and detail[k+'_velocity_max_vs_f64_m_s']<=1e-4 for k in ['cpu','vulkan']) and detail['cpu_gpu_velocity']<=.005 and detail['cpu_gpu_velocity_max_m_s']<=1e-4 and detail['same_input']
    analytical={};refinement={}
    for kind in ['f64','cpu','vulkan']:
        names=[f'tube-{n}-{s}-{kind}' for n,s in grids]
        if not all(name in metrics for name in names):analytical[kind]=False;continue
        v=[metrics[name]['velocity_relative_l2'] for name in names];q=[metrics[name]['flow_relative_error'] for name in names];tr=[metrics[name]['transverse_relative_l2'] for name in names]
        fine=v[-1]<=.10 and q[-1]<=.10;refine=v[0]>v[1]>v[2] and v[0]/v[1]>=1.1 and v[1]/v[2]>=1.1 and q[0]>q[1]>q[2];trans=all(x<=.01 for x in tr)
        analytical[kind]=fine and refine and trans;refinement[kind]={'velocity_errors':v,'flow_errors':q,'transverse_errors':tr,'fine':fine,'refinement':refine,'transverse':trans}
    complete=len(runs)==9 and len(gates)==3 and len(analytical)==3;resources=time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3
    assert all(common.sha(p)==h for p,h in hashes.items())
    result={'schema':'hemo-centered-tube-benchmark-v1','completed':complete,'comparison_gates_passed':complete and resources and all(gates.values()),
      'analytical_gates_passed':complete and all(analytical.values()),'contract_sha256':common.sha(out/'contract.json'),
      'preflight_sha256':common.sha(out/'preflight.json'),'analytical_check_sha256':common.sha(out/'analytical-check.json'),
      'source_sha256':hashes,'runs':runs,'metrics':metrics,'comparisons':comparisons,'gates':gates,'analytical_gates':analytical,
      'refinement':refinement,'wall_s':time.monotonic()-start,'original_beltrami_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}
    common.save(out/'results.json',result);print(json.dumps({'completed':complete,'comparison':result['comparison_gates_passed'],'analytical':result['analytical_gates_passed'],'refinement':refinement}),flush=True)
    return result['comparison_gates_passed'] and result['analytical_gates_passed']

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);p.add_argument('--cpu',required=True,type=Path);p.add_argument('--gpu',required=True,type=Path);p.add_argument('--f64',required=True,type=Path);p.add_argument('--seed',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output,a.cpu,a.gpu,a.f64,a.seed) else 2)
