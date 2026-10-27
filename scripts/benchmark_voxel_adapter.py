#!/usr/bin/env python3
"""Predeclared reusable voxel adapter CPU/Vulkan benchmark and one-step audit."""
import argparse,json,os,signal,subprocess,time
from pathlib import Path
import shutil
import numpy as np
import benchmark_direct_flow as common
import benchmark_centered_tube as tube

PLAN=Path('docs/voxel-flow-adapter-plan.md');FROZEN=Path('data/direct-flow-validation/centered-tube-v1');OLD=Path('data/direct-flow-validation/campaign-v2')
H=.004;R=.001
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
OP=[0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')


def execute(out,exe,case,initial,n,total,backend,card,start):
    name=f'{case}-{n}-{total}-{backend}';target=out/name;cmd=[str(exe),case,str(initial),str(n),str(total),backend,str(target)]
    stdout=out/(name+'.stdout');stderr=out/(name+'.stderr');before=common.used_bytes(card) if backend=='vulkan' and card else None
    total_vram=int((card/'mem_info_vram_total').read_text()) if backend=='vulkan' and card else None
    if backend=='vulkan' and (before is None or total_vram is None or total_vram-before<common.GPU_HEADROOM):
        return {'name':name,'status':'not_started_vram_headroom','initial_vram_bytes':before,'total_vram_bytes':total_vram}
    now=time.monotonic();peak=before;samples=0;timeout=False
    with stdout.open('x') as o,stderr.open('x') as e:
        p=subprocess.Popen(cmd,stdout=o,stderr=e,start_new_session=True)
        while True:
            pid,status,usage=os.wait4(p.pid,os.WNOHANG)
            if pid:code=os.waitstatus_to_exitcode(status);p.returncode=code;break
            if backend=='vulkan':
                v=common.used_bytes(card)
                if v is not None:peak=max(peak,v);samples+=1
            if time.monotonic()-now>120 or time.monotonic()-start>1800:
                timeout=True
                try:os.killpg(p.pid,signal.SIGKILL)
                except ProcessLookupError:pass
            time.sleep(.01)
    report=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None
    outputs={p.name:common.sha(p) for p in sorted(target.iterdir()) if p.is_file()} if target.exists() else {}
    wall=time.monotonic()-now;gpu_ok=backend!='vulkan' or (report is not None and report['timing']['allocated_gpu_buffer_bytes']<=common.GPU_BUFFER_BUDGET and samples>0 and total_vram-peak>=common.GPU_HEADROOM)
    row={'name':name,'case':case,'backend':backend,'command':cmd,'initial_sha256':common.sha(initial),'exit_code':code,'timed_out':timeout,
      'wall_s':wall,'maximum_rss_kib':usage.ru_maxrss,'initial_vram_bytes':before,'peak_sampled_device_wide_vram_bytes':peak,'total_vram_bytes':total_vram,'vram_samples':samples,
      'stdout_sha256':common.sha(stdout),'stderr_sha256':common.sha(stderr),'output_sha256':outputs,'report':report,
      'status':'completed' if code==0 and not timeout and report else 'failed',
      'resource_passed':not timeout and wall<=120 and usage.ru_maxrss<=common.CPU_RSS_BUDGET_KIB and gpu_ok}
    common.save(out/(name+'.run.json'),row);print(json.dumps({'name':name,'status':row['status'],'wall_s':wall}),flush=True);return row


def irregular_mask(n):
    z,y,x=np.indices((n,n,n));return (y!=0)&(z!=0)&~((x==3)&(y==3)&(z>=2)&(z<=4))


def one_step(initial,mask,omega,acc):
    n=mask.shape[0];old=initial.astype('f8').reshape(n,n,n,19);stream=np.empty_like(old);reflections=0;effect=0.;wrap=0;wrap_effect=0.
    for q,(cx,cy,cz) in enumerate(C):
        source=np.roll(old[...,q],(int(cz),int(cy),int(cx)),axis=(0,1,2));source_fluid=np.roll(mask,(int(cz),int(cy),int(cx)),axis=(0,1,2));blocked=mask & ~source_fluid
        reflections+=int(blocked.sum())
        if blocked.any():effect=max(effect,float(np.max(np.abs(source[blocked]-old[...,OP[q]][blocked]))))
        stream[...,q]=np.where(blocked,old[...,OP[q]],source)
        if cx==1:
            valid=mask[:,:,0]&source_fluid[:,:,0];wrap+=int(valid.sum())
            if valid.any():wrap_effect=max(wrap_effect,float(np.max(np.abs(source[:,:,0][valid]-old[:,:,0,q][valid]))))
    rho=stream.sum(axis=-1);mom=np.einsum('...q,qa->...a',stream,C);u=mom/rho[...,None];u[...,0]+=.5*acc
    dot=np.einsum('...a,qa->...q',u,C);speed=np.sum(u*u,axis=-1);eq=W*rho[...,None]*(1+3*dot+4.5*dot**2-1.5*speed[...,None])
    force=W*(1-.5*omega)*rho[...,None]*acc*(3*(C[:,0]-u[...,0,None])+9*dot*C[:,0])
    return np.where(mask[...,None],stream-omega*(stream-eq)+force,old),reflections,effect,wrap,wrap_effect


def main(out,binary,build_checks):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic();script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    build=json.loads(build_checks.read_text());assert build['passed']
    assert common.sha(binary)==build['binaries']['gpu-release']
    for p,h in build['source_sha256'].items():
        assert common.sha(build_checks.parent/'sources'/p)==h and common.sha(p)==h,p
    paths=[PLAN,Path('docs/direct-flow-circular-tube-plan.md'),Path('scripts/benchmark_direct_flow.py'),Path('scripts/benchmark_centered_tube.py'),
      script,Path('Cargo.toml'),Path('Cargo.lock'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    exe=out/'voxel_benchmark';shutil.copy2(binary,exe)
    frozen=json.loads((FROZEN/'results.json').read_text());frozen_audit=json.loads(Path('data/direct-flow-validation/centered-tube-audit-v1.json').read_text())
    assert frozen['comparison_gates_passed'] and frozen['analytical_gates_passed'] and frozen_audit['passed'] and frozen_audit['results_sha256']==common.sha(FROZEN/'results.json')
    for p,h in frozen['source_sha256'].items():assert common.sha(FROZEN/'sources'/p)==h
    common.save(out/'contract.json',{'schema':'hemo-voxel-adapter-contract-v1','plan_sha256':common.sha(PLAN),'source_sha256':hashes,
      'binary_sha256':common.sha(exe),'build_checks_sha256':common.sha(build_checks),'build_checks_path':str(build_checks),
      'frozen_results_sha256':common.sha(FROZEN/'results.json'),'frozen_audit_sha256':common.sha('data/direct-flow-validation/centered-tube-audit-v1.json'),
      'tube_cases':[(12,62),(24,245),(48,979)],'irregular_case':[8,91],'build_command':'cargo +1.99.0 build --release -p hemo-solver-3d --features gpu --example voxel_benchmark --locked --offline'})
    card=common.card_counters();initial=OLD/'nonuniform-8-1-cpu/initial.f32';pre=[]
    for backend in ['cpu','vulkan']:
        row=execute(out,exe,'irregular',initial,8,91,backend,card,start);pre.append(row)
        if row['status']!='completed' or not row['resource_passed']:raise RuntimeError('irregular one-step runner failed')
    mask=irregular_mask(8);r=pre[0]['report'];omega=float(np.float32(1/r['relaxation_time']));acc=float(np.float32(r['acceleration_x_m_s2']*r['timestep_s']**2/r['spacing_m']))
    reference,reflections,effect,wrap,wrap_effect=one_step(np.fromfile(initial,dtype='<f4'),mask,omega,acc)
    old=np.fromfile(initial,dtype='<f4').reshape(8,8,8,19).astype('f8');errors={};solid_unchanged={};same_mask={}
    for backend in ['cpu','vulkan']:
        folder=out/f'irregular-8-91-{backend}';p=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(8,8,8,19)
        errors[backend]=float(np.max(np.abs(p-reference)));solid_unchanged[backend]=bool(np.array_equal(p[~mask],old[~mask]));same_mask[backend]=bool(np.array_equal(np.fromfile(folder/'mask.u8',dtype='u1').reshape(8,8,8),mask))
    passed=all(v<=2e-7 for v in errors.values()) and all(solid_unchanged.values()) and all(same_mask.values()) and reflections>0 and effect>0 and wrap>0 and wrap_effect>0 and len({r['initial_sha256'] for r in pre})==1
    common.save(out/'preflight.json',{'passed':passed,'max_population_errors':errors,'solid_unchanged':solid_unchanged,'mask_equal':same_mask,
      'reflected_links':reflections,'reflection_effect':effect,'periodic_wrap_links':wrap,'periodic_wrap_effect':wrap_effect,'runs':pre})
    if not passed:raise RuntimeError('irregular one-step verification failed; no tube campaign started')
    refcheck=json.loads((FROZEN/'analytical-check.json').read_text());frozenrows={r['name']:r for r in frozen['runs']};runs=[];metrics={};gates={};comparisons={}
    for n,s in [(12,62),(24,245),(48,979)]:
        initial=FROZEN/f'seed-rest-{n}/initial.f32';local={}
        for backend in ['cpu','vulkan']:
            if time.monotonic()-start>1800 or common.disk_bytes(out)>1024**3:break
            row=execute(out,exe,'tube',initial,n,s,backend,card,start);runs.append(row);local[backend]=row
        if len(local)!=2 or any(r['status']!='completed' or not r['resource_passed'] for r in local.values()):gates[str(n)]=False;continue
        m2=tube.mask2(n);mask=np.broadcast_to(m2[:,:,None],(n,n,n));h=H/n;yz=(np.arange(n)+.5)*h-H/2;z,y=np.meshgrid(yz,yz,indexing='ij');radius=np.sqrt(y*y+z*z)
        ref=np.zeros((n,n,n,3));profile=np.zeros((n,n))
        for iz,iy in zip(*np.where(m2)):profile[iz,iy]=tube.profile(float(radius[iz,iy]),tube.T,refcheck['zeros'])
        ref[...,0]=profile[:,:,None];norm=np.linalg.norm(ref[mask]);qref=refcheck['reference_flow_m3_s'];values={};valid=True
        for backend,row in local.items():
            name=row['name'];folder=out/name;v=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(n,n,n,3);density=np.fromfile(folder/'density.f64',dtype='<f8').reshape(n,n,n);g=np.fromfile(folder/'shifted.f32',dtype='<f4')
            report=row['report'];diag=report['diagnostics'];q=float(np.sum(np.mean(v[...,0],axis=2)[m2])*h*h)
            oldname=f'tube-{n}-{s}-{backend}';frozen_g=FROZEN/oldname/'shifted.f32';cpu_exact=common.sha(folder/'shifted.f32')==frozenrows[oldname]['output_sha256']['shifted.f32'] if backend=='cpu' else None
            good=bool(np.isfinite(g).all() and np.isfinite(v[mask]).all() and np.isfinite(density[mask]).all() and np.all(density[mask]>0) and np.all(density[~mask]==0) and np.all(v[~mask]==0) and diag['maximum_mach']<=.15 and diag['relative_mass_drift']<=.002)
            valid=valid and good and (cpu_exact if backend=='cpu' else True)
            metrics[name]={'valid':good,'cpu_shifted_matches_specialized':cpu_exact,'velocity_relative_l2':float(np.linalg.norm((v-ref)[mask])/norm),
              'flow_relative_error':abs(q-qref)/abs(qref),'transverse_relative_l2':float(np.linalg.norm(v[mask,1:])/np.linalg.norm(v[mask,0])),
              'relative_mass_drift':diag['relative_mass_drift'],'maximum_mach':diag['maximum_mach'],'fluid_cells':report['fluid_cells']}
            values[backend]=v
        f64=np.fromfile(FROZEN/f'tube-{n}-{s}-f64/velocity.f64',dtype='<f8').reshape(n,n,n,3)
        gpu_old=np.fromfile(FROZEN/f'tube-{n}-{s}-vulkan/velocity.f64',dtype='<f8').reshape(n,n,n,3)
        detail={}
        for kind in ['cpu','vulkan']:
            detail[kind+'_velocity_vs_f64']=float(np.linalg.norm((values[kind]-f64)[mask])/norm)
            detail[kind+'_velocity_max_vs_f64_m_s']=float(np.max(np.abs((values[kind]-f64)[mask])))
        detail['gpu_vs_specialized']=float(np.linalg.norm((values['vulkan']-gpu_old)[mask])/norm)
        detail['gpu_vs_specialized_max_m_s']=float(np.max(np.abs((values['vulkan']-gpu_old)[mask])))
        detail['cpu_gpu_velocity']=float(np.linalg.norm((values['cpu']-values['vulkan'])[mask])/norm)
        detail['cpu_gpu_velocity_max_m_s']=float(np.max(np.abs((values['cpu']-values['vulkan'])[mask])))
        detail['same_input']=len({r['initial_sha256'] for r in local.values()})==1;comparisons[str(n)]=detail
        gates[str(n)]=valid and all(detail[k+'_velocity_vs_f64']<=.005 and detail[k+'_velocity_max_vs_f64_m_s']<=1e-4 for k in ['cpu','vulkan']) and detail['gpu_vs_specialized']<=.005 and detail['gpu_vs_specialized_max_m_s']<=1e-4 and detail['cpu_gpu_velocity']<=.005 and detail['cpu_gpu_velocity_max_m_s']<=1e-4 and detail['same_input']
    analytical={};refinement={}
    for backend in ['cpu','vulkan']:
        names=[f'tube-{n}-{s}-{backend}' for n,s in [(12,62),(24,245),(48,979)]]
        if not all(name in metrics for name in names):analytical[backend]=False;continue
        v=[metrics[n]['velocity_relative_l2'] for n in names];q=[metrics[n]['flow_relative_error'] for n in names];trans=[metrics[n]['transverse_relative_l2'] for n in names]
        fine=v[-1]<=.1 and q[-1]<=.1;refine=v[0]>v[1]>v[2] and v[0]/v[1]>=1.1 and v[1]/v[2]>=1.1 and q[0]>q[1]>q[2];tr=all(x<=.01 for x in trans)
        analytical[backend]=fine and refine and tr;refinement[backend]={'velocity_errors':v,'flow_errors':q,'fine':fine,'refinement':refine,'transverse':tr}
    complete=len(runs)==6 and len(gates)==3 and len(analytical)==2;resources=time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3
    assert all(common.sha(p)==h for p,h in hashes.items())
    result={'schema':'hemo-voxel-adapter-benchmark-v1','completed':complete,'comparison_gates_passed':complete and resources and all(gates.values()),
      'analytical_gates_passed':complete and all(analytical.values()),'contract_sha256':common.sha(out/'contract.json'),'preflight_sha256':common.sha(out/'preflight.json'),
      'source_sha256':hashes,'runs':runs,'metrics':metrics,'comparisons':comparisons,'gates':gates,'analytical_gates':analytical,'refinement':refinement,
      'wall_s':time.monotonic()-start,'original_beltrami_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}
    common.save(out/'results.json',result);print(json.dumps({'completed':complete,'comparison':result['comparison_gates_passed'],'analytical':result['analytical_gates_passed'],'refinement':refinement}),flush=True)
    return result['comparison_gates_passed'] and result['analytical_gates_passed']

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);p.add_argument('--binary',required=True,type=Path);p.add_argument('--build-checks',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output,a.binary,a.build_checks) else 2)
