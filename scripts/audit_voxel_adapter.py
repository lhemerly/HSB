#!/usr/bin/env python3
"""Independent mask, streaming, SI-field and frozen-tube audit."""
import argparse,ctypes,hashlib,json,math
from pathlib import Path
import numpy as np

ROOT=Path('data/direct-flow-validation/voxel-adapter-v1');FROZEN=Path('data/direct-flow-validation/centered-tube-v1');OLD=Path('data/direct-flow-validation/campaign-v2')
H=.004;R=.001;RHO=1060.;NU=.004/RHO;A=100/RHO;T=.06
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
OP=[0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]
W=np.asarray([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')
lib=ctypes.CDLL('libm.so.6');lib.j0.argtypes=[ctypes.c_double];lib.j0.restype=ctypes.c_double;lib.j1.argtypes=[ctypes.c_double];lib.j1.restype=ctypes.c_double


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def profile(r,roots):return A*R**2/NU*((1-(r/R)**2)/4-sum(2*lib.j0(j*r/R)*math.exp(-NU*j*j*T/R**2)/(j**3*lib.j1(j)) for j in roots))


def audit():
    d=json.loads((ROOT/'results.json').read_text());c=json.loads((ROOT/'contract.json').read_text());pre=json.loads((ROOT/'preflight.json').read_text())
    frozen=json.loads((FROZEN/'results.json').read_text());frozen_audit=json.loads(Path('data/direct-flow-validation/centered-tube-audit-v1.json').read_text());refcheck=json.loads((FROZEN/'analytical-check.json').read_text())
    assert d['completed'] and len(d['runs'])==6 and pre['passed'] and sha(ROOT/'contract.json')==d['contract_sha256'] and sha(ROOT/'preflight.json')==d['preflight_sha256']
    assert sha(FROZEN/'results.json')==c['frozen_results_sha256'] and frozen_audit['passed'] and sha('data/direct-flow-validation/centered-tube-audit-v1.json')==c['frozen_audit_sha256']
    for p,h in d['source_sha256'].items():assert sha(ROOT/'sources'/p)==h,p
    assert sha(ROOT/'voxel_benchmark')==c['binary_sha256']
    if c.get('build_checks_sha256'):
        checks_path=Path(c['build_checks_path']);assert sha(checks_path)==c['build_checks_sha256']
        build=json.loads(checks_path.read_text());assert build['passed'] and build['binaries']['gpu-release']==c['binary_sha256']
        for p,h in build['source_sha256'].items():assert sha(checks_path.parent/'sources'/p)==h,p
        for row in build['commands']:
            assert row['exit_code']==0 and sha(checks_path.parent/(row['name']+'.stdout'))==row['stdout_sha256'] and sha(checks_path.parent/(row['name']+'.stderr'))==row['stderr_sha256']
    # Scalar independent reference for every cell and direction, including
    # wrapped links, the varying 3D obstacle and immobile solids.
    n=8;old=np.fromfile(OLD/'nonuniform-8-1-cpu/initial.f32',dtype='<f4').reshape(n,n,n,19).astype('f8')
    mask=np.ones((n,n,n),dtype=bool);mask[0,:,:]=False;mask[:,0,:]=False;mask[2:5,3,3]=False
    row=pre['runs'][0];report=row['report'];omega=float(np.float32(1/report['relaxation_time']));acc=float(np.float32(report['acceleration_x_m_s2']*report['timestep_s']**2/report['spacing_m']))
    expected=np.empty_like(old);reflect=wrap=0
    for z in range(n):
        for y in range(n):
            for x in range(n):
                if not mask[z,y,x]:expected[z,y,x]=old[z,y,x];continue
                f=[]
                for q,(cx,cy,cz) in enumerate(C):
                    sx=(x-int(cx))%n;sy=(y-int(cy))%n;sz=(z-int(cz))%n;blocked=not mask[sz,sy,sx]
                    reflect+=int(blocked);wrap+=int(not blocked and cx==1 and x==0)
                    f.append(old[z,y,x,OP[q]] if blocked else old[sz,sy,sx,q])
                rho=math.fsum(f);mom=[math.fsum(f[q]*int(C[q,j]) for q in range(19)) for j in range(3)]
                u=[mom[0]/rho+.5*acc,mom[1]/rho,mom[2]/rho];speed=sum(a*a for a in u)
                for q in range(19):
                    cx=int(C[q,0]);dot=sum(int(C[q,j])*u[j] for j in range(3));eq=W[q]*rho*(1+3*dot+4.5*dot*dot-1.5*speed)
                    force=W[q]*(1-.5*omega)*rho*acc*(3*(cx-u[0])+9*dot*cx)
                    expected[z,y,x,q]=f[q]-omega*(f[q]-eq)+force
    assert reflect>0 and wrap>0;one={}
    for row in pre['runs']:
        folder=ROOT/row['name'];assert sha(OLD/'nonuniform-8-1-cpu/initial.f32')==row['initial_sha256']
        for f,hsh in row['output_sha256'].items():assert sha(folder/f)==hsh
        actualmask=np.fromfile(folder/'mask.u8',dtype='u1').reshape(n,n,n);assert np.array_equal(actualmask,mask)
        actual=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(n,n,n,19);err=float(np.max(np.abs(actual-expected)));assert err<2e-7 and np.array_equal(actual[~mask],old[~mask]);one[row['backend']]=err
    byname={r['name']:r for r in frozen['runs']};results={};max_density=max_vel=max_mass=max_metric=0.;files=0;device={}
    for row in d['runs']:
        assert row['status']=='completed' and row['resource_passed'];name=row['name'];folder=ROOT/name;r=row['report'];n=r['dimensions'][0];s=r['steps'];h=r['spacing_m'];dt=r['timestep_s'];backend=row['backend']
        for file,digest in row['output_sha256'].items():assert sha(folder/file)==digest,(name,file);files+=1
        seed=FROZEN/f'seed-rest-{n}/initial.f32';assert sha(seed)==row['initial_sha256']
        coords=np.arange(n)+.5-n/2;z,y=np.meshgrid(coords,coords,indexing='ij');mask2=y*y+z*z<(n/4)**2;fluid=np.broadcast_to(mask2[:,:,None],(n,n,n))
        disk_mask=np.fromfile(folder/'mask.u8',dtype='u1').reshape(n,n,n);assert np.array_equal(disk_mask,fluid) and int(fluid.sum())==r['fluid_cells']
        pop=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(n,n,n,19);g=np.fromfile(folder/'shifted.f32',dtype='<f4').reshape(n,n,n,19).astype('f8');assert np.array_equal(pop,g+W) and np.isfinite(pop).all()
        initial=np.fromfile(seed,dtype='<f4').reshape(n,n,n,19).astype('f8');assert np.array_equal(pop[~fluid],initial[~fluid])
        oldname=f'tube-{n}-{s}-{backend}';frozen_g=FROZEN/oldname/'shifted.f32'
        if backend=='cpu':assert sha(folder/'shifted.f32')==byname[oldname]['output_sha256']['shifted.f32']
        rho=pop.sum(axis=-1);mom=np.einsum('...q,qa->...a',pop,C);u=mom/rho[...,None];acc=float(np.float32(r['acceleration_x_m_s2']*dt**2/h));u[...,0]+=.5*acc;u*=h/dt
        reportedrho=np.fromfile(folder/'density.f64',dtype='<f8').reshape(n,n,n);v=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        dr=float(np.max(np.abs(rho[fluid]*RHO-reportedrho[fluid])));dv=float(np.max(np.abs(u[fluid]-v[fluid])));max_density=max(max_density,dr);max_vel=max(max_vel,dv)
        assert dr<2e-12 and dv<1e-14 and np.all(reportedrho[~fluid]==0) and np.all(v[~fluid]==0) and np.all(reportedrho[fluid]>0)
        diag=r['diagnostics'];mass0=float(np.sum(initial[fluid]));mass1=float(np.sum(pop[fluid]));err=max(abs(mass0-diag['initial_mass_lattice']),abs(mass1-diag['final_mass_lattice']));max_mass=max(max_mass,err);assert err<1e-7 and diag['maximum_mach']<=.15 and diag['relative_mass_drift']<=.002
        if backend=='vulkan':
            b=r['backend'];assert b['api']=='Vulkan' and b['device_type'] in ('DiscreteGpu','IntegratedGpu','VirtualGpu')
            assert row['vram_samples']>0 and row['total_vram_bytes']-row['peak_sampled_device_wide_vram_bytes']>=1024**3 and r['timing']['allocated_gpu_buffer_bytes']<=128*1024**2
            device={'name':b['name'],'vendor':b['vendor'],'device':b['device'],'driver_info':b['driver_info']}
        yz=coords*h;zz,yy=np.meshgrid(yz,yz,indexing='ij');radius=np.sqrt(yy*yy+zz*zz);ref2=np.zeros((n,n))
        for iz,iy in zip(*np.where(mask2)):ref2[iz,iy]=profile(radius[iz,iy],refcheck['zeros'])
        ref=np.zeros_like(v);ref[...,0]=ref2[:,:,None];norm=np.linalg.norm(ref[fluid]);q=float(np.sum(np.mean(v[...,0],axis=2)[mask2])*h*h)
        ve=float(np.linalg.norm((v-ref)[fluid])/norm);qe=abs(q-refcheck['reference_flow_m3_s'])/abs(refcheck['reference_flow_m3_s']);tr=float(np.linalg.norm(v[fluid,1:])/np.linalg.norm(v[fluid,0]));m=d['metrics'][name]
        max_metric=max(max_metric,abs(ve-m['velocity_relative_l2']),abs(qe-m['flow_relative_error']),abs(tr-m['transverse_relative_l2']));assert max_metric<1e-12
        results[name]={'v':v,'fluid':fluid,'norm':norm,'ve':ve,'qe':qe,'tr':tr,'input':row['initial_sha256']}
    gates={};analytic={}
    for n,s in c['tube_cases']:
        local={k:results[f'tube-{n}-{s}-{k}'] for k in ['cpu','vulkan']};fluid=local['cpu']['fluid'];norm=local['cpu']['norm']
        f64=np.fromfile(FROZEN/f'tube-{n}-{s}-f64/velocity.f64',dtype='<f8').reshape(n,n,n,3);oldgpu=np.fromfile(FROZEN/f'tube-{n}-{s}-vulkan/velocity.f64',dtype='<f8').reshape(n,n,n,3);measure={}
        for k in ['cpu','vulkan']:
            measure[k+'_velocity_vs_f64']=float(np.linalg.norm((local[k]['v']-f64)[fluid])/norm);measure[k+'_velocity_max_vs_f64_m_s']=float(np.max(np.abs((local[k]['v']-f64)[fluid])))
        measure['gpu_vs_specialized']=float(np.linalg.norm((local['vulkan']['v']-oldgpu)[fluid])/norm);measure['gpu_vs_specialized_max_m_s']=float(np.max(np.abs((local['vulkan']['v']-oldgpu)[fluid])))
        measure['cpu_gpu_velocity']=float(np.linalg.norm((local['cpu']['v']-local['vulkan']['v'])[fluid])/norm);measure['cpu_gpu_velocity_max_m_s']=float(np.max(np.abs((local['cpu']['v']-local['vulkan']['v'])[fluid])))
        assert local['cpu']['input']==local['vulkan']['input']
        for k,v in measure.items():assert abs(v-d['comparisons'][str(n)][k])<1e-12
        ok=all(measure[k+'_velocity_vs_f64']<=.005 and measure[k+'_velocity_max_vs_f64_m_s']<=1e-4 for k in ['cpu','vulkan']) and measure['gpu_vs_specialized']<=.005 and measure['gpu_vs_specialized_max_m_s']<=1e-4 and measure['cpu_gpu_velocity']<=.005 and measure['cpu_gpu_velocity_max_m_s']<=1e-4
        assert bool(ok)==d['gates'][str(n)];gates[str(n)]=bool(ok)
    for backend in ['cpu','vulkan']:
        a=[results[f'tube-{n}-{s}-{backend}'] for n,s in [(12,62),(24,245),(48,979)]];v=[x['ve'] for x in a];q=[x['qe'] for x in a]
        ok=bool(v[-1]<=.1 and q[-1]<=.1 and v[0]>v[1]>v[2] and v[0]/v[1]>=1.1 and v[1]/v[2]>=1.1 and q[0]>q[1]>q[2] and all(x['tr']<=.01 for x in a))
        assert ok==d['analytical_gates'][backend];analytic[backend]=ok
    assert all(gates.values())==d['comparison_gates_passed'] and all(analytic.values())==d['analytical_gates_passed']
    return {'schema':'hemo-voxel-adapter-independent-audit-v1','passed':True,'script_sha256':sha(__file__),
      'results_sha256':sha(ROOT/'results.json'),'runs':6,'output_files_verified':files,'irregular_all_population_max_error':one,
      'irregular_reflected_links':reflect,'irregular_periodic_wrap_links':wrap,'maximum_density_reconstruction_kg_m3':max_density,
      'maximum_velocity_reconstruction_m_s':max_vel,'maximum_fluid_mass_reconstruction':max_mass,'maximum_metric_discrepancy':max_metric,
      'device':device,'comparison_gates':gates,'analytical_gates':analytic,'original_beltrami_failed':True,
      'general_3d_acceptance':False,'clinical_acceptance':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--output',required=True,type=Path);a=p.parse_args();ROOT=a.root;r=audit()
    with a.output.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(r))
