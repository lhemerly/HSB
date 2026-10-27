#!/usr/bin/env python3
"""Independent masked streaming, moment and radial-diffusion audit of tube cases."""
import argparse,ctypes,hashlib,json,math
from pathlib import Path
import numpy as np

ROOT=Path('data/direct-flow-validation/centered-tube-v1');PRIOR=Path('data/direct-flow-validation/centered-channel-v2')
H=.004;R=.001;RHO=1060.;NU=.004/RHO;A=100/RHO;T=.06
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
OP=[0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]
W=np.asarray([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')
lib=ctypes.CDLL('libm.so.6');lib.j0.argtypes=[ctypes.c_double];lib.j0.restype=ctypes.c_double;lib.j1.argtypes=[ctypes.c_double];lib.j1.restype=ctypes.c_double


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def analytical(r,roots):
    return A*R**2/NU*((1-(r/R)**2)/4-sum(2*lib.j0(j*r/R)*math.exp(-NU*j*j*T/R**2)/(j**3*lib.j1(j)) for j in roots))


def finite_volume_reference(roots,expected_flow):
    # Independent Crank-Nicolson finite-volume solution of radial diffusion.
    n=256;steps=1200;dr=R/n;dt=T/steps;r=(np.arange(n)+.5)*dr
    a=np.arange(n)/(np.arange(n)+.5)/dr**2;c=(np.arange(n)+1)/(np.arange(n)+.5)/dr**2
    diag=-(a+c);diag[-1]=-(a[-1]+2*c[-1]);c[-1]=0.
    factor=.5*dt*NU;lower=-factor*a;upper=-factor*c;diagonal=1-factor*diag
    cp=np.zeros(n);inv=np.zeros(n);inv[0]=1/diagonal[0];cp[0]=upper[0]*inv[0]
    for i in range(1,n):inv[i]=1/(diagonal[i]-lower[i]*cp[i-1]);cp[i]=upper[i]*inv[i]
    u=np.zeros(n);dp=np.empty(n)
    for _ in range(steps):
        rhs=(1+factor*diag)*u+dt*A
        rhs[1:]+=factor*a[1:]*u[:-1];rhs[:-1]+=factor*c[:-1]*u[1:]
        dp[0]=rhs[0]*inv[0]
        for i in range(1,n):dp[i]=(rhs[i]-lower[i]*dp[i-1])*inv[i]
        u[-1]=dp[-1]
        for i in range(n-2,-1,-1):u[i]=dp[i]-cp[i]*u[i+1]
    q=float(np.sum(2*np.pi*r*u*dr));ref=np.array([analytical(x,roots) for x in r])
    qerror=abs(q-expected_flow)/abs(expected_flow);maxerror=float(np.max(np.abs(u-ref))/np.max(np.abs(ref)))
    assert qerror<5e-4 and maxerror<2e-3
    return {'radial_cells':n,'steps':steps,'flow_relative_error':qerror,'max_profile_error_relative_peak':maxerror}


def mask(n):
    z,y=np.meshgrid(np.arange(n)+.5-n/2,np.arange(n)+.5-n/2,indexing='ij')
    return y*y+z*z<(n/4)**2


def audit():
    d=json.loads((ROOT/'results.json').read_text());c=json.loads((ROOT/'contract.json').read_text());pre=json.loads((ROOT/'preflight.json').read_text());refcheck=json.loads((ROOT/'analytical-check.json').read_text())
    assert d['completed'] and len(d['runs'])==9 and pre['passed']
    assert sha(ROOT/'contract.json')==d['contract_sha256'] and sha(ROOT/'preflight.json')==d['preflight_sha256'] and sha(ROOT/'analytical-check.json')==d['analytical_check_sha256']
    assert sha(PRIOR/'results.json')==c['planar_results_sha256']
    for p,h in d['source_sha256'].items():assert sha(ROOT/'sources'/p)==h,p
    for kind,h in c['binary_sha256'].items():assert sha(ROOT/(kind+'-executable'))==h
    independent_fd=finite_volume_reference(refcheck['zeros'],refcheck['reference_flow_m3_s'])
    # Full-vector preflight was performed by the runner; independently derive
    # one-step values at fluid-solid links and interior nodes using scalar sums.
    old=np.fromfile(ROOT/'seed-nonuniform-12/initial.f32',dtype='<f4').reshape(12,12,12,19).astype('f8')
    after=np.fromfile(ROOT/'one-step-f64/trial.f64',dtype='<f8').reshape(12,12,12,19)
    row=next(r for r in pre['runs'] if r['name']=='one-step-f64');omega=row['report']['omega_f32_widened'];acc=row['report']['acceleration_f32_widened'];fluid=mask(12)
    chosen=[]
    for z in range(12):
        for y in range(12):
            if fluid[z,y] and any(not fluid[(z-int(cz))%12,(y-int(cy))%12] for _,cy,cz in C):chosen.append((z,y))
    assert len(chosen)>0;points=[(chosen[0][0],chosen[0][1],0),(chosen[-1][0],chosen[-1][1],11),(5,5,4)]
    max_one=0.;reflected=0
    for z,y,x in points:
        assert fluid[z,y];f=[]
        for q,(cx,cy,cz) in enumerate(C):
            sz=(z-int(cz))%12;sy=(y-int(cy))%12;sx=(x-int(cx))%12;blocked=not fluid[sz,sy]
            reflected+=int(blocked);f.append(old[z,y,x,OP[q]] if blocked else old[sz,sy,sx,q])
        rho=math.fsum(f);mom=[math.fsum(f[q]*int(C[q,j]) for q in range(19)) for j in range(3)]
        u=[mom[0]/rho+.5*acc,mom[1]/rho,mom[2]/rho];speed=sum(v*v for v in u)
        for q in range(19):
            cx=int(C[q,0]);dot=sum(int(C[q,j])*u[j] for j in range(3));eq=W[q]*rho*(1+3*dot+4.5*dot*dot-1.5*speed)
            force=W[q]*(1-.5*omega)*rho*acc*(3*(cx-u[0])+9*dot*cx)
            max_one=max(max_one,abs(f[q]-omega*(f[q]-eq)+force-after[z,y,x,q]))
    assert reflected>0 and max_one<2e-14
    for row in pre['runs']:
        for f,h in row['output_sha256'].items():assert sha(ROOT/row['name']/f)==h
    for key,files in pre['exact_replays'].items():
        priorname=key if key.startswith('periodic-') else 'channel-16-363-'+key.removeprefix('planar-')
        for f,eq in files.items():assert eq and sha(ROOT/key/f)==sha(PRIOR/priorname/f)
    results={};max_dens=max_vel=max_metrics=max_mass=0.;count=0;device={}
    for row in d['runs']:
        assert row['status']=='completed' and row['resource_passed'];name=row['name'];r=row['report'];kind=row['kind'];n=r['n'];s=r['total_steps'];h=r['spacing_m'];dt=r['timestep_s'];folder=ROOT/name
        for f,digest in row['output_sha256'].items():assert sha(folder/f)==digest,(name,f);count+=1
        seedpath=ROOT/f'seed-rest-{n}/initial.f32';assert sha(seedpath)==row['initial_sha256']
        initial=np.fromfile(seedpath,dtype='<f4').reshape(n,n,n,19).astype('f8');pop=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(n,n,n,19)
        mask2=mask(n);fluid=np.broadcast_to(mask2[:,:,None],(n,n,n));assert np.array_equal(pop[~fluid],initial[~fluid]) and np.isfinite(pop).all()
        if kind!='f64':
            g=np.fromfile(folder/'shifted.f32',dtype='<f4').reshape(n,n,n,19).astype('f8');assert np.array_equal(pop,g+W)
        rho=pop.sum(axis=-1);mom=np.einsum('...q,qa->...a',pop,C);v=mom/rho[...,None];acc=r.get('acceleration_f32_widened',r.get('acceleration_f32'));v[...,0]+=.5*acc;v*=h/dt
        reportedrho=np.fromfile(folder/'density.f64',dtype='<f8').reshape(n,n,n);reportedv=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        dr=float(np.max(np.abs(rho*RHO-reportedrho)));dv=float(np.max(np.abs(v-reportedv)));max_dens=max(max_dens,dr);max_vel=max(max_vel,dv)
        assert dr<2e-12 and dv<1e-14 and np.all(reportedrho[fluid]>0) and r['maximum_mach']<=.15 and r['relative_mass_drift']<=.002
        mass0=float(np.sum(initial[fluid].astype('f8')));mass1=float(np.sum(pop[fluid]));masserr=max(abs(mass0-r['initial_mass_lattice']),abs(mass1-r['final_mass_lattice']));max_mass=max(max_mass,masserr);assert masserr<1e-7
        if kind=='vulkan':
            b=r['backend'];assert b['api']=='Vulkan' and b['device_type'] in ('DiscreteGpu','IntegratedGpu','VirtualGpu')
            assert row['vram_samples']>0 and row['total_vram_bytes']-row['peak_sampled_device_wide_vram_bytes']>=1024**3 and r['timing']['allocated_gpu_buffer_bytes']<=128*1024**2
            device={'name':b['name'],'vendor':b['vendor'],'device':b['device'],'driver_info':b['driver_info']}
        coord=(np.arange(n)+.5)*h-H/2;z,y=np.meshgrid(coord,coord,indexing='ij');radius=np.sqrt(y*y+z*z);profile=np.zeros((n,n))
        for zi,yi in zip(*np.where(mask2)):profile[zi,yi]=analytical(radius[zi,yi],refcheck['zeros'])
        expected=np.zeros_like(reportedv);expected[...,0]=profile[:,:,None];norm=np.linalg.norm(expected[fluid]);
        velerr=float(np.linalg.norm((reportedv-expected)[fluid])/norm);q=float(np.sum(np.mean(reportedv[...,0],axis=2)[mask2])*h*h)
        qerr=abs(q-refcheck['reference_flow_m3_s'])/abs(refcheck['reference_flow_m3_s']);trans=float(np.linalg.norm(reportedv[fluid,1:])/np.linalg.norm(reportedv[fluid,0]));m=d['metrics'][name]
        max_metrics=max(max_metrics,abs(velerr-m['velocity_relative_l2']),abs(qerr-m['flow_relative_error']),abs(trans-m['transverse_relative_l2']));assert max_metrics<1e-12
        assert int(fluid.sum())==m['fluid_nodes'] and abs(float(mask2.sum()*h*h)-m['fluid_area_m2'])<1e-20
        results[name]={'v':reportedv,'norm':norm,'fluid':fluid,'ve':velerr,'qe':qerr,'trans':trans,'input':row['initial_sha256']}
    gates={};analytic={}
    for n,s in c['cases']:
        local={k:results[f'tube-{n}-{s}-{k}'] for k in ['f64','cpu','vulkan']};f=local['f64'];sel=f['fluid'];measure={}
        for k in ['cpu','vulkan']:
            measure[k+'_velocity_vs_f64']=float(np.linalg.norm((local[k]['v']-f['v'])[sel])/f['norm']);measure[k+'_velocity_max_vs_f64_m_s']=float(np.max(np.abs((local[k]['v']-f['v'])[sel])))
        measure['cpu_gpu_velocity']=float(np.linalg.norm((local['cpu']['v']-local['vulkan']['v'])[sel])/f['norm']);measure['cpu_gpu_velocity_max_m_s']=float(np.max(np.abs((local['cpu']['v']-local['vulkan']['v'])[sel])))
        assert len({v['input'] for v in local.values()})==1
        for k,v in measure.items():assert abs(v-d['comparisons'][str(n)][k])<1e-12
        ok=all(measure[k+'_velocity_vs_f64']<=.005 and measure[k+'_velocity_max_vs_f64_m_s']<=1e-4 for k in ['cpu','vulkan']) and measure['cpu_gpu_velocity']<=.005 and measure['cpu_gpu_velocity_max_m_s']<=1e-4
        assert bool(ok)==d['gates'][str(n)];gates[str(n)]=bool(ok)
    for kind in ['f64','cpu','vulkan']:
        a=[results[f'tube-{n}-{s}-{kind}'] for n,s in [(12,62),(24,245),(48,979)]];v=[x['ve'] for x in a];q=[x['qe'] for x in a]
        ok=bool(v[-1]<=.10 and q[-1]<=.10 and v[0]>v[1]>v[2] and v[0]/v[1]>=1.1 and v[1]/v[2]>=1.1 and q[0]>q[1]>q[2] and all(x['trans']<=.01 for x in a))
        assert ok==d['analytical_gates'][kind];analytic[kind]=ok
    assert all(gates.values())==d['comparison_gates_passed'] and all(analytic.values())==d['analytical_gates_passed']
    return {'schema':'hemo-centered-tube-independent-audit-v1','passed':True,'script_sha256':sha(__file__),'results_sha256':sha(ROOT/'results.json'),
      'runs':9,'output_files_verified':count,'independent_radial_finite_volume':independent_fd,'one_step_scalar_max_abs_error':max_one,
      'sampled_fluid_solid_reflections':reflected,'max_density_reconstruction_kg_m3':max_dens,'max_velocity_reconstruction_m_s':max_vel,
      'max_fluid_mass_reconstruction':max_mass,'max_metric_discrepancy':max_metrics,'device':device,'comparison_gates':gates,'analytical_gates':analytic,
      'original_beltrami_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();r=audit()
    with a.output.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(r))
