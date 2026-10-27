#!/usr/bin/env python3
"""Independent wall, force, moment and analytical audit of the centered channel."""
import argparse,hashlib,json,math
from pathlib import Path
import numpy as np

ROOT=Path('data/direct-flow-validation/centered-channel-v2');OLD=Path('data/direct-flow-validation/campaign-v2');PERIODIC=Path('data/direct-flow-validation/centered-vulkan-v1')
H=.004;RHO=1060.;NU=.004/RHO
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
OP=[0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def reference(n):
    y=(np.arange(n)+.5)*H/n;odd=np.arange(1,10001,2,dtype='f8');v=np.zeros((n,n,n,3));
    profile=np.zeros(n)
    for j in range(n):profile[j]=4*(100/RHO)*H**2/(NU*np.pi**3)*np.sum((1-np.exp(-NU*(odd*np.pi/H)**2*.2))*np.sin(odd*np.pi*y[j]/H)/odd**3)
    v[:,:,:,0]=profile[None,:,None];mean=8*(100/RHO)*H**2/(NU*np.pi**4)*np.sum((1-np.exp(-NU*(odd*np.pi/H)**2*.2))/odd**4)
    return v,mean*H**2


def audit():
    d=json.loads((ROOT/'results.json').read_text());c=json.loads((ROOT/'contract.json').read_text());pre=json.loads((ROOT/'preflight.json').read_text())
    assert d['completed'] and len(d['runs'])==15 and pre['passed'] and sha(ROOT/'contract.json')==d['contract_sha256'] and sha(ROOT/'preflight.json')==d['preflight_sha256']
    assert sha(OLD/'results.json')==c['baseline_channel_sha256'] and sha(PERIODIC/'results.json')==c['baseline_periodic_sha256']
    for path,h in d['source_sha256'].items():assert sha(ROOT/'sources'/path)==h,path
    for k,h in c['binary_sha256'].items():assert sha(ROOT/(k+'-executable'))==h
    original=np.fromfile(OLD/'nonuniform-8-1-cpu/initial.f32',dtype='<f4').reshape(8,8,8,19).astype('f8')
    full=np.fromfile(ROOT/'one-step-f64/trial.f64',dtype='<f8').reshape(8,8,8,19)
    report=json.loads((ROOT/'one-step-f64/report.json').read_text());omega=report['omega_f32_widened'];accel=report['acceleration_f32_widened']
    max_one=0.;wall_difference=0.;force_difference=0.
    for z,y,x in [(0,0,0),(3,7,4),(4,3,2),(7,0,7),(1,7,0)]:
        f=[];periodic=[]
        for q,(cx,cy,cz) in enumerate(C):
            periodic.append(original[(z-int(cz))%8,(y-int(cy))%8,(x-int(cx))%8,q])
            f.append(original[z,y,x,OP[q]] if ((y==0 and cy==1) or (y==7 and cy==-1)) else periodic[-1])
        wall_difference=max(wall_difference,max(abs(a-b) for a,b in zip(f,periodic)))
        rho=math.fsum(f);mom=[math.fsum(f[q]*int(C[q,j]) for q in range(19)) for j in range(3)]
        u=[mom[0]/rho+.5*accel,mom[1]/rho,mom[2]/rho];speed=sum(v*v for v in u)
        for q in range(19):
            cx=int(C[q,0]);dot=sum(int(C[q,j])*u[j] for j in range(3));eq=W[q]*rho*(1+3*dot+4.5*dot*dot-1.5*speed)
            force=W[q]*(1-.5*omega)*rho*accel*(3*(cx-u[0])+9*dot*cx);force_difference=max(force_difference,abs(force))
            expected=f[q]-omega*(f[q]-eq)+force;max_one=max(max_one,abs(expected-full[z,y,x,q]))
    assert max_one<2e-14 and wall_difference>1e-7 and force_difference>1e-7
    for row in pre['runs']:
        for f,hsh in row['output_sha256'].items():assert sha(ROOT/row['name']/f)==hsh
    for kind in ['f64','cpu','vulkan']:
        name='original-beltrami-16-91-'+kind;archived=json.loads((PERIODIC/(name+'.run.json')).read_text())
        for f,equal in pre['periodic_exact_replay'][kind].items():assert equal and sha(ROOT/('periodic-'+kind)/f)==archived['output_sha256'][f]
    results={};max_dens=max_vel=max_metric=0.;file_count=0
    for row in d['runs']:
        assert row['status']=='completed' and row['resource_passed'];name=row['name'];r=row['report'];kind=row['kind'];n=r['n'];s=r['total_steps'];h=r['spacing_m'];dt=r['timestep_s'];folder=ROOT/name
        for f,hsh in row['output_sha256'].items():assert sha(folder/f)==hsh;file_count+=1
        assert sha(OLD/f'channel-{n}-{s}-cpu/initial.f32')==row['initial_sha256']
        pop=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(-1,19);assert np.isfinite(pop).all()
        if kind!='f64':
            g=np.fromfile(folder/'shifted.f32',dtype='<f4').reshape(-1,19).astype('f8');assert np.array_equal(pop,g+W)
        rho=pop.sum(axis=1);mom=pop@C;velocity=mom/rho[:,None];accel=r.get('acceleration_f32_widened',r.get('acceleration_f32'))
        velocity[:,0]+=.5*accel;velocity*=h/dt
        rhoout=np.fromfile(folder/'density.f64',dtype='<f8');vout=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(-1,3)
        dr=float(np.max(np.abs(rho*RHO-rhoout)));dv=float(np.max(np.abs(velocity-vout)));max_dens=max(max_dens,dr);max_vel=max(max_vel,dv)
        assert dr<2e-12 and dv<1e-14 and np.all(rhoout>0) and r['maximum_mach']<=.15 and r['relative_mass_drift']<=.002
        if kind=='vulkan':
            assert r['backend']['api']=='Vulkan' and r['backend']['device_type'] in ('DiscreteGpu','IntegratedGpu','VirtualGpu')
            assert row['vram_samples']>0 and row['total_vram_bytes']-row['peak_sampled_device_wide_vram_bytes']>=1024**3 and r['timing']['allocated_gpu_buffer_bytes']<=128*1024**2
        grid=vout.reshape(n,n,n,3);ref,qref=reference(n);vn=np.linalg.norm(ref);q=float(np.mean(grid[...,0])*H**2)
        ve=float(np.linalg.norm(grid-ref)/vn);qe=abs(q-qref)/abs(qref);tv=float(np.linalg.norm(grid[...,1:])/np.linalg.norm(grid[...,0]))
        m=d['metrics'][name];max_metric=max(max_metric,abs(ve-m['velocity_relative_l2']),abs(qe-m['flow_relative_error']),abs(tv-m['transverse_relative_l2']));assert max_metric<1e-12
        inlet=-float(np.mean(grid[:,:,0,0])*H**2);outlet=float(np.mean(grid[:,:,-1,0])*H**2)
        assert abs(inlet-m['outward_inlet_m3_s'])<1e-18 and abs(outlet-m['outward_outlet_m3_s'])<1e-18 and abs(inlet+outlet)<1e-15 and inlet<0<outlet
        results[name]={'v':grid,'vn':vn,'ve':ve,'qe':qe,'tv':tv,'initial':row['initial_sha256']}
    gates={};analytic={}
    for n,s in c['cases']:
        local={k:results[f'channel-{n}-{s}-{k}'] for k in ['f64','cpu','vulkan']};ref=local['f64'];measure={}
        for k in ['cpu','vulkan']:
            measure[k+'_velocity_vs_f64']=float(np.linalg.norm(local[k]['v']-ref['v'])/ref['vn']);measure[k+'_velocity_max_vs_f64_m_s']=float(np.max(np.abs(local[k]['v']-ref['v'])))
        measure['cpu_gpu_velocity']=float(np.linalg.norm(local['cpu']['v']-local['vulkan']['v'])/ref['vn']);measure['cpu_gpu_velocity_max_m_s']=float(np.max(np.abs(local['cpu']['v']-local['vulkan']['v'])))
        assert len({v['initial'] for v in local.values()})==1
        for k,v in measure.items():assert abs(v-d['comparisons'][f'{n}-{s}'][k])<1e-12
        ok=all(measure[k+'_velocity_vs_f64']<=.005 and measure[k+'_velocity_max_vs_f64_m_s']<=1e-4 for k in ['cpu','vulkan']) and measure['cpu_gpu_velocity']<=.005 and measure['cpu_gpu_velocity_max_m_s']<=1e-4
        assert bool(ok)==d['gates'][f'{n}-{s}'];gates[f'{n}-{s}']=bool(ok)
    for kind in ['f64','cpu','vulkan']:
        a=[results[f'channel-{n}-{s}-{kind}'] for n,s in [(8,91),(16,363),(32,1450)]];v=[x['ve'] for x in a];q=[x['qe'] for x in a]
        fine=v[-1]<=.05 and q[-1]<=.05;spatial=v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25 and q[0]>q[1]>q[2]
        tv=all(x['tv']<=.01 for x in a);a=[results[f'channel-16-{s}-{kind}'] for s in [363,726,1452]]
        dif=[np.linalg.norm(a[i]['v']-a[i+1]['v'])/a[i]['vn'] for i in (0,1)]
        ok=bool(fine and spatial and tv and dif[1]<=.02 and dif[1]<=dif[0]);assert ok==d['analytic_gates'][kind];analytic[kind]=ok
    assert all(gates.values())==d['comparison_gates_passed'] and all(analytic.values())==d['analytical_gates_passed']
    return {'schema':'hemo-centered-channel-independent-audit-v1','passed':True,'script_sha256':sha(__file__),
      'results_sha256':sha(ROOT/'results.json'),'runs':15,'output_files_verified':file_count,'one_step_scalar_max_abs_error':max_one,
      'nonzero_wall_vs_periodic_population_difference':wall_difference,'nonzero_force_population':force_difference,
      'maximum_density_reconstruction_kg_m3':max_dens,'maximum_velocity_reconstruction_m_s':max_vel,'maximum_metric_discrepancy':max_metric,
      'comparison_gates':gates,'analytical_gates':analytic,'original_beltrami_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();r=audit()
    with a.output.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(r))
