#!/usr/bin/env python3
"""Independent archived replay and noncubic pressure-channel GPU audit."""
import argparse
import json
from pathlib import Path

import numpy as np
import audit_pressure_boundary as ref
import benchmark_direct_flow as base
import benchmark_pulsatile_pressure as pulse

ADAPTER=Path('data/direct-flow-validation/pressure-channel-adapter-v2')
STEADY=Path('data/direct-flow-validation/pressure-boundary-vulkan-v3')
PULSE=Path('data/direct-flow-validation/pulsatile-pressure-v2')


def arr(path,dims):
    nx,ny,nz=dims;return np.fromfile(path,dtype='<f4').astype('f8').reshape(nz,ny,nx,19)


def fields(g,h,dt):
    f=g+ref.W;rho=f.sum(axis=-1);u=np.einsum('...q,qa->...a',f,ref.V)/rho[...,None]*(h/dt)
    return rho,u,1060*(h/dt)**2/3*(rho-1.)


def independent_step(old,dims,dt,targets):
    nx,ny,nz=dims;f=old+ref.W;stream=np.empty_like(f)
    for q,(cx,cy,cz) in enumerate(ref.V):
        v=np.roll(f[...,q],(cz,cy,cx),axis=(0,1,2))
        if cy==1:v[:,0,:]=f[:,0,:,ref.O[q]]
        if cy==-1:v[:,-1,:]=f[:,-1,:,ref.O[q]]
        stream[...,q]=v
    inner=stream[:,:,1:-1];rho=inner.sum(axis=-1);u=np.einsum('...q,qa->...a',inner,ref.V)/rho[...,None]
    def equilibrium(d,v):
        cu=np.einsum('...a,qa->...q',v,ref.V);return d[...,None]*ref.W*(1+3*cu+4.5*cu**2-1.5*np.sum(v*v,axis=-1)[...,None])
    omega=float(np.float32(1/(.5+3*(.004/1060)*dt/.0005**2)));answer=np.zeros_like(f)
    answer[:,:,1:-1]=inner-omega*(inner-equilibrium(rho,u))
    for x,adj,delta in ((0,1,targets[0]),(nx-1,nx-2,targets[1])):
        near=answer[:,:,adj];r=near.sum(axis=-1);v=np.einsum('...q,qa->...a',near,ref.V)/r[...,None]
        answer[:,:,x]=near-equilibrium(r,v)+equilibrium(np.full_like(r,1+delta),v)
    left=right=0.
    for z in range(nz):
        for y in range(ny):
            for q,(cx,cy,cz) in enumerate(ref.V):
                if 0<=y-cy<ny:
                    if cx==1:left+=f[(z-cz)%nz,y-cy,0,q]
                    if cx==-1:right+=f[(z-cz)%nz,y-cy,nx-1,q]
                if 0<=y+cy<ny:
                    if cx==-1:left-=f[z,y,1,q]
                    if cx==1:right-=f[z,y,nx-2,q]
    return answer-ref.W,stream-ref.W,float(left),float(right)


def main(root):
    result=json.loads((root/'results.json').read_text());issues=[];rows=[];runs={r['name']:r for r in result['runs']}
    if not result['passed'] or result['binary_sha256']!=ref.sha(root/'pressure-channel-gpu'):issues.append('campaign or binary')
    for p,digest in result['source_sha256'].items():
        if ref.sha(root/'sources'/p)!=digest or ref.sha(Path(p))!=digest:issues.append('source '+p)
    for key,path in [('adapter_results_sha256',ADAPTER/'results.json'),('prior_gpu_steady_sha256',STEADY/'results.json'),('prior_gpu_pulse_sha256',PULSE/'results.json')]:
        if result[key]!=ref.sha(path):issues.append('previous '+key)
    for recorded in result['summary']:
        name=recorded['name'];r=runs[name];data=r['report'];folder=root/name;dims=data['dimensions'];n=dims[0];steps=data['steps'];dt=data['timestep_s'];h=data['spacing_m'];source=ADAPTER/name
        for filename,digest in r['files'].items():
            if ref.sha(folder/filename)!=digest:issues.append('file '+name+'/'+filename)
        initial=arr(folder/'initial.f32',dims);g=arr(folder/'final.f32',dims);cpu=arr(source/'final.f32',dims)
        if name=='preflight':previous=PULSE/'preflight-vulkan';vs=ps=qs=1.
        elif name.startswith('steady-'):
            previous=STEADY/name[len('steady-'):];v,qs=base.analytical('channel',n,.2);vs=np.linalg.norm(v[:,:,1:-1]);ps=np.linalg.norm(50*(n-1-2*np.arange(1,n-1))*h)*n
        else:
            previous=PULSE/('vulkan-'+name[len('pulse-cpu-'):]);_,_,_,_,vs,ps,qs=pulse.references(n,json.loads((source/'report.json').read_text())['total_steps'])
        old=arr(previous/'final.f32',dims);rho,u,p=fields(g,h,dt);cr,cu,cp=fields(cpu,h,dt);_,gu,gp=fields(old,h,dt)
        u=u[:,:,1:-1];cu=cu[:,:,1:-1];gu=gu[:,:,1:-1];p=p[:,:,1:-1];cp=cp[:,:,1:-1];gp=gp[:,:,1:-1]
        x=data['exchanges'];cx=json.loads((source/'report.json').read_text())['exchanges'];mass0=float((initial+ref.W)[:,:,1:-1].sum()*1060*h**3);mass1=float((g+ref.W)[:,:,1:-1].sum()*1060*h**3)
        ledger=sum(e['inlet_outward_mass_kg']+e['outlet_outward_mass_kg']-e['collision_mass_change_kg'] for e in x);balance=abs(mass1-mass0+ledger)/mass0
        ledger_error=max(max(abs(e[k]-c[k]) for k in ('inlet_outward_mass_kg','outlet_outward_mass_kg','collision_mass_change_kg')) for e,c in zip(x,cx))
        flow=max(abs(x[-1]['inlet_outward_nominal_m3_s']-cx[-1]['inlet_outward_nominal_m3_s']),abs(x[-1]['outlet_outward_nominal_m3_s']-cx[-1]['outlet_outward_nominal_m3_s']))/qs
        checks={'input':ref.sha(folder/'initial.f32')==ref.sha(source/'initial.f32'),'schedule':ref.sha(folder/'schedule.f32')==ref.sha(root/(name+'-schedule.f32')),
          'cpu_velocity':float(np.linalg.norm(u-cu)/vs)<=.005 and float(np.max(abs(u-cu)))<=1e-4,'cpu_pressure':float(np.linalg.norm(p-cp)/ps)<=.01,
          'gpu_velocity':float(np.linalg.norm(u-gu)/vs)<=.005 and float(np.max(abs(u-gu)))<=1e-4,'gpu_pressure':float(np.linalg.norm(p-gp)/ps)<=.01,
          'flow':float(flow)<=.005,'ledger':balance<=1e-8 and ledger_error<=1e-11 and len(x)==steps,
          'mass':abs(mass0-data['initial_interior_mass_kg'])<=1e-12 and abs(mass1-data['final_interior_mass_kg'])<=1e-12,
          'finite':bool(np.isfinite(g).all() and np.min(g+ref.W)>0 and np.min(rho)>0),'mach':data['maximum_mach']<=.15,'resources':r['resource_passed']}
        checks={k:bool(v) for k,v in checks.items()}
        if not all(checks.values()):issues.append('case '+name)
        rows.append({'name':name,'checks':checks,'mass_balance_relative':float(balance),'max_step_exchange_difference_kg':float(ledger_error),
           'cpu_velocity_difference':float(np.linalg.norm(u-cu)/vs),'cpu_pressure_difference':float(np.linalg.norm(p-cp)/ps)})
    dims=[8,6,5];dt=.2/91;src=root/'noncubic-input';original=arr(src/'initial.f32',dims);schedule=np.fromfile(src/'schedule.f32',dtype='<f4').reshape(-1,2)
    initial_rho,initial_u,_=fields(original,.0005,dt)
    expected,stream,left,right=independent_step(original,dims,dt,schedule[0]);one=arr(root/'noncubic-vulkan-1/final.f32',dims);cone=arr(root/'noncubic-cpu-1/final.f32',dims)
    report=runs['noncubic-vulkan-1']['report'];x=report['exchanges'][0];mass=1060*.0005**3;collision=float(np.sum((one-stream)[:,:,1:-1]));
    g=arr(root/'noncubic-vulkan-70/final.f32',dims);c=arr(root/'noncubic-cpu-70/final.f32',dims);rho,u,p=fields(g,.0005,dt);cr,cu,cp=fields(c,.0005,dt)
    gr=runs['noncubic-vulkan-70']['report'];ca=runs['noncubic-cpu-70']['report'];s=lambda r,k:sum(v[k] for v in r['exchanges'])
    transfer=max(abs(s(gr,k)-s(ca,k)) for k in ('inlet_outward_mass_kg','outlet_outward_mass_kg','collision_mass_change_kg'))
    initial_mass=float((original+ref.W)[:,:,1:-1].sum()*mass);final_mass=float((g+ref.W)[:,:,1:-1].sum()*mass)
    balance=abs(final_mass-initial_mass+sum(e['inlet_outward_mass_kg']+e['outlet_outward_mass_kg']-e['collision_mass_change_kg'] for e in gr['exchanges']))/initial_mass
    scale=1060*(.0005/dt)**2/3;boundary=max(float(np.max(abs(p[:,:,0]-float(schedule[-1,0])*scale))),float(np.max(abs(p[:,:,-1]-float(schedule[-1,1])*scale))))
    nc={'nonuniform_initial':float(np.ptp(initial_rho))>1e-4 and float(np.max(abs(initial_u)))>1e-5,
       'asymmetric_schedule':bool(np.any(abs(schedule[:,0]+schedule[:,1])>1e-5)),
       'one_gpu':float(np.max(abs(one-expected)))<=2e-7,'one_cpu':float(np.max(abs(cone-expected)))<=2e-7,
       'one_transfers':max(abs(-x['inlet_outward_mass_kg']/mass-left),abs(-x['outlet_outward_mass_kg']/mass-right),abs(x['collision_mass_change_kg']/mass-collision))<=1e-5,
       'velocity':float(np.max(abs(u-cu)))<=1e-4,'pressure':float(np.max(abs(p-cp)))<=.001,'exchange':transfer<=1e-11,
       'boundary':boundary<=1e-5,'mass':balance<=1e-8,'finite':bool(np.isfinite(g).all() and np.min(g+ref.W)>0),'mach':gr['maximum_mach']<=.15,
       'same_input':ref.sha(root/'noncubic-vulkan-70/initial.f32')==ref.sha(root/'noncubic-cpu-70/initial.f32')==ref.sha(src/'initial.f32'),
       'same_schedule':ref.sha(root/'noncubic-vulkan-70/schedule.f32')==ref.sha(root/'noncubic-cpu-70/schedule.f32')==ref.sha(src/'schedule.f32')}
    nc={k:bool(v) for k,v in nc.items()}
    if not all(nc.values()):issues.append('noncubic')
    if len(rows)!=24:issues.append('archive count')
    return {'schema':'pressure-channel-gpu-independent-audit-v1','passed':not issues,'issues':issues,'cases':rows,'noncubic_checks':nc,
       'noncubic_mass_balance_relative':float(balance),'results_sha256':ref.sha(root/'results.json'),'script_sha256':ref.sha(Path(__file__)),'clinical_acceptance':False}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=main(a.input)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(r,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':r['passed'],'issues':r['issues'],'noncubic':r['noncubic_checks']}),flush=True);raise SystemExit(0 if r['passed'] else 2)
