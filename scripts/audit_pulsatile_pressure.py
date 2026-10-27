#!/usr/bin/env python3
"""Independent modal, finite-difference and saved-array pulsatile-flow audit."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
import audit_pressure_boundary as independent

CPU=Path('data/direct-flow-validation/pressure-boundary-v2')
H=.004;NU=.004/1060.;A=100./1060.;OMEGA=2*math.pi/.16
CASES=((8,91),(16,363),(32,1450),(16,726),(16,1452))


def phases(total):return [math.floor(total*k/4+.5) for k in (1,2,3,4)]


def exact(n,t):
    # Complex convolution form is algebraically independent of the campaign's real formula.
    m=np.arange(1,4000,2,dtype='f8');decay=NU*(m*np.pi/H)**2
    coeff=4*A/(m*np.pi)*np.real((np.exp(1j*OMEGA*t)-np.exp(-decay*t))/(decay+1j*OMEGA))
    y=(np.arange(n)+.5)*H/n;profile=np.sum(coeff[:,None]*np.sin(m[:,None]*np.pi*y/H),axis=0)
    return profile,float(H**2*np.sum(coeff*2/(m*np.pi)))


def reference(n,total):
    dt=.2/total;st=phases(total);p=[exact(n,s*dt)[0] for s in st];q=[exact(n,(s-.5)*dt)[1] for s in st]
    ps=[50*(n-1-2*np.arange(1,n-1))*H/n*math.cos(OMEGA*s*dt) for s in st]
    return st,p,q,ps,max(float(np.linalg.norm(v)*math.sqrt(n*(n-2))) for v in p),max(float(np.linalg.norm(v)*n) for v in ps),max(abs(v) for v in q)


def fd_reference(times):
    # 511 interior finite-difference points, diagonalized discrete Laplacian,
    # Crank-Nicolson in time. This does not use the continuum modal formula.
    count=512;dx=H/count;mode=np.arange(1,count);nodes=np.arange(1,count)
    sine=np.sin(np.pi*mode[:,None]*nodes[None,:]/count)
    forcing=(2/count)*A*np.sum(sine,axis=1)
    lam=4*NU/dx**2*np.sin(np.pi*mode/(2*count))**2
    amplitudes=np.zeros(count-1);now=0.;base=.2/8192;output={}
    for target in sorted(set(times)):
        while now<target:
            h=min(base,target-now);denom=1+.5*h*lam
            amplitudes=((1-.5*h*lam)*amplitudes+.5*h*forcing*(math.cos(OMEGA*now)+math.cos(OMEGA*(now+h))))/denom
            now+=h
        u=sine.T@amplitudes
        sampled=u[(2*np.arange(32)+1)*8-1]
        output[target]=(sampled,float(H*dx*np.sum(u)))
    return output


def preflight(root,result,kind):
    name='preflight-'+kind;row=result['preflight'][kind];r=row['report'];n=8
    initial=independent.arrays(root/name/'initial.f32',n)+independent.W;final=independent.arrays(root/name/'final.f32',n)+independent.W
    streamed=np.empty_like(initial)
    for q,(cx,cy,cz) in enumerate(independent.V):
        v=np.roll(initial[...,q],(cz,cy,cx),axis=(0,1,2))
        if cy==1:v[:,0,:]=initial[:,0,:,independent.O[q]]
        if cy==-1:v[:,-1,:]=initial[:,-1,:,independent.O[q]]
        streamed[...,q]=v
    source=streamed[:,:,1:-1];rho=source.sum(axis=-1);u=np.einsum('...q,qa->...a',source,independent.V)/rho[...,None]
    def eq(d,u):
        cu=np.einsum('...a,qa->...q',u,independent.V)
        return d[...,None]*independent.W*(1+3*cu+4.5*cu**2-1.5*np.sum(u*u,axis=-1)[...,None])
    expected=np.zeros_like(initial);expected[:,:,1:-1]=source-r['omega_f32']*(source-eq(rho,u))
    target=float(np.fromfile(root/name/'pressure_schedule.f32',dtype='<f4')[0])
    for dst,adj,sgn in ((0,1,1),(n-1,n-2,-1)):
        a=expected[:,:,adj];d=a.sum(axis=-1);v=np.einsum('...q,qa->...a',a,independent.V)/d[...,None]
        expected[:,:,dst]=a-eq(d,v)+eq(np.full_like(d,1+sgn*target),v)
    left=right=0.
    for z in range(n):
        for y in range(n):
            for q,(cx,cy,cz) in enumerate(independent.V):
                if 0<=y-cy<n:
                    if cx==1:left+=initial[(z-cz)%n,y-cy,0,q]
                    if cx==-1:right+=initial[(z-cz)%n,y-cy,n-1,q]
                if 0<=y+cy<n:
                    if cx==-1:left-=initial[z,y,1,q]
                    if cx==1:right-=initial[z,y,n-2,q]
    if kind=='cpu':record=np.array([r['inward_left_total_lattice'],r['inward_right_total_lattice'],r['collision_change_total_lattice']])
    else:record=np.fromfile(root/name/'ledger.f32',dtype='<f4').astype('f8').reshape(1,r['groups_per_step'],4).sum(axis=(0,1))[:3]
    collision=float(np.sum((final-streamed)[:,:,1:-1]));pop=float(np.max(abs(final-expected)))
    return {'population_error':pop,'left_error':float(record[0]-left),'right_error':float(record[1]-right),'collision_error':float(record[2]-collision),
        'passed':bool(pop<=2e-7 and abs(record[0]-left)<=1e-5 and abs(record[1]-right)<=1e-5 and abs(record[2]-collision)<=1e-5)}


def main(root):
    result=json.loads((root/'results.json').read_text());prior=json.loads((CPU/'results.json').read_text());issues=[];rows=[];fields={};metrics={}
    if not result['passed'] or result['cpu_previous_sha256']!=independent.sha(CPU/'results.json'):issues.append('campaign or CPU provenance')
    for name,digest in result['binary_sha256'].items():
        if independent.sha(root/('pulsatile-'+name))!=digest:issues.append('binary '+name)
    for path,digest in result['source_sha256'].items():
        if independent.sha(root/'sources'/path)!=digest or independent.sha(Path(path))!=digest:issues.append('source '+path)
    pre={kind:preflight(root,result,kind) for kind in ('cpu','vulkan')}
    if not all(x['passed'] for x in pre.values()):issues.append('preflight')
    runs={r['name']:r for r in result['runs']};old={(r['report']['n'],r['report']['steps']):r for r in prior['runs']}
    for n,total in CASES:
        st,profiles,flows,pressures,vs,ps,qs=reference(n,total);dt=.2/total
        d0=old[(n,total)]['report']['boundary_density_delta_f32']
        schedule=np.array([d0*math.cos(2*math.pi*(k+1)*dt/.16) for k in range(total)],dtype='<f4')
        for j,step in enumerate(st):
            for kind in ('cpu','vulkan'):
                name=f'{kind}-{n}-{total}-{step}';run=runs[name];r=run['report'];folder=root/name
                for filename,digest in run['files'].items():
                    if independent.sha(folder/filename)!=digest:issues.append('file '+name+'/'+filename)
                initial=independent.arrays(folder/'initial.f32',n)+independent.W;final=independent.arrays(folder/'final.f32',n)+independent.W
                rho=final.sum(axis=-1);u=np.einsum('...q,qa->...a',final,independent.V)/rho[...,None]*(r['spacing_m']/r['timestep_s']);u=u[:,:,1:-1]
                target=np.zeros_like(u);target[...,0]=profiles[j][None,:,None];p=1060.*(r['spacing_m']/r['timestep_s'])**2/3*(rho[:,:,1:-1]-1.)
                if kind=='cpu':
                    totals=np.array([r['inward_left_total_lattice'],r['inward_right_total_lattice'],r['collision_change_total_lattice']]);last=np.array([r['inward_left_last_lattice'],r['inward_right_last_lattice']])
                else:
                    led=np.fromfile(folder/'ledger.f32',dtype='<f4').astype('f8').reshape(step,r['groups_per_step'],4)
                    totals=led[:,:,:3].sum(axis=(0,1));last=led[-1,:,:2].sum(axis=0)
                m0=float(initial[:,:,1:-1].sum());m1=float(final[:,:,1:-1].sum());balance=abs(m1-m0-totals.sum())/m0
                qin=float(last[0]*(r['spacing_m']**3/r['timestep_s']));qout=float(-last[1]*(r['spacing_m']**3/r['timestep_s']))
                computed={'velocity_error':float(np.linalg.norm(u-target)/vs),'pressure_error':float(np.linalg.norm(p-pressures[j][None,None,:])/ps),
                  'transverse_error':float(np.linalg.norm(u[...,1:])/vs),'flow_in_error':abs(qin-flows[j])/qs,'flow_out_error':abs(qout-flows[j])/qs,
                  'flow_in_m3_s':qin,'flow_out_m3_s':qout,'reference_flow_m3_s':flows[j],'mass_balance_relative':float(balance)}
                recorded=result['metrics'][name];differences={key:abs(recorded[key]-val) for key,val in computed.items()}
                actual=np.fromfile(folder/'pressure_schedule.f32',dtype='<f4');match=bool(np.array_equal(actual,schedule[:step]))
                checks={'metrics':max(differences.values())<=1e-9,'schedule':match,
                   'input':independent.sha(folder/'initial.f32')==independent.sha(CPU/f'channel-{n}-{total}/initial.f32'),
                   'finite':bool(np.isfinite(final).all() and np.min(final)>0 and np.min(rho)>0),'mass':balance<=1e-8,'mach':r['maximum_mach']<=.15,
                   'resources':run['resource_passed']}
                checks={key:bool(value) for key,value in checks.items()}
                if not all(checks.values()):issues.append('case '+name)
                rows.append({'name':name,'checks':checks,'metrics':computed});fields[name]=(u,p);metrics[name]=computed
            cn=f'cpu-{n}-{total}-{step}';gn=f'vulkan-{n}-{total}-{step}';uc,pc=fields[cn];ug,pg=fields[gn]
            pair={'velocity':float(np.linalg.norm(uc-ug)/vs),'velocity_max_m_s':float(np.max(abs(uc-ug))),
                'pressure':float(np.linalg.norm(pc-pg)/ps),'flow_in':abs(metrics[cn]['flow_in_m3_s']-metrics[gn]['flow_in_m3_s'])/qs,
                'flow_out':abs(metrics[cn]['flow_out_m3_s']-metrics[gn]['flow_out_m3_s'])/qs}
            if not(pair['velocity']<=.005 and pair['velocity_max_m_s']<=1e-4 and pair['pressure']<=.01 and pair['flow_in']<=.005 and pair['flow_out']<=.005
              and independent.sha(root/cn/'pressure_schedule.f32')==independent.sha(root/gn/'pressure_schedule.f32')):issues.append('parity '+cn)
    for kind in ('cpu','vulkan'):
        grids=[]
        for n,total in CASES[:3]:
            st,_,flows,_,vs,_,qs=reference(n,total);values=[metrics[f'{kind}-{n}-{total}-{s}'] for s in st]
            signs=[m for m in values if abs(m['reference_flow_m3_s'])>=.1*qs]
            ok=all(math.copysign(1,m['flow_in_m3_s'])==math.copysign(1,m['reference_flow_m3_s'])==math.copysign(1,m['flow_out_m3_s']) for m in signs)
            ok=ok and min(m['reference_flow_m3_s'] for m in signs)<0<max(m['reference_flow_m3_s'] for m in signs)
            grids.append({'velocity':max(m['velocity_error'] for m in values),'pressure':max(m['pressure_error'] for m in values),
                'flow':max(max(m['flow_in_error'],m['flow_out_error']) for m in values),'transverse':max(m['transverse_error'] for m in values),'signs':ok})
        v=[g['velocity'] for g in grids];p=[g['pressure'] for g in grids];vs=reference(16,363)[4]
        d=[float(np.linalg.norm(fields[f'{kind}-16-{a}-{a}'][0]-fields[f'{kind}-16-{b}-{b}'][0])/vs) for a,b in ((363,726),(726,1452))]
        if not(v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25 and p[0]>p[1]>p[2] and v[-1]<=.2 and p[-1]<=.25
            and grids[-1]['flow']<=.2 and grids[-1]['transverse']<=.02 and all(g['signs'] for g in grids) and d[1]<=.02 and d[1]<=d[0]):issues.append('physics '+kind)
    n,total=32,1450;dt=.2/total;st=phases(total);times=[s*dt for s in st]+[(s-.5)*dt for s in st];fd=fd_reference(times)
    vs=reference(n,total)[4]/math.sqrt(n*(n-2));qs=reference(n,total)[6]
    fd_errors=[]
    for s in st:
        t=s*dt;mid=(s-.5)*dt;exact_profile,_=exact(n,t);_,exact_flow=exact(n,mid)
        fd_errors.append({'velocity':float(np.linalg.norm(fd[t][0]-exact_profile)/vs),'flow':abs(fd[mid][1]-exact_flow)/qs})
    if any(x['velocity']>1e-3 or x['flow']>1e-3 for x in fd_errors):issues.append('independent reference convergence')
    return {'schema':'pulsatile-pressure-independent-audit-v1','passed':not issues,'issues':issues,'preflight':pre,'runs':rows,
       'finite_difference_reference_errors':fd_errors,'results_sha256':independent.sha(root/'results.json'),'script_sha256':independent.sha(Path(__file__)),
       'clinical_acceptance':False}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=main(a.input)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(r,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':r['passed'],'issues':r['issues'],'finite_difference_reference_errors':r['finite_difference_reference_errors']}),flush=True)
    raise SystemExit(0 if r['passed'] else 2)
