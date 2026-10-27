#!/usr/bin/env python3
"""Independent saved-array and boundary audit of pressure-plane channel runs."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

V=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],
 [0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
O=np.array([0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17])
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')
H=.004;NU=.004/1060.;RHO=1060.;ACC=100/1060.


def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def arrays(path,n):return np.fromfile(path,dtype='<f4').reshape(n,n,n,19).astype('f8')


def reference(n):
    # Steady parabolic solution minus the transient odd-mode remainder.
    y=(np.arange(n)+.5)*H/n;odd=np.arange(1,1000,2,dtype='f8')
    e=np.exp(-NU*(odd*np.pi/H)**2*.2)
    profile=ACC*y*(H-y)/(2*NU)-4*ACC*H**2/(NU*np.pi**3)*np.sum(e[:,None]*np.sin(odd[:,None]*np.pi*y/H)/odd[:,None]**3,axis=0)
    flow=ACC*H**4/(12*NU)-8*ACC*H**4/(NU*np.pi**4)*np.sum(e/odd**4)
    return profile,float(flow)


def preflight(root,result):
    rec=result['preflight'];r=rec['report'];n=r['n'];old=arrays(root/'preflight/initial.f32',n)+W;got=arrays(root/'preflight/final.f32',n)+W
    stream=np.empty_like(old)
    for q,(cx,cy,cz) in enumerate(V):
        src=np.roll(old[...,q],(cz,cy,cx),axis=(0,1,2))
        if cy==1:src[:,0,:]=old[:,0,:,O[q]]
        if cy==-1:src[:,-1,:]=old[:,-1,:,O[q]]
        stream[...,q]=src
    src=stream[:,:,1:-1];rho=src.sum(axis=-1);u=np.einsum('...q,qa->...a',src,V)/rho[...,None]
    def eq(density,velocity):
        cu=np.einsum('...a,qa->...q',velocity,V);uu=np.sum(velocity*velocity,axis=-1)
        return density[...,None]*W*(1+3*cu+4.5*cu**2-1.5*uu[...,None])
    expected=np.zeros_like(old);expected[:,:,1:-1]=src-r['omega_f32']*(src-eq(rho,u))
    for dst,near,sgn in ((0,1,1),(n-1,n-2,-1)):
        a=expected[:,:,near];rr=a.sum(axis=-1);uv=np.einsum('...q,qa->...a',a,V)/rr[...,None]
        expected[:,:,dst]=a-eq(rr,uv)+eq(np.full_like(rr,1+sgn*r['boundary_density_delta_f32']),uv)
    left=right=0.
    for z in range(n):
        for y in range(n):
            for q,(cx,cy,cz) in enumerate(V):
                if 0<=y-cy<n:
                    if cx==1:left+=old[(z-cz)%n,y-cy,0,q]
                    if cx==-1:right+=old[(z-cz)%n,y-cy,n-1,q]
                if 0<=y+cy<n:
                    if cx==-1:left-=old[z,y,1,q]
                    if cx==1:right-=old[z,y,n-2,q]
    pop=float(np.max(abs(got-expected)));collision=float(np.sum((got-stream)[:,:,1:-1]));
    checks={'population':pop<=2e-7,'left':abs(left-r['inward_left_total_lattice'])<=1e-10,
       'right':abs(right-r['inward_right_total_lattice'])<=1e-10,'collision':abs(collision-r['collision_change_total_lattice'])<=1e-10}
    checks={key:bool(value) for key,value in checks.items()}
    return {'checks':checks,'max_population_error':pop,'left_error':float(left-r['inward_left_total_lattice']),
      'right_error':float(right-r['inward_right_total_lattice']),'collision_error':collision-r['collision_change_total_lattice']}


def audit(root):
    results_path=root/'results.json';result=json.loads(results_path.read_text());issues=[];rows=[];arrays_by_case={}
    if not result['passed'] or sha(root/'pressure-boundary')!=result['binary_sha256']:issues.append('campaign or binary')
    for path,digest in result['source_sha256'].items():
        if sha(root/'sources'/path)!=digest or sha(Path(path))!=digest:issues.append('source '+path)
    pre=preflight(root,result)
    if not all(pre['checks'].values()):issues.append('preflight')
    for run in result['runs']:
        name=run['name'];r=run['report'];n=r['n'];directory=root/name
        for path,digest in run['files'].items():
            if sha(directory/path)!=digest:issues.append('file '+name+'/'+path)
        initial=arrays(directory/'initial.f32',n)+W;final=arrays(directory/'final.f32',n)+W
        rho=final.sum(axis=-1);moment=np.einsum('...q,qa->...a',final,V);u=(moment/rho[...,None])*(r['spacing_m']/r['timestep_s'])
        profile,flow=reference(n);target=np.broadcast_to(profile[None,:,None],(n,n,n-2));axial=u[:,:,1:-1,0]
        velerr=float(np.linalg.norm(axial-target)/np.linalg.norm(target));transverse=float(np.linalg.norm(u[:,:,1:-1,1:])/np.linalg.norm(target))
        totalerr=float(np.hypot(velerr,transverse));pressure=RHO*(r['spacing_m']/r['timestep_s'])**2/3*(rho-1.)
        expected_p=50*(n-1-2*np.arange(1,n-1))*r['spacing_m'];p3=np.broadcast_to(expected_p,(n,n,n-2))
        perr=float(np.linalg.norm(pressure[:,:,1:-1]-p3)/np.linalg.norm(p3))
        mass0=float(initial[:,:,1:-1].sum());mass1=float(final[:,:,1:-1].sum())
        balance=(mass1-mass0-r['inward_left_total_lattice']-r['inward_right_total_lattice']-r['collision_change_total_lattice'])/mass0
        delta=r['boundary_density_delta_f32'];desired=np.linspace(delta,-delta,n)
        seederr=float(np.max(abs(initial.sum(axis=-1)-1-desired[None,None,:])))
        boundaryerr=float(max(np.max(abs(rho[:,:,0]-1-delta)),np.max(abs(rho[:,:,-1]-1+delta))))
        scale=r['spacing_m']**3/r['timestep_s'];qin=r['inward_left_last_lattice']*scale;qout=-r['inward_right_last_lattice']*scale
        metric=run['metrics'];checks={'velocity':abs(totalerr-metric['velocity_l2'])<=1e-10,'pressure':abs(perr-metric['pressure_l2'])<=1e-10,
          'transverse':abs(transverse-metric['transverse_l2'])<=1e-10,'flow':abs(flow-metric['reference_flow_m3_s'])<=1e-16,
          'positive':bool(np.isfinite(final).all() and np.min(final)>0 and np.min(rho)>0),
          'initial':seederr<=2e-7,'boundary':boundaryerr<=2e-7,'balance':abs(balance)<=1e-8,
          'mass':abs(mass0-r['interior_initial_mass_lattice'])<=1e-8 and abs(mass1-r['interior_final_mass_lattice'])<=1e-8,
          'outward_signs':qin>0 and qout>0,'resource':run['resource_passed']}
        if not all(checks.values()):issues.append('case '+name)
        arrays_by_case[(n,r['steps'])]=u[:,:,1:-1]
        rows.append({'name':name,'checks':checks,'velocity_l2':totalerr,'pressure_l2':perr,'inlet_m3_s':qin,'outlet_m3_s':qout,
                     'mass_balance_relative':float(balance),'boundary_density_error':boundaryerr,'seed_density_error':seederr})
    if len(rows)==5:
        v=[r['velocity_l2'] for r in rows[:3]];p=[r['pressure_l2'] for r in rows[:3]]
        profile,_=reference(16);norm=np.linalg.norm(np.broadcast_to(profile[None,:,None],(16,16,14)))
        # Reference norm is axial only, matching the benchmark's vector norm.
        difference=[float(np.linalg.norm(arrays_by_case[(16,a)]-arrays_by_case[(16,b)])/norm) for a,b in ((363,726),(726,1452))]
        if not(v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25 and p[0]>p[1]>p[2] and difference[1]<=.02 and difference[1]<=difference[0]):issues.append('refinement')
    else:issues.append('incomplete runs');difference=[]
    return {'schema':'pressure-boundary-independent-audit-v1','passed':not issues,'issues':issues,'preflight':pre,'runs':rows,
        'time_differences':difference,'results_sha256':sha(results_path),'binary_sha256':sha(root/'pressure-boundary'),
        'script_sha256':sha(Path(__file__)),'clinical_acceptance':False}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=audit(a.input);a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues'],'preflight':result['preflight']}),flush=True)
    raise SystemExit(0 if result['passed'] else 2)
