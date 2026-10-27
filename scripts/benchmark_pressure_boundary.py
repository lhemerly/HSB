#!/usr/bin/env python3
"""Bounded CPU pressure-plane experiment with independent preflight and checks."""
import argparse
import json
import shutil
import time
from pathlib import Path

import numpy as np
import benchmark_direct_flow as reference
import validate_synthetic_shunt as bounded

C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],
 [0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]],dtype=int)
OPP=[0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype=np.float32).astype('f8')
CASES=((8,91),(16,363),(32,1450),(16,726),(16,1452))


def moments(g):
    f=g+W;rho=f.sum(axis=-1);u=np.einsum('...q,qa->...a',f,C)/rho[...,None]
    return rho,u


def equilibrium(rho,u):
    cu=np.einsum('...a,qa->...q',u,C);usq=np.sum(u*u,axis=-1)
    return rho[...,None]*W*(1+3*cu+4.5*cu*cu-1.5*usq[...,None])


def one_step(old,n,omega,pdelta):
    f=old+W;streamed=np.zeros_like(f);left=right=0.
    for z in range(n):
        for y in range(n):
            for x in range(1,n-1):
                for q,(cx,cy,cz) in enumerate(C):
                    sy=y-cy;blocked=sy<0 or sy>=n
                    v=f[z,y,x,OPP[q]] if blocked else f[(z-cz)%n,sy,x-cx,q]
                    streamed[z,y,x,q]=v
                    if not blocked and x==1 and cx==1:left+=v
                    if not blocked and x==n-2 and cx==-1:right+=v
                    if 0<=y+cy<n and x==1 and cx==-1:left-=f[z,y,x,q]
                    if 0<=y+cy<n and x==n-2 and cx==1:right-=f[z,y,x,q]
    interior=streamed[:,:,1:-1];rho=interior.sum(axis=-1);u=np.einsum('...q,qa->...a',interior,C)/rho[...,None]
    out=np.zeros_like(f);out[:,:,1:-1]=interior-omega*(interior-equilibrium(rho,u))
    for xb,xi,delta in ((0,1,pdelta),(n-1,n-2,-pdelta)):
        near=out[:,:,xi];rho=near.sum(axis=-1);u=np.einsum('...q,qa->...a',near,C)/rho[...,None]
        target=np.full_like(rho,1.+delta)
        out[:,:,xb]=equilibrium(target,u)+near-equilibrium(rho,u)
    return out-W,streamed-W,left,right


def load(path,n):
    return np.fromfile(path,dtype='<f4').astype('f8').reshape(n,n,n,19)


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    paths=[Path(p) for p in ('docs/direct-flow-pressure-boundary-plan.md','HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock',
        'scripts/benchmark_pressure_boundary.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-3d'):
        paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):bounded.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','pressure_boundary_cpu','--locked','--offline']
    b=bounded.execute(build,out/'build.stdout',out/'build.stderr',start+1800)
    if b['exit_code'] or not b['resource_passed']:raise RuntimeError('build failed')
    exe=out/'pressure-boundary';shutil.copy2('target/release/examples/pressure_boundary_cpu',exe)
    def run(name,n,steps,kind):
        target=out/name;rec=bounded.execute([str(exe),str(n),str(steps),kind,str(target)],out/(name+'.stdout'),out/(name+'.stderr'),start+1800)
        rec['name']=name;rec['report']=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None
        rec['files']={p.name:bounded.sha(p) for p in target.iterdir() if p.is_file()} if target.exists() else {}
        return rec
    pre=run('preflight',8,1,'preflight');prechecks={};rows=[];arrays={};issues=[]
    if pre['exit_code']==0 and pre['resource_passed'] and pre['report']:
        r=pre['report'];old=load(out/'preflight/initial.f32',8);got=load(out/'preflight/final.f32',8)
        expected,streamed,left,right=one_step(old,8,r['omega_f32'],r['boundary_density_delta_f32'])
        collision=float(np.sum((got-streamed)[:,:,1:-1]));maxerr=float(np.max(abs(got-expected)))
        left=float(left);right=float(right)
        prechecks={'population':maxerr<=2e-7,'left_transfer':abs(left-r['inward_left_total_lattice'])<=1e-10,
           'right_transfer':abs(right-r['inward_right_total_lattice'])<=1e-10,
           'collision':abs(collision-r['collision_change_total_lattice'])<=1e-10}
        pre['audit']={'checks':prechecks,'max_population_error':maxerr,'left':left,'right':right,'collision':collision}
    if not prechecks or not all(prechecks.values()):issues.append('independent preflight failed')
    if not issues:
        for n,steps in CASES:
            name=f'channel-{n}-{steps}';runrow=run(name,n,steps,'physical');rows.append(runrow)
            if runrow['exit_code'] or not runrow['resource_passed'] or not runrow['report']:
                issues.append('run '+name);continue
            r=runrow['report'];g=load(out/name/'final.f32',n);rho,u=moments(g);u=u*(r['spacing_m']/r['timestep_s']);
            analytical,flow=reference.analytical('channel',n,0.2);part=u[:,:,1:-1];target=analytical[:,:,1:-1]
            unorm=np.linalg.norm(target);verr=float(np.linalg.norm(part-target)/unorm)
            transverse=float(np.linalg.norm(part[...,1:])/unorm)
            pressure=1060.*(r['spacing_m']/r['timestep_s'])**2/3*(rho-1.)
            exact=(50.*(n-1-2*np.arange(n))*r['spacing_m'])[None,None,:]
            perr=float(np.linalg.norm(pressure[:,:,1:-1]-exact[:,:,1:-1])/np.linalg.norm(np.broadcast_to(exact[:,:,1:-1],pressure[:,:,1:-1].shape)))
            scale=r['spacing_m']**3/r['timestep_s'];qin=r['inward_left_last_lattice']*scale;qout=-r['inward_right_last_lattice']*scale
            storage=r['interior_final_mass_lattice']-r['interior_initial_mass_lattice']
            residual=storage-r['inward_left_total_lattice']-r['inward_right_total_lattice']-r['collision_change_total_lattice']
            finite=bool(np.isfinite(g).all() and np.min(g+W)>0 and np.isfinite(rho).all() and np.min(rho)>0 and np.isfinite(u).all())
            runrow['metrics']={'velocity_l2':verr,'pressure_l2':perr,'transverse_l2':transverse,
                'inlet_flow_m3_s':qin,'outlet_flow_m3_s':qout,'reference_flow_m3_s':flow,
                'inlet_flow_relative_error':abs(qin-flow)/flow,'outlet_flow_relative_error':abs(qout-flow)/flow,
                'mass_balance_relative':abs(residual)/r['interior_initial_mass_lattice'],'finite_positive':finite,'mach':r['maximum_mach']}
            arrays[(n,steps)]=part
            print(json.dumps({'case':name,'metrics':runrow['metrics']}),flush=True)
    gates={}
    if len(rows)==5 and all('metrics' in r for r in rows):
        grid=[x['metrics'] for x in rows[:3]];v=[x['velocity_l2'] for x in grid];p=[x['pressure_l2'] for x in grid]
        refu,_=reference.analytical('channel',16,0.2);norm=np.linalg.norm(refu[:,:,1:-1]);
        differences=[float(np.linalg.norm(arrays[(16,a)]-arrays[(16,b)])/norm) for a,b in ((363,726),(726,1452))]
        gates={'finite_mass_mach':all(x['metrics']['finite_positive'] and x['metrics']['mach']<=.15 and x['metrics']['mass_balance_relative']<=1e-8 for x in rows),
          'fine_accuracy':v[-1]<=.05 and p[-1]<=.1 and grid[-1]['transverse_l2']<=.01 and grid[-1]['inlet_flow_relative_error']<=.1 and grid[-1]['outlet_flow_relative_error']<=.1,
          'velocity_refinement':v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25,
          'pressure_refinement':p[0]>p[1]>p[2],'time_sensitivity':differences[1]<=.02 and differences[1]<=differences[0]}
    else:differences=[];gates={'complete':False}
    checks={'preflight':bool(prechecks) and all(prechecks.values()),'runs_complete':len(rows)==5 and all('metrics' in r for r in rows),
       'declared_gates':bool(gates) and all(gates.values()),'source_unchanged':all(bounded.sha(p)==h for p,h in hashes.items()),
       'campaign_resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
    result={'schema':'pressure-boundary-cpu-experiment-v1','passed':all(checks.values()),'checks':checks,'gates':gates,'issues':issues,
       'time_differences':differences,'preflight':pre,'runs':rows,'source_sha256':hashes,'binary_sha256':bounded.sha(exe),'build':b,
       'wall_s':time.monotonic()-start,'gpu_tested':False,'original_beltrami_still_failed':True,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'issues':issues,'time_differences':differences}),flush=True)
    return result['passed']


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    raise SystemExit(0 if main(args.output) else 2)
