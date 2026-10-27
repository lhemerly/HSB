#!/usr/bin/env python3
"""Independent continuous-ODE reference and fixed moving-scalar refinement."""
import hashlib,json,math,resource,shutil,subprocess,time
from pathlib import Path
import numpy as np
ROOT=Path('data/moving-flux-gross-refinement-v1')

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def reference_coefficients():
    p=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1],[0,0,-1]],dtype=float);d=np.column_stack((p[:,0],-.5*p[:,1],np.full(5,.1)));cells=[(0,1,2,3),(0,2,1,4)]
    faces=sorted({tuple(sorted(c[j] for j in range(4) if j!=omit)) for c in cells for omit in range(4)});results=[]
    for face in faces:
        owners=[i for i,c in enumerate(cells) if set(face).issubset(c)];owner=min(owners);other=max(owners) if len(owners)==2 else None;op=next(i for i in cells[owner] if i not in face)
        x=p[list(face)];dx=d[list(face)];norm=np.cross(x[1]-x[0],x[2]-x[0]);sign=-1. if norm.dot(p[op]-x[0])>0 else 1.;physical=sign*norm[2]*.106/2
        def rel(t):
            y=x+dx*t;return physical-sign*np.dot(dx.mean(axis=0),np.cross(y[1]-y[0],y[2]-y[0]))/2
        nodes=np.array([0.,1/3,1.]);co=np.linalg.solve(np.stack([np.ones(3),nodes,nodes**2],axis=1),np.array([rel(t) for t in nodes]));results.append((owner,other,*map(float,co)))
    return results

def integrate_reference(n,faces):
    state=[1/6,2/6,0.];dt=1/n
    def rhs(t,y):
        volume=(1+t)*(1-.5*t)/6; c=(y[0]/volume,y[1]/volume);out=[0.,0.,0.]
        for owner,other,a,b,cc in faces:
            flow=(cc*t+b)*t+a;donor=c[owner] if flow>=0 else (c[other] if other is not None else 3.);m=flow*donor;out[owner]-=m
            if other is None:out[2]+=m
            else:out[other]+=m
        return out
    def add(a,b,k):return [x+k*y for x,y in zip(a,b)]
    for i in range(n):
        t=i*dt;k1=rhs(t,state);k2=rhs(t+dt/2,add(state,k1,dt/2));k3=rhs(t+dt/2,add(state,k2,dt/2));k4=rhs(t+dt,add(state,k3,dt));state=[v+dt*(a+2*b+2*c+e)/6 for v,a,b,c,e in zip(state,k1,k2,k3,k4)]
    return {'steps':n,'concentration':[state[0]*6,state[1]*6],'boundary':state[2],'balance':state[0]+state[1]+state[2]-.5}

def main():
    ROOT.mkdir(parents=True,exist_ok=False);start=time.monotonic();binary=ROOT/'moving_flux_gross_refinement';shutil.copy2('target/release/examples/moving_flux_gross_refinement',binary)
    paths=[Path(p) for p in ['Cargo.lock','docs/moving-flux-gross-refinement-plan.md','scripts/audit_moving_flux_gross_refinement.py','crates/hemo-fields/examples/moving_flux_gross_refinement.rs','crates/hemo-fields/src/moving_flux.rs','crates/hemo-fields/tests/moving_flux.rs']];sources={str(p):sha(p) for p in paths}
    for p in paths:
        dest=ROOT/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    faces=reference_coefficients();refs=[integrate_reference(n,faces) for n in [16384,32768]];refdiff=max(abs(a-b) for a,b in zip(refs[0]['concentration'],refs[1]['concentration']));gates={'independent_reference_refinement':refdiff<=1e-8,'independent_reference_balance':all(abs(r['balance'])<=1e-10 for r in refs)}
    runs=[]
    for n in [1,2,4,8,16,32,64,128]:
        path=ROOT/f'run-{n}.json';err=ROOT/f'run-{n}.stderr';p=subprocess.run([str(binary),str(n)],capture_output=True,text=True,timeout=120);path.write_text(p.stdout);err.write_text(p.stderr)
        row={'substeps':n,'exit_code':p.returncode,'stdout_sha256':sha(path),'stderr_sha256':sha(err)}
        if p.returncode==0:
            data=json.loads(p.stdout);row['data']=data;row['maximum_concentration_error']=max(abs(a-b) for a,b in zip(data['final_concentrations'],refs[-1]['concentration']))
        runs.append(row)
    gates['all_runs_complete']=all(r['exit_code']==0 for r in runs)
    gates['mass_and_nonnegative']=gates['all_runs_complete'] and all(abs(r['data']['global_balance_error'])<=1e-12 and abs(r['data']['maximum_step_balance_error'])<=1e-12 and all(math.isfinite(x) and x>=0 for x in r['data']['final_concentrations']) and r['data']['maximum_gross_cfl']<=1 for r in runs)
    if gates['all_runs_complete']:
        errors=[r['maximum_concentration_error'] for r in runs[-4:]];gates['late_refinement']=all(a>b for a,b in zip(errors,errors[1:])) and errors[-3]/errors[-2]>=1.3 and errors[-2]/errors[-1]>=1.3;gates['fine_accuracy']=errors[-1]<=.01
    else:gates['late_refinement']=gates['fine_accuracy']=False
    assert all(sha(p)==h and sha(ROOT/'sources'/p)==h for p,h in sources.items())
    result={'schema':'moving-flux-gross-refinement-v1','passed':all(gates.values()),'gates':gates,'failed_gates':[k for k,v in gates.items() if not v],'reference':refs,'reference_max_difference':refdiff,'runs':runs,'source_sha256':sources,'binary_sha256':sha(binary),'wall_seconds':time.monotonic()-start,'child_max_rss_kib':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'clinical_validation':False,'scope':'two synthetic moving cells; first-order prescribed-flux scalar model'}
    with Path('docs/evidence/moving-flux-gross-refinement.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'failed_gates':result['failed_gates'],'reference_difference':refdiff,'rows':[(r['substeps'],r['exit_code'],r.get('maximum_concentration_error')) for r in runs],'wall_seconds':result['wall_seconds']}))
    return 0 if result['passed'] else 2
if __name__=='__main__':raise SystemExit(main())
