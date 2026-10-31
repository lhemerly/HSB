#!/usr/bin/env python3
"""Independently assemble and solve the specified stabilized Stokes equations."""
import json,sys
from pathlib import Path
import numpy as np

def audit(data):
    assert data['schema']=='tetra-stokes-manufactured-v1';p=np.asarray(data['vertices'],dtype=float);t=np.asarray(data['cells'],dtype=int);n=len(p);dim=4*n;rho=data['rho'];mu=data['mu'];dt=data['dt'];alpha=data['alpha'];a=np.zeros((dim,dim));b=np.zeros(dim);old=np.array(data['initial_velocity']);f=np.array(data['body_force']);weak=np.zeros(n);maxdiv=0.
    for cell in t:
        xyz=p[cell];basis=np.column_stack((np.ones(4),xyz));inverse=np.linalg.inv(basis);g=inverse[1:,:].T;volume=abs(np.linalg.det(basis))/6;h=max(np.linalg.norm(xyz[i]-xyz[j]) for i in range(4) for j in range(i+1,4));tau=alpha*h*h/mu
        mass=volume*(np.ones((4,4))+np.eye(4))/20;stiff=mu*volume*g@g.T;ps=tau*volume*g@g.T
        for i,I in enumerate(cell):
            for j,J in enumerate(cell):
                a[3*n+I,3*n+J]+=ps[i,j]
                for k in range(3):
                    a[3*I+k,3*J+k]+=rho/dt*mass[i,j]+stiff[i,j]
                    a[3*I+k,3*n+J]-=volume*g[i,k]/4
                    a[3*n+I,3*J+k]+=volume*g[j,k]/4+tau*rho*volume*g[i,k]/(4*dt)
                    b[3*I+k]+=mass[i,j]*(rho/dt*old[J,k]+f[J,k])
                    b[3*n+I]+=tau*volume*g[i,k]*(rho/dt*old[J,k]+f[J,k])/4
        vel=np.array(data['velocity'])[cell];div=float(np.sum(vel*g));maxdiv=max(maxdiv,abs(div));weak[cell]+=volume*div/4
    fixed=[(3*i+k,data['boundary_velocity'][j][k]) for j,i in enumerate(data['boundary_vertices']) for k in range(3)]+[(3*n+data['gauge'],0.)]
    for i,v in fixed:
        b-=a[:,i]*v;a[:,i]=0.;a[i,:]=0.;a[i,i]=1.;b[i]=v
    row=np.max(np.abs(a),axis=1);assert np.all(row>0);a/=row[:,None];b/=row;solution=np.linalg.solve(a,b)
    actual=np.r_[np.asarray(data['velocity']).reshape(-1),np.asarray(data['pressure'])];delta=np.max(np.abs(solution-actual));actual_u=np.asarray(data['velocity']);ref_u=np.asarray(data['exact_velocity']);actual_p=np.asarray(data['pressure']);ref_p=np.asarray(data['exact_pressure']);velocity_error=np.linalg.norm(actual_u-ref_u)/np.linalg.norm(ref_u);pressure_error=np.linalg.norm(actual_p-ref_p)/np.linalg.norm(ref_p)
    assert abs(maxdiv-data['diagnostics']['maximum_cell_divergence'])<1e-9 and abs(np.max(np.abs(weak))-data['diagnostics']['maximum_weak_divergence'])<1e-9
    return {'n':data['n'],'dofs':dim,'independent_max_absolute_difference':float(delta),'velocity_error':float(velocity_error),'pressure_error':float(pressure_error),'maximum_cell_divergence_per_s':float(maxdiv),'maximum_weak_divergence_m3_s':float(np.max(np.abs(weak))),'algebraic_residual':data['diagnostics']['algebraic_residual']}
def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);cases=[audit(json.loads((root/f'case-{n}.json').read_text())) for n in (2,3,4)]
    checks={'independent_solution':all(c['independent_max_absolute_difference']<=1e-8 for c in cases),'velocity_refines':all(a['velocity_error']>b['velocity_error'] for a,b in zip(cases,cases[1:])),'pressure_refines':all(a['pressure_error']>b['pressure_error'] for a,b in zip(cases,cases[1:])),'fine_velocity':cases[-1]['velocity_error']<=.30,'fine_pressure':cases[-1]['pressure_error']<=.50,'algebraic_residual':all(c['algebraic_residual']<=1e-10 for c in cases)}
    result={'schema':'tetra-stokes-manufactured-audit-v1','audit_integrity':'passed','scientific_status':'passed' if all(checks.values()) else 'failed','checks':checks,'cases':cases,'limitations':'One synthetic manufactured backward-Euler Stokes step; no advection, traction outlets, moving mesh, anatomical or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
