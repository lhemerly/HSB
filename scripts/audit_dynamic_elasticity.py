#!/usr/bin/env python3
"""Independent dense tetrahedral assembly and Newmark trajectory audit."""
import json,sys
from pathlib import Path
import numpy as np

def main():
    case_path=Path(sys.argv[1]);out=Path(sys.argv[2]);r=json.loads(case_path.read_text());assert r['schema']=='dynamic-elasticity-fixture-v1'
    points=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1],[1,1,1]],float);cells=[[0,1,2,3],[1,2,3,4]];fixed=[0,1,2,5,6]
    assert np.array_equal(points,np.array(r['vertices'])) and r['cells']==cells and sorted(v*3+a for v,a in r['fixed'])==fixed
    E=1e6;nu=.3;rho=1000.;dt=.001;steps=50
    assert (r['young_pa'],r['poisson'],r['density'],r['dt'],r['steps'])==(E,nu,rho,dt,steps)
    lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu));K=np.zeros((15,15));mass=np.zeros(5)
    for ids in cells:
        xyz=points[ids]; affine=np.column_stack((np.ones(4),xyz)); coeff=np.linalg.inv(affine);grad=coeff[1:,:].T
        volume=abs(np.linalg.det(affine))/6;assert volume>0
        for i,vi in enumerate(ids):
            mass[vi]+=rho*volume/4
            for j,vj in enumerate(ids):
                for a in range(3):
                    for b in range(3):
                        K[3*vi+a,3*vj+b]+=volume*(lam*grad[i,a]*grad[j,b]+mu*(a==b)*np.dot(grad[i],grad[j])+mu*grad[i,b]*grad[j,a])
    assert np.max(abs(mass-np.array(r['lumped_mass'])))<1e-12
    assert np.max(abs(K-K.T))<1e-9
    free=np.array([i for i in range(15) if i not in fixed]);M=np.repeat(mass,3);A=np.diag(M[free])+dt**2/4*K[np.ix_(free,free)]
    u=np.zeros((5,3));v=np.zeros((5,3))
    for i in range(1,5):
        for axis in range(3):u[i,axis]=(i*3+axis+1)*1e-6;v[i,axis]=(i-2)*(axis-1)*1e-4
    u=u.ravel();v=v.ravel();u[fixed]=0;v[fixed]=0
    def forces(step):return np.array([[(i-1.5)*(axis-.5)*(.02+step*.001) for axis in range(3)] for i in range(5)]).ravel()
    f=forces(0);acc=np.zeros(15);acc[free]=(f-K@u)[free]/M[free]
    def energy(u,v):return .5*np.dot(M*v,v)+.5*np.dot(u,K@u)
    e0=energy(u,v);work_total=0.;maxima={'displacement_m':0.,'velocity_m_s':0.,'acceleration_m_s2':0.,'reaction_n':0.,'work_j':0.,'force_residual_n':0.,'cumulative_energy_residual_j':0.}
    frames=r['frames'];assert len(frames)==steps+1
    def diff(field,target):return float(np.max(np.abs(np.array(field).ravel()-target)))
    def update(k,v):maxima[k]=max(maxima[k],float(v))
    for step,row in enumerate(frames):
        if step:
            nextf=forces(step);pred=u+dt*v+dt**2/4*acc;rhs=nextf-K@pred
            nextacc=np.zeros(15);nextacc[free]=np.linalg.solve(A,rhs[free]);nextu=pred+dt**2/4*nextacc;nextv=v+dt/2*(acc+nextacc)
            work=float(np.dot((f+nextf)/2,nextu-u));work_total+=work
            reaction=K@nextu-nextf;reaction[free]=0
            update('reaction_n',diff(row['reaction'],reaction));update('work_j',abs(row['work']-work))
            u,v,acc,f=nextu,nextv,nextacc,nextf
        assert abs(row['time']-step*dt)<1e-12
        update('displacement_m',diff(row['displacement'],u));update('velocity_m_s',diff(row['velocity'],v));update('acceleration_m_s2',diff(row['acceleration'],acc));assert diff(row['force'],f)<1e-14
        # Reconstruct balance using the recorded state, independent of the solver's residual.
        ur=np.array(row['displacement']).ravel();vr=np.array(row['velocity']).ravel();ar=np.array(row['acceleration']).ravel();fr=np.array(row['force']).ravel()
        update('force_residual_n',np.max(np.abs((M*ar+K@ur-fr)[free])))
        update('cumulative_energy_residual_j',abs(energy(ur,vr)-e0-work_total))
        assert abs(row['kinetic']-.5*np.dot(M*vr,vr))<1e-10 and abs(row['strain']-.5*np.dot(ur,K@ur))<1e-10
    gates={'displacement_m':1e-10,'velocity_m_s':1e-9,'acceleration_m_s2':1e-7,'reaction_n':1e-7,'work_j':1e-10,'force_residual_n':1e-7,'cumulative_energy_residual_j':1e-9}
    checks={key:bool(maxima[key]<=bound) for key,bound in gates.items()};report={'schema':'dynamic-elasticity-audit-v1','status':'passed' if all(checks.values()) else 'failed','checks':checks,'maximum_absolute_errors':maxima,'gates':gates,'steps':steps,'free_dofs':len(free),'limitations':'Small synthetic fixed-reference linear elastic solid; no fluid, moving mesh, anatomical properties or clinical validation.'}
    with out.open('x') as f:json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(report),flush=True);return 0 if report['status']=='passed' else 1
if __name__=='__main__':raise SystemExit(main())
