#!/usr/bin/env python3
"""Dense direct Newmark plus closed-fluid reference for a synthetic solid."""
import json,sys
from pathlib import Path
import numpy as np

def main():
    path=Path(sys.argv[1]);out=Path(sys.argv[2]);r=json.loads(path.read_text());assert r['schema']=='inertial-cavity-reference-v1'
    points=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1],[1,1,1]],float);cells=[[0,1,2,3],[1,2,3,4]];faces=[[0,1,2],[0,1,3]];fixed=[0,1,2,5,6]
    assert np.array_equal(points,np.array(r['vertices'])) and r['cells']==cells and r['faces']==faces and sorted(3*v+a for v,a in r['fixed'])==fixed
    E=1e6;nu=.3;rho=1000.;C=1e-5;V0=1.;dt=.001;steps=50
    assert (r['young_pa'],r['poisson'],r['density'],r['reference_volume'],r['compliance'],r['dt'],r['steps'])==(E,nu,rho,V0,C,dt,steps)
    lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu));K=np.zeros((15,15));mass=np.zeros(5)
    for ids in cells:
        affine=np.column_stack((np.ones(4),points[ids]));grad=np.linalg.inv(affine)[1:,:].T;vol=abs(np.linalg.det(affine))/6
        for i,vi in enumerate(ids):
            mass[vi]+=rho*vol/4
            for j,vj in enumerate(ids):
                for a in range(3):
                    for b in range(3):K[3*vi+a,3*vj+b]+=vol*(lam*grad[i,a]*grad[j,b]+mu*(a==b)*np.dot(grad[i],grad[j])+mu*grad[i,b]*grad[j,a])
    S=np.zeros((5,3))
    for face in faces:
        candidates=[cell for cell in cells if set(face).issubset(cell)];assert len(candidates)==1
        p0,p1,p2=points[face];area_vec=np.cross(p1-p0,p2-p0)/2;opposite=next(x for x in candidates[0] if x not in face)
        if np.dot(area_vec,points[opposite]-p0)>0:area_vec=-area_vec
        for index in face:S[index]-=area_vec/3
    assert np.max(abs(S-np.array(r['gradient'])))<1e-14 and np.max(abs(mass-np.array(r['mass'])))<1e-12
    S=S.ravel();M=np.repeat(mass,3);free=np.array([i for i in range(15) if i not in fixed]);A=np.diag(M[free])+dt**2/4*(K[np.ix_(free,free)]+np.outer(S[free],S[free])/C)
    u=np.zeros((5,3));v=np.zeros((5,3))
    for i in range(1,5):
        for a in range(3):u[i,a]=(i*3+a+1)*1e-6;v[i,a]=(i-2)*(a-1)*1e-4
    u=u.ravel();v=v.ravel();u[fixed]=0;v[fixed]=0;p=30.;acc=np.zeros(15);acc[free]=(p*S-K@u)[free]/M[free]
    def solid_energy(u,v):return .5*np.dot(M*v,v)+.5*np.dot(u,K@u)
    def total_energy(u,v,p):return solid_energy(u,v)+.5*C*p*p
    initial_energy=total_energy(u,v,p);initial_inventory=V0+np.dot(S,u)+C*p
    maxima={k:0. for k in ('pressure_pa','volume_m3','displacement_m','velocity_m_s','acceleration_m_s2','energy_j','work_j','inventory_residual_m3','combined_energy_residual_j')}
    def track(k,value):maxima[k]=max(maxima[k],float(abs(value)))
    history=r['history'];assert len(history)==steps+1
    for step,row in enumerate(history):
        if step:
            pred=u+dt*v+dt**2/4*acc;rhs=p*S-K@pred-S*np.dot(S,pred-u)/C
            nextacc=np.zeros(15);nextacc[free]=np.linalg.solve(A,rhs[free]);nextu=pred+dt**2/4*nextacc;nextv=v+dt/2*(acc+nextacc);nextp=p-np.dot(S,nextu-u)/C
            work=.5*(p+nextp)*np.dot(S,nextu-u);track('work_j',row['work']-work);assert 1<=row['evaluations']<=8
            u,v,acc,p=nextu,nextv,nextacc,nextp
        ur=np.array(row['displacement']).ravel();vr=np.array(row['velocity']).ravel();ar=np.array(row['acceleration']).ravel();pr=row['pressure'];volume=V0+np.dot(S,ur)
        assert abs(row['time']-step*dt)<1e-12
        track('pressure_pa',pr-p);track('volume_m3',row['volume']-volume);track('displacement_m',np.max(abs(ur-u)));track('velocity_m_s',np.max(abs(vr-v)));track('acceleration_m_s2',np.max(abs(ar-acc)))
        track('energy_j',(row['kinetic']+row['strain']+row['fluid_energy'])-total_energy(ur,vr,pr))
        track('inventory_residual_m3',volume+C*pr-initial_inventory);track('combined_energy_residual_j',total_energy(ur,vr,pr)-initial_energy)
        assert abs(row['inventory_residual'])<=1e-12 and abs(row['energy_residual'])<=1e-10
    bounds={'pressure_pa':1e-9,'volume_m3':1e-12,'displacement_m':1e-10,'velocity_m_s':1e-9,'acceleration_m_s2':1e-7,'energy_j':1e-10,'work_j':1e-10,'inventory_residual_m3':1e-12,'combined_energy_residual_j':1e-10}
    checks={k:bool(maxima[k]<=v) for k,v in bounds.items()};result={'schema':'inertial-cavity-dense-audit-v1','status':'passed' if all(checks.values()) else 'failed','checks':checks,'maxima':maxima,'bounds':bounds,'steps':steps,'limitations':'Synthetic linearized sealed chamber and structural solid; no resolved 3D fluid momentum or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True);return 0 if result['status']=='passed' else 1
if __name__=='__main__':raise SystemExit(main())
