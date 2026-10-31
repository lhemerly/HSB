#!/usr/bin/env python3
"""Independent dense continuum and coupled trapezoidal-system audit."""
import json,sys
from pathlib import Path
from decimal import Decimal,localcontext
import numpy as np

def decimal_single(steps):
    # Independent 60-digit four-state trapezoidal solve using scalar formulas.
    with localcontext() as ctx:
        ctx.prec=60;D=Decimal;nu=D('.3');E=D(1000000);rho=D(1000);cc=D('1e-6');cr=cc;resistance=D(100000);g=-D(1)/6
        lame=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu));k=(lame+2*mu)/6;m=rho/24
        A=[[D(0),D(1),D(0),D(0)],[-k/m,D(0),g/m,D(0)],[D(0),-g/cc,-1/(resistance*cc),1/(resistance*cc)],[D(0),D(0),1/(resistance*cr),-1/(resistance*cr)]]
        dt=D('.05')/steps;L=[[(D(1) if i==j else D(0))-dt*A[i][j]/2 for j in range(4)] for i in range(4)];H=[[(D(1) if i==j else D(0))+dt*A[i][j]/2 for j in range(4)] for i in range(4)]
        def solve(matrix,rhs):
            rows=[row[:]+[b] for row,b in zip(matrix,rhs)]
            for col in range(4):
                pivot=max(range(col,4),key=lambda i:abs(rows[i][col]));rows[col],rows[pivot]=rows[pivot],rows[col];div=rows[col][col];assert div!=0
                for j in range(col,5):rows[col][j]/=div
                for i in range(4):
                    if i!=col:
                        factor=rows[i][col]
                        for j in range(col,5):rows[i][j]-=factor*rows[col][j]
            return [rows[i][4] for i in range(4)]
        y=[D(0),D('.0002'),D(100),D(200)]
        for _ in range(steps):y=solve(L,[sum(H[i][j]*y[j] for j in range(4)) for i in range(4)])
        return [float(value) for value in y]

def system(r):
    single=r['kind']=='single';expected_points=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]]+([] if single else [[1,1,1]])
    cells=[[0,1,2,3]]+([] if single else [[1,2,3,4]]);faces=[[1,2,3]] if single else [[0,1,2],[0,1,3]];fixed=([i for i in range(12) if i!=3] if single else [0,1,2,5,6]);points=np.array(expected_points,float);n=len(points)
    assert np.array_equal(points,np.array(r['vertices'])) and r['cells']==cells and r['faces']==faces and sorted(3*v+a for v,a in r['fixed'])==fixed
    E=1e6;nu=.3;rho=1000.;R=1e5;cc=1e-6 if single else 1e-5;cr=1e-6 if single else 2e-5
    assert (r['young_pa'],r['poisson'],r['density'],r['resistance'],r['cavity_compliance'],r['reservoir_compliance'],r['cavity_reference_volume'],r['reservoir_unstressed_volume'])==(E,nu,rho,R,cc,cr,1.,1.)
    lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu));K=np.zeros((3*n,3*n));mass=np.zeros(n)
    for ids in cells:
        affine=np.column_stack((np.ones(4),points[ids]));grad=np.linalg.inv(affine)[1:,:].T;vol=abs(np.linalg.det(affine))/6
        for i,vi in enumerate(ids):
            mass[vi]+=rho*vol/4
            for j,vj in enumerate(ids):
                for a in range(3):
                    for b in range(3):K[3*vi+a,3*vj+b]+=vol*(lam*grad[i,a]*grad[j,b]+mu*(a==b)*np.dot(grad[i],grad[j])+mu*grad[i,b]*grad[j,a])
    S=np.zeros((n,3))
    for face in faces:
        candidates=[c for c in cells if set(face).issubset(c)];assert len(candidates)==1
        p0,p1,p2=points[face];area=np.cross(p1-p0,p2-p0)/2;opp=next(i for i in candidates[0] if i not in face)
        if np.dot(area,points[opp]-p0)>0:area=-area
        for i in face:S[i]-=area/3
    assert np.max(abs(S-np.array(r['gradient'])))<1e-14 and np.max(abs(mass-np.array(r['mass'])))<1e-12
    S=S.ravel();M=np.repeat(mass,3);free=np.array([i for i in range(3*n) if i not in fixed]);nf=len(free);A=np.zeros((2*nf+2,2*nf+2));A[:nf,nf:2*nf]=np.eye(nf);A[nf:2*nf,:nf]=-K[np.ix_(free,free)]/M[free,None];A[nf:2*nf,2*nf]=S[free]/M[free];A[2*nf,nf:2*nf]=-S[free]/cc;A[2*nf,2*nf]=-1/(R*cc);A[2*nf,2*nf+1]=1/(R*cc);A[2*nf+1,2*nf]=1/(R*cr);A[2*nf+1,2*nf+1]=-1/(R*cr)
    u=np.zeros((n,3));v=np.zeros((n,3))
    if single:v[1,0]=.0002;pc=100.;pr=200.
    else:
        pc=30.;pr=60.
        for i in range(1,n):
            for a in range(3):u[i,a]=(i*3+a+1)*1e-6;v[i,a]=(i-2)*(a-1)*1e-4
        u=u.ravel();v=v.ravel();u[fixed]=0;v[fixed]=0;u=u.reshape(n,3);v=v.reshape(n,3)
    u=u.ravel();v=v.ravel();y=np.concatenate([u[free],v[free],[pc,pr]])
    return K,M,S,free,A,y,cc,cr,R

def audit_case(path):
    r=json.loads(path.read_text());K,M,S,free,A,y,cc,cr,R=system(r);nf=len(free);n=len(M);dt=r['dt'];steps=r['steps'];assert len(r['history'])==steps+1 and abs(dt*steps-.05)<1e-14
    # Nondimensionalize the mixed SI state before dense solves. Pressure and
    # displacement otherwise differ by roughly six orders of magnitude.
    scales=np.r_[np.full(nf,1e-4),np.full(nf,1e-2),100.,100.]
    scaled=A*scales[None,:]/scales[:,None]
    P=np.linalg.solve(np.eye(len(y))-dt/2*scaled,np.eye(len(y))+dt/2*scaled);initial=y.copy();last=None;diss_total=0.
    def full(z):
        u=np.zeros(n);v=np.zeros(n);u[free]=z[:nf];v[free]=z[nf:2*nf];p=z[-2];pr=z[-1];acc=np.zeros(n);acc[free]=((S*p-K@u)/M)[free];return u,v,acc,p,pr
    def energy(u,v,p,pr):return .5*np.dot(M*v,v)+.5*np.dot(u,K@u)+.5*cc*p*p+.5*cr*pr*pr
    u,v,acc,p,pr=full(y);e0=energy(u,v,p,pr);inventory0=1+np.dot(S,u)+cc*p+1+cr*pr
    maximum={k:0. for k in ('pressure_pa','volume_m3','displacement_m','velocity_m_s','acceleration_m_s2','transfer_m3','energy_j','inventory_residual_m3','cumulative_energy_residual_j')}
    def update(k,val):maximum[k]=max(maximum[k],float(abs(val)))
    for step,row in enumerate(r['history']):
        if step:y=(P@(y/scales))*scales
        u,v,acc,p,pr=full(y);actual_u=np.array(row['displacement']).ravel();actual_v=np.array(row['velocity']).ravel();actual_a=np.array(row['acceleration']).ravel();pc=row['pc'];rp=row['pr']
        update('pressure_pa',max(abs(pc-p),abs(rp-pr)));update('volume_m3',max(abs(row['vc']-(1+np.dot(S,u))),abs(row['vr']-(1+cr*pr))));update('displacement_m',np.max(abs(actual_u-u)));update('velocity_m_s',np.max(abs(actual_v-v)));update('acceleration_m_s2',np.max(abs(actual_a-acc)))
        update('energy_j',row['kinetic']+row['strain']+row['cavity_energy']+row['reservoir_energy']-energy(actual_u,actual_v,pc,rp));update('inventory_residual_m3',(1+np.dot(S,actual_u)+cc*pc+1+cr*rp)-inventory0)
        if last is not None:
            pu,pp,rr=last;q=((rr-pp)+(rp-pc))/(2*R);transfer=dt*q;diss=dt*R*q*q
            update('transfer_m3',row['transfer']-transfer);update('energy_j',row['dissipation']-diss);assert abs(row['wall_delta']-np.dot(S,actual_u-pu))<1e-12 and abs(row['mean_flow']-q)<1e-12
            diss_total+=diss;assert abs(row['inventory_residual'])<=1e-12 and abs(row['energy_residual'])<=1e-10 and row['dissipation']>=0
        update('cumulative_energy_residual_j',energy(actual_u,actual_v,pc,rp)+diss_total-e0);assert abs(row['time']-step*dt)<1e-12
        last=(actual_u,pc,rp)
    displacement_error=pressure_error=reference=None
    if r['kind']=='single':
        eig,V=np.linalg.eig(scaled);reference=(V@(np.exp(eig*.05)*np.linalg.solve(V,initial/scales)))*scales;assert np.max(abs(reference.imag))<1e-10;reference=reference.real
        _,_,_,p0,pr0=full(initial);uf,_,_,pf,prf=full(reference);end=r['history'][-1]
        displacement_error=abs(np.array(end['displacement']).ravel()[3]-uf[3])/abs(uf[3])
        pressure_error=np.linalg.norm(np.array([end['pc']-pf,end['pr']-prf]))/np.linalg.norm([p0,pr0])
    return {'maximum':maximum,'continuous_displacement_error':displacement_error,'continuous_pressure_error':pressure_error,'relative_energy_drift':maximum['cumulative_energy_residual_j']/e0,'end_continuous':reference.tolist() if reference is not None else None}

def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);single={str(n):audit_case(root/f'single-{n}'/'case.json') for n in (25,50,100,200)};multi=audit_case(root/'multi-50'/'case.json')
    bounds={'pressure_pa':1e-9,'volume_m3':1e-12,'displacement_m':1e-10,'velocity_m_s':1e-9,'acceleration_m_s2':1e-7,'transfer_m3':1e-12,'energy_j':1e-10,'inventory_residual_m3':1e-12,'cumulative_energy_residual_j':1e-10}
    checks={f'{name}_{key}':bool(value['maximum'][key]<=bound) for name,value in list(single.items())+[('multi',multi)] for key,bound in bounds.items()}
    for name,value in list(single.items())+[('multi',multi)]:checks[f'{name}_energy_relative']=bool(value['relative_energy_drift']<1e-8)
    decimal_errors={}
    for n in (25,50,100,200):
        actual=json.loads((root/f'single-{n}'/'case.json').read_text())['history'][-1]
        y=[actual['displacement'][1][0],actual['velocity'][1][0],actual['pc'],actual['pr']];reference=decimal_single(n)
        difference=[abs(a-b) for a,b in zip(y,reference)];decimal_errors[str(n)]=difference
        checks[f'{n}_decimal_reference']=bool(difference[0]<=1e-10 and difference[1]<=1e-9 and max(difference[2:])<=1e-9)
    errors={k:[single[str(n)][f'continuous_{k}_error'] for n in (25,50,100,200)] for k in ('displacement','pressure')}
    ratios={k:[v[i]/v[i+1] for i in range(3)] for k,v in errors.items()}
    for k,v in errors.items():checks[f'{k}_temporal_order']=bool(min(ratios[k])>=3.5 and v[-1]<=1e-4)
    result={'schema':'inertial-reservoir-audit-v1','status':'passed' if all(checks.values()) else 'failed','checks':checks,'continuous_errors':errors,'refinement_ratios':ratios,'decimal_endpoint_errors':decimal_errors,'single':single,'multi':multi,'bounds':bounds,'limitations':'Synthetic lumped 0D fluid and linearized solid; no 1D waves, 3D momentum, moving CFD mesh or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True);return 0 if result['status']=='passed' else 1
if __name__=='__main__':raise SystemExit(main())
