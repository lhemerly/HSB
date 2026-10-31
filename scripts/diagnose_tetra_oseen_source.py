#!/usr/bin/env python3
"""Counterfactual uncondensed solve with analytically integrated body force."""
import json,sys
from pathlib import Path
import numpy as np
import audit_tetra_oseen as base
import audit_tetra_oseen_volume as volume_audit

def setup(order):
    x,w=np.polynomial.legendre.leggauss(order);x=(x+1)/2;w=w/2;a,b,c=np.meshgrid(x,x,x,indexing='ij');wa,wb,wc=np.meshgrid(w,w,w,indexing='ij')
    lam=np.stack(((1-a)*(1-b)*(1-c),a,(1-a)*b,(1-a)*(1-b)*c),axis=-1).reshape(-1,4);weight=(wa*wb*wc*(1-a)**2*(1-b)).reshape(-1);phi=np.column_stack((lam,256*np.prod(lam,axis=1)))
    return lam,weight,phi

def exact_force(pos):
    x,y,z=pos.T;pi=np.pi;u=np.column_stack((np.sin(pi*x)*np.cos(pi*y)*np.sin(pi*z),-np.cos(pi*x)*np.sin(pi*y)*np.sin(pi*z),np.zeros(len(x))))
    adv=np.column_stack((pi*np.sin(pi*x)*np.cos(pi*x)*np.sin(pi*z)**2,pi*np.sin(pi*y)*np.cos(pi*y)*np.sin(pi*z)**2,np.zeros(len(x))))
    return np.array([.4,-.2,.1])+2*((.11-.1)/.1*u+.1*.11*adv)+.3*3*pi*pi*.11*u

def solve(d,order):
    pts=np.asarray(d['vertices']);cells=np.asarray(d['cells']);n=len(pts);nc=len(cells);size=4*n+3*nc;rho=d['rho'];mu=d['mu'];dt=d['dt'];old=np.asarray(d['initial_velocity']);a=np.zeros((size,size));b=np.zeros(size);lam,w,phi=setup(order);one=np.ones(4,dtype=int);bi=256*base.moment(one);mb=256*base.moment(one+np.array([1,0,0,0]));m2=256**2*base.moment(2*one)
    for ci,ids in enumerate(cells):
        xyz=pts[ids];mat=np.column_stack((np.ones(4),xyz));volume=abs(np.linalg.det(mat))/6;g=np.linalg.inv(mat)[1:,:].T;mass=volume*(np.ones((4,4))+np.eye(4))/20;stiff=mu*volume*g@g.T;gb=0.
        for i in range(4):
            for j in range(4):gb+=256**2*base.moment(2*one-np.eye(4,dtype=int)[i]-np.eye(4,dtype=int)[j])*np.dot(g[i],g[j])
        adv=phi@np.vstack((old[ids],np.zeros(3)));gradbubble=256*(np.prod(lam,axis=1)[:,None]/lam)@g;conv=np.empty((5,5))
        for j in range(5):conv[:,j]=rho*volume*6*(phi.T@(w*np.sum(adv*(gradbubble if j==4 else g[j]),axis=1)))
        force=volume*6*(phi.T@(w[:,None]*exact_force(lam@xyz)));bb=4*n+3*ci;diag=rho*m2*volume/dt+mu*gb*volume;coupling=rho*mb*volume/dt
        for i,I in enumerate(ids):
            for j,J in enumerate(ids):
                for k in range(3):
                    a[3*I+k,3*J+k]+=rho*mass[i,j]/dt+stiff[i,j]+conv[i,j];a[3*I+k,3*n+J]-=volume*g[i,k]/4;a[3*n+I,3*J+k]+=volume*g[j,k]/4;b[3*I+k]+=mass[i,j]*rho*old[J,k]/dt
            for k in range(3):
                b[3*I+k]+=force[i,k];a[3*I+k,bb+k]+=coupling+conv[i,4];a[bb+k,3*I+k]+=coupling+conv[4,i];a[3*n+I,bb+k]-=bi*volume*g[i,k];a[bb+k,3*n+I]+=bi*volume*g[i,k];b[bb+k]+=mb*volume*rho*old[I,k]/dt;a[bb+k,bb+k]+=(diag+conv[4,4])/4
        b[bb:bb+3]+=force[4]
    fixed=[(3*i+k,d['boundary_velocity'][j][k]) for j,i in enumerate(d['boundary_vertices']) for k in range(3)]+[(3*n+d['gauge'],0.)]
    for i,v in fixed:b-=a[:,i]*v;a[:,i]=0.;a[i,:]=0.;a[i,i]=1.;b[i]=v
    scale=np.max(abs(a),axis=1);a/=scale[:,None];b/=scale;v=np.linalg.solve(a,b);res=float(np.linalg.norm(a@v-b,np.inf)/(np.linalg.norm(a,np.inf)*np.linalg.norm(v,np.inf)+np.linalg.norm(b,np.inf)));u=v[:3*n].reshape(n,3);p=v[3*n:4*n];bubble=v[4*n:].reshape(nc,3);eu=np.asarray(d['exact_velocity']);ep=np.asarray(d['exact_pressure']);frozen=np.r_[np.array(d['velocity']).reshape(-1),np.array(d['pressure']),np.array(d['bubble_velocity']).reshape(-1)]
    weak=np.zeros(n)
    for ci,ids in enumerate(cells):
        xyz=pts[ids];M=np.column_stack((np.ones(4),xyz));vol=abs(np.linalg.det(M))/6;g=np.linalg.inv(M)[1:,:].T;div=np.sum(u[ids]*g)
        for j,I in enumerate(ids):weak[I]+=vol*(div/4-bi*np.dot(bubble[ci],g[j]))
    candidate=dict(d,velocity=u.tolist(),pressure=p.tolist(),bubble_velocity=bubble.tolist())
    volume_metrics=volume_audit.calc(candidate,12)
    return {'solution':v,'velocity_error':float(np.linalg.norm(u-eu)/np.linalg.norm(eu)),'pressure_error':float(np.linalg.norm(p-ep)/np.linalg.norm(ep)),'velocity_volume_error':volume_metrics['velocity_volume_relative'],'pressure_volume_error':volume_metrics['pressure_volume_relative'],'max_difference_to_frozen':float(np.max(abs(v-frozen))),'relative_residual':res,'maximum_weak_divergence':float(np.max(abs(weak)))}
def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);previous=json.loads((root/'audit.json').read_text());assert previous['scientific_status']=='failed';cases=[];ok=True
    for n in (2,3,4):
        d=json.loads((root/f'case-{n}.json').read_text());lo=solve(d,8);hi=solve(d,12);delta=float(np.max(abs(lo.pop('solution')-hi.pop('solution'))));metric=max(abs(lo[k]-hi[k]) for k in lo);ok &= delta<=1e-8 and metric<=1e-8 and hi['relative_residual']<=1e-10 and hi['maximum_weak_divergence']<=1e-10;cases.append({'n':n,'quadrature_8':lo,'quadrature_12':hi,'maximum_solution_difference':delta,'maximum_metric_difference':metric,'original':next(c for c in previous['cases'] if c['n']==n)})
    result={'schema':'tetra-oseen-source-diagnostic-v1','status':'qualified' if ok else 'failed','previous_scientific_status':'failed','cases':cases,'limitations':'Post-hoc counterfactual solution on same synthetic cases; no production solver, held-out validation or proof of cause.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True);return 0 if ok else 1
if __name__=='__main__':raise SystemExit(main())
