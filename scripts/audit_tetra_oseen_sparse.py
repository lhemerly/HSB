#!/usr/bin/env python3
"""Compare sparse/dense and audit uncondensed equations by quadrature."""
import json,sys
from pathlib import Path
import numpy as np
import audit_tetra_oseen as ref
import audit_tetra_oseen_volume as volume

def residual(d):
    p=np.asarray(d['vertices']);cells=np.asarray(d['cells']);n=len(p);u=np.asarray(d['velocity']);ub=np.asarray(d['bubble_velocity']);old=np.asarray(d['initial_velocity']);force=np.asarray(d['body_force']);pressure=np.asarray(d['pressure']);rho=d['rho'];mu=d['mu'];dt=d['dt'];lam,w,phi=ref.LAM,ref.W,ref.PHI;mom=np.zeros((n,3));weak=np.zeros(n);abs_mom=np.zeros((n,3));bubble_max=0.;bubble_scale=0.
    for ci,ids in enumerate(cells):
        xyz=p[ids];m=np.column_stack((np.ones(4),xyz));vol=abs(np.linalg.det(m))/6;g=np.linalg.inv(m)[1:,:].T;prod=np.prod(lam,axis=1);gb=256*(prod[:,None]/lam)@g;grad=np.empty((len(w),5,3));grad[:,:4,:]=g[None,:,:];grad[:,4,:]=gb
        coef=np.vstack((u[ids],ub[ci]));grad_u=np.einsum('ik,qij->qkj',coef,grad);unew=phi@coef;uold=lam@old[ids];adv=np.einsum('qkj,qj->qk',grad_u,uold);fq=lam@force[ids];pq=lam@pressure[ids]
        inertia=rho*((unew-uold)/dt+adv);qweight=w*6*vol
        local=phi.T@(qweight[:,None]*(inertia-fq))+mu*np.einsum('q,qij,qkj->ik',qweight,grad,grad_u)-np.einsum('q,q,qij->ij',qweight,pq,grad)
        mom[ids]+=local[:4];abs_mom[ids]+=abs(local[:4]);bubble_max=max(bubble_max,float(np.max(abs(local[4]))));bubble_scale=max(bubble_scale,float(np.max(abs(phi.T@(qweight[:,None]*(inertia-fq))))),float(np.max(abs(mu*np.einsum('q,qij,qkj->ik',qweight,grad,grad_u)))),float(np.max(abs(np.einsum('q,q,qij->ij',qweight,pq,grad)))))
        div=np.trace(grad_u,axis1=1,axis2=2);weak[ids]+=lam.T@(qweight*div)
    fixed=np.zeros(n,dtype=bool);fixed[np.asarray(d['boundary_vertices'])]=True;free=~fixed
    nodal_max=float(np.max(abs(mom[free]))) if np.any(free) else 0.;scale=max(float(np.max(abs_mom[free])) if np.any(free) else 0.,bubble_scale,1e-300);relative=max(nodal_max,bubble_max)/scale
    return {'relative_uncondensed_momentum_residual':relative,'maximum_weak_divergence_m3_s':float(np.max(abs(weak))),'maximum_bubble_residual_n':bubble_max}

def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);dense=Path(sys.argv[3]);baseline=json.loads((dense/'audit.json').read_text());assert baseline['scientific_status']=='failed';cases=[]
    for n in (2,3,4,5,6):
        d=json.loads((root/f'case-{n}.json').read_text());assert d['schema']=='tetra-oseen-sparse-v1';lo=volume.calc(d,8);hi=volume.calc(d,12);vmax=max(abs(lo[k]-hi[k]) for k in lo);r=residual(d);exact=np.asarray(d['exact_velocity']);u=np.asarray(d['velocity']);ep=np.asarray(d['exact_pressure']);p=np.asarray(d['pressure']);comparison=None
        if n<=4:
            prev=json.loads((dense/f'case-{n}.json').read_text());comparison=max(float(np.max(abs(u-np.asarray(prev['velocity'])))),float(np.max(abs(p-np.asarray(prev['pressure'])))),float(np.max(abs(np.asarray(d['bubble_velocity'])-np.asarray(prev['bubble_velocity'])))))
        assert d['pressure'][d['gauge']]==0. and np.max(abs(u[np.asarray(d['boundary_vertices'])]-np.asarray(d['boundary_velocity'])))<1e-10
        cases.append({'n':n,'dense_difference':comparison,'nodal_velocity_error':float(np.linalg.norm(u-exact)/np.linalg.norm(exact)),'nodal_pressure_error':float(np.linalg.norm(p-ep)/np.linalg.norm(ep)),'volume':hi,'quadrature_difference':vmax,'independent_residual':r,'solver':d['diagnostics']})
    checks={'dense_comparison':all(c['dense_difference']<=1e-8 for c in cases[:3]),'true_algebraic_residual':all(c['solver']['algebraic_residual']<=1e-10 for c in cases),'uncondensed_residual':all(c['independent_residual']['relative_uncondensed_momentum_residual']<=1e-9 for c in cases),'weak_divergence':all(c['independent_residual']['maximum_weak_divergence_m3_s']<=1e-10 for c in cases),'quadrature':all(c['quadrature_difference']<=1e-8 for c in cases),'fine_velocity_refines':all(a['volume']['velocity_volume_relative']>b['volume']['velocity_volume_relative'] for a,b in zip(cases[2:],cases[3:])),'fine_pressure_refines':all(a['volume']['pressure_volume_relative']>b['volume']['pressure_volume_relative'] for a,b in zip(cases[2:],cases[3:])),'finest_pressure':cases[-1]['volume']['pressure_volume_relative']<=.5,'prior_failure_retained':True}
    result={'schema':'tetra-oseen-sparse-audit-v1','audit_integrity':'passed','scientific_status':'passed' if all(checks.values()) else 'failed','checks':checks,'cases':cases,'limitations':'Previously observed synthetic manufactured case; sparse/dense agreement and local residuals do not prove clinical, anatomical, open-boundary or nonlinear accuracy.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
