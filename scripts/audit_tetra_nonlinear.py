#!/usr/bin/env python3
"""Reconstruct uncondensed nonlinear MINI equations by independent quadrature."""
import json,sys
from pathlib import Path
import numpy as np
import audit_tetra_oseen as ref
import audit_tetra_oseen_volume as volume

def residual(d, second):
    xyz=np.asarray(d['vertices']); cells=np.asarray(d['cells']); n=len(xyz)
    u=np.asarray(d['second_velocity'] if second else d['velocity'])
    ub=np.asarray(d['second_bubble_velocity'] if second else d['bubble_velocity'])
    pressure=np.asarray(d['second_pressure'] if second else d['pressure'])
    old=np.asarray(d['velocity'] if second else d['initial_velocity'])
    old_bubble=np.asarray(d['bubble_velocity']) if second else np.zeros_like(ub)
    force=np.asarray(d['body_force']);rho=d['rho'];mu=d['mu'];dt=d['dt']
    lam,w,phi=ref.LAM,ref.W,ref.PHI
    mom=np.zeros((n,3));abs_mom=np.zeros((n,3));weak=np.zeros(n);bubble_max=0.;bubble_scale=0.
    for ci,ids in enumerate(cells):
        points=xyz[ids];m=np.column_stack((np.ones(4),points));vol=abs(np.linalg.det(m))/6;g=np.linalg.inv(m)[1:,:].T
        grad=np.empty((len(w),5,3));grad[:,:4,:]=g[None,:,:];grad[:,4,:]=256*(np.prod(lam,axis=1)[:,None]/lam)@g
        coef=np.vstack((u[ids],ub[ci]));grad_u=np.einsum('ik,qij->qkj',coef,grad);unew=phi@coef
        uold=phi@np.vstack((old[ids],old_bubble[ci]));adv=np.einsum('qkj,qj->qk',grad_u,unew)
        fq=lam@force[ids];pq=lam@pressure[ids];inertia=rho*((unew-uold)/dt+adv);weight=w*6*vol
        mass=phi.T@(weight[:,None]*(inertia-fq));visc=mu*np.einsum('q,qij,qkj->ik',weight,grad,grad_u);press=-np.einsum('q,q,qij->ij',weight,pq,grad)
        local=mass+visc+press;mom[ids]+=local[:4];abs_mom[ids]+=abs(mass[:4])+abs(visc[:4])+abs(press[:4])
        bubble_max=max(bubble_max,float(np.max(abs(local[4]))));bubble_scale=max(bubble_scale,float(np.max(abs(mass[4])+abs(visc[4])+abs(press[4]))))
        div=np.trace(grad_u,axis1=1,axis2=2);weak[ids]+=lam.T@(weight*div)
    free=np.ones(n,dtype=bool);free[np.asarray(d['boundary_vertices'])]=False
    nodal=float(np.max(abs(mom[free]))) if np.any(free) else 0.;scale=max(float(np.max(abs_mom[free])) if np.any(free) else 0.,bubble_scale,1e-300)
    return {'relative_uncondensed_momentum':max(nodal,bubble_max)/scale,'maximum_weak_divergence_m3_s':float(np.max(abs(weak))), 'maximum_bubble_residual_n':bubble_max}

def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);cases=[]
    prior=json.loads((root/'prior-run.json').read_text());assert prior['scientific_status']=='failed'
    for n in (4,5,6):
        d=json.loads((root/f'case-{n}.json').read_text());assert d['schema']=='tetra-nonlinear-v1'
        low=volume.calc(d,8);high=volume.calc(d,12);diff=max(abs(low[k]-high[k]) for k in low)
        first=residual(d,False);second=residual(d,True)
        fixed=np.asarray(d['boundary_vertices']);assert np.max(abs(np.asarray(d['velocity'])[fixed]-np.asarray(d['boundary_velocity'])))<1e-10
        assert np.max(abs(np.asarray(d['second_velocity'])[fixed]-np.asarray(d['boundary_velocity'])))<1e-10 and d['pressure'][d['gauge']]==0. and d['second_pressure'][d['gauge']]==0.
        cases.append({'n':n,'volume':high,'quadrature_difference':diff,'first':first,'second':second,'diagnostics':d['diagnostics'],'second_diagnostics':d['second_diagnostics']})
    checks={'velocity_refines':all(a['volume']['velocity_volume_relative']>b['volume']['velocity_volume_relative'] for a,b in zip(cases,cases[1:])),
            'pressure_refines':all(a['volume']['pressure_volume_relative']>b['volume']['pressure_volume_relative'] for a,b in zip(cases,cases[1:])),
            'finest_pressure':cases[-1]['volume']['pressure_volume_relative']<=0.5,
            'quadrature':all(c['quadrature_difference']<=1e-8 for c in cases),
            'uncondensed_momentum':all(c[s]['relative_uncondensed_momentum']<=1e-9 for c in cases for s in ('first','second')),
            'weak_divergence':all(c[s]['maximum_weak_divergence_m3_s']<=1e-10 for c in cases for s in ('first','second')),
            'prior_failure_retained':True}
    result={'schema':'tetra-nonlinear-audit-v1','audit_integrity':'passed','scientific_status':'passed' if all(checks.values()) else 'failed','checks':checks,'cases':cases,'limitations':'Reused synthetic case; numerical residual and refinement checks do not establish clinical or anatomical validity.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
