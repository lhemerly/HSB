#!/usr/bin/env python3
"""Independent P2 volume and nonlinear uncondensed equation quadrature."""
import json,sys
from pathlib import Path
import numpy as np
from audit_tetra_oseen_volume import quadrature
EDGES=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
def basis(lam,g):
    phi=np.empty((len(lam),10));grad=np.empty((len(lam),10,3))
    phi[:,:4]=lam*(2*lam-1);grad[:,:4,:]=(4*lam[:,:,None]-1)*g[None,:,:]
    for i,(a,b) in enumerate(EDGES):
        phi[:,4+i]=4*lam[:,a]*lam[:,b];grad[:,4+i,:]=4*(lam[:,a,None]*g[b]+lam[:,b,None]*g[a])
    return phi,grad
def volume(d,order):
    lam,w=quadrature(order);vertices=np.asarray(d['vertices']);cells=np.asarray(d['cells']);nodes=np.asarray(d['cell_nodes']);u=np.asarray(d['velocity']);p=np.asarray(d['pressure']);s=np.zeros(5)
    for ids,loc in zip(cells,nodes):
        xyz=vertices[ids];m=np.column_stack((np.ones(4),xyz));vol=abs(np.linalg.det(m))/6;g=np.linalg.inv(m)[1:,:].T;phi,grad=basis(lam,g);x=lam@xyz;actual=phi@u[loc];pressure=lam@p[ids];pi=np.pi
        exact=0.11*np.column_stack((np.sin(pi*x[:,0])*np.cos(pi*x[:,1])*np.sin(pi*x[:,2]),-np.cos(pi*x[:,0])*np.sin(pi*x[:,1])*np.sin(pi*x[:,2]),np.zeros(len(w))))
        exact_p=0.4*x[:,0]-0.2*x[:,1]+0.1*x[:,2];div=np.einsum('qik,ik->q',grad,u[loc]);weight=w*vol
        s+=np.array([np.sum(weight*np.sum((actual-exact)**2,axis=1)),np.sum(weight*np.sum(exact**2,axis=1)),np.sum(weight*(pressure-exact_p)**2),np.sum(weight*exact_p**2),np.sum(weight*div**2)])
    return {'velocity_volume_relative':float(np.sqrt(s[0]/s[1])),'pressure_volume_relative':float(np.sqrt(s[2]/s[3])),'divergence_l2_per_s':float(np.sqrt(s[4]))}
def residual(d,second):
    lam,w=quadrature(8);vertices=np.asarray(d['vertices']);cells=np.asarray(d['cells']);nodes=np.asarray(d['cell_nodes']);u=np.asarray(d['second_velocity'] if second else d['velocity']);p=np.asarray(d['second_pressure'] if second else d['pressure']);old=np.asarray(d['velocity'] if second else d['initial_velocity']);force=np.asarray(d['body_force']);rho=d['rho'];mu=d['mu'];dt=d['dt'];mom=np.zeros_like(u);scales=np.zeros_like(u);weak=np.zeros(len(vertices))
    for ids,loc in zip(cells,nodes):
        xyz=vertices[ids];m=np.column_stack((np.ones(4),xyz));vol=abs(np.linalg.det(m))/6;g=np.linalg.inv(m)[1:,:].T;phi,grad=basis(lam,g);unew=phi@u[loc];uold=phi@old[loc];grad_u=np.einsum('ik,qij->qkj',u[loc],grad);adv=np.einsum('qkj,qj->qk',grad_u,unew);fq=phi@force[loc];pq=lam@p[ids];weight=w*vol
        mass=phi.T@(weight[:,None]*(rho*((unew-uold)/dt+adv)-fq));visc=mu*np.einsum('q,qij,qkj->ik',weight,grad,grad_u);press=-np.einsum('q,q,qij->ij',weight,pq,grad);mom[loc]+=mass+visc+press;scales[loc]+=abs(mass)+abs(visc)+abs(press);weak[ids]+=lam.T@(weight*np.trace(grad_u,axis1=1,axis2=2))
    free=np.ones(len(u),dtype=bool);free[np.asarray(d['boundary_nodes'])]=False
    return {'relative_uncondensed_momentum':float(np.max(abs(mom[free]))/max(np.max(scales[free]),1e-300)),'maximum_weak_divergence_m3_s':float(np.max(abs(weak)))}
def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);prior=json.loads((root/'prior-run.json').read_text());assert prior['scientific_status']=='failed';cases=[]
    for n in (4,5,6):
        d=json.loads((root/f'case-{n}.json').read_text());assert d['schema']=='tetra-p2-nonlinear-v1';low=volume(d,8);high=volume(d,12);fixed=np.asarray(d['boundary_nodes']);assert np.max(abs(np.asarray(d['velocity'])[fixed]-np.asarray(d['boundary_velocity'])))<1e-10 and np.max(abs(np.asarray(d['second_velocity'])[fixed]-np.asarray(d['boundary_velocity'])))<1e-10 and d['pressure'][d['gauge']]==0. and d['second_pressure'][d['gauge']]==0.
        xyz=np.asarray(d['nodes']);x,y,z=xyz.T;pi=np.pi;base=np.column_stack((np.sin(pi*x)*np.cos(pi*y)*np.sin(pi*z),-np.cos(pi*x)*np.sin(pi*y)*np.sin(pi*z),np.zeros(len(x))))
        conv=np.column_stack((pi*np.sin(pi*x)*np.cos(pi*x)*np.sin(pi*z)**2,pi*np.sin(pi*y)*np.cos(pi*y)*np.sin(pi*z)**2,np.zeros(len(x))))
        expected_force=np.array([0.4,-0.2,0.1])+2*((0.11-0.1)/0.1*base+0.11**2*conv)+0.3*3*pi*pi*0.11*base
        assert d['rho']==2. and d['mu']==0.3 and d['dt']==0.1 and np.max(abs(np.asarray(d['initial_velocity'])-0.1*base))<1e-12 and np.max(abs(np.asarray(d['body_force'])-expected_force))<1e-12
        vertices=np.asarray(d['vertices']);cells=np.asarray(d['cells']);loc=np.asarray(d['cell_nodes']);assert np.max(abs(xyz[loc[:,:4]]-vertices[cells]))<1e-14
        for i,(a,b) in enumerate(EDGES):assert np.max(abs(xyz[loc[:,4+i]]-(vertices[cells[:,a]]+vertices[cells[:,b]])/2))<1e-14
        cases.append({'n':n,'volume':high,'quadrature_difference':max(abs(low[k]-high[k]) for k in low),'first':residual(d,False),'second':residual(d,True),'diagnostics':d['diagnostics'],'second_diagnostics':d['second_diagnostics']})
    checks={'velocity_refines':all(a['volume']['velocity_volume_relative']>b['volume']['velocity_volume_relative'] for a,b in zip(cases,cases[1:])), 'pressure_refines':all(a['volume']['pressure_volume_relative']>b['volume']['pressure_volume_relative'] for a,b in zip(cases,cases[1:])), 'finest_pressure':cases[-1]['volume']['pressure_volume_relative']<=0.5,'quadrature':all(c['quadrature_difference']<=1e-8 for c in cases),'uncondensed_momentum':all(c[s]['relative_uncondensed_momentum']<=1e-9 for c in cases for s in ('first','second')),'weak_divergence':all(c[s]['maximum_weak_divergence_m3_s']<=1e-10 for c in cases for s in ('first','second')),'prior_failure_retained':True}
    result={'schema':'tetra-p2-audit-v1','audit_integrity':'passed','scientific_status':'passed' if all(checks.values()) else 'failed','checks':checks,'cases':cases,'limitations':'Reused synthetic fixture; no clinical, anatomical, open-boundary or moving-wall validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
