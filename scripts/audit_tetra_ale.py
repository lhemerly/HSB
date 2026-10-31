#!/usr/bin/env python3
"""Independently audit an expanding nonlinear P2 ALE manufactured step."""
import json,sys
from pathlib import Path
import numpy as np
from audit_tetra_oseen_volume import quadrature
from audit_tetra_p2 import basis,EDGES
from audit_tetra_p2_duct import face_rule,edge_map

def main():
    d=json.loads(Path(sys.argv[1]).read_text());out=Path(sys.argv[2]);assert d['schema']=='tetra-ale-fixture-v1' and d['rho']==2. and d['mu']==0.3 and d['dt']==0.1 and d['rate']==0.2
    oldxyz=np.asarray(d['old_vertices']);xyz=np.asarray(d['vertices']);delta=np.asarray(d['displacement']);nodes=np.asarray(d['nodes']);cells=np.asarray(d['cells']);loc=np.asarray(d['cell_nodes']);u=np.asarray(d['velocity']);old=np.asarray(d['initial_velocity']);wmesh=np.asarray(d['mesh_velocity']);force=np.asarray(d['body_force']);pressure=np.asarray(d['pressure']);dt=d['dt'];rate=d['rate'];alpha=rate/(1+rate*dt)
    assert np.max(abs(delta-np.column_stack((rate*dt*oldxyz[:,0],np.zeros((len(oldxyz),2))))))<1e-14 and np.max(abs(xyz-oldxyz-delta))<1e-14
    oldnodes=np.empty_like(nodes);oldnodes[:len(oldxyz)]=oldxyz
    for ids,el in zip(cells,loc):
        assert np.max(abs(nodes[el[:4]]-xyz[ids]))<1e-14
        for j,(a,b) in enumerate(EDGES):oldnodes[el[4+j]]=(oldxyz[ids[a]]+oldxyz[ids[b]])/2
    assert np.max(abs(wmesh-np.column_stack((rate*oldnodes[:,0],np.zeros((len(nodes),2))))))<1e-14
    assert np.max(abs(old-np.column_stack((rate*oldnodes[:,0],-rate*oldnodes[:,1],np.zeros(len(nodes))))))<1e-14
    expected_force=np.column_stack((np.zeros(len(nodes)),2*((rate-alpha)*nodes[:,1]/dt+alpha**2*nodes[:,1]),np.zeros(len(nodes))))
    assert np.max(abs(force-expected_force))<1e-13
    exact=np.column_stack((alpha*nodes[:,0],-alpha*nodes[:,1],np.zeros(len(nodes))));velocity_error=float(np.max(abs(u-exact)));pressure_error=float(np.max(abs(pressure)))
    lam,weights=quadrature(8);mom=np.zeros_like(u);scale=np.zeros_like(u);weak=np.zeros(len(xyz));old_volume=0.;end_volume=0.;min_ratio=float('inf')
    for ids,el in zip(cells,loc):
        x0=oldxyz[ids];x1=xyz[ids];m0=np.column_stack((np.ones(4),x0));m1=np.column_stack((np.ones(4),x1));v0=abs(np.linalg.det(m0))/6;v1=abs(np.linalg.det(m1))/6;old_volume+=v0;end_volume+=v1
        ts=np.array([0.,1/3,2/3,1.]);values=np.array([np.linalg.det(np.column_stack((np.ones(4),x0+t*(x1-x0)))) for t in ts]);coeff=np.polynomial.polynomial.polyfit(ts,values,3);roots=np.polynomial.polynomial.polyroots(np.polynomial.polynomial.polyder(coeff));candidate=[0.,1.]+[r.real for r in roots if abs(r.imag)<1e-9 and 0<r.real<1];min_ratio=min(min_ratio,min(float(np.polynomial.polynomial.polyval(t,coeff)/values[0]) for t in candidate))
        g=np.linalg.inv(m1)[1:,:].T;phi,grad=basis(lam,g);weight=weights*v1;unew=phi@u[el];uold=phi@old[el];meshvel=phi@wmesh[el];grad_u=np.einsum('ik,qij->qkj',u[el],grad);adv=np.einsum('qkj,qj->qk',grad_u,unew-meshvel);f=phi@force[el];p=lam@pressure[ids]
        mass=phi.T@(weight[:,None]*(d['rho']*((unew-uold)/dt+adv)-f));visc=d['mu']*np.einsum('q,qij,qkj->ik',weight,grad,grad_u);press=-np.einsum('q,q,qij->ij',weight,p,grad);mom[el]+=mass+visc+press;scale[el]+=abs(mass)+abs(visc)+abs(press);weak[ids]+=lam.T@(weight*np.trace(grad_u,axis1=1,axis2=2))
    edges=edge_map(cells,loc);face_shape,fw=face_rule(8);traction=dict(zip(d['traction_faces'],np.asarray(d['traction'])));assert len(traction)==len(d['boundary_faces']);swept=0.;fluid_flux=0.;mesh_flux=0.
    for i,face in enumerate(d['boundary_faces']):
        v=face['vertices'];ids=[*v,edges[tuple(sorted((v[0],v[1])))],edges[tuple(sorted((v[0],v[2])))],edges[tuple(sorted((v[1],v[2])))]];normal=np.asarray(face['normal']);area=face['area'];expected=np.array([d['mu']*alpha*normal[0],-d['mu']*alpha*normal[1],0.]);assert np.max(abs(traction[i]-expected))<1e-14
        loads=area*(face_shape.T@fw)[:,None]*traction[i];mom[ids]-=loads;scale[ids]+=abs(loads);fluid_flux+=area*np.dot(fw,(face_shape@u[ids])@normal);mesh_flux+=area*np.dot(fw,(face_shape@wmesh[ids])@normal)
        p0=oldxyz[v];dv=delta[v];cross0=np.cross(p0[1]-p0[0],p0[2]-p0[0]);assert np.dot(cross0,normal)>0
        avg=np.mean(dv,axis=0)/dt
        for t,weight in ((0.,1/6),(0.5,4/6),(1.,1/6)):
            points=p0+t*dv;area_vec=np.cross(points[1]-points[0],points[2]-points[0])/2;swept+=dt*weight*np.dot(avg,area_vec)
    residual=float(np.max(abs(mom))/max(np.max(scale),1e-300));weakmax=float(np.max(abs(weak)));geometry_error=abs((end_volume-old_volume)-swept);relative_ledger=abs(end_volume-old_volume+dt*(fluid_flux-mesh_flux))
    checks={'analytic_velocity':velocity_error<=1e-8,'analytic_pressure':pressure_error<=1e-8,'momentum':residual<=1e-9,'weak_divergence':weakmax<=1e-10,'swept_volume':geometry_error<=1e-12,'relative_flux_ledger':relative_ledger<=1e-10,'geometry_matches':abs(d['initial_volume']-old_volume)<=1e-12 and abs(d['final_volume']-end_volume)<=1e-12 and abs(d['swept_volume']-swept)<=1e-12,'jacobian':min_ratio>0.05 and abs(min_ratio-d['minimum_jacobian_ratio'])<1e-10}
    checks={k:bool(v) for k,v in checks.items()}
    result={'schema':'tetra-ale-audit-v1','status':'passed' if all(checks.values()) else 'failed','checks':checks,'metrics':{'velocity_max_abs_m_s':velocity_error,'pressure_max_abs_pa':pressure_error,'relative_uncondensed_momentum':residual,'maximum_weak_divergence_m3_s':weakmax,'old_volume_m3':old_volume,'end_volume_m3':end_volume,'swept_volume_m3':swept,'swept_volume_error_m3':geometry_error,'relative_flux_ledger_m3':relative_ledger,'minimum_jacobian_ratio':min_ratio},'limitations':'One affine expanding synthetic case; no two-way FSI or patient/clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
