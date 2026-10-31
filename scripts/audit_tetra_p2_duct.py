#!/usr/bin/env python3
"""Audit P2 square duct, including independently integrated face tractions."""
import json,sys
from pathlib import Path
import numpy as np
from audit_tetra_oseen_volume import quadrature
from audit_tetra_p2 import basis,EDGES

def flow_reference(terms):
    n=np.arange(1,terms+1,2,dtype=float);pi=np.pi
    return float(16/pi**4*np.sum((1-2*np.tanh(n*pi/2)/(n*pi))/n**4))
def profile(nodes,terms):
    y=nodes[:,1];z=nodes[:,2];s=np.zeros(len(nodes));pi=np.pi
    for n in range(1,terms+1,2):s+=np.sin(n*pi*y)*(1-np.cosh(n*pi*(z-0.5))/np.cosh(n*pi/2))/n**3
    return np.column_stack((8/pi**3*s,np.zeros((len(nodes),2))))
def face_rule(order):
    x,w=np.polynomial.legendre.leggauss(order);x=(x+1)/2;w=w/2
    a,b=np.meshgrid(x,x,indexing='ij');wa,wb=np.meshgrid(w,w,indexing='ij');lam=np.stack(((1-a)*(1-b),a,(1-a)*b),axis=-1).reshape(-1,3);weights=(wa*wb*(1-a)*2).reshape(-1)
    phi=np.column_stack((lam*(2*lam-1),4*lam[:,0]*lam[:,1],4*lam[:,0]*lam[:,2],4*lam[:,1]*lam[:,2]));return phi,weights
def edge_map(cells,loc):
    edges={}
    for ids,nodes in zip(cells,loc):
        for i,(a,b) in enumerate(EDGES):
            key=tuple(sorted((int(ids[a]),int(ids[b]))));node=int(nodes[4+i]);assert key not in edges or edges[key]==node;edges[key]=node
    return edges
def audit(d,order):
    xyz=np.asarray(d['vertices']);nodes=np.asarray(d['nodes']);cells=np.asarray(d['cells']);loc=np.asarray(d['cell_nodes']);u=np.asarray(d['velocity']);old=np.asarray(d['initial_velocity']);p=np.asarray(d['pressure']);force=np.asarray(d['body_force']);lam,w=quadrature(order);mom=np.zeros_like(u);scale=np.zeros_like(u);weak=np.zeros(len(xyz));pnum=0.;pden=0.;divnorm=0.
    for ids,el in zip(cells,loc):
        verts=xyz[ids];m=np.column_stack((np.ones(4),verts));vol=abs(np.linalg.det(m))/6;g=np.linalg.inv(m)[1:,:].T;phi,grad=basis(lam,g);weight=w*vol;v=phi@u[el];before=phi@old[el];gvel=np.einsum('ik,qij->qkj',u[el],grad);pressure=lam@p[ids];f=phi@force[el]
        transient=phi.T@(weight[:,None]*(-f if d.get('steady') else d['rho']*(v-before)/d['dt']-f));visc=d['mu']*np.einsum('q,qij,qkj->ik',weight,grad,gvel);press=-np.einsum('q,q,qij->ij',weight,pressure,grad);mom[el]+=transient+visc+press;scale[el]+=abs(transient)+abs(visc)+abs(press)
        div=np.trace(gvel,axis1=1,axis2=2);weak[ids]+=lam.T@(weight*div);divnorm+=np.sum(weight*div**2);position=lam@verts;reference=d['pressure_gradient']*(1-position[:,0]);pnum+=np.sum(weight*(pressure-reference)**2);pden+=np.sum(weight*reference**2)
    edges=edge_map(cells,loc);fshape,fw=face_rule(order);tractions=dict(zip(d['traction_faces'],np.asarray(d['traction'])));outflow=0.;net=0.
    for i,face in enumerate(d['boundary_faces']):
        v=face['vertices'];ids=[*v,edges[tuple(sorted((v[0],v[1])))],edges[tuple(sorted((v[0],v[2])))],edges[tuple(sorted((v[1],v[2])))]];normal=np.asarray(face['normal']);area=face['area'];a,b,c=xyz[v];cross=np.cross(b-a,c-a);assert abs(np.linalg.norm(cross)/2-area)<1e-12 and abs(np.linalg.norm(normal)-1)<1e-12 and abs(abs(np.dot(cross/np.linalg.norm(cross),normal))-1)<1e-12
        q=area*np.dot(fw,(fshape@u[ids])@normal);net+=q
        if normal[0]>0.99:outflow+=q
        if i in tractions:
            loads=area*(fshape.T@fw)[:,None]*tractions[i];mom[ids]-=loads;scale[ids]+=abs(loads)
    free=np.ones(len(u),bool);free[np.asarray(d['boundary_nodes'])]=False
    result={'relative_uncondensed_momentum':float(np.max(abs(mom[free]))/max(np.max(scale[free]),1e-300)),'maximum_weak_divergence_m3_s':float(np.max(abs(weak))),'pressure_volume_relative':float(np.sqrt(pnum/pden)),'divergence_l2_per_s':float(np.sqrt(divnorm)),'outlet_flow_m3_s':float(outflow),'net_flux_m3_s':float(net)}
    if d.get('steady'):
        result['maximum_reported_reaction_error_n']=float(np.max(np.abs(mom-np.asarray(d['momentum_residual_n']))))
    return result
def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);prior=json.loads((root/'prior-run.json').read_text());assert prior['scientific_status']=='passed'
    q81,q121,q321,q481=map(flow_reference,(81,121,321,481));cases=[]
    for n in (2,3,4):
        d=json.loads((root/f'case-{n}.json').read_text());assert d['schema']=='tetra-p2-duct-v1' and d['rho']==1. and d['mu']==0.1 and d['dt']==1000. and d['pressure_gradient']==0.2
        xyz=np.asarray(d['nodes']);assert np.max(abs(np.asarray(d['initial_velocity'])-profile(xyz,81)))<1e-12 and np.max(abs(np.asarray(d['body_force'])))==0.
        fixed=np.asarray(d['boundary_nodes']);assert np.max(abs(np.asarray(d['velocity'])[fixed]))<1e-10 and np.max(abs(np.asarray(d['boundary_velocity'])))==0.
        faces=d['boundary_faces'];expected=[i for i,f in enumerate(faces) if abs(f['normal'][0])>0.99];assert d['traction_faces']==expected
        for i,t in zip(expected,d['traction']):assert np.max(abs(np.asarray(t)-([0.2,0.,0.] if faces[i]['normal'][0]<0 else [0.,0.,0.])))<1e-14
        lo=audit(d,8);hi=audit(d,12);node_ref=0.2*(1-np.asarray(d['vertices'])[:,0]);node_err=float(np.linalg.norm(np.asarray(d['pressure'])-node_ref)/np.linalg.norm(node_ref));cases.append({'n':n,'audit':hi,'quadrature_difference':max(abs(lo[k]-hi[k]) for k in lo),'pressure_nodal_relative':node_err,'flow_relative_to_81':abs(hi['outlet_flow_m3_s']-q81)/q81,'flow_relative_to_481':abs(hi['outlet_flow_m3_s']-q481)/q481,'diagnostics':d['diagnostics']})
    flow=[c['flow_relative_to_81'] for c in cases];checks={'flow_refines':flow[2]<flow[1]<flow[0],'finest_flow':flow[2]<0.1,'finest_pressure_nodal':cases[2]['pressure_nodal_relative']<0.1,'uncondensed_momentum':all(c['audit']['relative_uncondensed_momentum']<=1e-9 for c in cases),'weak_divergence':all(c['audit']['maximum_weak_divergence_m3_s']<=1e-10 for c in cases),'net_flux':all(abs(c['audit']['net_flux_m3_s'])<=1e-10 for c in cases),'quadrature':all(c['quadrature_difference']<=1e-8 for c in cases),'series_81_121':abs(q81-q121)/q121<=1e-7,'prior_p2_pass_retained':True}
    followup={'series_321_481':abs(q321-q481)/q481<=1e-7,'finest_flow_481':cases[2]['flow_relative_to_481']<0.1}
    result={'schema':'tetra-p2-duct-audit-v1','audit_integrity':'passed','scientific_status':'passed' if all(checks.values()) else 'failed','checks':checks,'followup_status':'passed' if all(followup.values()) else 'failed','followup_checks':followup,'series':{'q81':q81,'q121':q121,'q321':q321,'q481':q481,'relative_81_121':abs(q81-q121)/q121,'relative_321_481':abs(q321-q481)/q481},'cases':cases,'limitations':'Synthetic straight square duct; not anatomy, clinical validation, or nonlinear multiscale acceptance.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
