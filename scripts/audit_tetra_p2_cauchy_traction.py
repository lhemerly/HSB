#!/usr/bin/env python3
"""Independent volume/face quadrature for manufactured Cauchy traction cases."""
import json,sys
from pathlib import Path
import numpy as np
from audit_tetra_oseen_volume import quadrature
from audit_tetra_p2 import basis
from audit_tetra_p2_duct import edge_map,face_rule

def audit(d,key,order):
    xyz=np.asarray(d['vertices']);nodes=np.asarray(d['nodes']);cells=np.asarray(d['cells']);loc=np.asarray(d['cell_nodes']);solution=d[key];u=np.asarray(solution['velocity']);p=np.asarray(solution['pressure']);mu=d['mu'];lam,w=quadrature(order);momentum=np.zeros_like(u);weak=np.zeros(len(xyz))
    for ids,el in zip(cells,loc):
        verts=xyz[ids];matrix=np.column_stack((np.ones(4),verts));vol=abs(np.linalg.det(matrix))/6;g=np.linalg.inv(matrix)[1:,:].T;_,grad=basis(lam,g);gu=np.einsum('ik,qij->qkj',u[el],grad);weights=w*vol
        visc=mu*(np.einsum('q,qia,qka->ik',weights,grad,gu)+np.einsum('q,qia,qak->ik',weights,grad,gu));pressure=-np.einsum('q,q,qik->ik',weights,lam@p[ids],grad);momentum[el]+=visc+pressure
        weak[ids]+=lam.T@(weights*np.trace(gu,axis1=1,axis2=2))
    edges=edge_map(cells,loc);shape,fw=face_rule(order);outlet=0.;net=0.;traction_power=0.
    tr=dict(zip(d['traction_faces'],np.asarray(d['traction'] if key=='physical' else d['constant_traction'])))
    for i,face in enumerate(d['boundary_faces']):
        v=face['vertices'];idx=[*v,*[edges[tuple(sorted((v[a],v[b])))] for a,b in ((0,1),(0,2),(1,2))]];n=np.asarray(face['normal']);area=face['area'];flux=area*np.dot(fw,(shape@u[idx])@n);net+=flux
        if n[0]>.99:outlet+=flux
        if i in tr:
            t=tr[i];t=np.tile(t,(6,1)) if t.ndim==1 else t
            loads=area*shape.T@(fw[:,None]*(shape@t));momentum[idx]-=loads;traction_power+=float(area*np.dot(fw,np.sum((shape@u[idx])*(shape@t),axis=1)))
    free=np.ones(len(nodes),bool);free[np.asarray(d['boundary_nodes'])]=False;expected=np.column_stack((nodes[:,1]*(1-nodes[:,1]),np.zeros((len(nodes),2))));pref=.2*(1-xyz[:,0])
    return {'velocity_max_error':float(np.max(abs(u-expected))),'pressure_max_error':float(np.max(abs(p-pref))),'outlet_flow':float(outlet),'net_flux':float(net),'reaction_max_error':float(np.max(abs(momentum-np.asarray(solution['momentum_residual_n'])))),'free_residual':float(np.max(abs(momentum[free]))),'weak_divergence':float(np.max(abs(weak))),'traction_power':traction_power}

def main():
    directory,out=map(Path,sys.argv[1:3]);cases=[]
    for n in (2,3,4):
        d=json.loads((directory/f'case-{n}.json').read_text());assert d['schema']=='tetra-p2-cauchy-traction-v1' and d['n']==n
        nodes=np.asarray(d['nodes']);faces=d['boundary_faces'];edges=edge_map(np.asarray(d['cells']),np.asarray(d['cell_nodes']))
        for face_id,t in zip(d['traction_faces'],d['traction']):
            f=faces[face_id];v=f['vertices'];idx=[*v,*[edges[tuple(sorted((v[a],v[b])))] for a,b in ((0,1),(0,2),(1,2))]];nrm=np.asarray(f['normal']);p=nodes[idx];expected=np.column_stack((-.2*(1-p[:,0])*nrm[0],.1*(1-2*p[:,1])*nrm[0],np.zeros(6)))
            if not np.allclose(t,expected,atol=1e-14,rtol=1e-14):raise ValueError('traction profile')
        physical=audit(d,'physical',8);pressure_only=audit(d,'pressure_only',8);low=audit(d,'physical',6)
        if max(physical['velocity_max_error'],physical['pressure_max_error'],abs(physical['outlet_flow']-1/6),abs(physical['net_flux']),physical['reaction_max_error'],physical['free_residual'],physical['weak_divergence'])>1e-8:raise ValueError('manufactured solution failed')
        if max(pressure_only['reaction_max_error'],pressure_only['free_residual'],pressure_only['weak_divergence'])>1e-8:raise ValueError('pressure-only residual failed')
        cases.append({'n':n,'physical':physical,'pressure_only':pressure_only,'quadrature_difference':max(abs(low[k]-physical[k]) for k in low)})
    result={'checks_passed':True,'cases':cases,'scope':'manufactured steady plane Poiseuille flow with exact velocity prescribed on the non-port faces; not full-cycle, an anatomical duct, or clinical validation'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
