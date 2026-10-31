#!/usr/bin/env python3
"""Independently reconstruct P2 Cauchy shear on a coupled fixture's endpoint meshes."""
import json
import sys
from pathlib import Path
import numpy as np

EDGES=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))

def sample(vertices, cells, cell_nodes, velocity, face_vertices, bary, mu):
    face_set=set(face_vertices)
    owners=[i for i,c in enumerate(cells) if face_set.issubset(c)]
    if len(owners)!=1: raise ValueError('boundary owner')
    i=owners[0]; ids=cells[i]; xyz=vertices[ids]
    # Solve affine barycentric coefficients independently in global coordinates.
    coeff=np.linalg.solve(np.column_stack((np.ones(4),xyz)),np.eye(4))
    g=coeff[1:,:].T
    lam=np.zeros(4)
    for v,w in zip(face_vertices,bary):lam[list(ids).index(v)]=w
    grad=np.empty((10,3))
    grad[:4]=(4*lam[:,None]-1)*g
    for j,(a,b) in enumerate(EDGES):grad[4+j]=4*(lam[a]*g[b]+lam[b]*g[a])
    G=velocity[cell_nodes[i]].T@grad
    p=vertices[face_vertices]
    cross=np.cross(p[1]-p[0],p[2]-p[0]); area=np.linalg.norm(cross)/2
    normal=cross/(2*area)
    opposite=next(v for v in ids if v not in face_set)
    if np.dot(normal,vertices[opposite]-p[0])>0:normal=-normal
    t=mu*(G+G.T)@normal
    shear=-(t-normal*np.dot(normal,t))
    return bary@p,area/3,G,shear

def main():
    case,out=map(Path,sys.argv[1:3]);d=json.loads(case.read_text());initial=d['initial'];final=d['final'];samples=d['wall_shear']['samples']
    vertices=[np.asarray(initial['vertices']),np.asarray(final['fluid_vertices_m'])]
    velocities=[np.asarray(initial['velocity']),np.asarray(final['fluid_velocity_m_s'])]
    cells=np.asarray(initial['cells']);nodes=np.asarray(initial['cell_nodes']);faces=initial['boundary_faces'];mu=initial['mu']
    selected=[x['fluid_face'] for x in initial['interface_mapping']]
    if len(samples)!=3*len(selected) or [x['face'] for x in samples]!=[f for f in selected for _ in range(3)]:raise ValueError('selection or sample count')
    maxerr={'position_m':0.,'area_weight_m2':0.,'gradient_per_s':0.,'shear_pa':0.,'tawss_pa':0.,'osi':0.,'peak_pa':0.}
    max_wss=0.
    def check(key,actual,expected,atol,rtol=1e-9):
        actual=np.asarray(actual);expected=np.asarray(expected)
        if not np.all(np.isfinite(actual)) or not np.allclose(actual,expected,atol=atol,rtol=rtol):raise ValueError(f'{key} mismatch')
        maxerr[key]=max(maxerr[key],float(np.max(np.abs(actual-expected))))
    for row in samples:
        face=faces[row['face']]['vertices'];bary=np.asarray(row['barycentric'])
        if not np.isclose(bary.sum(),1,atol=1e-14) or np.min(bary)<0:raise ValueError('barycentric weights')
        values=[]
        for j,label in enumerate(('initial','final')):
            pos,area,grad,shear=sample(vertices[j],cells,nodes,velocities[j],face,bary,mu);values.append(shear)
            check('position_m',row[label+'_position_m'],pos,1e-14)
            check('area_weight_m2',row[label+'_area_weight_m2'],area,1e-18)
            check('gradient_per_s',row[label+'_gradient_per_s'],grad,1e-9)
            check('shear_pa',row[label+'_shear_pa'],shear,1e-11)
            max_wss=max(max_wss,float(np.linalg.norm(shear)))
        mag=np.linalg.norm(values,axis=1);avg=(mag[0]+mag[1])/2;vec=(values[0]+values[1])/2
        check('tawss_pa',row['sampled_tawss_pa'],avg,1e-11)
        check('peak_pa',row['sampled_peak_pa'],max(mag),1e-11)
        osi=None if avg==0 else min(.5,max(0.,.5*(1-np.linalg.norm(vec)/avg)))
        if osi is None:
            if row['sampled_osi'] is not None:raise ValueError('undefined OSI')
        else:check('osi',row['sampled_osi'],osi,1e-10)
    result={'checks_passed':True,'samples':len(samples),'faces':len(selected),'maximum_absolute_errors':maxerr,'maximum_endpoint_shear_pa':max_wss,'scope':'two endpoint samples of the synthetic coupled fixture; no cycle or clinical inference'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
