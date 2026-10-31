#!/usr/bin/env python3
"""Reassemble a nonlinear mortar map and verify its tangent by finite differences."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)!=3: raise SystemExit('usage: audit_objective_mortar.py TRACE_JSON OUTPUT_JSON')
    raw=Path(sys.argv[1]).read_bytes();d=json.loads(raw)
    xf=np.asarray(d['fluid_points']);xs=np.asarray(d['solid_points'])
    ff={int(i):np.asarray(v,dtype=int) for i,v in d['fluid_faces']};sf=[np.asarray(v,dtype=int) for v in d['solid_faces']]
    nodes=np.asarray(d['fluid_nodes'],dtype=int);index={v:i for i,v in enumerate(nodes)};nf=len(nodes);ns=len(xs)
    mass=np.zeros((nf,nf));coupling=np.zeros((nf,ns))
    for ids in ff.values():
        p=xf[ids];area=np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2
        local=[index[v] for v in ids];mass[np.ix_(local,local)]+=area/12*(np.ones((3,3))+np.eye(3))
    for sample in d['samples']:
        ids=ff[sample['face']];bary=np.asarray(sample['bary']);pos=np.asarray(sample['position']);area=sample['area'];candidates=[]
        assert np.linalg.norm(bary@xf[ids]-pos)<1e-12
        for face in sf:
            m=np.vstack((xs[face,:2].T,np.ones(3)));w=np.linalg.lstsq(m,np.r_[pos[:2],1.],rcond=None)[0]
            if np.linalg.norm(m@w-np.r_[pos[:2],1.])<1e-11 and np.min(w)>-1e-10 and np.max(w)<1+1e-10:candidates.append((face,w))
        assert candidates
        face,w=candidates[0];w=np.clip(w,0.,1.);w/=w.sum();local=[index[v] for v in ids]
        coupling[np.ix_(local,face)]+=area*np.outer(bary,w)
    projection=np.linalg.solve(mass,coupling);anchors=np.asarray(d['anchors'],dtype=int)
    def frame(coords):
        a=coords[1]-coords[0];b=coords[2]-coords[0]
        e1=a/np.linalg.norm(a);e3=np.cross(a,b);e3/=np.linalg.norm(e3);e2=np.cross(e3,e1)
        return np.stack((e1,e2,e3))
    reference=frame(xs[anchors]);gap=(xf[nodes]-projection@xs)@reference.T
    def mapping(u):return projection@u+gap@(frame(xs[anchors]+u[anchors])-reference)
    u=np.asarray(d['displacement']);v=np.asarray(d['velocity']);force=np.asarray(d['fluid_forces'])
    displacement_error=float(np.max(np.abs(mapping(u)-np.asarray(d['mapped_displacement']))));assert displacement_error<1e-10
    eps=1e-6;jac=np.zeros((3*nf,3*ns))
    for i in range(ns):
        for k in range(3):
            delta=np.zeros_like(u);delta[i,k]=eps
            jac[:,3*i+k]=((mapping(u+delta)-mapping(u-delta))/(2*eps)).reshape(-1)
    tangent=(jac@v.reshape(-1)).reshape(nf,3);transpose=(jac.T@force.reshape(-1)).reshape(ns,3)
    tangent_error=float(np.max(np.abs(tangent-np.asarray(d['mapped_velocity']))))
    transpose_error=float(np.max(np.abs(transpose-np.asarray(d['solid_forces']))))
    assert tangent_error<1e-8 and transpose_error<1e-8
    work_error=float(abs(np.sum(force*np.asarray(d['mapped_velocity']))-np.sum(np.asarray(d['solid_forces'])*v)))
    moment_error=float(np.max(np.abs(np.cross(xf[nodes]+mapping(u),force).sum(axis=0)-np.cross(xs+u,np.asarray(d['solid_forces'])).sum(axis=0))))
    assert work_error<1e-9 and moment_error<1e-9
    result={'trace_sha256':hashlib.sha256(raw).hexdigest(),'numpy_version':np.__version__,'anchors':anchors.tolist(),'fluid_nodes':nf,'structural_vertices':ns,'finite_difference_epsilon':eps,'displacement_error':displacement_error,'finite_difference_tangent_error':tangent_error,'finite_difference_transpose_error':transpose_error,'work_error':work_error,'current_moment_error':moment_error,'scope':'Synthetic nonmatching charted surface. Dense reconstruction and finite-difference Jacobian only; objective transfer is not integrated into the FSI time stepper or validated anatomically.'}
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print('independent objective mortar audit passed')


if __name__=='__main__':main()
