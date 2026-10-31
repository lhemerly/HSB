#!/usr/bin/env python3
"""Reconstruct the corrected mortar operator independently from quadrature."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)!=3: raise SystemExit('usage: audit_rigid_mortar.py TRACE_JSON OUTPUT_JSON')
    raw=Path(sys.argv[1]).read_bytes(); d=json.loads(raw)
    xf=np.asarray(d['fluid_points']); xs=np.asarray(d['solid_points'])
    ff={int(i):np.asarray(ids,dtype=int) for i,ids in d['fluid_faces']}
    sf=[np.asarray(ids,dtype=int) for ids in d['solid_faces']]
    nodes=np.asarray(d['fluid_nodes'],dtype=int); index={v:i for i,v in enumerate(nodes)}
    ns=len(xs); nf=len(nodes); mass=np.zeros((nf,nf)); coupling=np.zeros((nf,ns)); weights=np.zeros(ns)
    for ids in ff.values():
        p=xf[ids];area=np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2
        local=[index[v] for v in ids];mass[np.ix_(local,local)] += area/12*(np.ones((3,3))+np.eye(3))
    for sample in d['samples']:
        ids=ff[sample['face']]; bary=np.asarray(sample['bary']); area=sample['area'];pos=np.asarray(sample['position'])
        assert np.linalg.norm(bary@xf[ids]-pos)<1e-12
        candidates=[]
        for face in sf:
            matrix=np.vstack((xs[face,:2].T,np.ones(3)));w=np.linalg.lstsq(matrix,np.r_[pos[:2],1.],rcond=None)[0]
            if np.linalg.norm(matrix@w-np.r_[pos[:2],1.])<1e-11 and np.min(w)>-1e-10 and np.max(w)<1+1e-10:candidates.append((face,w))
        assert candidates
        face,w=candidates[0];w=np.clip(w,0.,1.);w/=w.sum();local=[index[v] for v in ids]
        coupling[np.ix_(local,face)] += area*np.outer(bary,w)
        weights[face]+=area*w
    projection=np.linalg.solve(mass,coupling)
    ids=np.flatnonzero(weights>0);alpha=weights[ids]/weights.sum()
    center=xs[ids[0]]+np.sum(alpha[:,None]*(xs[ids]-xs[ids[0]]),axis=0)
    rel=xs[ids]-center; scale=float(np.max(np.linalg.norm(rel,axis=1)));r=rel/scale
    inertia=sum(a*(np.dot(q,q)*np.eye(3)-np.outer(q,q)) for a,q in zip(alpha,r))
    inverse=np.linalg.inv(inertia)
    gap=(xf[nodes]-center-projection@(xs-center))/scale
    def apply(u):
        omega=inverse@np.sum(alpha[:,None]*np.cross(r,u[ids]-u[ids[0]]),axis=0)
        return projection@u+np.cross(omega,gap)
    force=np.asarray(d['fluid_forces']); torque=np.sum(np.cross(gap,force),axis=0);q=inverse.T@torque
    correction=alpha[:,None]*np.cross(q,r); expected=projection.T@force
    expected[ids]+=correction;expected[ids[0]]-=correction.sum(axis=0)
    values=np.asarray(d['solid_values']); predicted=apply(values); actual=np.asarray(d['solid_forces'])
    projection_error=float(np.max(np.abs(predicted-np.asarray(d['projected']))))
    force_error=float(np.max(np.abs(expected-actual)))
    rigid_error=float(np.max(np.abs(apply(np.asarray(d['rigid_input']))-np.asarray(d['rigid_projected']))))
    assert max(projection_error,force_error,rigid_error)<1e-10
    raw_force=np.asarray(d['raw_solid_forces'])
    fluid_moment=np.cross(xf[nodes],force).sum(axis=0)
    raw_moment=float(np.max(np.abs(fluid_moment-np.cross(xs,raw_force).sum(axis=0))))
    corrected_moment=float(np.max(np.abs(fluid_moment-np.cross(xs,actual).sum(axis=0))))
    work_error=float(abs(np.sum(force*predicted)-np.sum(actual*values)))
    assert raw_moment>1e-5 and corrected_moment<1e-10 and work_error<1e-9
    solid_displacement=values*0.001; fluid_displacement=apply(solid_displacement)
    current=float(np.max(np.abs(np.cross(xf[nodes]+fluid_displacement,force).sum(axis=0)-np.cross(xs+solid_displacement,actual).sum(axis=0))))
    assert abs(current-d['current_moment_error'])<1e-10 and current>1e-8
    result={'trace_sha256':hashlib.sha256(raw).hexdigest(),'numpy_version':np.__version__,'solid_interface_vertices':len(ids),'fluid_interface_vertices':nf,'reference_max_gap_over_radius':float(np.max(np.linalg.norm(gap,axis=1))),'inertia_eigenvalues':np.linalg.eigvalsh(inertia).tolist(),'projection_max_error':projection_error,'transpose_max_error':force_error,'rigid_projection_max_error':rigid_error,'raw_reference_moment_error':raw_moment,'corrected_reference_moment_error':corrected_moment,'deformed_moment_error':current,'work_error':work_error,'scope':'Synthetic nonmatching charted interface. Reassembled dense projection, rigid fit and transpose; the deformed moment residual remains nonzero. No anatomical or clinical validation.'}
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print('independent rigid mortar audit passed')


if __name__=='__main__':main()
