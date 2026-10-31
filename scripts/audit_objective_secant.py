#!/usr/bin/env python3
"""Reassemble the objective map and audit its path-integrated tangent."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)!=3:raise SystemExit('usage: audit_objective_secant.py TRACE_JSON OUTPUT_JSON')
    raw=Path(sys.argv[1]).read_bytes();d=json.loads(raw);xf=np.asarray(d['fluid_points']);xs=np.asarray(d['solid_points'])
    ff={int(i):np.asarray(v,dtype=int) for i,v in d['fluid_faces']};sf=[np.asarray(v,dtype=int) for v in d['solid_faces']]
    ids=np.asarray(d['fluid_nodes'],dtype=int);lookup={v:i for i,v in enumerate(ids)};nf=len(ids);ns=len(xs);mass=np.zeros((nf,nf));coupling=np.zeros((nf,ns))
    for face in ff.values():
        p=xf[face];area=np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2;local=[lookup[v] for v in face]
        mass[np.ix_(local,local)]+=area/12*(np.ones((3,3))+np.eye(3))
    for sample in d['samples']:
        face=ff[sample['face']];bary=np.asarray(sample['bary']);pos=np.asarray(sample['position']);candidates=[]
        assert np.linalg.norm(bary@xf[face]-pos)<1e-12
        for solid in sf:
            matrix=np.vstack((xs[solid,:2].T,np.ones(3)));weights=np.linalg.lstsq(matrix,np.r_[pos[:2],1.],rcond=None)[0]
            if np.linalg.norm(matrix@weights-np.r_[pos[:2],1.])<1e-11 and np.min(weights)>-1e-10 and np.max(weights)<1+1e-10:candidates.append((solid,weights))
        assert candidates
        solid,weights=candidates[0];weights=np.clip(weights,0.,1.);weights/=weights.sum();local=[lookup[v] for v in face]
        coupling[np.ix_(local,solid)]+=sample['area']*np.outer(bary,weights)
    projection=np.linalg.solve(mass,coupling);anchors=np.asarray(d['anchors'],dtype=int)
    # The analytic, non-conjugating norm permits complex-step differentiation.
    def frame(x):
        a=x[1]-x[0];b=x[2]-x[0];e1=a/np.sqrt(a@a);normal=np.cross(a,b);e3=normal/np.sqrt(normal@normal);e2=np.cross(e3,e1)
        return np.stack((e1,e2,e3))
    reference=frame(xs[anchors]);gap=(xf[ids]-projection@xs)@reference.T
    def mapping(u):return projection@u+gap@(frame(xs[anchors]+u[anchors])-reference)
    old=np.asarray(d['old_displacement']);new=np.asarray(d['new_displacement']);velocity=np.asarray(d['velocity']);forces=np.asarray(d['fluid_forces'])
    # Sampled geometry is an independent check, not a proof between samples.
    ref_a=xs[anchors[1]]-xs[anchors[0]];span=np.linalg.norm(ref_a);samples=np.linspace(0.,1.,10001)
    current=xs[anchors][None,:,:]+old[anchors][None,:,:]+samples[:,None,None]*(new-old)[anchors][None,:,:]
    a=current[:,1]-current[:,0];b=current[:,2]-current[:,0];an=np.linalg.norm(a,axis=1)/span;bn=np.linalg.norm(b,axis=1)/span
    sine=np.linalg.norm(np.cross(a,b),axis=1)/(np.linalg.norm(a,axis=1)*np.linalg.norm(b,axis=1))
    assert min(np.min(an),np.min(bn))>=.01 and max(np.max(an),np.max(bn))<=10. and np.min(sine)>=.01
    sampled_min_edge=float(min(np.min(an),np.min(bn)));sampled_min_sine=float(np.min(sine))
    start=mapping(old);end=mapping(new);start_error=float(np.max(np.abs(start-np.asarray(d['start']))));end_error=float(np.max(np.abs(end-np.asarray(d['end']))))
    quadrature,weights=np.polynomial.legendre.leggauss(64);quadrature=(quadrature+1)/2;weights=weights/2;eps=1e-25
    mapped=np.zeros((nf,3));transferred=np.zeros((ns,3))
    for t,weight in zip(quadrature,weights):
        path=old+t*(new-old)
        mapped+=weight*np.imag(mapping(path.astype(complex)+1j*eps*velocity))/eps
        for i in range(ns):
            for k in range(3):
                direction=np.zeros((ns,3),dtype=complex);direction[i,k]=1j*eps
                derivative=np.imag(mapping(path.astype(complex)+direction))/eps
                transferred[i,k]+=weight*np.sum(forces*derivative)
    recorded_mapped=np.asarray(d['mapped_velocity']);recorded_forces=np.asarray(d['solid_forces'])
    velocity_error=float(np.max(np.abs(mapped-recorded_mapped)));force_error=float(np.max(np.abs(transferred-recorded_forces)))
    virtual_work_error=float(abs(np.sum(forces*recorded_mapped)-np.sum(recorded_forces*velocity)))
    increment=new-old;step_work_error=float(abs(np.sum(forces*(end-start))-np.sum(recorded_forces*increment)))
    resultant_error=float(np.max(np.abs(np.sum(forces,axis=0)-np.sum(recorded_forces,axis=0))))
    assert d['quadrature_points']==64 and d['path_intervals']>1 and d['secant_error_m']<=d['secant_tolerance_m']
    assert max(start_error,end_error)<1e-10 and max(velocity_error,force_error)<1e-8
    assert max(virtual_work_error,step_work_error,resultant_error)<1e-8
    report={'trace_sha256':hashlib.sha256(raw).hexdigest(),'numpy_version':np.__version__,'reference_quadrature_points':64,'complex_step':eps,
      'sampled_path_points':len(samples),'sampled_minimum_edge_ratio':sampled_min_edge,'sampled_minimum_sine':sampled_min_sine,
      'start_error_m':start_error,'end_error_m':end_error,'velocity_error':velocity_error,'force_error_n':force_error,
      'virtual_work_error':virtual_work_error,'step_work_error':step_work_error,'resultant_error_n':resultant_error,
      'scope':'Dense independent nonmatching-surface reconstruction with complex-step path Jacobians. No full FSI integration, continuous volume-mesh certification, anatomical or clinical validation.'}
    Path(sys.argv[2]).write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print('independent objective secant audit passed')


if __name__=='__main__':main()
