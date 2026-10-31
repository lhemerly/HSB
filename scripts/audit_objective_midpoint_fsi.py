#!/usr/bin/env python3
"""Independently audit two-step objective midpoint FSI interface data."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)!=3:raise SystemExit('usage: audit_objective_midpoint_fsi.py TRACE_JSON OUTPUT_JSON')
    raw=Path(sys.argv[1]).read_bytes();d=json.loads(raw);xf=np.asarray(d['fluid_points']);xs=np.asarray(d['solid_points'])
    ff={int(i):np.asarray(v,dtype=int) for i,v in d['fluid_faces']};sf=[np.asarray(v,dtype=int) for _,v in d['solid_faces']]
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
    old=np.asarray(d['old']);new=np.asarray(d['new']);dt=d['dt'];forces=np.asarray(d['fluid_forces']);stage_force=np.asarray(d['solid_stage_forces'])
    start=mapping(old);end=mapping(new);stage_s=(new-old)/dt;stage_f=(end-start)/dt
    wall=2*stage_f-np.asarray(d['prior_wall'])
    kinematic_error=max(float(np.max(np.abs(stage_s-d['stage_s']))),float(np.max(np.abs(stage_f-d['stage_f']))),float(np.max(np.abs(wall-d['endpoint_wall']))))
    residual=np.asarray(d['stage_fluid_residual']);old_residual=np.asarray(d['old_fluid_residual']);endpoint_residual=np.asarray(d['endpoint_fluid_residual'])
    residual_error=float(np.max(np.abs(endpoint_residual-(2*residual-old_residual))))
    condensed=-residual[ids].copy();edges={}
    for nodes in d['interface_face_nodes']:
        for edge,(a,b) in zip(nodes[3:],[(0,1),(0,2),(1,2)]):
            pair=tuple(sorted((nodes[a],nodes[b])))
            if edge in edges:assert edges[edge]==pair
            edges[edge]=pair
    for edge,(a,b) in edges.items():
        condensed[lookup[a]]-=residual[edge]/2;condensed[lookup[b]]-=residual[edge]/2
    condensation_error=float(np.max(np.abs(condensed-forces)))
    quad,weights=np.polynomial.legendre.leggauss(64);quad=(quad+1)/2;weights=weights/2;eps=1e-25
    def tangent(u,v):return np.imag(mapping(u.astype(complex)+1j*eps*v))/eps
    transferred=np.zeros((ns,3))
    for t,weight in zip(quad,weights):
        path=old+t*(new-old)
        for i in range(ns):
            for k in range(3):
                direction=np.zeros((ns,3));direction[i,k]=1.
                transferred[i,k]+=weight*np.sum(forces*tangent(path,direction))
    transpose_error=float(np.max(np.abs(transferred-stage_force)))
    load_error=float(np.max(np.abs(np.asarray(d['endpoint_solid_force'])-(2*transferred-np.asarray(d['old_solid_force'])))))
    fluid_power=float(np.sum(forces*stage_f));solid_power=float(np.sum(transferred*stage_s));power_error=abs(solid_power-fluid_power)
    power_report_error=abs((solid_power-fluid_power)-d['power_residual'])
    origin=np.asarray(d['assembly_fluid_points'])[ids[0]];assembly=np.asarray(d['assembly_fluid_points'])[ids]-origin
    midpoint=xf[ids]-origin+(start+end)/2;solid_end=xs-origin+new;solid_mid=xs-origin+(old+new)/2
    assembly_moment=np.sum(np.cross(assembly,forces),axis=0)-np.sum(np.cross(solid_end,transferred),axis=0)
    midpoint_moment=np.sum(np.cross(midpoint,forces),axis=0)-np.sum(np.cross(solid_mid,transferred),axis=0)
    moment=max(float(np.max(np.abs(assembly_moment))),float(np.max(np.abs(midpoint_moment))))
    assert max(kinematic_error,residual_error,condensation_error,transpose_error,load_error,power_error,power_report_error)<1e-8
    assert moment<1e-6 and d['reconstructed_load_error']>1e-16
    report={'trace_sha256':hashlib.sha256(raw).hexdigest(),'numpy_version':np.__version__,'complex_step':eps,'reference_quadrature_points':64,
        'kinematic_error':kinematic_error,'fluid_endpoint_residual_error_n':residual_error,'p2_condensation_error_n':condensation_error,
        'stage_transpose_error_n':transpose_error,'endpoint_structural_load_error_n':load_error,'stage_power_error_w':power_error,'reported_power_error_w':power_report_error,
        'solver_geometry_moment_residual_nm':assembly_moment.tolist(),'midpoint_geometry_moment_residual_nm':midpoint_moment.tolist(),
        'scope':'Two-step standalone objective midpoint FSI interface reconstruction; not a full independent fluid or structure solve, circulation, checkpoint, convergence, anatomical or clinical validation.'}
    Path(sys.argv[2]).write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print('independent midpoint FSI interface audit passed')


if __name__=='__main__':main()
