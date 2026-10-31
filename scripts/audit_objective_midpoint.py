#!/usr/bin/env python3
"""Independently audit midpoint history, transpose and stage balances."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)!=3:raise SystemExit('usage: audit_objective_midpoint.py TRACE_JSON OUTPUT_JSON')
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
    old=np.asarray(d['old']);new=np.asarray(d['new']);nxt=np.asarray(d['next']);dt=d['dt'];velocity=np.asarray(d['velocity']);forces=np.asarray(d['fluid_forces'])
    eps=1e-25
    def tangent(u,v):return np.imag(mapping(u.astype(complex)+1j*eps*v))/eps
    start=mapping(old);end=mapping(new);next_end=mapping(nxt)
    stage_s=(new-old)/dt;endpoint_s=2*stage_s-velocity
    initial_wall=tangent(old,velocity);stage_f=(end-start)/dt;endpoint_f=2*stage_f-initial_wall
    next_stage_f=(next_end-end)/dt;next_endpoint_f=2*next_stage_f-endpoint_f
    recorded={k:np.asarray(d[k]) for k in ['start','end','next_end','stage_s','endpoint_s','stage_f','endpoint_f','next_stage_f','next_endpoint_f']}
    calculated=dict(start=start,end=end,next_end=next_end,stage_s=stage_s,endpoint_s=endpoint_s,stage_f=stage_f,endpoint_f=endpoint_f,next_stage_f=next_stage_f,next_endpoint_f=next_endpoint_f)
    history_error=max(float(np.max(np.abs(calculated[k]-recorded[k]))) for k in calculated)
    endpoint_error=float(np.max(np.abs(endpoint_f-tangent(new,endpoint_s))))
    quadrature,weights=np.polynomial.legendre.leggauss(64);quadrature=(quadrature+1)/2;weights=weights/2
    transferred=np.zeros((ns,3));mapped=np.zeros((nf,3))
    for t,weight in zip(quadrature,weights):
        path=old+t*(new-old);mapped+=weight*tangent(path,stage_s)
        for i in range(ns):
            for k in range(3):
                direction=np.zeros((ns,3));direction[i,k]=1.
                transferred[i,k]+=weight*np.sum(forces*tangent(path,direction))
    force_error=float(np.max(np.abs(transferred-np.asarray(d['solid_forces']))))
    stage_error=float(np.max(np.abs(mapped-stage_f)))
    solid_forces=np.asarray(d['solid_forces']);origin=xf[ids[0]]
    fluid_position=xf[ids]-origin+(start+end)/2;solid_position=xs-origin+(old+new)/2
    fluid_power=float(np.sum(forces*stage_f));solid_power=float(np.sum(solid_forces*stage_s))
    resultant=np.sum(forces,axis=0)-np.sum(solid_forces,axis=0)
    moment=np.sum(np.cross(fluid_position,forces),axis=0)-np.sum(np.cross(solid_position,solid_forces),axis=0)
    report_error=max(abs(fluid_power-d['fluid_power']),abs(solid_power-d['solid_power']),float(np.max(np.abs(resultant-d['resultant']))),float(np.max(np.abs(moment-d['moment']))),abs(endpoint_error-d['endpoint_error']))
    assert history_error<1e-9 and force_error<1e-8 and stage_error<1e-9 and report_error<1e-8
    assert abs(fluid_power-solid_power)<1e-8 and np.max(np.abs(resultant))<1e-8
    assert endpoint_error>1e-12 and np.max(np.abs(moment))>1e-12
    report={'trace_sha256':hashlib.sha256(raw).hexdigest(),'numpy_version':np.__version__,'complex_step':eps,'reference_quadrature_points':64,
      'history_error':history_error,'force_error_n':force_error,'stage_error_m_s':stage_error,'reported_balance_error':report_error,'endpoint_tangent_mismatch_m_s':endpoint_error,
      'moment_residual_nm':moment.tolist(),'fluid_power_w':fluid_power,'structural_power_w':solid_power,
      'scope':'Independent dense nonmatching-surface reconstruction, complex-step path Jacobian, two-step history and arithmetic-midpoint balances. No FSI, endpoint-load history, anatomical or clinical validation.'}
    Path(sys.argv[2]).write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print('independent objective midpoint audit passed')


if __name__=='__main__':main()
