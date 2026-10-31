#!/usr/bin/env python3
"""Independently audit serialized midpoint run histories and restart endpoints."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import struct
from audit_tetra_fsi_checkpoint import envelope,fluid,solid as audit_solid,circulation


def main():
    if len(sys.argv)!=4:raise SystemExit('usage: audit_objective_midpoint_checkpoint.py FIXTURE_DIR RESTART_DIR OUTPUT_JSON')
    fixture=Path(sys.argv[1]);restart=Path(sys.argv[2]);raw=(fixture/'trace.json').read_bytes();d=json.loads(raw);xf=np.asarray(d['fluid_points']);xs=np.asarray(d['solid_points'])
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
    eps=1e-25
    def tangent(u,v):return np.imag(mapping(u.astype(complex)+1j*eps*v))/eps
    def unpack(path):
        data=path.read_bytes();assert data[:8]==b'HEMOMC01' and struct.unpack_from('<II',data,8)==(1,0)
        assert hashlib.sha256(data[:-32]).digest()==data[-32:]
        hlen,ilen=struct.unpack_from('<QQ',data,48);assert len(data)==64+hlen+ilen+32
        history=json.loads(data[64:64+hlen]);meta,parts=envelope(data[64+hlen:-32]);return data,history,meta,parts
    split,split_h,split_meta,split_parts=unpack(restart/'split.bin')
    resumed,resumed_h,resumed_meta,resumed_parts=unpack(restart/'resumed.bin')
    assert resumed==(restart/'resumed-expected.bin').read_bytes()
    report={'trace_sha256':hashlib.sha256(raw).hexdigest(),'checkpoints':{},'reference_quadrature_points':64,'complex_step':eps,
      'scope':'Independent raw checkpoint, midpoint history, P2 condensation, path transpose and component-state reconstruction. No authentication, rollback protection, full-cycle, anatomical or clinical validation.'}
    for label,index,history,meta,parts,data in [('split',1,split_h,split_meta,split_parts,split),('resumed',2,resumed_h,resumed_meta,resumed_parts,resumed)]:
        assert len(meta['steps'])==index and meta['step']['diagnostics']==meta['steps'][-1]['fsi']
        ft,_,_=fluid(parts[0],parts[1]);st,_=audit_solid(parts[2],parts[3]);ct,_,_,_=circulation(parts[4],parts[5])
        assert ft==st==ct==meta['steps'][-1]['time_s']
        for chunk,name in zip(parts,[f'fluid{index}-layout.bin',f'fluid{index}-state.bin','solid-layout.bin',f'solid{index}-state.bin','circuit-layout.bin',f'circuit{index}-state.bin']):
            assert chunk==(fixture/name).read_bytes()
        h=history['step'];old=np.asarray(h['old_displacement']);new=np.asarray(h['new_displacement']);old_v=np.asarray(h['old_velocity']);old_wall=np.asarray(h['old_wall_velocity']);dt=h['dt_s']
        assert dt==meta['steps'][-1]['dt_s'];stage_s=(new-old)/dt;end_s=2*stage_s-old_v
        ns_s=struct.unpack_from('<Q',parts[3],8)[0];fields=np.frombuffer(parts[3],'<f8',offset=40).reshape(4,ns_s,3)
        displacement_error=float(np.max(np.abs(new-fields[0])));velocity_error=float(np.max(np.abs(end_s-fields[1])))
        assert displacement_error<1e-12 and velocity_error<1e-8
        start=mapping(old);end=mapping(new);stage_f=(end-start)/dt;wall=2*stage_f-old_wall
        mesh_wall=np.asarray(meta['step']['endpoint_mesh_velocity_m_s'])[ids];wall_error=float(np.max(np.abs(wall-mesh_wall)));assert wall_error<1e-9
        stage_residual=np.asarray(meta['step']['stage_momentum_residual_n']);old_residual=np.asarray(history['old_fluid_residual_n'])
        nn,nv,_=struct.unpack_from('<3Q',parts[1],8);endpoint_residual=np.frombuffer(parts[1],'<f8',offset=40+24*nn+8*nv).reshape(nn,3)
        residual_error=float(np.max(np.abs(2*stage_residual-old_residual-endpoint_residual)));assert residual_error<1e-18
        condensed=-stage_residual[ids].copy();edges={}
        for nodes in d['first_interface_nodes' if index==1 else 'next_interface_nodes']:
            for edge,(a,b) in zip(nodes[3:],[(0,1),(0,2),(1,2)]):
                pair=tuple(sorted((nodes[a],nodes[b])))
                if edge in edges:assert edges[edge]==pair
                edges[edge]=pair
        for edge,(a,b) in edges.items():
            condensed[lookup[a]]-=stage_residual[edge]/2;condensed[lookup[b]]-=stage_residual[edge]/2
        quad,weights=np.polynomial.legendre.leggauss(64);quad=(quad+1)/2;weights=weights/2
        transferred=np.zeros((ns,3))
        for t,weight in zip(quad,weights):
            path=old+t*(new-old)
            for i in range(ns):
                for k in range(3):
                    direction=np.zeros((ns,3));direction[i,k]=1.
                    transferred[i,k]+=weight*np.sum(condensed*tangent(path,direction))
        expected=2*transferred-np.asarray(history['old_structural_force_n']);stored=np.asarray(history['endpoint_structural_force_n'])
        load_error=float(np.max(np.abs(expected-stored)));total_error=float(np.max(np.abs(stored+np.asarray(history['endpoint_external_force_n'])-fields[3])))
        assert max(load_error,total_error)<1e-12
        report['checkpoints'][label]={'sha256':hashlib.sha256(data).hexdigest(),'time_s':ft,'displacement_error_m':displacement_error,
          'velocity_error_m_s':velocity_error,'wall_error_m_s':wall_error,'fluid_residual_error_n':residual_error,
          'interface_load_error_n':load_error,'total_force_error_n':total_error,'steps':len(meta['steps']),
          'retry_reserved_mortar_work':meta['mortar_usage']['retry_reserved_work']}
    assert split_meta['mortar_usage']['retry_reserved_work']==resumed_meta['mortar_usage']['retry_reserved_work']==d['max_probe_work']
    Path(sys.argv[3]).write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print('independent midpoint checkpoint audit passed')


if __name__=='__main__':main()
