#!/usr/bin/env python3
"""Rebuild a synthetic objective stationary initializer and its force transfer."""
import hashlib
import json
import struct
import sys
from pathlib import Path
import numpy as np
from audit_tetra_fsi_checkpoint import fluid, solid, circulation
from audit_tetra_p2_reaction import integrate


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: audit_objective_initialization.py FIXTURE_DIR OUTPUT_JSON')
    root = Path(sys.argv[1]); raw = (root/'trace.json').read_bytes(); d = json.loads(raw)
    xf = np.asarray(d['fluid_points']); xs = np.asarray(d['solid_points'])
    nfids = np.asarray(d['fluid_nodes'], dtype=int); index = {v:i for i,v in enumerate(nfids)}
    ff = {int(i):np.asarray(v,dtype=int) for i,v in d['fluid_faces']}
    sf = [np.asarray(v,dtype=int) for v in d['solid_faces']]
    mass = np.zeros((len(nfids),len(nfids))); coupling = np.zeros((len(nfids),len(xs)))
    for ids in ff.values():
        p=xf[ids]; area=np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2
        local=[index[v] for v in ids];mass[np.ix_(local,local)]+=area/12*(np.ones((3,3))+np.eye(3))
    for sample in d['samples']:
        ids=ff[sample['face']]; bary=np.asarray(sample['bary']); pos=np.asarray(sample['position']); candidates=[]
        assert np.linalg.norm(bary@xf[ids]-pos)<1e-12
        for face in sf:
            mat=np.vstack((xs[face,:2].T,np.ones(3))); w=np.linalg.lstsq(mat,np.r_[pos[:2],1.],rcond=None)[0]
            if np.linalg.norm(mat@w-np.r_[pos[:2],1.])<1e-11 and np.min(w)>-1e-10 and np.max(w)<1+1e-10:candidates.append((face,w))
        assert candidates
        face,w=candidates[0];w=np.clip(w,0.,1.);w/=w.sum()
        coupling[np.ix_([index[v] for v in ids],face)]+=sample['area']*np.outer(bary,w)
    p=np.linalg.solve(mass,coupling); anchors=np.asarray(d['anchors'],dtype=int)
    def frame(coords):
        a=coords[1]-coords[0]; b=coords[2]-coords[0]
        e1=a/np.linalg.norm(a); e3=np.cross(a,b);e3/=np.linalg.norm(e3); e2=np.cross(e3,e1)
        return np.stack((e1,e2,e3))
    ref=frame(xs[anchors]); gap=(xf[nfids]-p@xs)@ref.T
    def mapping(u):return p@u+gap@(frame(xs[anchors]+u[anchors])-ref)
    u=np.asarray(d['displacement']); direction=np.asarray(d['velocity_input']); force=np.asarray(d['fluid_forces'])
    mapped=mapping(u); epsilon=1e-9
    j=np.zeros((3*len(nfids),3*len(xs)))
    for i in range(len(xs)):
        for k in range(3):
            delta=np.zeros_like(u);delta[i,k]=epsilon
            j[:,3*i+k]=((mapping(u+delta)-mapping(u-delta))/(2*epsilon)).reshape(-1)
    mapped_v=(j@direction.reshape(-1)).reshape(-1,3); mapped_f=(j.T@force.reshape(-1)).reshape(-1,3)
    disp_error=float(np.max(np.abs(mapped-np.asarray(d['mapped_displacement']))))
    vel_error=float(np.max(np.abs(mapped_v-np.asarray(d['mapped_velocity']))))
    force_error=float(np.max(np.abs(mapped_f-np.asarray(d['solid_forces']))))
    actual=np.asarray(d['current_fluid'])[nfids]-xf[nfids]
    geometry_error=float(np.max(np.abs(actual-mapped)))
    force_scale=float(np.max(np.abs(d['solid_forces'])))
    assert disp_error<1e-14 and geometry_error<1e-14 and vel_error<1e-10
    assert force_error < max(1e-15,force_scale*1e-5)
    faces=d['current_faces'];tractions=[-p*np.asarray(faces[i]['normal']) for i,p in zip(d['traction_faces'],d['face_pressure'])]
    velocity=np.asarray(d['fluid_velocity']); mesh=np.zeros_like(velocity)
    data={'vertices':d['current_fluid'],'cells':d['fluid_cells'],'cell_nodes':d['fluid_cell_nodes'],
          'velocity':velocity,'initial_velocity':velocity,'mesh_velocity':mesh,'body_force':d['body_force'],
          'pressure':d['fluid_pressure'],'rho':d['rho'],'mu':d['mu'],'dt':1.,
          'boundary_faces':faces,'traction_faces':d['traction_faces'],'traction':tractions}
    residual,_=integrate(data,8,mode='stokes');coarse,_=integrate(data,6,mode='stokes')
    saved=np.asarray(d['fluid_momentum_residual']); momentum_error=float(np.max(np.abs(residual-saved)))
    quad_error=float(np.max(np.abs(residual-coarse)))
    condensed=-saved[nfids].copy(); edges={}
    for nodes in d['interface_face_nodes']:
        for node,(a,b) in zip(nodes[3:],((0,1),(0,2),(1,2))):
            pair=tuple(sorted((nodes[a],nodes[b])));assert node not in edges or edges[node]==pair;edges[node]=pair
    for node,(a,b) in edges.items():condensed[index[a]]-=saved[node]/2;condensed[index[b]]-=saved[node]/2
    condensation_error=float(np.max(np.abs(condensed-force)))
    assert momentum_error<1e-12 and quad_error<1e-12 and condensation_error<1e-15
    ft,fv,fd=fluid((root/'fluid-layout.bin').read_bytes(),(root/'fluid-state.bin').read_bytes())
    solid_layout=(root/'solid-layout.bin').read_bytes();solid_state=(root/'solid-state.bin').read_bytes()
    st,sd=solid(solid_layout,solid_state)
    n=struct.unpack_from('<Q',solid_state,8)[0]
    fields=np.asarray(struct.unpack_from(f'<{12*n}d',solid_state,40)).reshape(4,n,3)
    masses=np.array([struct.unpack_from('<d',solid_layout,112+59*i+24)[0] for i in range(n)])
    fixed=np.array([list(solid_layout[112+59*i+56:112+59*i+59]) for i in range(n)],dtype=bool)
    static_residual=float(np.max(np.abs((masses[:,None]*fields[2])[~fixed])))
    assert abs(static_residual-d['init_force_residual_n'])<1e-22 and static_residual<=1e-12
    ct,cv,pressures,cd=circulation((root/'circuit-layout.bin').read_bytes(),(root/'circuit-state.bin').read_bytes())
    assert ft==st==ct==0. and np.max(np.abs(velocity))>1e-7
    result={'trace_sha256':hashlib.sha256(raw).hexdigest(),'numpy_version':np.__version__,
        'fluid':fd,'solid':sd,'circulation':cd,'circuit_volume_m3':cv,'fluid_volume_m3':fv,
        'displacement_error_m':disp_error,'geometry_error_m':geometry_error,'tangent_error_m_s':vel_error,
        'force_transpose_error_n':force_error,'force_scale_n':force_scale,'momentum_error_n':momentum_error,
        'quadrature_error_n':quad_error,'condensation_error_n':condensation_error,
        'init_iterations':d['init_iterations'],'init_force_residual_n':d['init_force_residual_n'],'independent_static_residual_n':static_residual,
        'hydro_force_residual_n':d['hydro_force_residual_n'],
        'scope':'Synthetic stationary Stokes initializer on a curved nonmatching interface. Independent transfer, momentum and component reconstruction; no independent nonlinear or hydrostatic reconstruction, anatomical, full-cycle or clinical validation.'}
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print('independent objective initialization audit passed')


if __name__=='__main__': main()
