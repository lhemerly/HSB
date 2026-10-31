#!/usr/bin/env python3
"""Independent finite-difference audit of the objective Newmark transfer and optional FSI trace."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from audit_tetra_p2_duct import edge_map
from audit_tetra_p2_reaction import integrate


def main():
    if len(sys.argv)!=3: raise SystemExit('usage: audit_objective_step.py TRACE_JSON OUTPUT_JSON')
    raw=Path(sys.argv[1]).read_bytes();d=json.loads(raw)
    xf=np.asarray(d['fluid_points']);xs=np.asarray(d['solid_points']);nfids=np.asarray(d['fluid_nodes'],dtype=int)
    ff={int(i):np.asarray(v,dtype=int) for i,v in d['fluid_faces']};sf=[np.asarray(v,dtype=int) for v in d['solid_faces']]
    index={v:i for i,v in enumerate(nfids)};nf=len(nfids);ns=len(xs);mass=np.zeros((nf,nf));coupling=np.zeros((nf,ns))
    for ids in ff.values():
        p=xf[ids];area=np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2;local=[index[v] for v in ids]
        mass[np.ix_(local,local)]+=area/12*(np.ones((3,3))+np.eye(3))
    for sample in d['samples']:
        ids=ff[sample['face']];bary=np.asarray(sample['bary']);pos=np.asarray(sample['position']);area=sample['area'];candidates=[]
        assert np.linalg.norm(bary@xf[ids]-pos)<1e-12
        for face in sf:
            mat=np.vstack((xs[face,:2].T,np.ones(3)));w=np.linalg.lstsq(mat,np.r_[pos[:2],1.],rcond=None)[0]
            if np.linalg.norm(mat@w-np.r_[pos[:2],1.])<1e-11 and np.min(w)>-1e-10 and np.max(w)<1+1e-10:candidates.append((face,w))
        assert candidates
        face,w=candidates[0];w=np.clip(w,0.,1.);w/=w.sum();local=[index[v] for v in ids];coupling[np.ix_(local,face)]+=area*np.outer(bary,w)
    p=np.linalg.solve(mass,coupling);anchors=np.asarray(d['anchors'],dtype=int)
    def frame(x):
        a=x[1]-x[0];b=x[2]-x[0];e1=a/np.linalg.norm(a);e3=np.cross(a,b);e3/=np.linalg.norm(e3);e2=np.cross(e3,e1)
        return np.stack((e1,e2,e3))
    ref=frame(xs[anchors]);gap=(xf[nfids]-p@xs)@ref.T
    def mapping(u):return p@u+gap@(frame(xs[anchors]+u[anchors])-ref)
    eps=1e-6
    def jacobian(u):
        j=np.zeros((3*nf,3*ns))
        for i in range(ns):
            for k in range(3):
                delta=np.zeros_like(u);delta[i,k]=eps
                j[:,3*i+k]=((mapping(u+delta)-mapping(u-delta))/(2*eps)).reshape(-1)
        return j
    u0=np.asarray(d['u0']);u1=np.asarray(d['u1']);v0=np.asarray(d['v0']);dt=d['dt'];j1=jacobian(u1)
    v1=2*(u1-u0)/dt-v0;assert np.max(np.abs(v1-np.asarray(d['v1'])))<1e-12
    if 'prior_wall' in d: old_wall=np.asarray(d['prior_wall'])
    else: old_wall=(jacobian(u0)@v0.reshape(-1)).reshape(nf,3)
    wall=2*(mapping(u1)-mapping(u0))/dt-old_wall;e=wall-(j1@v1.reshape(-1)).reshape(nf,3)
    corrected=d.get('corrected',True);operator=j1.copy();ids=np.asarray(sorted({int(i) for face in sf for i in face}),dtype=int)
    if corrected:
        current=xs[ids]+u1[ids];center=current.mean(axis=0);r=current-center;design=np.zeros((3*len(ids),6))
        for i,(x,y,z) in enumerate(r):
            design[3*i:3*i+3,:3]=np.eye(3);design[3*i:3*i+3,3:]=[[0.,z,-y],[-z,0.,x],[y,-x,0.]]
        fit=np.linalg.lstsq(design,v1[ids].reshape(-1),rcond=None)[0];deformation=(v1[ids].reshape(-1)-design@fit).reshape(-1,3)
        squared=np.sum(deformation**2);assert squared>0
        direction=deformation/squared;w=np.zeros((ns,3));w[ids]=direction;w[ids[0]]-=direction.sum(axis=0)
        operator+=np.outer(e.reshape(-1),w.reshape(-1))
        gain=float(np.linalg.norm(e)/np.sqrt(squared));assert abs(gain-d['correction_gain'])<max(1e-8,1e-4*gain)
    else:gain=0.
    v=np.asarray(d['velocity_input']);f=np.asarray(d['fluid_forces']);actual_force=np.asarray(d['solid_forces'])
    mapped=(operator@v.reshape(-1)).reshape(nf,3);transferred=(operator.T@f.reshape(-1)).reshape(ns,3)
    displacement_error=float(np.max(np.abs(mapping(u1)-np.asarray(d['endpoint']))))
    wall_error=float(np.max(np.abs(wall-np.asarray(d['wall1']))))
    velocity_error=float(np.max(np.abs(mapped-np.asarray(d['mapped_velocity']))))
    force_error=float(np.max(np.abs(transferred-actual_force)))
    assert displacement_error<1e-10 and wall_error<1e-8 and velocity_error<1e-7 and force_error<1e-7
    work_error=float(abs(np.sum(f*np.asarray(d['mapped_velocity']))-np.sum(actual_force*v)))
    moment_error=float(np.max(np.abs(np.cross(xf[nfids]+mapping(u1),f).sum(axis=0)-np.cross(xs+u1,actual_force).sum(axis=0))))
    assert work_error<1e-9 and moment_error<1e-8
    result={'trace_sha256':hashlib.sha256(raw).hexdigest(),'numpy_version':np.__version__,'fluid_nodes':nf,'structural_vertices':ns,'corrected':corrected,'correction_gain':gain,'displacement_error_m':displacement_error,'wall_error_m_s':wall_error,'velocity_error_m_s':velocity_error,'force_error_n':force_error,'work_error_w':work_error,'moment_error_nm':moment_error,'finite_difference_epsilon':eps}
    if 'u2' in d:
        u2=np.asarray(d['u2']);wall2=np.asarray(d['wall2']);continuity=float(np.max(np.abs(wall2+np.asarray(d['wall1'])-2*(mapping(u2)-mapping(u1))/dt)))
        assert continuity<1e-10;result['second_step_wall_history_error_m_s']=continuity
    if 'current_fluid' in d:
        current=np.asarray(d['current_fluid']);cells=np.asarray(d['fluid_cells']);cell_nodes=np.asarray(d['fluid_cell_nodes']);edges=edge_map(cells,cell_nodes)
        mesh_vertex=np.asarray(d['mesh_velocity']);mesh=np.full_like(np.asarray(d['stage_velocity']),np.nan);mesh[:len(mesh_vertex)]=mesh_vertex
        for (a,b),node in edges.items():mesh[node]=(mesh_vertex[a]+mesh_vertex[b])/2
        assert np.isfinite(mesh).all()
        faces=d['current_faces'];tractions=[-d['pressure_pa']*np.asarray(faces[i]['normal']) for i in d['traction_faces']]
        data={'vertices':current,'cells':cells,'cell_nodes':cell_nodes,'velocity':d['stage_velocity'],'initial_velocity':d['old_velocity'],'mesh_velocity':mesh,'body_force':d['body_force'],'pressure':d['stage_pressure'],'rho':d['rho'],'mu':d['mu'],'dt':dt,'boundary_faces':faces,'traction_faces':d['traction_faces'],'traction':tractions}
        residual,_=integrate(data,8,mode='stokes');coarse,_=integrate(data,6,mode='stokes');saved=np.asarray(d['stage_residual'])
        momentum_error=float(np.max(np.abs(residual-saved)));quad_error=float(np.max(np.abs(residual-coarse)))
        condensed=-saved[nfids].copy();edge_nodes={}
        for nodes in d['interface_face_nodes']:
            for node,(a,b) in zip(nodes[3:],((0,1),(0,2),(1,2))):
                pair=tuple(sorted((nodes[a],nodes[b])));assert node not in edge_nodes or edge_nodes[node]==pair;edge_nodes[node]=pair
        for node,(a,b) in edge_nodes.items():condensed[index[a]]-=saved[node]/2;condensed[index[b]]-=saved[node]/2
        condensation_error=float(np.max(np.abs(condensed-f)));mesh_error=float(np.max(np.abs(mesh_vertex[nfids]-np.asarray(d['wall1']))))
        actual=np.asarray(d['actual_u1']);actual_moment=float(np.max(np.abs(np.cross(current[nfids],f).sum(axis=0)-np.cross(xs+actual,actual_force).sum(axis=0))))
        assert max(momentum_error,quad_error,condensation_error)<1e-9 and mesh_error<1e-8 and actual_moment<1e-8
        result.update({'momentum_error_n':momentum_error,'quadrature_error_n':quad_error,'condensation_error_n':condensation_error,'mesh_wall_error_m_s':mesh_error,'accepted_moment_error_nm':actual_moment})
    result['scope']='Synthetic objective Newmark transfer; optional two-step Stokes FSI trace includes independent fluid momentum reconstruction. No circulation, checkpoint, anatomical or clinical validation.'
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print('independent objective step audit passed')


if __name__=='__main__':main()
