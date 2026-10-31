#!/usr/bin/env python3
"""Reconstruct every accepted coupled P2 momentum equation with nodal port loads."""
import json,sys
from pathlib import Path
import numpy as np
from audit_tetra_p2_reaction import integrate
from audit_tetra_p2_duct import edge_map
from audit_tetra_p2_wall_history import audit as shear_audit

def audit(path,reference):
    d=json.loads(path.read_text());old=json.loads(reference.read_text()) if reference is not None else None;i=d['initial'];frames=d['wall_shear']['history_frames'];rows=d['steps'];faces=i['boundary_faces'];selected=i['traction_faces'];cells=np.asarray(i['cells']);nodes=np.asarray(i['cell_nodes']);edges=edge_map(cells,nodes)
    preloaded=d['topology']['mode']=='replacement-cauchy-preloaded'
    if d['topology']['mode'] not in ('replacement-cauchy-traction','replacement-cauchy-preloaded') or not d['port_traction_offsets']['active'] or i['viscous_form']!='symmetric_gradient':raise ValueError('invalid case')
    if len(frames)!=len(rows)+1 or (old is not None and len(old['steps'])!=len(rows)):raise ValueError('missing step frames')
    if not preloaded:
        if old is not None:
            for k in ('vertices','velocity','pressure','momentum_residual_n','circuit_pressure_pa','circuit_volumes_m3','initial_solid_displacement_m'):
                if i[k]!=old['initial'][k]:raise ValueError('initial state changed '+k)
        if np.max(np.abs(d['port_traction_offsets']['initial_pa']))!=0:raise ValueError('nonzero initial load')
    elif old is not None:
        for k in ('reference_vertices','cells','cell_nodes','reference_circuit_volumes_m3'):
            if i[k]!=old['initial'][k]:raise ValueError('reference mismatch '+k)
    ref=np.asarray(i['reference_vertices']);expected_nodes=[]
    for face in selected:
        f=faces[face];v=f['vertices'];idx=[*v,*[edges[tuple(sorted((v[a],v[b])))] for a,b in ((0,1),(0,2),(1,2))]]
        points=np.vstack([ref[v],(ref[v[0]]+ref[v[1]])/2,(ref[v[0]]+ref[v[2]])/2,(ref[v[1]]+ref[v[2]])/2])
        if len(idx)!=6:raise ValueError('face node mapping')
        nx=-1 if np.max(abs(points[:,0]))<1e-12 else 1 if np.max(abs(points[:,0]-.001))<1e-12 else 0
        if nx==0:raise ValueError('not a port')
        expected_nodes.append((points[:,1]/.001,nx))
    max_error=0.;max_free=0.;max_quadrature=0.;max_balance=0.;max_profile_error=0.;max_offset=0.
    if preloaded:
        initial=np.asarray(d['port_traction_offsets']['initial_pa'])
        if initial.shape!=(len(selected),6,3) or not np.array_equal(initial,np.asarray(i['traction_offsets_pa'])):raise ValueError('initial traction identity')
        for k,(y,nx) in enumerate(expected_nodes):
            expect=np.column_stack((np.zeros(6),.05*(1-2*y)*nx,np.zeros(6)))
            max_profile_error=max(max_profile_error,float(np.max(abs(initial[k]-expect))))
    for j,(prev,frame,row) in enumerate(zip(frames,frames[1:],rows),start=1):
        xyz=np.asarray(frame['vertices_m']);prev_xyz=np.asarray(prev['vertices_m']);vel=np.asarray(frame['velocity_m_s']);pressure=np.asarray(frame['pressure_pa']);vertex_w=np.asarray(frame['mesh_vertex_velocity_m_s']);w=np.full_like(vel,np.nan);w[:len(vertex_w)]=vertex_w
        for cell,local in zip(cells,nodes):
            for q,(a,b) in enumerate(((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))):w[local[4+q]]=(vertex_w[cell[a]]+vertex_w[cell[b]])/2
        if not np.isfinite(w).all():raise ValueError('mesh velocity reconstruction')
        current_faces=[]
        for face in faces:
            vertices=face['vertices'];p=xyz[vertices];cross=np.cross(p[1]-p[0],p[2]-p[0]);area=np.linalg.norm(cross)/2;n=cross/(2*area)
            if np.dot(n,np.asarray(face['normal']))<0:raise ValueError('face orientation changed')
            current_faces.append({'vertices':vertices,'area':float(area),'normal':n.tolist()})
        offsets=np.asarray(frame['port_traction_offsets_pa']);port_p=np.asarray(frame['port_pressure_pa'])
        if offsets.shape!=(len(selected),6,3) or port_p.shape!=(len(selected),):raise ValueError('traction shape')
        traction=[]
        for k,face in enumerate(selected):
            y,nx=expected_nodes[k];fraction=frame['time_s']/frames[-1]['time_s'] if d.get('retry',{}).get('enabled',False) else j/len(rows);scale=.05*(1+.5*fraction) if preloaded else .05*fraction;expect=np.column_stack((np.zeros(6),scale*(1-2*y)*nx,np.zeros(6)))
            max_profile_error=max(max_profile_error,float(np.max(abs(offsets[k]-expect))));max_offset=max(max_offset,float(np.max(abs(offsets[k]))))
            pressure_group=0 if nx<0 else 1
            if abs(port_p[k]-row['port_pressures_pa'][pressure_group])>1e-9:raise ValueError('pressure map')
            traction.append(offsets[k]-port_p[k]*np.asarray(current_faces[face]['normal']))
        local={'vertices':xyz,'cells':cells,'cell_nodes':nodes,'velocity':vel,'initial_velocity':np.asarray(prev['velocity_m_s']),'mesh_velocity':w,'body_force':i['body_force'],'pressure':pressure,'rho':i['rho'],'mu':i['mu'],'dt':frame['time_s']-prev['time_s'],'viscous_form':'symmetric_gradient','boundary_faces':current_faces,'traction_faces':selected,'traction':traction,'kinetic_pressure_faces':i.get('kinetic_pressure_faces',[])}
        low,_=integrate(local,6,mode='nonlinear');actual,balance=integrate(local,8,mode='nonlinear')
        reported=np.asarray(frame['momentum_residual_n']);free=np.ones(len(vel),dtype=bool);free[np.asarray(i['boundary_nodes'])]=False
        max_error=max(max_error,float(np.max(abs(actual-reported))));max_free=max(max_free,float(np.max(abs(actual[free]))));max_quadrature=max(max_quadrature,float(np.max(abs(actual-low))));max_balance=max(max_balance,float(np.max(abs(actual.sum(axis=0)-balance))))
    if max(max_error,max_free,max_quadrature,max_balance)>1e-12 or max_profile_error>1e-14 or max_offset<0.04:raise ValueError('momentum or load reconstruction failed')
    result={'steps':len(rows),'duration_s':frames[-1]['time_s'],'initial_load_pa':float(np.max(np.abs(d['port_traction_offsets']['initial_pa']))),'maximum_load_pa':max_offset,'maximum_load_profile_error_pa':max_profile_error,'maximum_momentum_reconstruction_error_n':max_error,'maximum_free_momentum_residual_n':max_free,'maximum_quadrature_difference_n':max_quadrature,'maximum_global_balance_error_n':max_balance,'shear_audit':shear_audit(path,None)}
    if old is not None:
        def diff(k):return float(np.max(abs(np.asarray(d['final'][k])-np.asarray(old['final'][k]))))
        if diff('fluid_velocity_m_s')<1e-9:raise ValueError('imposed load had no observed effect')
        result.update({'initial_velocity_max_difference_from_zero_offset_m_s':float(np.max(np.abs(np.asarray(i['velocity'])-np.asarray(old['initial']['velocity'])))),'final_velocity_max_difference_from_zero_offset_m_s':diff('fluid_velocity_m_s'),'final_pressure_max_difference_from_zero_offset_pa':diff('fluid_pressure_pa'),'comparison_note':'corresponding nodes may lie on different deformed meshes'})
    return result

def main():
    cases,ref,out=map(Path,sys.argv[1:4]);results=[audit(cases/f'case-{n}.json',ref/f'case-{n}.json') for n in (10,20,40,80)]
    result={'checks_passed':True,'cases':results,'scope':'synthetic prescribed face-local port traction, coupled to 0D/1D pressure matching; not a calibrated or closed boundary-stress model'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
