#!/usr/bin/env python3
"""Reconstruct a held-load nonlinear FSI restart from a preloaded stationary state."""
import json,sys
from pathlib import Path
import numpy as np
from audit_tetra_p2_reaction import integrate

def audit(path):
    d=json.loads(path.read_text());i=d['initial'];h=d['held_load_restart'];cells=np.asarray(i['cells']);nodes=np.asarray(i['cell_nodes']);old_xyz=np.asarray(i['vertices']);xyz=np.asarray(h['vertices_m']);w_vertex=np.asarray(h['mesh_vertex_velocity_m_s']);velocity=np.asarray(h['velocity_m_s']);w=np.full_like(velocity,np.nan);w[:len(w_vertex)]=w_vertex
    if d['topology']['mode']!='replacement-cauchy-preloaded' or not h:raise ValueError('not a preloaded restart')
    if h['port_traction_offsets_pa']!=d['port_traction_offsets']['initial_pa'] or h['port_pressure_pa']!=[i['circuit_pressure_pa'][5] if np.asarray(i['boundary_faces'][f]['normal'])[0]<0 else i['circuit_pressure_pa'][6] for f in i['traction_faces']]:raise ValueError('held load mismatch')
    for cell,local in zip(cells,nodes):
        for j,(a,b) in enumerate(((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))):w[local[4+j]]=(w_vertex[cell[a]]+w_vertex[cell[b]])/2
    if not np.isfinite(w).all():raise ValueError('mesh velocity')
    faces=[]
    for face in i['boundary_faces']:
        vertices=face['vertices'];p=xyz[vertices];cross=np.cross(p[1]-p[0],p[2]-p[0]);area=np.linalg.norm(cross)/2;n=cross/(2*area)
        if np.dot(n,face['normal'])<0:raise ValueError('face orientation')
        faces.append({'vertices':vertices,'area':float(area),'normal':n.tolist()})
    traction=[np.asarray(offset)-p*np.asarray(faces[face]['normal']) for offset,p,face in zip(h['port_traction_offsets_pa'],h['port_pressure_pa'],i['traction_faces'])]
    local={'vertices':xyz,'cells':cells,'cell_nodes':nodes,'velocity':velocity,'initial_velocity':i['velocity'],'mesh_velocity':w,'body_force':i['body_force'],'pressure':h['pressure_pa'],'rho':i['rho'],'mu':i['mu'],'dt':h['dt_s'],'viscous_form':'symmetric_gradient','boundary_faces':faces,'traction_faces':i['traction_faces'],'traction':traction}
    low,_=integrate(local,6,mode='nonlinear');actual,balance=integrate(local,8,mode='nonlinear');free=np.ones(len(velocity),dtype=bool);free[np.asarray(i['boundary_nodes'])]=False
    result={'dt_s':h['dt_s'],'velocity_change_m_s':float(np.max(abs(velocity-np.asarray(i['velocity'])))),'pressure_change_pa':float(np.max(abs(np.asarray(h['pressure_pa'])-np.asarray(i['pressure'])))),'mesh_change_m':float(np.max(abs(xyz-old_xyz))),'solid_displacement_change_m':float(np.max(abs(np.asarray(h['solid_displacement_m'])-np.asarray(i['initial_solid_displacement_m'])))),'momentum_reconstruction_error_n':float(np.max(abs(actual-np.asarray(h['momentum_residual_n'])))),'maximum_free_residual_n':float(np.max(abs(actual[free]))),'quadrature_difference_n':float(np.max(abs(actual-low))),'global_balance_error_n':float(np.max(abs(actual.sum(axis=0)-balance))),'reported_energy_residual_j':abs(h['energy_balance_residual_j'])}
    if result['velocity_change_m_s']>1e-7 or result['solid_displacement_change_m']>1e-12 or max(result[k] for k in ('momentum_reconstruction_error_n','maximum_free_residual_n','quadrature_difference_n','global_balance_error_n','reported_energy_residual_j'))>1e-12:raise ValueError('held-load restart failed '+str(result))
    return result

def main():
    directory,out=map(Path,sys.argv[1:3]);results=[audit(directory/f'case-{n}.json') for n in (10,20,40,80)]
    r={'checks_passed':True,'cases':results,'scope':'held external pressure and nodal traction, FSI only; not a stationary circulation or physiological validation'}
    with out.open('x') as f:json.dump(r,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(r))
if __name__=='__main__':main()
