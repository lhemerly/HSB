#!/usr/bin/env python3
"""Independent component, port-flux and volume audit for objective circulation."""
import hashlib
import json
import math
import struct
import sys
from pathlib import Path
import numpy as np
from audit_tetra_fsi_checkpoint import fluid,solid,circulation


def points(layout):
    nv,nc=struct.unpack_from('<2Q',layout,8)
    xyz=np.asarray(struct.unpack_from(f'<{3*nv}d',layout,177)).reshape(nv,3)
    cells=np.asarray(struct.unpack_from(f'<{4*nc}I',layout,177+24*nv)).reshape(nc,4)
    return xyz,cells

def velocity(state):
    nn=struct.unpack_from('<Q',state,8)[0]
    return np.asarray(struct.unpack_from(f'<{3*nn}d',state,40)).reshape(nn,3)

def surface(xyz,face):
    ids=np.asarray(face['vertices'],dtype=int);p=xyz[ids];area_vector=np.cross(p[1]-p[0],p[2]-p[0])/2
    area=np.linalg.norm(area_vector);normal=area_vector/area
    assert abs(area-face['area'])<max(1e-18,area*1e-10)
    assert np.linalg.norm(normal-np.asarray(face['normal']))<1e-10
    return ids,area,normal

def sweep(old,new,w0,ids,dt):
    p0=old[ids];dx=new[ids]-p0;initial=w0[ids]*dt;curvature=dx-initial
    x,w=np.polynomial.legendre.leggauss(4);total=0.
    for t,weight in zip((x+1)/2,w/2):
        p=p0+initial*t+curvature*t*t;derivative=initial+2*curvature*t
        area_vector=np.cross(p[1]-p[0],p[2]-p[0])/2
        total+=weight*np.dot(derivative.mean(axis=0),area_vector)
    return float(total)

def main():
    if len(sys.argv)!=3:raise SystemExit('usage: audit_objective_circulation.py FIXTURE_DIR OUTPUT_JSON')
    root=Path(sys.argv[1]);trace=json.loads((root/'trace.json').read_text());dt=trace['dt_s'];groups=trace['groups'];assert len(groups)==2
    load=lambda n:(root/n).read_bytes()
    fluid_data=[];solid_data=[];circuit_data=[]
    sl=load('solid-layout.bin');cl=load('circuit-layout.bin')
    for i in range(3):
        fl=load(f'fluid{i}-layout.bin');fs=load(f'fluid{i}-state.bin');ss=load(f'solid{i}-state.bin');cs=load(f'circuit{i}-state.bin')
        ft,fv,fd=fluid(fl,fs);st,sd=solid(sl,ss);ct,cv,pressures,cd=circulation(cl,cs)
        assert abs(ft-i*dt)<1e-15 and ft==st==ct
        xyz,cells=points(fl);fluid_data.append((fv,xyz,cells,velocity(fs),fd));solid_data.append(sd);circuit_data.append((cv,pressures,cd))
    result={'states':[],'scope':'Synthetic objective FSI/circulation trial; independent raw component, port flux, swept-volume and volume-ledger reconstruction. No objective checkpoint, full-cycle, anatomical or clinical validation.'}
    for i,key in enumerate(('first','next')):
        row=trace[key];fv0,x0,c0,v0,_=fluid_data[i];fv1,x1,c1,v1,_=fluid_data[i+1];cv0,_,_=circuit_data[i];cv1,pressures,_=circuit_data[i+1]
        assert np.array_equal(c0,c1);oldfaces=row['old_faces'];newfaces=row['new_faces'];oldnodes={int(k):v for k,v in row['old_face_nodes']};newnodes={int(k):v for k,v in row['new_face_nodes']}
        w0=np.asarray(row['initial_mesh_velocity']);w1=np.asarray(row['endpoint_mesh_velocity']);ex=row['exchanges']
        source0=[];source1=[];portvol=[];max_flux_error=0.;max_sweep_error=0.
        for pi,group in enumerate(groups):
            volume=0.;change=0.
            for face_id in group:
                oldids,oldarea,oldnormal=surface(x0,oldfaces[face_id]);newids,newarea,newnormal=surface(x1,newfaces[face_id]);assert np.array_equal(oldids,newids)
                q0=float(oldarea*np.dot(v0[np.asarray(oldnodes[face_id][3:],dtype=int)].mean(axis=0),oldnormal));q1=float(newarea*np.dot(v1[np.asarray(newnodes[face_id][3:],dtype=int)].mean(axis=0),newnormal))
                mq0=float(oldarea*np.dot(w0[oldids].mean(axis=0),oldnormal));mq1=float(newarea*np.dot(w1[newids].mean(axis=0),newnormal))
                measured=ex[face_id];assert measured['face']==face_id
                max_flux_error=max(max_flux_error,abs(q0-measured['initial_fluid_flux_m3_s']),abs(q1-measured['endpoint_fluid_flux_m3_s']))
                swept=sweep(x0,x1,w0,oldids,dt);max_sweep_error=max(max_sweep_error,abs(swept-measured['swept_mesh_volume_m3']))
                rel=0.5*dt*(q0+q1)-swept;assert abs(rel-measured['relative_volume_m3'])<1e-20
                volume+=rel;change+=(q1-mq1)-(q0-mq0)
            rate=volume/dt;source0.append(rate-0.5*change);source1.append(rate+0.5*change);portvol.append(volume)
            assert abs(pressures[pi]-row['pressure_pa'][pi])<1e-5
        assert max_flux_error<1e-18 and max_sweep_error<1e-20
        assert np.max(np.abs(np.asarray(portvol)-row['port_volume_m3']))<1e-20
        assert np.max(np.abs(np.asarray(source0)-row['source_start_m3_s']))<1e-17
        assert np.max(np.abs(np.asarray(source1)-row['source_end_m3_s']))<1e-17
        total=(cv1-cv0)+(fv1-fv0);source=(cv1-cv0)-sum(portvol)
        assert abs(total-row['total_change_m3'])<1e-18 and abs(source-row['source_residual_m3'])<1e-18
        assert row['fsi_evaluations']==row['network_evaluations'] and row['fsi_evaluations']>1
        result['states'].append({'time_s':(i+1)*dt,'fluid_volume_m3':fv1,'circuit_volume_m3':cv1,'pressure_pa':pressures,'port_volume_m3':portvol,'total_change_m3':total,'source_residual_m3':source,'max_flux_error_m3_s':max_flux_error,'max_sweep_error_m3':max_sweep_error,'solid':solid_data[i+1],'fsi_evaluations':row['fsi_evaluations']})
    result['numpy_version']=np.__version__;result['trace_sha256']=hashlib.sha256((root/'trace.json').read_bytes()).hexdigest()
    result['component_sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.glob('*.bin'))}
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print('independent objective circulation audit passed')


if __name__=='__main__':main()
