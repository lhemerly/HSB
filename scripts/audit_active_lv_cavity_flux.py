#!/usr/bin/env python3
"""Measure moving-cap flux and check the declared cavity-volume derivative."""
import argparse
import json
from pathlib import Path

import numpy as np

from audit_active_lv_pressure_volume import audit, sha
from vtk_inline_reference import InlineVtk


def check(native, report):
    # First establish actual native/report geometry, displacement and time.
    verified=audit(native,report)
    data=json.loads((report/'deformation.json').read_bytes());points=np.asarray(data['positions_m'])
    surface=InlineVtk((native/'case/mesh/mesh-surfaces/endo.vtp').read_bytes())
    ids=surface.array('PointData','GlobalNodeID')-1
    triangles=ids[surface.array('Polys','connectivity').reshape(-1,3)]
    wanted={tuple(sorted(face)) for face in triangles}
    faces=np.asarray([list(reversed(face)) for face in data['boundary_faces'] if tuple(sorted(face)) in wanted])
    assert faces.shape==(2500,3)
    edges={}
    for face in faces:
        for a,b in zip(face,np.roll(face,-1)):
            edges.setdefault(tuple(sorted((int(a),int(b)))),[]).append((int(a),int(b)))
    boundary=np.asarray([value[0] for value in edges.values() if len(value)==1]);ring=np.unique(boundary)
    assert len(ring)==len(boundary)==32
    def volume(x):
        centre=x[ring].mean(axis=0);p=x[faces]-centre
        return float(np.einsum('ij,ij->',p[:,0],np.cross(p[:,1],p[:,2]))/6)
    rows=[]
    epsilon=1e-6
    for frame in data['frames']:
        path=native/f"case/1-procs/result_{frame['step']:03}.vtu"
        velocity=InlineVtk(path.read_bytes()).array('PointData','Velocity')
        assert velocity.shape==points.shape and np.isfinite(velocity).all()
        x=points+np.asarray(frame['displacement_m']);centre=x[ring].mean(axis=0);vcentre=velocity[ring].mean(axis=0)
        wall=x[faces]
        area=np.cross(wall[:,1]-wall[:,0],wall[:,2]-wall[:,0])/2
        wall_flux=float(np.einsum('ij,ij->',area,velocity[faces].mean(axis=1)))
        a,b=boundary[:,1],boundary[:,0]
        cap_area=np.cross(x[a]-centre,x[b]-centre)/2
        cap_flux=float(np.einsum('ij,ij->',cap_area,(velocity[a]+velocity[b]+vcentre)/3))
        derivative=(volume(x+epsilon*velocity)-volume(x-epsilon*velocity))/(2*epsilon)
        assert abs(derivative-wall_flux-cap_flux)<=1e-10
        rows.append({'time_s':frame['scheduled_time_s'],'native_sha256':sha(path),
                     'endocardial_wall_flux_m3_s':wall_flux,'virtual_cap_flux_m3_s':cap_flux,
                     'closed_surface_flux_m3_s':wall_flux+cap_flux,'volume_directional_derivative_m3_s':derivative})
    return {'schema':'heart-active-lv-moving-cap-flux-diagnostic-v1','geometric_identity_passed':True,
            'native_execution_sha256':sha(native/'execution.json'),'report_execution_sha256':sha(report/'execution.json'),
            'pressure_volume_audit':verified,'directional_difference_epsilon_s':epsilon,
            'absolute_directional_derivative_limit_m3_s':1e-10,'samples':rows,
            'max_abs_omitted_cap_flux_m3_s':max(abs(r['virtual_cap_flux_m3_s']) for r in rows),
            'cap_flux_l2_over_closed_flux_l2':float(np.linalg.norm([r['virtual_cap_flux_m3_s'] for r in rows])/np.linalg.norm([r['closed_surface_flux_m3_s'] for r in rows])),
            'maximum_directional_derivative_difference_m3_s':max(abs(r['volume_directional_derivative_m3_s']-r['closed_surface_flux_m3_s']) for r in rows),
            'scope':'Twenty actual native frames; geometric directional derivative for the declared moving-centroid fan closure. Wall flux alone omits moving-cap storage. No temporal conservation, active circulation coupling, anatomical valve-plane or physical/medical acceptance.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['native_run','report','new_diagnostic']:parser.add_argument(name,type=Path)
    args=parser.parse_args();result=check(args.native_run,args.report)
    with args.new_diagnostic.open('x') as f:f.write(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['samples','pressure_volume_audit']},indent=2))
