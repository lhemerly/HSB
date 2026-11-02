#!/usr/bin/env python3
"""Check a rebuilt active-LV report against retained native frames and geometry."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

import numpy as np

from compare_active_lv_cycle import source_mesh
from compare_svmultiphysics_lv import timing
from vtk_inline_reference import InlineVtk


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit(native, report):
    original=json.loads((native/'execution.json').read_bytes())
    execution=json.loads((report/'execution.json').read_bytes())
    assert original['status']=='completed_unvalidated' and original['exit_code']==0
    if execution['schema']=='heart-retained-active-lv-presentation-v1':
        assert execution['native_execution_sha256']==sha(native/'execution.json')==sha(report/'native-execution.json')
    else:
        assert execution['schema']=='heart-native-lv-contraction-v1'
        assert report.resolve()==native.resolve() and execution==original
    presentation=execution['presentation']
    assert sha(report/'index.html')==presentation['html_sha256']
    assert sha(report/'deformation.json')==presentation['deformation_json_sha256']
    assert sha(report/'pressure-volume.json')==presentation['pressure_volume']['json_sha256']
    assert sha(report/'pressure-volume.csv')==presentation['pressure_volume']['csv_sha256']
    data=json.loads((report/'deformation.json').read_bytes())
    assert data['scenario']=='published_active_lv'
    embedded=re.findall(r'<script type="application/json" id="data">(.*?)</script>',(report/'index.html').read_text(),re.S)
    assert len(embedded)==1 and json.loads(embedded[0])==data
    points,cells=source_mesh(native/'original-case/mesh/mesh-complete.mesh.vtu')
    assert np.array_equal(points,data['positions_m'])
    surface=InlineVtk((native/'case/mesh/mesh-surfaces/endo.vtp').read_bytes(),maximum_input_bytes=100_000,maximum_decoded_bytes=2_000_000)
    xyz=surface.array('Points');ids=surface.array('PointData','GlobalNodeID')-1
    local=surface.array('Polys','connectivity').reshape(-1,3)
    assert np.array_equal(xyz,points[ids]);faces=ids[local].copy()
    attachment={}
    for cell in cells:
        for i in range(4):
            key=tuple(sorted(np.delete(cell,i)));attachment.setdefault(key,[]).append(cell[i])
    for face in faces:
        opposite=attachment[tuple(sorted(face))];assert len(opposite)==1
        area=np.cross(points[face[1]]-points[face[0]],points[face[2]]-points[face[0]])
        if np.dot(area,points[opposite[0]]-points[face[0]])<0:
            face[1],face[2]=face[2],face[1]
    edges={}
    for face in faces:
        for i in range(3):
            a,b=int(face[i]),int(face[(i+1)%3]);edges.setdefault(tuple(sorted((a,b))),[]).append((a,b))
    boundary=[value[0] for value in edges.values() if len(value)==1]
    ring=sorted({v for edge in boundary for v in edge})
    assert len(ring)==len(boundary)==data['cavity']['basal_ring_vertices']==32
    assert all(len(value)==1 or len(value)==2 and value[0]==value[1][::-1] for value in edges.values())
    def volume(u):
        deformed=points+u;centre=deformed[ring].mean(axis=0)
        wall=deformed[faces]
        # Independent origin-zero closed-surface sum, including every moving
        # cap triangle explicitly rather than dropping its contribution.
        cap=np.asarray([[centre,deformed[b],deformed[a]] for a,b in boundary])
        all_faces=np.concatenate((wall,cap))
        return float(np.einsum('ij,ij->',all_faces[:,0],np.cross(all_faces[:,1],all_faces[:,2]))/6)
    initial=volume(np.zeros_like(points));assert np.isclose(initial,data['cavity']['initial_volume_m3'],rtol=1e-12,atol=1e-15)
    pressure=np.loadtxt(native/'case/pressure.dat',skiprows=1)
    assert pressure.shape==(1001,2) and pressure[0,0]==pressure[0,1]==0
    dt=original.get('time_step_s',original.get('experiment',{}).get('time_step_s'))
    assert len(data['frames'])==len(presentation['frames'])==20
    expected=[[0.,initial,0.]];largest=0.
    for frame,entry in zip(data['frames'],presentation['frames']):
        step=frame['step'];path=f'case/1-procs/result_{step:03}.vtu'
        assert sha(native/path)==sha(report/path)==entry['sha256']
        vtk=InlineVtk((native/path).read_bytes());native_u=vtk.array('PointData','Displacement')
        assert np.array_equal(native_u,frame['displacement_m'])
        time=step*dt;assert frame['scheduled_time_s']==time and timing(vtk,time)['passed']
        row=round(time*1000);assert abs(pressure[row,0]-time)<1e-12 and pressure[row,1]==frame['scheduled_pressure_pa']
        value=volume(native_u);difference=abs(value-frame['cavity_volume_m3']);largest=max(largest,difference)
        assert value>0 and np.isclose(value,frame['cavity_volume_m3'],rtol=1e-12,atol=1e-15)
        expected.append([frame['scheduled_time_s'],value,frame['scheduled_pressure_pa']])
    curve=json.loads((report/'pressure-volume.json').read_bytes());assert len(curve['samples'])==21
    actual=np.array([[s[k] for k in ['time_s','cavity_volume_m3','prescribed_pressure_pa']] for s in curve['samples']])
    assert np.allclose(actual,expected,rtol=1e-12,atol=1e-15)
    with (report/'pressure-volume.csv').open() as f:
        rows=list(csv.reader(f))
    assert rows[0]==['time_s','cavity_volume_m3','prescribed_pressure_pa']
    assert np.array_equal(np.array(rows[1:],dtype=float),actual)
    html=(report/'index.html').read_text();plot=re.findall(r'id="pv-trace" points="([^"]+)"',html);assert len(plot)==1
    plotted=np.array([[float(v) for v in pair.split(',')] for pair in plot[0].split()])
    lo=actual[:,1].min()*1e6;hi=actual[:,1].max()*1e6;pad=max((hi-lo)*.05,1e-6);top=max(actual[:,2].max()/1000*1.05,1e-6)
    mapped=np.column_stack((60+480*(actual[:,1]*1e6-(lo-pad))/(hi-lo+2*pad),250-210*actual[:,2]/1000/top))
    assert plotted.shape==(21,2) and np.allclose(plotted,mapped,rtol=0,atol=5.1e-9)
    return {'schema':'heart-active-lv-pressure-volume-audit-v1','passed':True,'frames_checked':20,'samples_checked':21,
            'native_execution_sha256':sha(native/'execution.json'),
            'initial_cavity_volume_m3':initial,'minimum_sampled_volume_m3':float(actual[:,1].min()),'maximum_sampled_volume_m3':float(actual[:,1].max()),
            'largest_independent_volume_difference_m3':largest,'report_execution_sha256':sha(report/'execution.json'),
            'data_sha256':sha(report/'deformation.json'),'curve_sha256':sha(report/'pressure-volume.json'),'csv_sha256':sha(report/'pressure-volume.csv'),
            'scope':'All 20 retained native displacements and 21 cavity/pressure export and plotted values checked. Explicit moving-centroid fan cap; no independent physical volume, full-cycle accuracy or medical acceptance.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['native_run','report','new_audit']:parser.add_argument(name,type=Path)
    args=parser.parse_args();result=audit(args.native_run,args.report)
    with args.new_audit.open('x') as f:f.write(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps(result,indent=2))
