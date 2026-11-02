#!/usr/bin/env python3
"""Compare native active-LV displacement traces with eight independent solvers."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import struct
import xml.etree.ElementTree as ET

import numpy as np

from build_svmultiphysics_pinned import ROOT
from compare_svmultiphysics_lv import timing
from vtk_inline_reference import InlineVtk

MANIFEST=ROOT/'docs/evidence/svmultiphysics-active-lv-reference.json'
MIXED_MANIFEST=ROOT/'docs/evidence/svmultiphysics-active-lv-mixed-reference.json'
PROTOCOL=ROOT/'docs/evidence/active-lv-comparison-protocol.json'
LOADING_REFERENCE=ROOT/'docs/evidence/active-lv-loading-reference.json'
PUBLISHED_LOADS=ROOT/'examples/svmultiphysics-active-lv/published-loads'
LIMITS={'Cauchy_stress':1e-4,'Def_grad':1e-10,'Displacement':1e-10,'Jacobian':1e-10,'Stress':1e-4,'Strain':1e-10,'Velocity':1e-7,'VonMises_stress':1e-3}


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def source_mesh(path):
    raw=path.read_bytes();assert len(raw)<1000000 and b'<!DOCTYPE' not in raw and b'<!ENTITY' not in raw
    marker=raw.index(b'<AppendedData');start=raw.index(b'_',raw.index(b'>',marker))+1;end=raw.rindex(b'</AppendedData>')
    root=ET.fromstring(raw[:start]+raw[end:]);assert root.get('header_type')=='UInt64' and root.get('byte_order')=='LittleEndian' and root.get('compressor') is None
    piece=root.find('./UnstructuredGrid/Piece');assert piece.get('NumberOfPoints')=='4577' and piece.get('NumberOfCells')=='17625'
    def array(section,name,dtype,count):
        nodes=[n for n in piece.findall(section+'/DataArray') if name is None or n.get('Name')==name];assert len(nodes)==1
        node=nodes[0];assert node.get('format')=='appended';offset=start+int(node.get('offset'));n=struct.unpack_from('<Q',raw,offset)[0]
        assert n==np.dtype(dtype).itemsize*count and offset+8+n<=end
        return np.frombuffer(raw[offset+8:offset+8+n],dtype=dtype).copy()
    points=array('Points',None,'<f8',4577*3).reshape(-1,3);cells=array('Cells','connectivity','<i8',17625*4).reshape(-1,4)
    assert np.array_equal(array('Cells','offsets','<i8',17625),np.arange(1,17626)*4)
    assert np.all(array('Cells','types','u1',17625)==10) and np.isfinite(points).all() and cells.min()>=0 and cells.max()<4577
    return points,cells


def probes(points,cells,locations):
    jac=np.stack([points[cells[:,j]]-points[cells[:,0]] for j in [1,2,3]],axis=2);inverse=np.linalg.inv(jac);found={}
    for name,location in locations.items():
        xyz=np.einsum('nij,nj->ni',inverse,np.asarray(location)-points[cells[:,0]])
        weights=np.column_stack([1-xyz.sum(axis=1),xyz]);inside=np.where(np.all(weights>=-1e-9,axis=1)&np.all(weights<=1+1e-9,axis=1))[0]
        assert len(inside)>0,'published point outside original mesh'
        found[name]={'cell':int(inside[0]),'vertices':cells[inside[0]].tolist(),'weights':weights[inside[0]].tolist(),'incident_cells':inside.tolist()}
    return found,inverse


def native_status(log,steps):
    records={};warnings=[]
    for line in log.splitlines():
        if 'WARNING' in line:warnings.append(line)
        if not re.match(r'^\s*ST\s',line):continue
        t=line.replace('[',' [ ').replace(']',' ] ').replace('!',' ! ').split();assert len(t)>=14
        step,iteration=map(int,t[1].rstrip('s').split('-'));r=min(float(t[5]),float(t[6]));assert np.isfinite(r) and r>=0
        assert 1<=step<=steps and 1<=iteration<=10
        old=records.get(step);assert old is None and iteration==1 or old and iteration==old['iteration']+1 and not old['saved']
        records[step]={'step':step,'iteration':iteration,'relative_residual':r,'saved':t[1].endswith('s'),'linear_success':t[9]=='['}
    assert sorted(records)==list(range(1,steps+1)) and all(v['saved'] for v in records.values())
    return {'all_final_printed_residuals_passed':all(v['relative_residual']<=1e-9 for v in records.values()),'warnings':warnings,'steps':list(records.values())}


def reported_frames(run, execution):
    """Bind the actual offline report to the completed Rust-run receipt."""
    if execution['schema'] != 'heart-native-lv-contraction-v1':
        return None
    presentation=execution['presentation']
    assert sha(run/'deformation.json')==presentation['deformation_json_sha256']
    assert sha(run/'index.html')==presentation['html_sha256']
    data=json.loads((run/'deformation.json').read_bytes())
    embedded=re.findall(r'<script type="application/json" id="data">(.*?)</script>',(run/'index.html').read_text(),re.S)
    assert len(embedded)==1 and json.loads(embedded[0])==data
    assert data['scenario']=='published_active_lv' and data['solver_sha256']==execution['solver_sha256']
    steps=round(1/execution['experiment']['time_step_s'])
    assert [f['step'] for f in data['frames']]==[i*steps//20 for i in range(1,21)]
    assert len(presentation['frames'])==20
    for entry,frame in zip(presentation['frames'],data['frames']):
        path=f"case/1-procs/result_{frame['step']:03}.vtu"
        assert entry['file']==path and entry['sha256']==sha(run/path) and entry['bytes']==(run/path).stat().st_size
    return data


def audit(run,references,linear_backend='fsils'):
    e=json.loads((run/'execution.json').read_bytes());assert e['status']=='completed_unvalidated' and e['exit_code']==0
    assert e.get('linear_backend','fsils')==linear_backend
    formulation=e.get('formulation','displacement');assert formulation in ['displacement','mixed']
    manifest_path=MIXED_MANIFEST if formulation=='mixed' else MANIFEST
    assert e['case_manifest_sha256']==sha(manifest_path)
    m=json.loads(manifest_path.read_bytes());original=run/'original-case';case=run/'case'
    for name,d in m['files'].items():
        p=original/name;assert p.stat().st_size==d['size'] and sha(p)==d['sha256']
    build=json.loads((run/'build-record.json').read_bytes());assert build['solver_sha256']==e['solver_sha256'] and build['source']==build['source_after_build']
    record_hash=e.get('native_build_record_sha256',e.get('source_build',{}).get('record_sha256'));assert record_hash==sha(run/'build-record.json')
    p=e.get('experiment',{});dt=e.get('time_step_s',p.get('time_step_s'));steps=e.get('steps',round(1/dt));assert steps*dt==1.0
    assert p.get('active_scale',1)==p.get('pressure_scale',1)==1,'reference comparison requires unchanged load amplitudes'
    profile=e.get('loading_profile',p.get('loading_profile','upstream'));assert profile in ['upstream','published-ode']
    if profile=='published-ode':
        assert sha(run/'loading-reference.json')==sha(LOADING_REFERENCE)==e['loading_reference_sha256']
    expected=(original/'solver.xml').read_text().replace('<Number_of_time_steps> 1 </Number_of_time_steps>',f'<Number_of_time_steps> {steps} </Number_of_time_steps>')
    if dt!=.001 or p:expected=expected.replace('<Time_step_size> 1e-3 </Time_step_size>',f'<Time_step_size> {dt} </Time_step_size>')
    if linear_backend=='fsils':assert (case/'solver.xml').read_text()==expected
    else:
        from compare_active_lv_mixed_startup import verify_linear_backend
        verify_linear_backend(run,e,linear_backend,steps,dt)
    assert sha(case/'solver.xml')==e.get('effective_xml_sha256',sha(case/'solver.xml'))
    for name in m['files']:
        if name!='solver.xml':
            expected=PUBLISHED_LOADS/name if profile=='published-ode' and name in ['LV_stress.dat','pressure.dat'] else original/name
            assert (case/name).read_bytes()==expected.read_bytes()
    log=(run/'solver.log').read_text();assert sha(run/'solver.log')==e['solver_log_sha256'];status=native_status(log,steps)
    points,cells=source_mesh(original/'mesh/mesh-complete.mesh.vtu');protocol=json.loads(PROTOCOL.read_bytes());locations,inverse=probes(points,cells,protocol['probes_m'])
    report=reported_frames(run,e);frames={} if report is None else {f['step']:f for f in report['frames']}
    if report is not None:
        assert np.array_equal(np.asarray(report['positions_m']),points)
        assert report['vertices']==len(points) and report['tetrahedra']==len(cells) and report['time_step_s']==dt
    reference=InlineVtk((original/'result_001.vtu').read_bytes())
    native_cells=reference.array('Cells','connectivity').reshape(-1,4)
    assert np.array_equal(reference.array('Points'),points.astype(np.float32))
    # The native reader normalizes tetrahedral orientation. Cell identity and
    # vertex membership stay fixed; require its exact pinned output ordering.
    assert np.array_equal(np.sort(native_cells,axis=1),np.sort(cells,axis=1))
    times=np.arange(1,100)/100.;samples={n:[] for n in locations};jmin=float('inf');outputs=[]
    shared={round(t/dt):float(t) for t in times}
    for step in range(1,steps+1):
        time=step*dt
        path=case/f'1-procs/result_{step:03}.vtu';raw=path.read_bytes();assert len(raw)<3000000
        vtk=InlineVtk(raw);assert np.array_equal(vtk.array('Points'),points.astype(np.float32)) and np.array_equal(vtk.array('Cells','connectivity').reshape(-1,4),native_cells)
        assert timing(vtk,time)['passed'];u=vtk.array('PointData','Displacement');assert u.shape==(4577,3)
        for field in LIMITS:
            values=vtk.array('PointData',field);assert np.isfinite(values).all()
        if formulation=='mixed':
            pressure=vtk.array('PointData','Pressure');assert pressure.shape==(4577,) and np.isfinite(pressure).all()
        gradient=np.einsum('nij,njk->nik',np.stack([u[cells[:,j]]-u[cells[:,0]] for j in [1,2,3]],axis=2),inverse)
        determinant=np.linalg.det(np.eye(3)+gradient);assert np.isfinite(determinant).all() and determinant.min()>0;jmin=min(jmin,float(determinant.min()))
        if step in frames:
            frame=frames[step]
            assert np.array_equal(np.asarray(frame['displacement_m']),u) and frame['scheduled_time_s']==time
            assert np.isclose(frame['maximum_displacement_m'],np.linalg.norm(u,axis=1).max(),rtol=1e-12,atol=1e-14)
            for key,value in [('p1_jacobian_min',determinant.min()),('p1_jacobian_max',determinant.max())]:
                assert np.isclose(frame[key],value,rtol=1e-11,atol=1e-12)
            for name,key in [('pressure.dat','scheduled_pressure_pa'),('LV_stress.dat','active_tension_pa')]:
                rows=(case/name).read_text().splitlines();t,value=map(float,rows[round(time*1000)+1].split())
                assert abs(t-time)<1e-12 and frame[key]==value
        if step in shared:
            for name,probe in locations.items():samples[name].append(np.asarray(probe['weights'])@u[probe['vertices']])
        outputs.append({'step':step,'time_s':float(time),'sha256':hashlib.sha256(raw).hexdigest()})
    manifest=json.loads((references/'manifest.json').read_bytes());models={};source_info=[]
    for group in protocol['independent_groups']:
        name=f'monoventricular_nonblinded_step_1_group_{group}.json';p=references/name
        entry=next(x for x in manifest['entries'] if x['output']==name);assert sha(p)==entry['output_sha256'];data=json.loads(p.read_bytes());t=np.asarray(data['time'])
        idx=[np.flatnonzero(abs(t-x)<1e-10) for x in times];assert all(len(i)==1 for i in idx);idx=np.asarray([i[0] for i in idx])
        models[group]={n:np.column_stack([data['displacement'][n][c] for c in ['ux','uy','uz']])[idx] for n in locations}
        source_info.append({'group':group,'json_sha256':sha(p)})
    compared={}
    for name in locations:
        actual=np.asarray(samples[name]);ensemble=np.asarray([d[name] for d in models.values()]);median=np.median(ensemble,axis=0);error=actual-median
        relative=float(np.linalg.norm(error)/np.linalg.norm(median));maximum=float(np.linalg.norm(error,axis=1).max());criteria=protocol['criteria_per_probe']
        compared[name]={'relative_vector_trace_l2':relative,'maximum_vector_error_m':maximum,'passed':relative<=criteria['relative_vector_trace_l2_maximum'] and maximum<=criteria['maximum_vector_error_m'],
            'native_displacement_m':actual.tolist(),'independent_median_m':median.tolist(),'independent_min_m':ensemble.min(axis=0).tolist(),'independent_max_m':ensemble.max(axis=0).tolist()}
    return {'schema':'heart-active-lv-cycle-comparison-v1','native_run_schema':e['schema'],'linear_backend':linear_backend,'gpu_numerical_execution_verified':False,'loading_profile':profile,'formulation':formulation,'loading_reference_sha256':sha(LOADING_REFERENCE) if profile=='published-ode' else None,'execution_sha256':sha(run/'execution.json'),'source_build_record_sha256':sha(run/'build-record.json'),'protocol_sha256':sha(PROTOCOL),'reference_ranges_manifest_sha256':sha(references/'manifest.json'),'reference_groups':source_info,'steps':steps,'time_step_s':dt,'duration_s':1.0,'times_s':times.tolist(),'probes':locations,'comparison':compared,'trajectory_comparison_passed':all(v['passed'] for v in compared.values()),'native_status':status,'all_native_step_fields_time_and_geometry_checked':True,'offline_report_values_checked':report is not None,'minimum_reconstructed_P1_jacobian':jmin,'native_samples':outputs,'scope':'all native steps checked for time, finite selected fields and positive P1 geometry; actual Rust report values checked when present; two displacement probes at 99 shared interior times against eight independent solver groups; no GPU execution/performance, independent stress/volume, refinement, circuit, physiology or medical acceptance'}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('native_run',type=Path);p.add_argument('reference_curves',type=Path);p.add_argument('new_report',type=Path)
    p.add_argument('--linear-backend',choices=['fsils','petsc-cpu','petsc-opencl'],default='fsils')
    a=p.parse_args();result=audit(a.native_run,a.reference_curves,a.linear_backend)
    with a.new_report.open('x') as f:f.write(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'trajectory_comparison_passed':result['trajectory_comparison_passed'],'probes':{k:{x:y for x,y in v.items() if x in ['relative_vector_trace_l2','maximum_vector_error_m','passed']} for k,v in result['comparison'].items()},'native_residuals_passed':result['native_status']['all_final_printed_residuals_passed']}))


if __name__=='__main__':main()
