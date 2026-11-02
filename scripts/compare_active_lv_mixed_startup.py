#!/usr/bin/env python3
"""Reproduce the pinned upstream mixed active-LV startup field/time gates."""
import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from build_svmultiphysics_pinned import ROOT
from compare_active_lv_cycle import native_status, sha, source_mesh
from compare_svmultiphysics_lv import p1_jacobian, timing
from compare_svmultiphysics_upstream_run import field_metrics
from vtk_inline_reference import InlineVtk

MANIFEST=ROOT/'docs/evidence/svmultiphysics-active-lv-mixed-reference.json'
PROTOCOL=ROOT/'docs/evidence/active-lv-mixed-startup-protocol.json'


def verify_linear_backend(run, execution, backend, steps=1, time_step_s=.001):
    assert execution.get('linear_backend','fsils')==backend
    if backend=='fsils':return
    build=json.loads((run/'build-record.json').read_bytes())
    from build_svmultiphysics_pinned import petsc_identity
    assert petsc_identity(Path(build['petsc']['prefix_asserted']))==build['petsc']
    original=ET.fromstring((run/'original-case/solver.xml').read_bytes())
    effective=ET.fromstring((run/'case/solver.xml').read_bytes())
    if steps!=1:
        original.find('./GeneralSimulationParameters/Number_of_time_steps').text=str(steps)
        original.find('./GeneralSimulationParameters/Time_step_size').text=str(time_step_s)
    old=original.find('./Add_equation/LS/Linear_algebra')
    new=effective.find('./Add_equation/LS/Linear_algebra')
    assert old is not None and new is not None and new.attrib=={'type':'petsc'}
    assert {node.tag:node.text.strip() for node in new}=={
        'Preconditioner':'petsc-rcs','Assembly':'fsils'}
    assert len(new)==2
    original.find('./Add_equation/LS').remove(old)
    effective.find('./Add_equation/LS').remove(new)
    # Ignore formatting only; every other XML value and attribute must match.
    for tree in [original,effective]:
        for node in tree.iter():
            node.text=(node.text or '').strip();node.tail=(node.tail or '').strip()
    assert ET.tostring(original)==ET.tostring(effective)
    options=(run/'case/petsc-options.inp').read_text()
    assert sha(run/'case/petsc-options.inp')==execution['petsc_options_sha256']
    profile=execution.get('petsc_options_profile','rcs-v1')
    assert profile in ['rcs-v1','fsils-restart-cap-v2']
    expected=['-ksp_view','-ksp_converged_reason','-ksp_error_if_not_converged']
    if profile=='fsils-restart-cap-v2':expected+=['-on_error_abort']
    expected+=['-ksp_gmres_restart 100']
    if profile=='fsils-restart-cap-v2':expected+=['-ksp_max_it 100000']
    expected+=['-ksp_rtol 1e-12','-ksp_atol 1e-12','-ksp_orthogonalization mgs','-pc_type jacobi']
    expected+=['-vec_type standard','-mat_type aij'] if backend=='petsc-cpu' else ['-vec_type viennacl','-mat_type aijviennacl','-viennacl_backend opencl','-viennacl_opencl_device_type gpu','-viennacl_view']
    assert options.splitlines()==expected
    log=(run/'solver.log').read_text()
    assert execution['petsc_options_delivery']=={'PETSC_OPTIONS':'-options_file petsc-options.inp'}
    assert 'CONVERGED_' in log and 'DIVERGED_' not in log and 'KSP Object:' in log
    assert 'PETSC ERROR' not in log


def audit(run, linear_backend='fsils'):
    execution=json.loads((run/'execution.json').read_bytes())
    protocol=json.loads(PROTOCOL.read_bytes());manifest=json.loads(MANIFEST.read_bytes())
    assert execution['status']=='completed_unvalidated' and execution['exit_code']==0
    assert execution['formulation']=='mixed' and execution['loading_profile']=='upstream'
    assert execution['steps']==1 and execution['time_step_s']==.001
    assert execution['case_manifest_sha256']==protocol['case_manifest_sha256']==sha(MANIFEST)
    verify_linear_backend(run,execution,linear_backend)
    for name,expected in manifest['files'].items():
        original=run/'original-case'/name;effective=run/'case'/name
        assert original.stat().st_size==expected['size'] and sha(original)==expected['sha256']
        if name!='solver.xml' or linear_backend=='fsils':
            assert original.read_bytes()==effective.read_bytes()
    assert sha(run/'solver.log')==execution['solver_log_sha256']
    assert sha(run/'runner-source.py')==execution['runner_sha256']
    assert len(execution['results'])==1 and execution['results'][0]['step']==1
    result=execution['results'][0]
    assert result['file']=='case/1-procs/result_001.vtu'
    assert sha(run/result['file'])==result['sha256'] and (run/result['file']).stat().st_size==result['bytes']
    assert sha(run/'build-record.json')==execution['native_build_record_sha256']
    build=json.loads((run/'build-record.json').read_bytes())
    assert build['solver_sha256']==execution['solver_sha256'] and build['source']==build['source_after_build']
    assert build['source']['revision']==protocol['revision']
    reference=InlineVtk((run/'original-case/result_001.vtu').read_bytes())
    actual=InlineVtk((run/'case/1-procs/result_001.vtu').read_bytes())
    for section,name in [('Points','Points'),('Cells','connectivity'),('Cells','offsets'),('Cells','types')]:
        assert np.array_equal(reference.array(section,name),actual.array(section,name))
    fields={name:field_metrics(actual.array('PointData',name),reference.array('PointData',name),gate['rtol'])
            for name,gate in protocol['fields'].items()}
    assert all(g['atol']==g['rtol'] for g in protocol['fields'].values())
    time=timing(actual,protocol['time_s'])
    points,cells=source_mesh(run/'original-case/mesh/mesh-complete.mesh.vtu')
    geometry=p1_jacobian(points,cells,actual.array('PointData','Displacement'))
    status=native_status((run/'solver.log').read_text(),1)
    # This exact pinned RCS setup message describes the selected scaling, not
    # a linear-solver stopping failure. Retain it and reject every other warning.
    rcs_messages={
        'WARNING <PETSC_CREATE_LINEARSOLVER>: precondition the linear system with RCS first.',
        'WARNING <PETSC_CREATE_LINEARSOLVER>: This will NOT be overwritten by petsc_option.inp!',
    }
    setup_notices=[w for w in status['warnings'] if linear_backend!='fsils' and w.strip() in rcs_messages]
    if linear_backend!='fsils':assert {w.strip() for w in setup_notices}==rcs_messages and len(setup_notices)==2
    unexpected_warnings=[w for w in status['warnings'] if w not in setup_notices]
    passed=all(v['failed_components']==0 for v in fields.values()) and time['passed'] and geometry['positive'] and status['all_final_printed_residuals_passed'] and not unexpected_warnings
    return {'schema':'heart-active-lv-mixed-startup-native-v1','passed':passed,
            'linear_backend':linear_backend,'gpu_numerical_execution_verified':False,
            'petsc_options_profile':execution.get('petsc_options_profile','rcs-v1') if linear_backend!='fsils' else None,
            'petsc_options_sha256':execution.get('petsc_options_sha256'),
            'retained_rcs_setup_notices':setup_notices,'unexpected_warnings':unexpected_warnings,
            'execution_sha256':sha(run/'execution.json'),'source_build_record_sha256':sha(run/'build-record.json'),
            'solver_sha256':execution['solver_sha256'],'case_manifest_sha256':sha(MANIFEST),
            'upstream_protocol_sha256':sha(PROTOCOL),'upstream_test_sources':protocol['upstream_test_sources'],
            'native_reference_sha256':sha(run/'original-case/result_001.vtu'),
            'native_result_sha256':sha(run/'case/1-procs/result_001.vtu'),
            'fields':fields,'time':time,'geometry':geometry,'native_status':status,
            'scope':'Seven unchanged pinned upstream ustruct field gates and output time, original one-step tissue/load inputs and positive P1 geometry; any PETSc linear-interface change is checked separately. Active tension remains zero at 1ms; no GPU execution/performance, contraction-cycle, circulation or medical acceptance.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('native_run',type=Path);parser.add_argument('new_report',type=Path)
    parser.add_argument('--linear-backend',choices=['fsils','petsc-cpu','petsc-opencl'],default='fsils')
    args=parser.parse_args();result=audit(args.native_run,args.linear_backend)
    with args.new_report.open('x') as f:f.write(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'failed_components':{k:v['failed_components'] for k,v in result['fields'].items()},'time':result['time'],'native_status':result['native_status']},indent=2))
