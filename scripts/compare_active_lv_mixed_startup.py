#!/usr/bin/env python3
"""Reproduce the pinned upstream mixed active-LV startup field/time gates."""
import argparse
import json
from pathlib import Path

import numpy as np

from build_svmultiphysics_pinned import ROOT
from compare_active_lv_cycle import native_status, sha, source_mesh
from compare_svmultiphysics_lv import p1_jacobian, timing
from compare_svmultiphysics_upstream_run import field_metrics
from vtk_inline_reference import InlineVtk

MANIFEST=ROOT/'docs/evidence/svmultiphysics-active-lv-mixed-reference.json'
PROTOCOL=ROOT/'docs/evidence/active-lv-mixed-startup-protocol.json'


def audit(run):
    execution=json.loads((run/'execution.json').read_bytes())
    protocol=json.loads(PROTOCOL.read_bytes());manifest=json.loads(MANIFEST.read_bytes())
    assert execution['status']=='completed_unvalidated' and execution['exit_code']==0
    assert execution['formulation']=='mixed' and execution['loading_profile']=='upstream'
    assert execution['steps']==1 and execution['time_step_s']==.001
    assert execution['case_manifest_sha256']==protocol['case_manifest_sha256']==sha(MANIFEST)
    for name,expected in manifest['files'].items():
        original=run/'original-case'/name;effective=run/'case'/name
        assert original.stat().st_size==expected['size'] and sha(original)==expected['sha256']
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
    passed=all(v['failed_components']==0 for v in fields.values()) and time['passed'] and geometry['positive'] and status['all_final_printed_residuals_passed'] and not status['warnings']
    return {'schema':'heart-active-lv-mixed-startup-native-v1','passed':passed,
            'execution_sha256':sha(run/'execution.json'),'source_build_record_sha256':sha(run/'build-record.json'),
            'solver_sha256':execution['solver_sha256'],'case_manifest_sha256':sha(MANIFEST),
            'upstream_protocol_sha256':sha(PROTOCOL),'upstream_test_sources':protocol['upstream_test_sources'],
            'native_reference_sha256':sha(run/'original-case/result_001.vtu'),
            'native_result_sha256':sha(run/'case/1-procs/result_001.vtu'),
            'fields':fields,'time':time,'geometry':geometry,'native_status':status,
            'scope':'Seven unchanged pinned upstream ustruct field gates and output time, original one-step inputs and positive P1 geometry. Active tension remains zero at 1ms; no contraction-cycle, circulation or medical acceptance.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('native_run',type=Path);parser.add_argument('new_report',type=Path)
    args=parser.parse_args();result=audit(args.native_run)
    with args.new_report.open('x') as f:f.write(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'failed_components':{k:v['failed_components'] for k,v in result['fields'].items()},'time':result['time'],'native_status':result['native_status']},indent=2))
