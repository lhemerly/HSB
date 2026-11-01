#!/usr/bin/env python3
"""Independently compare every displayed native activation value and stopping state."""
import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np

from compare_svmultiphysics_electromechanics import compare, hexahedral_fields, structural_log
from fetch_electromechanics_case import verify, MANIFEST
from vtk_inline_reference import InlineVtk


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()


def audit(root):
    receipt=json.loads((root/'execution.json').read_bytes());data=json.loads((root/'activation.json').read_bytes())
    assert receipt['schema']=='heart-native-activation-slab-v1' and receipt['status']=='completed_unvalidated' and receipt['exit_code']==0
    assert receipt['case_manifest_sha256']==sha(MANIFEST)
    verify(root/'original-case')
    assert receipt['experiment']==data['experiment']
    p=data['experiment'];steps=p['duration_ms'];model=p['model'];assert 1<=steps<=20
    assert receipt['presentation']['activation_json_sha256']==sha(root/'activation.json')
    assert receipt['presentation']['html_sha256']==sha(root/'index.html')
    assert receipt['solver_log_sha256']==sha(root/'solver.log')
    assert receipt['source_build']['solver_sha256']==receipt['solver_sha256']
    original_cfg=root/'original-case/electromechanics/slab'/f'solver_{model}.xml'
    expected_cfg=original_cfg.read_text().replace('<Number_of_time_steps> 1 </Number_of_time_steps>',f'<Number_of_time_steps> {steps} </Number_of_time_steps>')
    ionic_step=p.get('ionic_step_ms',1.0)
    if ionic_step!=1.0:
        old='\n      <ODE_solver> RK4 </ODE_solver>';assert expected_cfg.count(old)==2
        expected_cfg=expected_cfg.replace(old,f'{old}\n      <Time_step_for_integration> {ionic_step} </Time_step_for_integration>')
    for item in receipt['effective_inputs']:
        q=root/'case'/item['file'];assert q.stat().st_size==item['bytes'] and sha(q)==item['sha256']
        if q.name==f'solver_{model}.xml':assert q.read_text()==expected_cfg
        else:assert q.read_bytes()==(root/'original-case'/item['file']).read_bytes()
    log=(root/'solver.log').read_bytes();stopped=structural_log(log,steps)
    native_status=data['structural_stopping'];assert native_status==receipt['numerical_status']==receipt['presentation']['structural_stopping']
    assert len(native_status['steps'])==steps
    converged=sum(s['minimum_printed_relative_residual']<=1e-12 for s in stopped['steps'])
    assert native_status['converged_steps']==converged
    assert native_status['iteration_limit_steps']==sum(s['iteration']==6 and s['minimum_printed_relative_residual']>1e-12 for s in stopped['steps'])
    assert len(data['frames'])==len(receipt['presentation']['native_frames'])==steps
    artifacts=[]
    for frame,item,status,independent in zip(data['frames'],receipt['presentation']['native_frames'],native_status['steps'],stopped['steps']):
        step=frame['step'];assert step==status['step']==independent['step']
        assert status['iteration']==independent['iteration']
        assert status['status']==('converged' if independent['minimum_printed_relative_residual']<=1e-12 else 'iteration_limit' if independent['iteration']==6 else 'unconverged')
        assert status['minimum_printed_relative_residual']==independent['minimum_printed_relative_residual']
        q=root/item['file'];assert item['sha256']==sha(q) and q.stat().st_size==item['bytes']
        reader=InlineVtk(q.read_bytes());points=reader.array('Points').astype(float);cells=reader.array('Cells','connectivity').reshape(-1,8)
        assert np.array_equal(np.asarray(data['positions_m']),points*.001)
        time_nodes=reader.root.findall('./UnstructuredGrid/FieldData/DataArray')
        assert len(time_nodes)==1 and time_nodes[0].get('Name')=='TimeValue'
        assert reader.array_node(time_nodes[0])[0]==step
        assert frame['time_s']==step*.001
        displacement=reader.array('PointData','Displacement');assert np.array_equal(np.asarray(frame['displacement_m']),displacement*.001)
        fields={'membrane_potential_mv':reader.array('PointData','Membrane_potential'), 'calcium_umol_l':reader.array('PointData','Calcium')*1000,
                'total_active_tension_pa':sum(reader.array('PointData',n) for n in ['Active_tension_fibers','Active_tension_sheets','Active_tension_normal'])*1e6}
        for name,values in fields.items():
            assert np.array_equal(np.asarray(frame[name]),values),name
            assert frame['ranges'][name]==[float(values.min()),float(values.max())]
        assert np.isclose(frame['maximum_displacement_m'],np.linalg.norm(displacement*.001,axis=1).max(),rtol=1e-14,atol=0)
        geometry,_=hexahedral_fields(points,cells,displacement);assert geometry['positive_at_eight_gauss_points']
        assert frame['native_reported_jacobian_min']==float(reader.array('PointData','Jacobian').min())
        artifacts.append({'step':step,'sha256':sha(q),'positive_reconstructed_gauss_jacobians':geometry})
    first=root/'case/electromechanics/slab/1-procs/result_001.vtu'
    first_log='\n'.join(s for s in log.decode().splitlines() if re.match(r'^\s*ST\s+1-',s)).encode()
    compared=compare(model,(root/'original-case/electromechanics/slab'/f'result_{model}_001.vtu').read_bytes(),first.read_bytes(),first_log)
    assert data['first_step_reference']==receipt['presentation']['first_step_reference']
    assert data['first_step_reference']['first_step_reference_fields_passed']==(compared['reference_fields_passed'] if ionic_step==1 else None)
    for field,metric in compared['fields'].items():
        actual=data['first_step_reference']['fields'][field]
        assert actual['failed_components']==metric['failed_components']
        assert actual['components']==metric['components']
        assert actual['maximum_absolute_error']==metric['max_absolute_error']
    html=(root/'index.html').read_text()
    encoded=re.search(r'<script type="application/json" id="data">(.*?)</script>',html,re.S)
    assert encoded and json.loads(encoded.group(1))==data
    assert '<script src=' not in html and 'https://' not in html
    return {'model':model,'duration_ms':steps,'ionic_step_ms':ionic_step,'execution_sha256':sha(root/'execution.json'),'runner_sha256':receipt['runner_sha256'],
            'solver_sha256':receipt['solver_sha256'],'all_displayed_values_match_native':True,'frames':artifacts,
            'first_step_reference_fields_passed':data['first_step_reference']['first_step_reference_fields_passed'],'structural_stopping_accepted':stopped['structural_convergence_passed'],'converged_steps':converged,'iteration_limit_steps':native_status['iteration_limit_steps'],
            'final_ranges':data['frames'][-1]['ranges'],'html_sha256':sha(root/'index.html'),
            'presentation_json_sha256':sha(root/'activation.json'),'scope':'native fields, conversions, decoded payload, identities, Gauss Jacobians and retained printed status checked; no visual or medical acceptance'}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('runs_root',type=Path);p.add_argument('new_report',type=Path);a=p.parse_args()
    result={'schema':'heart-activation-feature-audit-v1','runs':[audit(a.runs_root/model) for model in ['Regazzoni','NashPanfilov','LandNiederer']],
            'auditor_sha256':sha(Path(__file__)),'scope':'bounded Rust research feature; all original failed stopping gates retained'}
    with a.new_report.open('x') as f:f.write(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'runs_checked':len(result['runs']),'displayed_fields_checked':True,'printed_structural_stopping_all_passed':all(r['structural_stopping_accepted'] for r in result['runs'])}))


if __name__=='__main__':main()
