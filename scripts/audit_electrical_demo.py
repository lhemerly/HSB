#!/usr/bin/env python3
"""Audit the synthetic mesh runner against the previously audited Heart slab."""
import csv
import hashlib
import json
import math
import sys
import xml.etree.ElementTree as ET
from pathlib import Path


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main(mesh, config, run, reference):
    record=json.loads((run/'run.json').read_text())
    cfg=json.loads(config.read_text())
    prior=json.loads(reference.read_text())
    assert record['schema']=='heart-br77-mesh-result-v1' and record['status']=='completed'
    assert record['mesh_sha256']==sha(mesh)==prior['audits']['2']['mesh_vtu_sha256']
    assert record['config_sha256']==sha(config)==sha(run/'config.json')
    assert record['external_solver_run'] is False and record['mesh_input_copied'] is False
    assert record['nodes']==625 and record['tetrahedra']==2304 and record['stimulated_cells']==576
    assert record['activated_nodes']==625 and record['steps']==40000 and record['samples_per_probe']==201
    assert cfg['mesh_scale_to_m']==1 and cfg['steps']==40000 and cfg['sample_every_steps']==200 and cfg['pulse_steps']==2000
    assert cfg['time_step_ms']==.0005 and cfg['stimulus_ua_mm2']==.5 and cfg['activation_threshold_mv']==-40
    assert cfg['longitudinal_diffusion_m2_s']==.000115 and cfg['transverse_diffusion_m2_s']==.000015
    for name,key in [('trace.csv','trace'),('activation.csv','activation'),('stimulus.csv','stimulus')]:
        assert sha(run/name)==record[f'{key}_sha256']==prior['artifact_sha256']['2'][f'{name}_sha256']
    with (run/'trace.csv').open(newline='') as f:
        trace=list(csv.DictReader(f))
    assert len(trace)==27*201
    for i,row in enumerate(trace):
        sample,probe=divmod(i,27)
        assert int(row['probe_id'])==probe and int(row['node_id'])==cfg['probe_nodes'][probe]
        assert abs(float(row['time_ms'])-sample*.1)<1e-8
        vals=[float(row[k]) for k in ('voltage_mv','m','h','j','calcium','d','f','x1')]
        assert all(math.isfinite(v) for v in vals) and vals[4]>0 and all(0<=vals[k]<=1 for k in (1,2,3,5,6,7))
    with (run/'activation.csv').open(newline='') as f:
        activation=list(csv.DictReader(f))
    assert len(activation)==625 and all(int(r['node_id'])==i and 0<float(r['activation_s'])<=.02 for i,r in enumerate(activation))
    assert sha(run/'activation.vtu')==record['activation_vtu_sha256']
    source_piece=ET.parse(mesh).find('./UnstructuredGrid/Piece')
    output_piece=ET.parse(run/'activation.vtu').find('./UnstructuredGrid/Piece')
    assert source_piece is not None and output_piece is not None
    for path in ('./Points/DataArray','./Cells/DataArray[@Name="connectivity"]','./Cells/DataArray[@Name="offsets"]','./Cells/DataArray[@Name="types"]'):
        a=source_piece.find(path);b=output_piece.find(path)
        assert a is not None and b is not None
        assert [float(v) for v in a.text.split()]==[float(v) for v in b.text.split()]
    arrays={a.attrib['Name']:[float(v) for v in a.text.split()] for a in output_piece.findall('./PointData/DataArray')}
    assert set(arrays)=={'activation_time_s','activated','final_voltage_mv'}
    assert all(len(v)==625 and all(math.isfinite(x) for x in v) for v in arrays.values())
    assert all(arrays['activated'][i]==1 and arrays['activation_time_s'][i]==float(row['activation_s']) for i,row in enumerate(activation))
    for row in trace[-27:]:
        assert arrays['final_voltage_mv'][int(row['node_id'])]==float(row['voltage_mv'])
    with (run/'stimulus.csv').open(newline='') as f:
        stimulus=list(csv.DictReader(f))
    assert len(stimulus)==625
    integral=sum(float(row['source_ua_mm2'])*float(row['lumped_volume_m3']) for row in stimulus)
    assert abs(integral-7.5e-10)<7.5e-22
    print(json.dumps({'status':'passed','nodes':625,'tetrahedra':2304,'trace_rows':len(trace),'activated_nodes':len(activation),
                      'projected_source_integral':integral,'matches_previous_audited_fixture':True,'activation_vtu_checked':True,
                      'scope':'synthetic Heart BR77 fixture; no independent tissue solver or clinical validation'},indent=2))


if __name__=='__main__':
    if len(sys.argv)!=5:
        raise SystemExit('usage: audit_electrical_demo.py MESH CONFIG RUN_DIR PRIOR_EVIDENCE_JSON')
    main(*map(Path,sys.argv[1:]))
