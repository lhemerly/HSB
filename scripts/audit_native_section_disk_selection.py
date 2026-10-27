#!/usr/bin/env python3
"""Verify automatic disk cell selection against the frozen public-case replay."""
import argparse
import json
import resource
import tarfile
import time
from pathlib import Path

import numpy as np

from coronary_cut_section import ROOT, sha
from run_native_section_disk_selection import FIELDS, FIELDS_AUDIT, SECTIONS


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--run',type=Path,required=True);args=parser.parse_args();start=time.monotonic()
    run=json.loads((args.run/'run.json').read_text());request=json.loads((args.run/'request.json').read_text());actual=json.loads((args.run/'native.json').read_text())
    assert run['exit_code']==0 and not run['timeout'] and not run['rss_exceeded']
    assert sha(args.run/'request.json')==run['request_sha256'] and sha(args.run/'native.json')==run['output_sha256']
    assert sha(args.run/'native.stdout')==run['stdout_sha256'] and sha(args.run/'native.stderr')==run['stderr_sha256']
    assert sha(run['command'][0])==run['binary_sha256']
    for path,h in {**run['source_sha256'],**run['input_sha256']}.items():assert sha(path)==h
    fields=json.loads(FIELDS.read_text());fa=json.loads(FIELDS_AUDIT.read_text());geo=json.loads(SECTIONS.read_text());assert fa['passed'] and fa['diagnostic_sha256']==sha(FIELDS)
    record=json.loads(Path('docs/evidence/native-coronary-section-replay-archive.json').read_text());archive=Path(record['archive']);assert sha(archive)==record['sha256']
    with tarfile.open(archive,'r:gz') as tar:
        prefix='native-coronary-section-replay-v1/'
        old=json.load(tar.extractfile(prefix+'native.json'));old_run=json.load(tar.extractfile(prefix+'run.json'));old_audit=json.load(tar.extractfile(prefix+'audit.json'))
    assert old_audit['passed'] and old_audit['native_sha256']==old_run['output_sha256']
    assert old_run['input_sha256'][str(FIELDS)]==sha(FIELDS)
    assert actual['schema']==request['schema']=='hemo-interior-disk-reference-v1'
    assert [request['metres_per_source_unit'],request['velocity_to_m_s'],request['pressure_to_pa']]==[.01,.01,.1]
    assert actual['points']==old['points']==701795 and actual['cells']==old['cells']==3831813
    with np.load(ROOT/'mesh.npz',allow_pickle=False) as f:cells=f['cells']
    results=[]
    for current in actual['sections']:
        original=next(x for x in old['sections'] if x['name']==current['name']);saved=next(x for x in fields['cases'] if x['name']==current['name']);g=next(x for x in geo['cases'] if x['name']==current['name']);req=next(x for x in request['sections'] if x['name']==current['name'])
        expected=sorted(x['cell'] for x in saved['polygons']);observed=current['selected_cells']
        assert observed==expected==sorted(req['cells']) and len(expected)==len(set(expected))
        assert req['radius_source']==g['selection_radius_source'] and req['origin_source']==g['center_source'] and req['normal']==g['normal']
        np.testing.assert_array_equal(np.sort(np.asarray(current['selected_cell_vertices']),axis=1),np.sort(cells[observed],axis=1))
        assert current['polygon_count']==original['polygon_count']==len(expected)
        assert current['boundary_edges']==original['boundary_edges'] and current['internal_edges']==original['internal_edges']
        values=['area_m2','velocity_endpoint_relative_l2','pressure_endpoint_mean_free_relative_l2']
        np.testing.assert_allclose([current[k] for k in values],[original[k] for k in values],rtol=1e-10,atol=1e-12)
        for a,b in zip(current['observations'],original['observations'],strict=True):
            assert a['id']==b['id'];keys=['signed_flow_m3_s','mean_pressure_pa','signed_pressure_power_w']
            np.testing.assert_allclose([a[k] for k in keys],[b[k] for k in keys],rtol=1e-10,atol=1e-12)
        results.append({'name':current['name'],'selected_cells':len(expected),'set_equal':True,'boundary_edges':current['boundary_edges'],
                        'area_m2':current['area_m2'],'selection_wall_seconds':current['selection_wall_seconds'],
                        'velocity_endpoint_relative_l2':current['velocity_endpoint_relative_l2'],'pressure_endpoint_mean_free_relative_l2':current['pressure_endpoint_mean_free_relative_l2']})
    assert len(results)==2 and {x['name'] for x in results}=={'LAD','RCA'}
    out={'schema':'native-section-disk-selection-audit-v1','passed':True,'run_sha256':sha(args.run/'run.json'),'native_sha256':sha(args.run/'native.json'),
         'audit_script_sha256':sha(__file__),'prior_archive_sha256':sha(archive),'cases':results,'source_units_status':'declared_unverified',
         'physical_units_verified':False,'timestamps_verified':False,'original_full_volume_gates_remain_failed':True,
         'closed_subdomain_constructed':False,'clinical_validation':False,'reserved_evaluation_loaded':False,
         'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    (args.run/'audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out))


if __name__=='__main__':main()
