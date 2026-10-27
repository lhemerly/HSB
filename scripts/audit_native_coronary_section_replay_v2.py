#!/usr/bin/env python3
"""Compare native sections with frozen P1 fields and independent power quadrature."""
import argparse
import json
import resource
import time
from pathlib import Path

import numpy as np

from coronary_cut_section import ROOT, sha
from run_native_coronary_section_replay import FIELDS, FIELDS_AUDIT, SECTIONS, NATIVE_CHECKS, PLAN


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--run',type=Path,required=True);args=parser.parse_args()
    start=time.monotonic();run=json.loads((args.run/'run.json').read_text());req=json.loads((args.run/'request.json').read_text());actual=json.loads((args.run/'native.json').read_text())
    assert run['exit_code']==0 and not run['timeout'] and not run['rss_exceeded']
    assert sha(args.run/'request.json')==run['request_sha256'] and sha(args.run/'native.json')==run['output_sha256']
    for path,h in run['source_sha256'].items():assert sha(path)==h
    for path,h in run['input_sha256'].items():assert sha(path)==h
    assert sha(args.run/'native.stdout')==run['stdout_sha256'] and sha(args.run/'native.stderr')==run['stderr_sha256']
    assert sha(run['command'][0])==run['binary_sha256']
    prior=json.loads(FIELDS.read_text()); prior_audit=json.loads(FIELDS_AUDIT.read_text());geo=json.loads(SECTIONS.read_text())
    native_audit=json.loads(Path('docs/evidence/coronary-healthy-reference-audit.json').read_text())
    assert prior_audit['passed'] and prior_audit['diagnostic_sha256']==sha(FIELDS)
    assert native_audit['passed'] and native_audit['native_full_volume_field_arrays']==6 and native_audit['native_snapshot_indices']==[0,100,200]
    assert native_audit['preparation_sha256']==sha(ROOT/'preparation.json')
    assert [req['metres_per_source_unit'],req['velocity_to_m_s'],req['pressure_to_pa']]==[.01,.01,.1]
    assert all(actual[k]==req[k] for k in ('schema','source_units_status','metres_per_source_unit','velocity_to_m_s','pressure_to_pa'))
    with np.load(ROOT/'mesh.npz',allow_pickle=False) as f:points,cells=f['positions'],f['cells']
    with np.load(ROOT/'witness-fields.npz',allow_pickle=False) as f:
        velocity=np.stack([f[f'velocity_{t}'] for t in (10020,10520,11020)])
        pressure=np.stack([f[f'pressure_{t}'] for t in (10020,10520,11020)])
    assert actual['points']==len(points) and actual['cells']==len(cells)
    checks=[];max_error=0.
    for got in actual['sections']:
        expected=next(x for x in prior['cases'] if x['name']==got['name']);section=next(x for x in geo['cases'] if x['name']==got['name']);request=next(x for x in req['sections'] if x['name']==got['name'])
        ids=[x['cell'] for x in expected['polygons']];assert ids==request['cells'] and len(ids)==len(set(ids))
        np.testing.assert_array_equal(np.sort(np.asarray(got['selected_cell_vertices']),axis=1),np.sort(cells[ids],axis=1))
        assert got['polygon_count']==len(ids) and got['boundary_edges']==expected['boundary_edges'] and got['internal_edges']==expected['internal_edges']
        np.testing.assert_allclose(got['area_m2'],expected['section_area_source_squared']*.01**2,rtol=1e-8,atol=1e-14)
        np.testing.assert_allclose(got['velocity_endpoint_relative_l2'],expected['velocity_endpoint_relative_l2'],rtol=0,atol=1e-8)
        np.testing.assert_allclose(got['pressure_endpoint_mean_free_relative_l2'],expected['pressure_endpoint_mean_free_relative_l2'],rtol=0,atol=1e-8)
        center=np.asarray(section['center_source']);normal=np.asarray(section['normal']);signed=(points-center)@normal
        power=np.zeros(3);bary=np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])
        for poly in expected['polygons']:
            cell=poly['cell']; ids_cell=cells[cell];keys=[tuple(v) for v in poly['edges']];crossed=set()
            for i in range(4):
                for j in range(i+1,4):
                    a,b=int(ids_cell[i]),int(ids_cell[j])
                    if signed[a]*signed[b]<0:crossed.add(tuple(sorted((a,b))))
            assert len(keys) in (3,4) and set(keys)==crossed
            xyz=[];v=[];p=[]
            for a,b in keys:
                t=signed[a]/(signed[a]-signed[b]);xyz.append((1-t)*points[a]+t*points[b]);v.append((1-t)*velocity[:,a]+t*velocity[:,b]);p.append((1-t)*pressure[:,a]+t*pressure[:,b])
            xyz=np.asarray(xyz);v=np.stack(v,axis=1);p=np.stack(p,axis=1);xc=xyz.mean(axis=0);vc=v.mean(axis=1);pc=p.mean(axis=1)
            for i in range(len(keys)):
                j=(i+1)%len(keys);area=float(np.linalg.norm(np.cross(xyz[i]-xc,xyz[j]-xc))/2)
                v3=np.stack([vc,v[:,i],v[:,j]],axis=1);p3=np.stack([pc,p[:,i],p[:,j]],axis=1)
                vq=np.einsum('qj,tjk->tqk',bary,v3);pq=np.einsum('qj,tj->tq',bary,p3)
                power+=area/3*np.sum(pq*np.einsum('tqk,k->tq',vq,normal),axis=1)
        observations=got['observations']; assert [x['id'] for x in observations]==['10020','10520','11020']
        flow=np.array([x['signed_flow_m3_s'] for x in observations]);pm=np.array([x['mean_pressure_pa'] for x in observations]);pw=np.array([x['signed_pressure_power_w'] for x in observations]); expected_power=power*(.1*.01*.01**2)
        np.testing.assert_allclose(flow,np.array(expected['flow_source'])*1e-6,rtol=1e-8,atol=1e-14)
        np.testing.assert_allclose(pm,np.array(expected['mean_pressure_source'])*.1,rtol=1e-8,atol=1e-7)
        np.testing.assert_allclose(pw,expected_power,rtol=1e-8,atol=1e-12)
        error=max(abs(got['velocity_endpoint_relative_l2']-expected['velocity_endpoint_relative_l2']),abs(got['pressure_endpoint_mean_free_relative_l2']-expected['pressure_endpoint_mean_free_relative_l2']))
        max_error=max(max_error,error)
        checks.append({'name':got['name'],'polygon_count':len(ids),'area_m2':got['area_m2'],'flow_m3_s':flow.tolist(),'mean_pressure_pa':pm.tolist(),
                       'native_power_w':pw.tolist(),'independent_power_w':expected_power.tolist(),
                       'velocity_endpoint_relative_l2':got['velocity_endpoint_relative_l2'],'pressure_endpoint_mean_free_relative_l2':got['pressure_endpoint_mean_free_relative_l2'],
                       'max_power_difference_w':float(np.max(np.abs(pw-expected_power)))})
    assert len(checks)==2 and {c['name'] for c in checks}=={'LAD','RCA'}
    result={'schema':'native-coronary-section-replay-audit-v1','passed':True,'run_sha256':sha(args.run/'run.json'),'native_sha256':sha(args.run/'native.json'),
            'audit_script_sha256':sha(__file__),'healthy_native_audit_sha256':sha('docs/evidence/coronary-healthy-reference-audit.json'),
            'cases':checks,'max_endpoint_metric_difference':float(max_error),'physical_units_verified':False,'timestamps_verified':False,
            'original_full_volume_gates_remain_failed':True,'closed_subdomain_constructed':False,'clinical_validation':False,
            'reserved_evaluation_loaded':False,'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    (args.run/'audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result))


if __name__=='__main__':main()
