#!/usr/bin/env python3
"""P1 section geometry and field integrals for a frozen development case."""
import argparse
import collections
import json
import resource
import time
from pathlib import Path

import numpy as np

from coronary_cut_section import ROOT, _basis, _origin_inside, sha

SECTION = Path('docs/evidence/coronary-cut-section-result.json')
SECTION_AUDIT = Path('docs/evidence/coronary-cut-section-audit.json')
PLAN = Path('docs/coronary-cut-fields-plan.md')


def polygon(points, ids, signed, center, normal):
    edges = []
    for i in range(4):
        for j in range(i+1, 4):
            a, b = int(ids[i]), int(ids[j])
            if signed[a]*signed[b] < 0:
                edges.append(tuple(sorted((a, b))))
    if len(edges) not in (3, 4):
        raise ValueError('invalid tetrahedral plane intersection')
    edges = np.array(edges, dtype=np.int64)
    t = signed[edges[:, 0]]/(signed[edges[:, 0]]-signed[edges[:, 1]])
    xyz = points[edges[:, 0]]+t[:, None]*(points[edges[:, 1]]-points[edges[:, 0]])
    u, v = _basis(normal); q = np.column_stack(((xyz-center)@u, (xyz-center)@v))
    relative = q-q.mean(axis=0); order = np.argsort(np.arctan2(relative[:, 1], relative[:, 0]))
    return edges[order], t[order], xyz[order], q[order]


def disk_status(q, radius):
    if q.ndim != 2 or q.shape[1] != 2 or len(q) < 3 or not np.isfinite(q).all() or radius <= 0:
        raise ValueError('invalid disk polygon')
    nxt = np.roll(q, -1, axis=0); d = nxt-q; length2 = np.sum(d*d, axis=1)
    if np.any(length2 <= 1e-24):
        raise ValueError('degenerate polygon')
    t = np.clip(-np.sum(q*d, axis=1)/length2, 0., 1.)
    nearest = float(np.min(np.linalg.norm(q+t[:, None]*d, axis=1)))
    intersects = nearest <= radius or _origin_inside(q)
    inside = bool(np.max(np.linalg.norm(q, axis=1)) <= radius)
    return bool(intersects), inside


def quadratic_integral(area, values):
    a = np.asarray(values, dtype=float)
    if not np.isfinite(area) or area <= 0 or a.shape[0] != 3 or not np.isfinite(a).all():
        raise ValueError('invalid triangle field')
    return float(area/12*(np.sum(a*a)+np.sum(np.sum(a, axis=0)**2)))


def section(points, cells, center, normal, radius, fields, expected_loop):
    signed = (points-center)@normal
    if np.any(np.abs(signed) <= 1e-10):
        raise ValueError('mesh vertex touches section plane')
    cross = signed[cells]; candidates = np.flatnonzero((cross.min(axis=1)<0) & (cross.max(axis=1)>0))
    edge_counts = collections.Counter(); selected = []; area = 0.; p_sum = np.zeros(3); p_sq = np.zeros(3); flux = np.zeros(3)
    pressure_reference = fields['pressure'][:, 0]; p_shift_sum = np.zeros(3)
    vel_sq = np.zeros(3); vel_diff_sq = 0.; pressure_diff_sq = 0.
    for cell in candidates:
        edges, t, xyz, q = polygon(points, cells[cell], signed, center, normal)
        intersects, inside = disk_status(q, radius)
        if not intersects:
            continue
        if not inside:
            raise ValueError('section polygon straddles selection disk')
        keys = [tuple(map(int, e)) for e in edges]
        for a, b in zip(keys, keys[1:]+keys[:1], strict=True):
            edge_counts[tuple(sorted((a,b)))] += 1
        selected.append({'cell': int(cell), 'edges': [list(e) for e in keys]})
        vv = (1-t)[None,:,None]*fields['velocity'][:,edges[:,0],:]+t[None,:,None]*fields['velocity'][:,edges[:,1],:]
        pp = (1-t)[None,:]*fields['pressure'][:,edges[:,0]]+t[None,:]*fields['pressure'][:,edges[:,1]]
        for k in range(1, len(edges)-1):
            ids = [0,k,k+1]; xyz3 = xyz[ids]
            a = float(np.linalg.norm(np.cross(xyz3[1]-xyz3[0], xyz3[2]-xyz3[0]))/2)
            if a <= 0 or not np.isfinite(a):
                raise ValueError('degenerate section triangle')
            area += a
            for step in range(3):
                v3 = vv[step,ids]; p3 = pp[step,ids]
                flux[step] += a*float(np.mean(v3@normal)); p_sum[step] += a*float(np.mean(p3))
                shifted = p3-pressure_reference[step]
                vel_sq[step] += quadratic_integral(a,v3); p_sq[step] += quadratic_integral(a,shifted); p_shift_sum[step] += a*float(np.mean(shifted))
            vel_diff_sq += quadratic_integral(a,vv[2,ids]-vv[0,ids])
            pressure_diff_sq += quadratic_integral(a,(pp[2,ids]-pressure_reference[2])-(pp[0,ids]-pressure_reference[0]))
    if not selected or not edge_counts or max(edge_counts.values()) > 2:
        raise ValueError('empty or nonmanifold section')
    boundary = {k for k,v in edge_counts.items() if v == 1}
    loop = [tuple(x) for x in expected_loop['edge_keys']]
    expected = {tuple(sorted((a,b))) for a,b in zip(loop,loop[1:]+loop[:1],strict=True)}
    if boundary != expected or len(expected) != len(loop):
        raise ValueError('section boundary differs from prior loop')
    np.testing.assert_allclose(area, expected_loop['area_source_squared'], rtol=1e-9, atol=1e-12)
    pressure_base = p_sq[0]-p_shift_sum[0]**2/area
    pressure_diff = pressure_diff_sq-(p_shift_sum[2]-p_shift_sum[0])**2/area
    if min(vel_sq[0],pressure_base) <= 0 or pressure_diff < -1e-8*pressure_base:
        raise ValueError('invalid endpoint norm')
    return {'polygons': selected, 'candidate_tetrahedra': len(candidates), 'section_area_source_squared': area,
            'internal_edges': sum(v==2 for v in edge_counts.values()), 'boundary_edges': len(boundary),
            'flow_source': flux.tolist(), 'mean_pressure_source': (p_sum/area).tolist(),
            'velocity_initial_squared_norm': float(vel_sq[0]), 'velocity_difference_squared_norm': float(vel_diff_sq),
            'pressure_initial_mean_free_squared_norm': float(pressure_base),
            'pressure_difference_mean_free_squared_norm': float(max(pressure_diff,0)),
            'velocity_endpoint_relative_l2': float(np.sqrt(vel_diff_sq/vel_sq[0])),
            'pressure_endpoint_mean_free_relative_l2': float(np.sqrt(max(pressure_diff,0)/pressure_base))}


def main():
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path, required=True); args=parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False); start=time.monotonic()
    geometry=json.loads(SECTION.read_text()); audit=json.loads(SECTION_AUDIT.read_text())
    assert audit['passed'] and audit['diagnostic_sha256']==sha(SECTION) and geometry['all_candidate_cuts_accepted']
    for p,h in geometry['input_sha256'].items(): assert sha(p)==h
    prep=json.loads((ROOT/'preparation.json').read_text()); ports=prep['ports']
    with np.load(ROOT/'mesh.npz',allow_pickle=False) as d: points,cells=d['positions'],d['cells']
    with np.load(ROOT/'witness-fields.npz',allow_pickle=False) as d:
        fields={'velocity': np.stack([d[f'velocity_{t}'] for t in (10020,10520,11020)]),
                'pressure': np.stack([d[f'pressure_{t}'] for t in (10020,10520,11020)])}
    with np.load(ROOT/'boundary_diagnostics.npz',allow_pickle=False) as d: outward=d['outward_flow_source']
    results=[]
    for cut in geometry['cases']:
        names = ('LAD','LCX') if cut['name']=='LAD' else ('RCA',)
        port_indices=[i for i,p in enumerate(ports) if not p['is_inlet'] and p['name'].startswith(names)]
        assert len(port_indices)==(17 if cut['name']=='LAD' else 7)
        answer=section(points,cells,np.array(cut['center_source']),np.array(cut['normal']),cut['selection_radius_source'],fields,cut['loops'][cut['selected_loop']])
        out=outward[np.ix_([0,100,200],port_indices)]; total=out.sum(axis=1); denom=np.maximum(np.abs(answer['flow_source']),np.abs(out).sum(axis=1))
        if np.any(denom<=0):raise ValueError('zero flow comparison scale')
        relative=np.abs(np.array(answer['flow_source'])-total)/denom
        answer.update({'name':cut['name'],'outlet_labels':[ports[i]['label'] for i in port_indices],
                       'outlet_sum_source':total.tolist(),'outlet_absolute_sum_source':np.abs(out).sum(axis=1).tolist(),
                       'flow_mismatch_relative':relative.tolist(),
                       'gates':{'velocity_endpoint':answer['velocity_endpoint_relative_l2']<=.01,
                                'pressure_endpoint':answer['pressure_endpoint_mean_free_relative_l2']<=.01,
                                'all_three_fluxes':bool(np.all(relative<=.01))}})
        results.append(answer)
    report={'schema':'coronary-cut-fields-v1','case':prep['case'],'source_steps':[10020,10520,11020],
            'section_sha256':sha(SECTION),'section_audit_sha256':sha(SECTION_AUDIT),'plan_sha256':sha(PLAN),'script_sha256':sha(__file__),
            'input_sha256':{str(p):sha(p) for p in (ROOT/'preparation.json',ROOT/'mesh.npz',ROOT/'witness-fields.npz',ROOT/'boundary_diagnostics.npz')},
            'cases':results,'all_section_gates_passed':all(all(x['gates'].values()) for x in results),
            'original_full_volume_gates_remain_failed':True,'physical_units_verified':False,'timestamps_verified':False,
            'closed_subdomain_constructed':False,'clinical_validation':False,'reserved_evaluation_loaded':False,
            'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    (args.output/'result.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'cases':[{'name':x['name'],'velocity':x['velocity_endpoint_relative_l2'],
                                'pressure':x['pressure_endpoint_mean_free_relative_l2'],'flow':x['flow_mismatch_relative'],'gates':x['gates']} for x in results]}))


if __name__=='__main__':main()
