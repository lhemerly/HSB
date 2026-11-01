#!/usr/bin/env python3
"""Audit native LV filling: interface flux, mesh volume and temporal refinement."""
import argparse
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np

from audit_lv_coupling import MANIFEST, half_print_quantum, read_json, surface
from audit_lv_inflation import canonical, native_residuals
from compare_svmultiphysics_lv import LIMITS, p1_jacobian, read_raw_reference, timing
from compare_svmultiphysics_upstream_run import native_build_context, sha
from vtk_inline_reference import InlineVtk


class Endocardium:
    def __init__(self, points, cells, raw_surface):
        ids, xyz, triangles = surface(raw_surface)
        assert np.array_equal(points[ids], xyz)
        self.faces = ids[triangles]
        attached, edges = {}, {}
        for cell in cells:
            for i in range(4):
                attached.setdefault(tuple(sorted(np.delete(cell, i))), []).append(cell[i])
        for f in self.faces:
            for i in range(3):
                edge = tuple(sorted((f[i], f[(i+1) % 3])))
                edges[edge] = edges.get(edge, 0)+1
        assert all(v in (1, 2) for v in edges.values())
        ring_edges = [edge for edge, count in edges.items() if count == 1]
        self.ring = np.array(sorted(set(v for edge in ring_edges for v in edge)))
        assert len(ring_edges) == len(self.ring) == 20
        assert all(sum(v in edge for edge in ring_edges) == 2 for v in self.ring)
        self.origin = points[self.ring].mean(axis=0)
        assert np.linalg.svd(points[self.ring]-self.origin, compute_uv=False)[-1] < 1e-9
        assert all(len(attached[tuple(sorted(f))]) == 1 for f in self.faces)
        opposite = np.array([attached[tuple(sorted(f))][0] for f in self.faces])
        area = np.cross(points[self.faces[:, 1]]-points[self.faces[:, 0]], points[self.faces[:, 2]]-points[self.faces[:, 0]])/2
        self.sign = np.where(np.einsum('ij,ij->i', area, points[opposite]-points[self.faces[:, 0]]) > 0, -1., 1.)
        self.initial_volume = self.volume(points)
        assert self.initial_volume > 0

    def volume(self, points):
        # The fixed planar basal opening is capped through its centroid. Its
        # signed-volume contribution is zero with this origin, closing the LV.
        xyz = points-self.origin
        return -float(np.sum(self.sign*np.einsum('ij,ij->i', xyz[self.faces[:, 0]],
                           np.cross(xyz[self.faces[:, 1]], xyz[self.faces[:, 2]])))/6)

    def flux(self, points, velocity):
        area = np.cross(points[self.faces[:, 1]]-points[self.faces[:, 0]], points[self.faces[:, 2]]-points[self.faces[:, 0]])/2*self.sign[:, None]
        return -float(np.einsum('ij,ij->', area, velocity[self.faces].mean(axis=1)))


def effective_inputs(root, run):
    p = run['experiment']
    dt, pressure, resistance = [p[k] for k in ('time_step_s', 'source_pressure_pa', 'resistance_pa_s_m3')]
    assert dt in (.01, .005, .0025) and 500 <= pressure <= 2000 and 1e7 <= resistance <= 5e7
    assert run['duration_s'] == 1 and run['benchmark_acceptance'] == 'not_applicable_modified_inputs'
    steps = round(1/dt)
    original, effective = [ET.fromstring((root/k/'solver.xml').read_bytes()) for k in ('original-case', 'case')]
    for tag, value in [('Number_of_time_steps', steps), ('Time_step_size', dt), ('Shared_library', './libsvzero_interface.so')]:
        a, b = original.findall('.//'+tag), effective.findall('.//'+tag)
        assert len(a) == len(b) == 1
        assert (b[0].text or '').strip() == value if isinstance(value, str) else float(b[0].text) == value
        a[0].text = b[0].text
    assert canonical(original) == canonical(effective)
    _, cfg = read_json(root/'case/svzerod_3Dcoupling.json')
    _, expected = read_json(root/'original-case/svzerod_3Dcoupling.json')
    expected['boundary_conditions'][0]['bc_values'] = {'P': [0., pressure*10, pressure*10], 't': [0., .1, 2.]}
    expected['external_solver_coupling_blocks'][0]['values']['t'] = [0., 2.]
    expected['vessels'][0]['zero_d_element_values']['R_poiseuille'] = resistance/1e5
    assert cfg == expected
    manifest = json.loads(MANIFEST.read_bytes())
    expected_records = {}
    for name in [*manifest['files'], 'result_003.vtu', 'libsvzero_interface.so']:
        raw = (root/'case'/name).read_bytes()
        if name not in ('solver.xml', 'svzerod_3Dcoupling.json', 'libsvzero_interface.so'):
            assert raw == (root/'original-case'/name).read_bytes()
        expected_records[name] = {'file': name, 'bytes': len(raw), 'sha256': sha(raw)}
    assert {v['file']: v for v in run['effective_inputs']} == expected_records
    library = run['zero_d_library']
    assert library['sha256'] == expected_records['libsvzero_interface.so']['sha256']
    assert library['bytes'] == expected_records['libsvzero_interface.so']['bytes']
    raw, build = read_json(root/'zero-d-build-record.json')
    assert sha(raw) == library['build_record_sha256'] and build['library_sha256'] == library['sha256']
    assert build['schema'] == 'heart-svzerod-native-interface-build-v1' and build['status'] == 'passed'
    assert build['archive_sha256'] == '0fc612fa7bbf299876dd79fa900490e03ddf40aa973b12d4e5acae88941a5330'
    return p, steps


def audit(root):
    _, run = read_json(root/'execution.json')
    p, steps = effective_inputs(root, run)
    dt = p['time_step_s']
    context = native_build_context(root/'execution.json', (root/f'case/1-procs/result_{steps:03}.vtu').read_bytes(),
        case_manifest_filename=MANIFEST.name, run_schema='heart-svmultiphysics-lv-filling-v1', input_directory='original-case', reference_name='result_003')
    log = (root/'solver.log').read_bytes()
    assert b'WARNING:' not in log
    residual = native_residuals(log, steps, 1, maximum_iterations=20)
    for key in ('steps_checked', 'maximum_nonlinear_iterations', 'maximum_final_printed_relative_residual'):
        assert residual[key] == run['native_residual_gate'][key]
    raw_circuit = (root/'case/1-procs/svZeroD_data').read_bytes()
    raw_rows = raw_circuit.decode().splitlines()
    assert raw_rows[0].split() == ['4', 'flow:P_SOURCE:branch0_seg0', 'pressure:P_SOURCE:branch0_seg0', 'flow:branch0_seg0:LV_IN', 'pressure:branch0_seg0:LV_IN']
    assert len(raw_rows) == steps+1
    state = np.array([[float(v) for v in line.split()] for line in raw_rows[1:]])
    assert state.shape == (steps, 5) and np.isfinite(state).all()
    assert np.max(np.abs(state[:, 0]-np.arange(steps)*dt)) < 1e-12
    assert np.array_equal(state[:, 1], state[:, 3])
    assert np.all(state[:, 3] > 0)
    circuit_raw, circuit = read_json(root/'circuit.json')
    assert sha(circuit_raw) == run['circuit']['circuit_json_sha256']
    assert circuit == {k: v for k, v in run['circuit'].items() if k != 'circuit_json_sha256'}
    assert circuit['native_data_sha256'] == sha(raw_circuit) and len(circuit['samples']) == steps
    assert circuit['resistance_pa_s_m3'] == p['resistance_pa_s_m3'] and circuit['time_step_s'] == dt
    source, _ = read_raw_reference((root/'original-case/result_003.vtu').read_bytes())
    x, cells = source['Points', 'Points'], source['Cells', 'connectivity'].reshape(-1, 4)
    endo = Endocardium(x.astype(float), cells, (root/'case/mesh/mesh-surfaces/endo.vtp').read_bytes())
    data_raw, data = read_json(root/'deformation.json')
    html = (root/'index.html').read_bytes()
    assert sha(data_raw) == run['presentation']['deformation_json_sha256'] and sha(html) == run['presentation']['html_sha256']
    embedded = re.findall(rb'<script type="application/json" id="data">(.*?)</script>', html, re.S)
    assert len(embedded) == 1 and json.loads(embedded[0]) == data
    assert data['experiment'] == p and data['circuit'] == run['circuit']
    assert data['scenario'] == 'finite_pressure_filling' and len(data['frames']) == len(run['presentation']['frames']) == 20
    assert np.array_equal(data['positions_m'], x)
    saved = {int(f['step']): (f, a) for f, a in zip(data['frames'], run['presentation']['frames'])}
    assert sorted(saved) == [i*steps//20 for i in range(1, 21)]
    tables = re.findall(rb'<tbody>(.*?)</tbody>', html, re.S)
    assert len(tables) == 1
    table_rows = re.findall(rb'<tr>(.*?)</tr>', tables[0], re.S)
    assert len(table_rows) == 20
    flow, volume = [0.], [endo.initial_volume]
    frames, interface = [], []
    traces = {name: [] for name in ('Displacement', 'Velocity', 'Cauchy_stress', 'LV_pressure', 'LV_flow')}
    for step in range(1, steps+1):
        time = step*dt
        relative = f'case/1-procs/result_{step:03}.vtu'
        raw = (root/relative).read_bytes()
        reader = InlineVtk(raw, maximum_input_bytes=1_000_000, maximum_decoded_bytes=16_000_000)
        assert timing(reader, time)['passed']
        assert np.array_equal(reader.array('Points'), x) and np.array_equal(reader.array('Cells', 'connectivity').reshape(-1, 4), cells)
        fields = {name: reader.array('PointData', name) for name in LIMITS}
        u, velocity = fields['Displacement'], fields['Velocity']*.01
        assert np.max(np.abs(u[endo.ring])) < 1e-14 and np.max(np.abs(velocity[endo.ring])) < 1e-14
        jacobian = p1_jacobian(x, cells, u)
        assert jacobian['positive']
        flux = endo.flux(x+u, velocity)
        mesh_volume = endo.volume(x+u)
        source_q, source_p, lv_q, lv_p = state[step-1, 1:]
        assert math.isclose(source_p*.1, p['source_pressure_pa']*min(time/.1, 1), rel_tol=1e-6, abs_tol=1e-7)
        flow_error = abs(flux-lv_q*1e-6)
        flow_limit = half_print_quantum(lv_q)*1e-6+1e-15
        assert flow_error <= flow_limit
        pressure_error = abs((source_p-lv_p)*.1-p['resistance_pa_s_m3']*lv_q*1e-6)
        pressure_limit = half_print_quantum(lv_p)*.1+p['resistance_pa_s_m3']*half_print_quantum(lv_q)*1e-6+half_print_quantum(source_p)*.1+1e-8
        assert pressure_error <= pressure_limit
        sample = {'step': step, 'state_time_s': time, 'native_reported_time_s': state[step-1, 0],
                  'source_flow_m3_s': source_q*1e-6, 'source_pressure_pa': source_p*.1, 'lv_flow_m3_s': lv_q*1e-6, 'lv_pressure_pa': lv_p*.1}
        assert circuit['samples'][step-1] == sample
        flow.append(flux)
        volume.append(mesh_volume)
        interface.append({'step': step, 'wall_flux_m3_s': flux, 'mesh_volume_m3': mesh_volume,
                          'flux_error_m3_s': flow_error, 'flux_rounding_limit_m3_s': flow_limit,
                          'resistor_residual_pa': pressure_error, 'resistor_rounding_limit_pa': pressure_limit})
        if step in saved:
            f, a = saved[step]
            assert a == {'file': relative, 'bytes': len(raw), 'sha256': sha(raw)}
            assert f['scheduled_time_s'] == time and f['pressure_pa'] == sample['lv_pressure_pa'] and f['flow_m3_s'] == sample['lv_flow_m3_s']
            assert np.array_equal(f['displacement_m'], u)
            assert math.isclose(f['maximum_displacement_m'], float(np.linalg.norm(u, axis=1).max()), rel_tol=1e-12, abs_tol=1e-15)
            assert abs(jacobian['minimum']-f['p1_jacobian_min']) < 1e-12 and abs(jacobian['maximum']-f['p1_jacobian_max']) < 1e-12
            fields['Velocity'] = velocity
            fields['Cauchy_stress'] = fields['Cauchy_stress']*.1
            for name in ('Displacement', 'Velocity', 'Cauchy_stress'):
                traces[name].append(fields[name])
            traces['LV_pressure'].append(sample['lv_pressure_pa'])
            traces['LV_flow'].append(sample['lv_flow_m3_s'])
            frames.append({'step': step, 'time_s': time, 'sha256': sha(raw), 'maximum_displacement_m': f['maximum_displacement_m'], 'p1_jacobian': jacobian})
    for row, step in zip(table_rows, sorted(saved)):
        values = [float(s) for s in re.findall(rb'<td>(.*?)</td>', row)]
        assert values == [circuit['samples'][step-1][k] for k in ('state_time_s', 'native_reported_time_s', 'lv_pressure_pa', 'lv_flow_m3_s')]
    increase = np.array(volume)-volume[0]
    integrated = np.r_[0, np.cumsum((np.array(flow[:-1])+flow[1:])*.5*dt)]
    integrated_circuit = np.r_[0, np.cumsum((np.r_[0, state[:-1, 3]]+state[:, 3])*1e-6*.5*dt)]
    assert increase[-1] > 0
    error = max(float(np.max(np.abs(integrated-increase))), float(np.max(np.abs(integrated_circuit-increase))))
    normalized = float(error/increase[-1])
    balance_passed = normalized <= .001
    return {'schema': 'heart-lv-filling-audit-v1', 'passed': balance_passed, 'experiment': p, 'native_source_build': context,
            'native_residuals': residual, 'frames': frames, 'interface_all_steps': interface,
            'volume_balance': {'passed': balance_passed, 'initial_cavity_volume_m3': volume[0], 'final_cavity_volume_m3': volume[-1],
                'mesh_volume_increase_m3': increase[-1], 'integrated_wall_flux_m3': integrated[-1], 'integrated_circuit_inflow_m3': integrated_circuit[-1],
                'maximum_absolute_difference_m3': error, 'normalized_maximum_difference': normalized, 'limit': .001,
                'method': 'signed deformed endocardial triangles closed with a fixed planar basal cap; trapezoidal integration of all end-step flows including zero initial flow'},
            'report_sha256': sha(html), 'circuit_json_sha256': sha(circuit_raw),
            'scope': 'one synthetic passive filling run: retained identities, no linear warnings, native residuals, all-step interface flux and circuit algebra, mesh-volume balance; temporal/spatial accuracy and medical use require separate evidence',
            'browser_appearance': 'unverified'}, {k: np.array(v) for k, v in traces.items()}


def study(roots):
    rows = [audit(root) for root in roots]
    assert [v[0]['experiment']['time_step_s'] for v in rows] == [.01, .005, .0025]
    assert all(v[0]['experiment']['source_pressure_pa'] == 1000 and v[0]['experiment']['resistance_pa_s_m3'] == 2e7 for v in rows)
    assert len({v[0]['native_source_build']['solver_sha256'] for v in rows}) == 1
    metrics = {}
    for name, limit in [('Displacement', .02), ('Velocity', .05), ('Cauchy_stress', .05), ('LV_pressure', .02), ('LV_flow', .02)]:
        a, b, c = [v[1][name] for v in rows]
        denominator = float(np.linalg.norm(c))
        assert denominator > 0
        coarse, fine = [float(np.linalg.norm(v))/denominator for v in (a-b, b-c)]
        ratio = fine/coarse if coarse else (0 if fine == 0 else math.inf)
        metrics[name] = {'coarse_medium_normalized_l2': coarse, 'medium_fine_normalized_l2': fine, 'reduction_ratio': ratio,
                         'fine_difference_limit': limit, 'reduction_limit': .70, 'passed': ratio <= .70 and fine <= limit}
    return {'schema': 'heart-lv-filling-temporal-v1', 'passed': all(v[0]['passed'] for v in rows) and all(m['passed'] for m in metrics.values()),
            'metrics': metrics, 'cases': [v[0] for v in rows], 'scope': 'fixed idealized passive filling case at twenty shared times; observed three-grid differences, not independent truth, spatial convergence, full cardiac cycles or medical validation'}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run', type=Path, action='append', required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    assert len(args.run) in (1, 3)
    result = audit(args.run[0])[0] if len(args.run) == 1 else study(args.run)
    encoded = json.dumps(result, indent=2, sort_keys=True, allow_nan=False)+'\n'
    with args.output.open('x') as f:
        f.write(encoded)
    print(json.dumps({'passed': result['passed'], 'metrics': result.get('metrics'), 'volume_balance': result.get('volume_balance')}))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
