#!/usr/bin/env python3
"""Independent original/effective input, native residual, frame and temporal checks."""
import argparse
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np

from compare_svmultiphysics_lv import compare, load, native_build_context, p1_jacobian, read_raw_reference, sha, timing
from vtk_inline_reference import InlineVtk


def native_residuals(raw, steps, interval, maximum_iterations=10):
    number = r'([+\-0-9.eE]+)'
    pattern = re.compile(r'^\s*ST\s+(\d+)-(\d+)(s?)\s+'+number+r'\s+[\[!]\s*-?\d+\s+'+number+r'\s+'+number+r'\s+'+number+r'[\]!]\s+([\[!])\s+\d+\s+-?\d+\s+[-0-9]+[\]!]\s*$')
    rows = {}
    for line in raw.decode().splitlines():
        assert 'WARNING: The linear system solution has not converged' not in line
        if not re.match(r'^\s*ST\s', line):
            continue
        m = pattern.fullmatch(line)
        assert m, 'unrecognized native equation row'
        step, iteration = int(m[1]), int(m[2])
        ratios = [float(m[5]), float(m[6])]
        assert all(math.isfinite(r) and r >= 0 for r in ratios) and m[8] == '['
        assert 1 <= step <= steps and 1 <= iteration <= maximum_iterations
        entries = rows.setdefault(step, [])
        assert iteration == len(entries)+1 and not any(x[2] for x in entries)
        entries.append((iteration, min(ratios), bool(m[3])))
    assert sorted(rows) == list(range(1, steps+1))
    final = [rows[i][-1] for i in range(1, steps+1)]
    assert all(it >= 3 and residual < 1e-9 and saved == (i % interval == 0)
               for i, (it, residual, saved) in enumerate(final, 1))
    return {'steps_checked': steps, 'maximum_nonlinear_iterations': max(x[0] for x in final),
            'maximum_final_printed_relative_residual': max(x[1] for x in final),
            'scope': 'independent parsing of printed native residuals; not independent force or constitutive validation'}


def canonical(node):
    return node.tag, sorted(node.attrib.items()), (node.text or '').strip(), [canonical(x) for x in node]


def effective_case(root, run):
    p = run['experiment']
    dt, pressure, modulus = [p[k] for k in ('time_step_s', 'end_pressure_pa', 'young_modulus_pa')]
    assert dt in (.01, .005, .0025, .00125) and 250 <= pressure <= 2000 and 5000 <= modulus <= 20000
    steps = round(1/dt)
    original_raw = (root/'original-case/solver.xml').read_bytes()
    actual_raw = (root/'case/solver.xml').read_bytes()
    assert b'<!DOCTYPE' not in actual_raw.upper() and b'<!ENTITY' not in actual_raw.upper()
    original, actual = ET.fromstring(original_raw), ET.fromstring(actual_raw)
    changes = {'Number_of_time_steps': steps, 'Time_step_size': dt,
               'Increment_in_saving_VTK_files': steps//20, 'Elasticity_modulus': modulus*10}
    for name, value in changes.items():
        a, b = original.findall('.//'+name), actual.findall('.//'+name)
        assert len(a) == len(b) == 1 and float(b[0].text) == value
        a[0].text = b[0].text
    assert canonical(original) == canonical(actual), 'unexpected effective LV XML change'
    values = (root/'case/endo_pressure.dat').read_text().split()
    assert len(values) == 6 and [float(x) for x in values] == [2, 1, 0, 0, 1, pressure*10]
    expected_names = set()
    for item in run['effective_inputs']:
        name = item['file']
        assert '..' not in Path(name).parts and not Path(name).is_absolute() and name not in expected_names
        expected_names.add(name)
        raw = (root/'case'/name).read_bytes()
        assert len(raw) == item['bytes'] and sha(raw) == item['sha256']
        if name not in ('solver.xml', 'endo_pressure.dat'):
            assert raw == (root/'original-case'/name).read_bytes()
    manifest = json.loads((Path(__file__).resolve().parents[1]/'docs/evidence/svmultiphysics-lv-reference.json').read_bytes())
    assert expected_names == set(manifest['files']) | {'result_005.vtu'}
    return dt, pressure, modulus, steps


def audit(root):
    _, run = load(root/'execution.json')
    assert run['schema'] == 'heart-svmultiphysics-lv-inflation-v1' and run['status'] == 'completed_unvalidated'
    assert run['duration_s'] == 1 and run['benchmark_acceptance'] == 'not_applicable_modified_inputs'
    dt, pressure, modulus, steps = effective_case(root, run)
    interval = steps//20
    final_raw = (root/f'case/1-procs/result_{steps:03}.vtu').read_bytes()
    context = native_build_context(root/'execution.json', final_raw,
                case_manifest_filename='svmultiphysics-lv-reference.json',
                run_schema='heart-svmultiphysics-lv-inflation-v1', input_directory='original-case')
    residuals = native_residuals((root/'solver.log').read_bytes(), steps, interval)
    for key in ('steps_checked', 'maximum_nonlinear_iterations', 'maximum_final_printed_relative_residual'):
        assert residuals[key] == run['native_residual_gate'][key]
    assert run['result']['file'] == f'case/1-procs/result_{steps:03}.vtu'
    data_raw, data = load(root/'deformation.json', maximum=5_000_000)
    html = (root/'index.html').read_bytes()
    assert len(html) < 2_000_000 and sha(html) == run['presentation']['html_sha256']
    assert sha(data_raw) == run['presentation']['deformation_json_sha256']
    embedded = re.findall(rb'<script type="application/json" id="data">(.*?)</script>', html, flags=re.S)
    assert len(embedded) == 1 and json.loads(embedded[0]) == data
    assert data['scenario'] == 'one_second_inflation' and data['time_step_s'] == dt
    assert data['solver_sha256'] == run['solver_sha256'] and data['material']['young_modulus_pa'] == modulus
    assert len(data['frames']) == len(run['presentation']['frames']) == 20
    source, reader = read_raw_reference((root/'original-case/mesh/mesh-complete.mesh.vtu').read_bytes())
    points, cells = source[('Points', 'Points')], source[('Cells', 'connectivity')].reshape(-1, 4)
    assert reader.points == 618 and reader.cells == 1977
    coords = points[cells].astype(float)
    positive = np.linalg.det(coords[:, 1:]-coords[:, :1]) > 0
    expected_cells = cells.copy()
    expected_cells[positive, 0], expected_cells[positive, 1] = cells[positive, 1], cells[positive, 0]
    traces = {'Displacement': [], 'Velocity': [], 'Cauchy_stress': []}
    frames = []
    for i, (shown, artifact) in enumerate(zip(data['frames'], run['presentation']['frames']), 1):
        step, time = i*interval, i*.05
        relative = f'case/1-procs/result_{step:03}.vtu'
        raw = (root/relative).read_bytes()
        assert artifact['file'] == relative and artifact['bytes'] == len(raw) and artifact['sha256'] == sha(raw)
        actual = InlineVtk(raw)
        assert timing(actual, time)['passed']
        assert np.array_equal(actual.array('Points'), points)
        assert np.array_equal(actual.array('Cells', 'connectivity').reshape(-1, 4), expected_cells)
        assert np.array_equal(actual.array('Cells', 'offsets'), np.arange(1, 1978)*4)
        assert np.all(actual.array('Cells', 'types') == 10)
        for name, scale in [('Displacement', 1), ('Velocity', .01), ('Cauchy_stress', .1)]:
            values = actual.array('PointData', name)
            assert values.shape == (618, 6 if name == 'Cauchy_stress' else 3)
            traces[name].append(values*scale)
        u = traces['Displacement'][-1]
        geometry = p1_jacobian(points, expected_cells, u)
        assert geometry['positive'] and np.array_equal(np.array(data['positions_m']), points)
        assert shown['step'] == step and math.isclose(shown['scheduled_time_s'], time, rel_tol=1e-14)
        assert math.isclose(shown['scheduled_pressure_pa'], pressure*time, rel_tol=1e-14)
        assert np.array_equal(np.array(shown['displacement_m']), u)
        maximum = float(np.max(np.linalg.norm(u, axis=1)))
        assert math.isclose(maximum, shown['maximum_displacement_m'], rel_tol=1e-12, abs_tol=1e-15)
        assert abs(geometry['minimum']-shown['p1_jacobian_min']) < 1e-12
        assert abs(geometry['maximum']-shown['p1_jacobian_max']) < 1e-12
        frames.append({'step': step, 'time_s': time, 'pressure_pa': pressure*time,
                       'sha256': sha(raw), 'maximum_displacement_m': maximum, 'p1_jacobian': geometry})
    startup = None
    if dt == .01 and pressure == 1000 and modulus == 10000:
        startup = compare((root/'original-case/result_005.vtu').read_bytes(), (root/'case/1-procs/result_005.vtu').read_bytes())
        assert startup['reproduction_passed']
    result = {'schema': 'heart-lv-inflation-audit-v1', 'passed': True, 'temporal_acceptance': 'not_evaluated_in_single_run', 'experiment': run['experiment'],
              'duration_s': 1., 'execution_sha256': sha((root/'execution.json').read_bytes()),
              'native_source_build': context, 'native_residual_gate': residuals, 'frames': frames,
              'default_startup_reference': startup, 'report_sha256': sha(html), 'deformation_json_sha256': sha(data_raw),
              'scope': 'one idealized LV ramp: input provenance, native printed residuals, frame values/time/geometry and positive P1 Jacobians; no independent force/stress, spatial or medical validation'}
    return result, {name: np.stack(values) for name, values in traces.items()}


def study(roots):
    rows = [audit(root) for root in roots]
    assert len({r[0]['native_source_build']['solver_sha256'] for r in rows}) == 1
    grids = [r[0]['experiment']['time_step_s'] for r in rows]
    assert grids in ([.01, .005, .0025], [.005, .0025, .00125])
    assert all(r[0]['experiment']['end_pressure_pa'] == 1000 and r[0]['experiment']['young_modulus_pa'] == 10000 for r in rows)
    metrics = {}
    for field, limit, unit in [('Displacement', .02, 'm'), ('Velocity', .05, 'm/s'), ('Cauchy_stress', .05, 'Pa')]:
        a, b, c = [r[1][field] for r in rows]
        denominator = float(np.linalg.norm(c))
        assert denominator > 0 and math.isfinite(denominator)
        coarse = float(np.linalg.norm(a-b))/denominator
        fine = float(np.linalg.norm(b-c))/denominator
        ratio = fine/coarse if coarse > 0 else (0. if fine == 0 else math.inf)
        metrics[field] = {'coarse_medium_normalized_l2': coarse, 'medium_fine_normalized_l2': fine,
                          'reduction_ratio': ratio, 'reduction_limit': .70, 'fine_difference_limit': limit,
                          'medium_fine_component_rms': float(np.sqrt(np.mean((b-c)**2))), 'rms_units': unit,
                          'passed': ratio <= .70 and fine <= limit}
    return {'schema': 'heart-lv-inflation-temporal-v1', 'passed': all(m['passed'] for m in metrics.values()),
            'time_steps_s': grids, 'metrics': metrics, 'cases': [r[0] for r in rows],
            'scope': 'three time grids on one fixed idealized nonlinear LV geometry; twenty shared times; no independent truth, spatial convergence, patient anatomy or medical validation'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, action='append', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    assert len(args.run) in (1, 3)
    result = audit(args.run[0])[0] if len(args.run) == 1 else study(args.run)
    encoded = json.dumps(result, indent=2, allow_nan=False)+'\n'
    with args.output.open('x') as stream:
        stream.write(encoded)
    print(json.dumps({'passed': result['passed'], 'output': str(args.output)}))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
