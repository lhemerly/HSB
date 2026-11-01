#!/usr/bin/env python3
"""Independently audit the fixed native coupled LV regression and SI report."""
import argparse
import json
import math
from pathlib import Path
import re
import struct
import xml.etree.ElementTree as ET
import zlib

import numpy as np

from compare_svmultiphysics_lv import LIMITS, p1_jacobian, read_raw_reference, timing
from compare_svmultiphysics_upstream_run import field_metrics, native_build_context, sha
from verify_upstream_build_source import unique
from vtk_inline_reference import InlineVtk
from vtk_stream_reference import TYPES

REFERENCE_SHA256 = '3f7d1f326990e28a5561fdd71e1c4cdac04b4047943ea6e86d44fbb55e5ba6b6'
MANIFEST = Path(__file__).resolve().parents[1]/'docs/evidence/svmultiphysics-lv-coupled-reference.json'


def read_json(path, limit=5_000_000):
    raw = path.read_bytes()
    assert 0 < len(raw) <= limit
    return raw, json.loads(raw, object_pairs_hook=unique)


def compare(reference_raw, actual_raw):
    assert sha(reference_raw) == REFERENCE_SHA256
    reference, original = read_raw_reference(reference_raw)
    actual = InlineVtk(actual_raw, maximum_input_bytes=1_000_000, maximum_decoded_bytes=16_000_000)
    assert original.points == 618 and original.cells == 1977
    for section, name in [('Points', 'Points'), ('Cells', 'connectivity'), ('Cells', 'offsets'), ('Cells', 'types')]:
        assert np.array_equal(actual.array(section, name), reference[section, name])
    fields = {name: field_metrics(actual.array('PointData', name), reference['PointData', name], tol)
              for name, tol in LIMITS.items()}
    geometry = p1_jacobian(actual.array('Points'), actual.array('Cells', 'connectivity').reshape(-1, 4),
                           actual.array('PointData', 'Displacement'))
    time = timing(actual, .03)
    passed = all(f['failed_components'] == 0 for f in fields.values()) and time['passed'] and geometry['positive']
    return {'passed': passed, 'reference_sha256': sha(reference_raw), 'native_output_sha256': sha(actual_raw),
            'fields': fields, 'time_metadata': time, 'p1_jacobian': geometry,
            'scope': 'unchanged eight upstream final-field gates on one three-step coupled startup'}


def surface(raw):
    # Narrow independent decoder for this hash-bound small raw-appended VTP.
    assert 0 < len(raw) < 100_000 and b'<!' not in raw[:raw.index(b'<AppendedData')]
    header, tail = raw.split(b'<AppendedData', 1)
    root = ET.fromstring(header+b'</VTKFile>')
    assert root.get('type') == 'PolyData' and root.get('byte_order') == 'LittleEndian'
    assert root.get('header_type') == 'UInt32' and root.get('compressor') == 'vtkZLibDataCompressor'
    piece = root.find('./PolyData/Piece')
    assert int(piece.get('NumberOfPoints')) == 262 and int(piece.get('NumberOfPolys')) == 502
    assert all(int(piece.get(n)) == 0 for n in ['NumberOfVerts', 'NumberOfLines', 'NumberOfStrips'])
    marker = re.match(rb'\s+encoding="raw"\s*>\s*_', tail)
    assert marker is not None and tail.rstrip().endswith(b'</VTKFile>')
    start = len(header)+len(b'<AppendedData')+marker.end()
    result = {}
    for section, name in [('PointData', 'GlobalNodeID'), ('Points', 'Points'),
                          ('Polys', 'connectivity'), ('Polys', 'offsets')]:
        nodes = [n for n in piece.findall(section+'/DataArray') if n.get('Name') == name]
        assert len(nodes) == 1
        node = nodes[0]
        assert node.get('format') == 'appended' and node.get('type') in TYPES
        offset = start+int(node.get('offset'))
        blocks, size, last = struct.unpack_from('<III', raw, offset)
        assert 0 < blocks <= 10 and 0 < size <= 32768 and 0 < last <= size
        lengths = struct.unpack_from('<'+'I'*blocks, raw, offset+12)
        offset += 12+4*blocks
        output = bytearray()
        for i, length in enumerate(lengths):
            assert 0 < length < 40000 and offset+length <= len(raw)
            expected = last if i == blocks-1 else size
            decoder = zlib.decompressobj()
            value = decoder.decompress(raw[offset:offset+length], expected+1)
            assert len(value) == expected and decoder.eof and not decoder.unused_data and not decoder.unconsumed_tail
            output.extend(value)
            offset += length
        assert len(output) <= 100_000
        value = np.frombuffer(output, dtype=TYPES[node.get('type')])
        components = int(node.get('NumberOfComponents', '1'))
        result[section, name] = value.reshape(-1, components) if components > 1 else value
    assert np.array_equal(result['Polys', 'offsets'], np.arange(1, 503)*3)
    return result['PointData', 'GlobalNodeID']-1, result['Points', 'Points'], result['Polys', 'connectivity'].reshape(-1, 3)


def wall_flux(reader, surface_arrays):
    ids, surface_points, triangles = surface_arrays
    points = reader.array('Points').astype(np.float64)
    assert points.shape == (618, 3) and np.array_equal(points[ids], surface_points)
    cells = reader.array('Cells', 'connectivity').reshape(-1, 4)
    faces = ids[triangles]
    attached = {}
    for cell in cells:
        for k in range(4):
            attached.setdefault(tuple(sorted(np.delete(cell, k))), []).append(cell[k])
    assert all(len(attached[tuple(sorted(f))]) == 1 for f in faces)
    opposite = np.array([attached[tuple(sorted(f))][0] for f in faces])
    normals = np.cross(points[faces[:, 1]]-points[faces[:, 0]], points[faces[:, 2]]-points[faces[:, 0]])/2
    # Orient away from the adjacent solid tet, hence into the LV lumen.
    sign = np.where(np.einsum('ij,ij->i', normals, points[opposite]-points[faces[:, 0]]) > 0, -1., 1.)
    deformed = points+reader.array('PointData', 'Displacement')
    areas = np.cross(deformed[faces[:, 1]]-deformed[faces[:, 0]], deformed[faces[:, 2]]-deformed[faces[:, 0]])/2*sign[:, None]
    velocity = reader.array('PointData', 'Velocity')*.01  # native cm/s -> m/s
    flux = np.einsum('ij,ij->', areas, velocity[faces].mean(axis=1))
    assert math.isfinite(flux)
    return -float(flux)  # lumen inflow, opposite outward solid flux


def half_print_quantum(value):
    # Native std::ostream default precision is six significant decimal digits.
    assert value != 0 and math.isfinite(value)
    return .5*10**(math.floor(math.log10(abs(value)))-5)


def circuit_check(raw, readers, surface_arrays):
    rows = raw.decode().splitlines()
    assert rows[0].split() == ['4', 'flow:P_SOURCE:branch0_seg0', 'pressure:P_SOURCE:branch0_seg0',
                              'flow:branch0_seg0:LV_IN', 'pressure:branch0_seg0:LV_IN']
    assert len(rows) == 4 and len(readers) == 3
    reports = []
    for step, (line, reader) in enumerate(zip(rows[1:], readers), 1):
        row = np.array([float(word) for word in line.split()])
        assert row.shape == (5,) and np.isfinite(row).all()
        raw_time, source_q, source_p, lv_q, lv_p = row
        assert math.isclose(raw_time, (step-1)*.01, rel_tol=0, abs_tol=1e-12)
        time = step*.01
        assert timing(reader, time)['passed']
        assert source_p == 1e8*time  # exact known source ramp, dyne/cm²
        assert source_q == lv_q and lv_q > 0
        flux = wall_flux(reader, surface_arrays)
        flow_error = abs(flux-lv_q*1e-6)
        flow_limit = half_print_quantum(lv_q)*1e-6+1e-15
        assert flow_error <= flow_limit
        pressure_error = abs((source_p-lv_p)*.1-1e10*lv_q*1e-6)
        pressure_limit = half_print_quantum(lv_p)*.1+1e10*half_print_quantum(lv_q)*1e-6+1e-8
        assert pressure_error <= pressure_limit
        reports.append({'step': step, 'state_time_s': time, 'native_reported_time_s': raw_time,
                        'source_pressure_pa': source_p*.1, 'source_flow_m3_s': source_q*1e-6,
                        'lv_pressure_pa': lv_p*.1, 'lv_flow_m3_s': lv_q*1e-6,
                        'independent_3d_wall_flux_m3_s': flux, 'flux_absolute_difference_m3_s': flow_error,
                        'flux_print_rounding_limit_m3_s': flow_limit,
                        'resistor_pressure_residual_pa': pressure_error, 'resistor_print_rounding_limit_pa': pressure_limit})
    return reports


def log_check(raw):
    rows, warnings = {}, 0
    for line in raw.decode().splitlines():
        if not line.lstrip().startswith('ST '):
            continue
        match = re.fullmatch(r'\s*ST\s+(\d+)-(\d+)(s?)\s+([\d.eE+\-]+)\s+\[\s*[\d+\-]+\s+([\d.eE+\-]+)\s+([\d.eE+\-]+)\s+([\d.eE+\-]+)\]\s+([\[!])\s*\d+\s+[\d+\-]+\s+\d+[\]!](.*)', line)
        assert match is not None, line
        step, iteration = int(match[1]), int(match[2])
        assert 1 <= step <= 3 and 1 <= iteration <= 20
        assert iteration == len(rows.get(step, []))+1
        assert step == len(rows)+(0 if step in rows else 1)
        ratios = [float(match[i]) for i in (5, 6)]
        assert all(math.isfinite(v) and v >= 0 for v in ratios)
        warning = match[8] == '!'
        if warning:
            assert iteration == 1 and not match[3] and match[9].strip() == 'WARNING: The linear system solution has not converged'
            warnings += 1
        else:
            assert not match[9].strip()
        assert not rows.get(step) or not rows[step][-1]['saved']
        rows.setdefault(step, []).append({'iteration': iteration, 'ratio': min(ratios), 'saved': bool(match[3]), 'warning': warning})
    assert list(rows) == [1, 2, 3]
    assert all(3 <= len(values) <= 20 and values[-1]['ratio'] < 1e-9 and values[-1]['saved'] and not values[-1]['warning']
               for values in rows.values())
    return {'steps': 3, 'initial_iteration_linear_warnings': warnings,
            'final_relative_residuals': [values[-1]['ratio'] for values in rows.values()],
            'scope': 'final nonlinear residuals only; first-iteration linear failures preserved, not accepted as accurate solves'}


def audit(root):
    actual_raw = (root/'case/1-procs/result_003.vtu').read_bytes()
    context = native_build_context(root/'execution.json', actual_raw,
        case_manifest_filename=MANIFEST.name, run_schema='heart-svmultiphysics-lv-coupled-v1',
        input_directory='original-case', reference_name='result_003')
    _, run = read_json(root/'execution.json')
    manifest = json.loads(MANIFEST.read_bytes())
    reference = compare((root/'original-case/result_003.vtu').read_bytes(), actual_raw)
    assert reference['passed']
    library = (root/'case/libsvzero_interface.so').read_bytes()
    assert len(library) == run['zero_d_library']['bytes'] and sha(library) == run['zero_d_library']['sha256']
    build_raw, build = read_json(root/'zero-d-build-record.json')
    assert sha(build_raw) == run['zero_d_library']['build_record_sha256']
    assert build['schema'] == 'heart-svzerod-native-interface-build-v1' and build['status'] == 'passed'
    assert build['library_sha256'] == sha(library) and build['archive_sha256'] == '0fc612fa7bbf299876dd79fa900490e03ddf40aa973b12d4e5acae88941a5330'
    expected = {}
    for name in [*manifest['files'], 'result_003.vtu']:
        original = (root/'original-case'/name).read_bytes()
        effective = (root/'case'/name).read_bytes()
        if name == 'solver.xml':
            old = b'../../../../svZeroDSolver/build/src/interface/libsvzero_interface.dylib'
            assert original.count(old) == 1 and effective == original.replace(old, b'./libsvzero_interface.so')
        else:
            assert effective == original
        expected[name] = {'file': name, 'bytes': len(effective), 'sha256': sha(effective)}
    expected['libsvzero_interface.so'] = {'file': 'libsvzero_interface.so', 'bytes': len(library), 'sha256': sha(library)}
    assert {d['file']: d for d in run['effective_inputs']} == expected
    log = log_check((root/'solver.log').read_bytes())
    assert run['native_residual_gate']['initial_iteration_linear_warnings'] == log['initial_iteration_linear_warnings']
    readers = [InlineVtk((root/f'case/1-procs/result_{i:03}.vtu').read_bytes()) for i in range(1, 4)]
    surface_arrays = surface((root/'case/mesh/mesh-surfaces/endo.vtp').read_bytes())
    raw_circuit = (root/'case/1-procs/svZeroD_data').read_bytes()
    circuit = circuit_check(raw_circuit, readers, surface_arrays)
    circuit_raw, circuit_data = read_json(root/'circuit.json')
    assert sha(circuit_raw) == run['circuit']['circuit_json_sha256']
    assert circuit_data == {k: v for k, v in run['circuit'].items() if k != 'circuit_json_sha256'}
    assert circuit_data['native_data_sha256'] == sha(raw_circuit)
    for sample, checked in zip(circuit_data['samples'], circuit):
        assert sample == {k: checked[k] for k in sample}
    assert len(circuit_data['samples']) == 3 and circuit_data['resistance_pa_s_m3'] == 1e10
    data_raw, data = read_json(root/'deformation.json')
    html = (root/'index.html').read_bytes()
    assert sha(data_raw) == run['presentation']['deformation_json_sha256'] and sha(html) == run['presentation']['html_sha256']
    embed = re.findall(rb'<script type="application/json" id="data">(.*?)</script>', html, flags=re.S)
    assert len(embed) == 1 and json.loads(embed[0], object_pairs_hook=unique) == data
    tables = re.findall(rb'<tbody>(.*?)</tbody>', html, flags=re.S)
    assert len(tables) == 1
    table_rows = re.findall(rb'<tr>(.*?)</tr>', tables[0], flags=re.S)
    assert len(table_rows) == 3
    for row, state in zip(table_rows, circuit):
        cells = [float(value) for value in re.findall(rb'<td>(.*?)</td>', row)]
        assert cells == [state[k] for k in ('state_time_s', 'native_reported_time_s', 'lv_pressure_pa', 'lv_flow_m3_s')]
    assert data['circuit'] == run['circuit'] and len(data['frames']) == len(run['presentation']['frames']) == 3
    frames = []
    for step, (reader, displayed, artifact, state) in enumerate(zip(readers, data['frames'], run['presentation']['frames'], circuit), 1):
        path = f'case/1-procs/result_{step:03}.vtu'
        raw = (root/path).read_bytes()
        assert artifact == {'file': path, 'bytes': len(raw), 'sha256': sha(raw)}
        assert np.array_equal(np.array(data['positions_m']), reader.array('Points'))
        assert np.array_equal(np.array(displayed['displacement_m']), reader.array('PointData', 'Displacement'))
        assert displayed['step'] == step and displayed['scheduled_time_s'] == state['state_time_s']
        assert displayed['pressure_pa'] == state['lv_pressure_pa'] and displayed['flow_m3_s'] == state['lv_flow_m3_s']
        geometry = p1_jacobian(reader.array('Points'), reader.array('Cells', 'connectivity').reshape(-1, 4), reader.array('PointData', 'Displacement'))
        assert geometry['positive']
        assert abs(geometry['minimum']-displayed['p1_jacobian_min']) < 1e-12 and abs(geometry['maximum']-displayed['p1_jacobian_max']) < 1e-12
        maximum = float(np.linalg.norm(reader.array('PointData', 'Displacement'), axis=1).max())
        assert math.isclose(maximum, displayed['maximum_displacement_m'], rel_tol=1e-12, abs_tol=1e-15)
        frames.append({'step': step, 'maximum_displacement_m': maximum, 'p1_jacobian': geometry})
    return {'schema': 'heart-lv-coupling-audit-v1', 'passed': True, 'native_source_build': context,
            'zero_d_library_sha256': sha(library), 'zero_d_build_record_sha256': sha(build_raw),
            'upstream_comparison': reference, 'native_log': log, 'circuit_and_wall_flux': circuit, 'frames': frames,
            'report_sha256': sha(html), 'deformation_json_sha256': sha(data_raw), 'circuit_json_sha256': sha(circuit_raw),
            'scope': 'three-step reference reproduction, retained run identities, SI circuit arithmetic and instantaneous 3D endocardial flux; not coupling convergence, integrated volume conservation, full-cycle or medical validation',
            'browser_appearance': 'unverified'}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('run_directory', type=Path)
    p.add_argument('new_report', type=Path)
    args = p.parse_args()
    report = audit(args.run_directory.resolve())
    with args.new_report.open('x') as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write('\n')
    print(json.dumps({'passed': report['passed'], 'warnings': report['native_log']['initial_iteration_linear_warnings'],
                      'failed_reference_components': sum(v['failed_components'] for v in report['upstream_comparison']['fields'].values())}))


if __name__ == '__main__':
    main()
