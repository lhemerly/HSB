#!/usr/bin/env python3
"""Compare the pinned nonlinear LV regression; audit actual frames and provenance."""
import argparse
import io
import json
import math
from pathlib import Path
import re

import numpy as np

from compare_svmultiphysics_upstream_run import field_metrics, native_build_context, sha
from verify_upstream_build_source import unique
from vtk_inline_reference import InlineVtk
from vtk_stream_reference import StreamVtk, Limits

REFERENCE_SHA256 = 'cd5872272d06cd92c9a9bc9e3d2ee10cfd77ac75bddd6979ad0ee03b53cd4266'
LIMITS = {'Cauchy_stress': 1e-4, 'Def_grad': 1e-10, 'Displacement': 1e-10,
          'Jacobian': 1e-10, 'Stress': 1e-4, 'Strain': 1e-10,
          'Velocity': 1e-7, 'VonMises_stress': 1e-3}


def read_raw_reference(raw):
    assert 0 < len(raw) <= 1_000_000
    reader = StreamVtk(io.BytesIO(raw), len(raw), Limits(input_bytes=1_000_000,
                       header_bytes=100_000, points=1000, cells=5000,
                       array_bytes=8_000_000, decoded_bytes=16_000_000))
    arrays = dict(reader.arrays(list(reader.specs)))
    reader.finish()
    return arrays, reader


def timing(reader, expected):
    nodes = [n for n in reader.root.iter('DataArray') if n.get('Name') == 'TimeValue']
    valid = reader.root.findall('./UnstructuredGrid/FieldData/DataArray')+reader.piece.findall('FieldData/DataArray')
    if not nodes:
        return {'passed': False, 'status': 'absent', 'expected_s': expected}
    if len(nodes) != 1 or nodes[0] not in valid:
        raise ValueError('ambiguous or misplaced native time metadata')
    node = nodes[0]
    if (node.get('type') not in ('Float32', 'Float64') or node.get('NumberOfComponents', '1') != '1'
            or node.get('NumberOfTuples', '1') != '1'):
        raise ValueError('invalid native time metadata type')
    values = reader.array_node(node)
    if values.shape != (1,) or not np.isfinite(values).all():
        raise ValueError('invalid native time value')
    actual = float(values[0])
    return {'passed': math.isclose(actual, expected, rel_tol=1e-12, abs_tol=0),
            'status': 'checked', 'observed_s': actual, 'expected_s': expected,
            'relative_tolerance': 1e-12, 'absolute_tolerance': 0}


def p1_jacobian(points, cells, displacement):
    original = points[cells].astype(np.float64)
    deformed = original+displacement[cells]
    base = np.linalg.det(original[:, 1:]-original[:, :1])
    assert np.all(np.isfinite(base)) and np.all(base != 0)
    values = np.linalg.det(deformed[:, 1:]-deformed[:, :1])/base
    assert np.isfinite(values).all()
    return {'minimum': float(values.min()), 'maximum': float(values.max()), 'positive': bool(np.all(values > 0))}


def compare(reference_raw, actual_raw):
    if sha(reference_raw) != REFERENCE_SHA256:
        raise ValueError('LV reference differs from pinned upstream bytes')
    reference, original = read_raw_reference(reference_raw)
    actual = InlineVtk(actual_raw, maximum_input_bytes=1_000_000, maximum_decoded_bytes=16_000_000)
    for section, name in [('Points', 'Points'), ('Cells', 'connectivity'), ('Cells', 'offsets'), ('Cells', 'types')]:
        if not np.array_equal(actual.array(section, name), reference[(section, name)]):
            raise ValueError('LV reference geometry/connectivity/order differs: '+section+'/'+name)
    assert original.points == 618 and original.cells == 1977
    fields = {name: field_metrics(actual.array('PointData', name), reference[('PointData', name)], tolerance)
              for name, tolerance in LIMITS.items()}
    time = timing(actual, .05)
    cells = actual.array('Cells', 'connectivity').reshape(-1, 4)
    assert np.array_equal(actual.array('Cells', 'offsets'), np.arange(1, 1978)*4)
    assert np.all(actual.array('Cells', 'types') == 10) and cells.min() >= 0 and cells.max() < 618
    geometry = p1_jacobian(actual.array('Points'), cells, actual.array('PointData', 'Displacement'))
    passed = all(f['failed_components'] == 0 for f in fields.values())
    return {'schema': 'heart-svmultiphysics-lv-comparison-v1', 'reproduction_passed': passed and time['passed'] and geometry['positive'],
            'reference_sha256': sha(reference_raw), 'native_output_sha256': sha(actual_raw), 'vertices': 618, 'tetrahedra': 1977,
            'matching_geometry_and_connectivity': True, 'fields': fields, 'field_tolerances_passed': passed,
            'time_metadata': time, 'p1_jacobian': geometry,
            'scope': 'one five-step upstream idealized passive NeoHookean LV startup; no full inflation, convergence, anatomical or medical validation',
            'units': 'unchanged upstream raw fields; coordinates/displacement m, velocity cm/s, stresses dyne/cm^2, strain/Jacobian/deformation gradient dimensionless',
            'reference_source': 'https://github.com/SimVascular/svMultiPhysics/tree/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/struct/LV_NeoHookean_passive'}


def load(path, maximum=1_000_000):
    raw = path.read_bytes()
    assert 0 < len(raw) <= maximum
    return raw, json.loads(raw, object_pairs_hook=unique)


def audit_presentation(receipt):
    raw, run = load(receipt)
    root = receipt.parent
    presentation = run['presentation']
    data_raw, data = load(root/'deformation.json')
    assert sha(data_raw) == presentation['deformation_json_sha256']
    html = (root/'index.html').read_bytes()
    assert len(html) <= 2_000_000 and sha(html) == presentation['html_sha256']
    embedded = re.findall(rb'<script type="application/json" id="data">(.*?)</script>', html, flags=re.S)
    assert len(embedded) == 1 and json.loads(embedded[0], object_pairs_hook=unique) == data
    assert data['schema'] == 'heart-svmultiphysics-lv-view-v1' and len(data['frames']) == 5 and len(presentation['frames']) == 5
    reports = []
    for i, (frame, artifact) in enumerate(zip(data['frames'], presentation['frames']), 1):
        relative = f'case/1-procs/result_{i:03}.vtu'
        assert artifact['file'] == relative
        raw = (root/relative).read_bytes()
        assert len(raw) == artifact['bytes'] and sha(raw) == artifact['sha256']
        reader = InlineVtk(raw)
        checked_time = timing(reader, i*.01)
        assert checked_time['passed'] and frame['step'] == i and frame['scheduled_time_s'] == i*.01
        assert frame['scheduled_pressure_pa'] == i*10.
        points, displacement = reader.array('Points'), reader.array('PointData', 'Displacement')
        assert np.array_equal(np.array(data['positions_m']), points)
        assert np.array_equal(np.array(frame['displacement_m']), displacement)
        maximum = float(np.max(np.linalg.norm(displacement, axis=1)))
        assert math.isclose(maximum, frame['maximum_displacement_m'], rel_tol=1e-12, abs_tol=1e-15)
        cells = reader.array('Cells', 'connectivity').reshape(-1, 4)
        geometry = p1_jacobian(points, cells, displacement)
        assert geometry['positive']
        assert abs(geometry['minimum']-frame['p1_jacobian_min']) < 1e-12
        assert abs(geometry['maximum']-frame['p1_jacobian_max']) < 1e-12
        reports.append({'step': i, 'sha256': sha(raw), 'actual_time_s': checked_time['observed_s'],
                        'maximum_displacement_m': maximum, 'p1_jacobian': geometry})
    return {'frames_verified': reports, 'report_sha256': sha(html), 'deformation_json_sha256': sha(data_raw),
            'scope': 'all embedded displacement values, frame hashes/times and positive P1 Jacobians checked independently; not browser appearance or physics validation'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('actual', type=Path)
    parser.add_argument('report', type=Path)
    parser.add_argument('--run-receipt', type=Path)
    args = parser.parse_args()
    raw = args.actual.read_bytes()
    result = compare(args.reference.read_bytes(), raw)
    if args.run_receipt:
        result['native_source_build'] = native_build_context(args.run_receipt, raw,
                case_manifest_filename='svmultiphysics-lv-reference.json', run_schema='heart-svmultiphysics-lv-cli-v1')
        result['offline_presentation'] = audit_presentation(args.run_receipt)
    encoded = json.dumps(result, indent=2, allow_nan=False)+'\n'
    with args.report.open('x') as stream:
        stream.write(encoded)
    print(json.dumps({'reproduction_passed': result['reproduction_passed'], 'report': str(args.report)}))
    raise SystemExit(0 if result['reproduction_passed'] else 1)


if __name__ == '__main__':
    main()
