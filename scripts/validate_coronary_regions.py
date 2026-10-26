#!/usr/bin/env python3
"""Analytic, malformed-input and independent full ROI weight checks."""
import argparse
import json
from pathlib import Path
import struct
import time

import numpy as np

from prepare_coronary_reference import sha
from prepare_coronary_regions import bind_region, decode_roi, save
from audit_coronary_regions import regional_metrics


def fixture(points, cells, ids, element_ids, *, kind=10):
    values = [('PointData', 'GlobalNodeID', ids.astype('<i4'), 1),
              ('CellData', 'GlobalElementID', element_ids.astype('<i4'), 1),
              ('Points', 'Points', points.astype('<f4'), 3),
              ('Cells', 'connectivity', cells.astype('<i8'), 1),
              ('Cells', 'offsets', np.arange(1, len(cells) + 1, dtype='<i8') * 4, 1),
              ('Cells', 'types', np.full(len(cells), kind, dtype='u1'), 1)]
    types = {'<i4': 'Int32', '<i8': 'Int64', '<f4': 'Float32', '|u1': 'UInt8'}
    sections = {}; payload = bytearray()
    for section, name, value, components in values:
        sections.setdefault(section, []).append(f'<DataArray Name="{name}" type="{types[value.dtype.str]}" NumberOfComponents="{components}" format="appended" offset="{len(payload)}"/>')
        raw = value.tobytes(); payload.extend(struct.pack('<Q', len(raw))); payload.extend(raw)
    content = ''.join(f'<{section}>' + ''.join(arrays) + f'</{section}>' for section, arrays in sections.items())
    prefix = f'<VTKFile type="UnstructuredGrid" byte_order="LittleEndian" header_type="UInt64"><UnstructuredGrid><Piece NumberOfPoints="{len(points)}" NumberOfCells="{len(cells)}">{content}</Piece></UnstructuredGrid><AppendedData encoding="raw">_'
    return prefix.encode() + payload + b'</AppendedData></VTKFile>'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--regions', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    start = time.monotonic(); checks = []
    assert not args.output.exists()
    args.output.mkdir(parents=True)

    def rejects(name, operation):
        try:
            operation()
        except (AssertionError, ValueError, KeyError, struct.error):
            checks.append(name)
        else:
            raise AssertionError('accepted invalid input: ' + name)

    p = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.],
                  [0., 0., -2.]])
    cells = np.array([[0, 1, 2, 3], [2, 1, 0, 4]])
    ids = np.array([31, 7, 81, 19, 3]); element_ids = np.array([17, 2])
    parent = dict(positions=p, cells=cells, global_node_ids=ids, global_element_ids=element_ids)
    selected_points = np.array([4, 2, 0, 1]); local_cells = np.array([[1, 3, 2, 0]])
    raw = fixture(p[selected_points], local_cells, ids[selected_points], element_ids[1:])
    geometry = decode_roi(raw)
    np.testing.assert_array_equal(geometry[0], p[selected_points])
    np.testing.assert_array_equal(geometry[1], local_cells)
    checks.append('raw_UInt64_fixture_arrays_exact')
    sample = np.array([0, 1, 3, 4])
    mapped, weights, volume = bind_region(parent, sample, geometry)
    np.testing.assert_array_equal(mapped, [1])
    np.testing.assert_allclose(weights, [1 / 12, 1 / 12, 0., 1 / 12], rtol=0, atol=2e-17)
    np.testing.assert_allclose(volume, 1 / 3, rtol=0, atol=5e-17)
    checks.append('analytic_tetrahedral_region_volume_and_lumped_weights')
    rejects('wrong_endian', lambda: decode_roi(raw.replace(b'LittleEndian', b'BigEndian')))
    rejects('wrong_header', lambda: decode_roi(raw.replace(b'UInt64', b'UInt32')))
    rejects('duplicate_offset', lambda: decode_roi(raw.replace(b'offset="24"', b'offset="0"')))
    rejects('truncated_payload', lambda: decode_roi(raw[:-70] + b'</AppendedData></VTKFile>'))
    marker = raw.index(b'>_') + 2
    rejects('oversized_block', lambda: decode_roi(raw[:marker] + struct.pack('<Q', 2**63) + raw[marker+8:]))
    rejects('doctype', lambda: decode_roi(b'<!DOCTYPE VTKFile>' + raw))
    rejects('wrong_cell_kind', lambda: decode_roi(fixture(p[selected_points], local_cells, ids[selected_points], element_ids[1:], kind=12)))
    rejects('out_of_bounds_connectivity', lambda: decode_roi(fixture(p[selected_points], np.array([[0, 1, 2, 9]]), ids[selected_points], element_ids[1:])))
    rejects('duplicate_node_ID', lambda: decode_roi(fixture(p[selected_points], local_cells, np.array([1, 1, 2, 3]), element_ids[1:])))
    bad = p[selected_points].copy(); bad[0, 0] = np.nan
    rejects('nonfinite_position', lambda: decode_roi(fixture(bad, local_cells, ids[selected_points], element_ids[1:])))
    bad = p.copy(); bad[4, 0] = .125
    rejects('mismatched_parent_coordinates', lambda: bind_region(parent | {'positions': bad}, sample, geometry))
    bad_cells = cells.copy(); bad_cells[1] = cells[0]
    rejects('mismatched_parent_cell', lambda: bind_region(parent | {'cells': bad_cells}, sample, geometry))
    rejects('unknown_parent_ID', lambda: bind_region(parent | {'global_node_ids': ids + 100}, sample, geometry))
    rejects('duplicate_parent_ID', lambda: bind_region(parent | {'global_node_ids': np.ones(5)}, sample, geometry))

    truth = np.arange(2 * 4 * 4, dtype=float).reshape(2, 4, 4) / 4
    prediction = truth + np.array([.3, -.2, .1, 5.])
    pressure = np.array([2., 4.])
    w = np.array([1., 2., 0., 3.])
    metric = regional_metrics(prediction, truth, pressure, w)
    np.testing.assert_allclose(metric['velocity_component_rmse_declared_m_s'], np.sqrt(.14 / 3), rtol=2e-15)
    np.testing.assert_allclose(metric['pressure_rmse_declared_pa'], 5., rtol=0, atol=0)
    denominator = sum(w[j] * sum(truth[t, j, k]**2 for k in range(3))
                      for t in range(2) for j in range(4)) / (2 * w.sum())
    np.testing.assert_allclose(metric['velocity_relative_l2'], np.sqrt(.14 / denominator), rtol=2e-15)
    checks.append('independent_analytic_weighted_errors')
    assert regional_metrics(prediction, truth, pressure, 3*w) == metric
    checks.append('weight_scale_invariance')
    offset = np.array([300., -700.])
    a, b = prediction.copy(), truth.copy(); a[:, :, 3] += offset[:, None]; b[:, :, 3] += offset[:, None]
    assert regional_metrics(a, b, pressure + offset, w) == metric
    checks.append('time_dependent_pressure_offset_invariance')
    rotation, _ = np.linalg.qr(np.array([[.2, -.1, .7], [.3, .5, .6], [.7, -.1, .2]]))
    a, b = prediction.copy(), truth.copy(); a[:, :, :3] = a[:, :, :3] @ rotation; b[:, :, :3] = b[:, :, :3] @ rotation
    for key, expected in metric.items():
        np.testing.assert_allclose(regional_metrics(a, b, pressure, w)[key], expected, rtol=1e-14)
    checks.append('velocity_rotation_invariance')
    assert regional_metrics(prediction, truth, pressure, np.zeros(4)) is None
    assert regional_metrics(prediction, np.zeros_like(truth), np.zeros(2), w)['velocity_relative_l2'] is None
    checks.append('empty_region_and_zero_signal_not_false_zero_error')
    rejects('negative_region_weight', lambda: regional_metrics(prediction, truth, pressure, -w))
    rejects('nonfinite_prediction', lambda: regional_metrics(prediction * np.nan, truth, pressure, w))

    preparation = json.loads((args.regions / 'preparation.json').read_text())
    real_checks = []
    for case in preparation['cases']:
        mesh = next(Path(p) for p in case['input_sha256'] if p.endswith('/mesh.npz'))
        assert sha(mesh) == case['input_sha256'][str(mesh)]
        with np.load(mesh, allow_pickle=False) as a:
            points, tetrahedra = a['positions'], a['cells']
        for region in case['regions']:
            path = Path(region['directory']) / 'selection.npz'
            assert sha(path) == region['selection_sha256']
            with np.load(path, allow_pickle=False) as a:
                t = tetrahedra[a['parent_cell_indices']]
                sample = a['sampled_node_indices']; expected = a['sampled_nodal_volume_source_cubed']
            d = points[t[:, 1:]] - points[t[:, :1]]
            volumes = np.abs(np.sum(np.cross(d[:, 0], d[:, 1]) * d[:, 2], axis=1)) / 6
            nodal = np.bincount(t.ravel(), weights=np.repeat(volumes / 4, 4), minlength=len(points))
            np.testing.assert_allclose(nodal[sample], expected, rtol=3e-12, atol=1e-18)
            np.testing.assert_allclose(volumes.sum(), region['region_volume_source_cubed'], rtol=1e-14, atol=0)
            for path, expected_hash in region['output_sha256'].items():
                assert sha(Path(region['directory']) / path) == expected_hash
            real_checks.append({'case': case['case'], 'source_label': region['source_label'],
                                'independent_parent_volume_and_weights_passed': True,
                                'all_native_and_selection_file_hashes_verified': True})
    save(args.output / 'validation.json', {'passed': True, 'analytic_and_rejection_checks': checks,
        'published_region_checks': real_checks, 'preparation_sha256': sha(args.regions / 'preparation.json'),
        'source_sha256': {str(Path('scripts') / name): sha(Path('scripts') / name) for name in
                          ['prepare_coronary_regions.py', 'audit_coronary_regions.py', 'validate_coronary_regions.py']},
        'evaluation_assets_loaded': False, 'wall_seconds': time.monotonic() - start})
    print(json.dumps({'passed': True, 'analytic_and_rejection_checks': len(checks), 'published_regions': len(real_checks)}))


if __name__ == '__main__':
    main()
