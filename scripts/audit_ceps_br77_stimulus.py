#!/usr/bin/env python3
"""Independently audit generated point labels against tetrahedron volume sums."""
import collections
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit(source, prepared):
    manifest = json.loads((prepared / 'manifest.json').read_text())
    if manifest['schema'] != 'heart-ceps-br77-projected-stimulus-v1' or manifest['ceps_executed'] is not False:
        raise ValueError('invalid candidate manifest')
    for path, key in [(source / 'slab.vtk', 'source_vtk_sha256'), (source / 'slab.vtu', 'source_vtu_sha256'),
                      (prepared / 'slab-point-stimulus.vtk', 'candidate_vtk_sha256'), (prepared / 'stimulus.yaml', 'stimulus_yaml_sha256')]:
        if sha(path) != manifest[key]:
            raise ValueError(f'hash mismatch: {key}')
    original = (source / 'slab.vtk').read_text()
    new = (prepared / 'slab-point-stimulus.vtk').read_text()
    if not new.startswith(original):
        raise ValueError('original mesh was changed')
    tokens = new[len(original):].split()
    if len(tokens) < 8 or tokens[0] != 'POINT_DATA' or tokens[2:8] != ['SCALARS', 'stim_fraction_class', 'int', '1', 'LOOKUP_TABLE', 'default']:
        raise ValueError('invalid point attribute section')
    count = int(tokens[1])
    labels = [int(x) for x in tokens[8:]]
    if len(labels) != count or count != manifest['nodes']:
        raise ValueError('invalid point label count')
    pattern = r'    - attributes: \[(\d+)\]\n      value:\n        type: FUNCTION\n        time:\n          profile: CONST\n          start: 0\.0\n          duration: 1\.0\n          amplitude: ([^\n]+)\n'
    text = (prepared / 'stimulus.yaml').read_text()
    if not text.startswith('stimulation:\n  volumic:\n'):
        raise ValueError('invalid stimulus YAML header')
    body = text[len('stimulation:\n  volumic:\n'):]
    matches = list(re.finditer(pattern, body))
    if ''.join(m.group() for m in matches) != body:
        raise ValueError('invalid or unparsed stimulus YAML')
    amplitude = {int(m.group(1)): float(m.group(2)) for m in matches}
    if len(amplitude) != len(matches) or any(x in (1, 2) or x < 0 for x in amplitude):
        raise ValueError('duplicate or colliding stimulus attributes')
    if any(not math.isfinite(v) or not (0 < v <= 50) for v in amplitude.values()):
        raise ValueError('invalid stimulus amplitude')
    counts = collections.Counter(labels)
    declared = manifest['classes']
    if len(declared) != len(amplitude) or len({g['attribute'] for g in declared}) != len(declared):
        raise ValueError('invalid class manifest')
    for g in declared:
        if (g['attribute'] not in amplitude or g['denominator'] <= 0 or g['numerator'] <= 0
                or g['nodes'] != counts[g['attribute']]
                or abs(amplitude[g['attribute']] / 50 - g['numerator'] / g['denominator']) > 1e-15
                or g['amplitude_uA_per_cm2'] != amplitude[g['attribute']]):
            raise ValueError('class metadata mismatch')
    piece = ET.parse(source / 'slab.vtu').find('./UnstructuredGrid/Piece')
    coords = [float(x) for x in piece.find('./Points/DataArray').text.split()]
    pts = list(zip(coords[::3], coords[1::3], coords[2::3], strict=True))
    flat = [int(x) for x in piece.find('./Cells/DataArray[@Name="connectivity"]').text.split()]
    cells = list(zip(flat[::4], flat[1::4], flat[2::4], flat[3::4], strict=True))
    regions = [int(x) for x in piece.find('./CellData/DataArray[@Name="stim_region"]').text.split()]
    all_weights = [0.] * count
    selected_weights = [0.] * count
    for cell, region in zip(cells, regions, strict=True):
        p, q, r, s = [pts[i] for i in cell]
        a, b, c = ([v[j] - p[j] for j in range(3)] for v in (q, r, s))
        volume = abs(a[0]*(b[1]*c[2]-b[2]*c[1]) + a[1]*(b[2]*c[0]-b[0]*c[2]) + a[2]*(b[0]*c[1]-b[1]*c[0])) / 6
        if volume <= 0 or region not in (1, 2):
            raise ValueError('invalid input tetrahedron')
        for i in cell:
            all_weights[i] += volume / 4
            if region == 1:
                selected_weights[i] += volume / 4
    max_error = 0.
    reconstructed = []
    for label, all_weight, selected_weight in zip(labels, all_weights, selected_weights, strict=True):
        if all_weight <= 0 or (label != -1 and label not in amplitude):
            raise ValueError('unrecognized or unsupported node')
        expected = selected_weight / all_weight
        actual = 0. if label == -1 else amplitude[label] / 50
        max_error = max(max_error, abs(expected - actual))
        reconstructed.append(all_weight * actual)
    volume = math.fsum(reconstructed)
    expected_volume = math.fsum(selected_weights)
    naive_volume = math.fsum(total for total, selected in zip(all_weights, selected_weights, strict=True) if selected > 0)
    fractional_nodes = sum(0 < selected < total for total, selected in zip(all_weights, selected_weights, strict=True))
    if max_error > 1e-12 or abs(volume / expected_volume - 1) > 1e-12 or abs(volume / 1.5e-9 - 1) > 1e-12:
        raise ValueError('candidate source differs from volume-weighted projection')
    if (naive_volume <= expected_volume or abs(naive_volume / manifest['naive_nodal_support_volume_m3'] - 1) > 1e-12
            or abs(expected_volume / manifest['selected_volume_m3'] - 1) > 1e-12
            or abs(volume / manifest['projected_volume_m3'] - 1) > 1e-12
            or fractional_nodes != manifest['nonzero_fractional_nodes']
            or abs(100 * (naive_volume / expected_volume - 1) - manifest['naive_excess_percent']) > 1e-10):
        raise ValueError('incorrect source summary')
    if set(amplitude) != set(labels) - {-1}:
        raise ValueError('unused stimulus attribute')
    return {'nodes': count, 'max_fraction_error': max_error, 'projected_volume_m3': volume,
            'ceps_executed': False, 'audit': 'passed'}


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('usage: audit_ceps_br77_stimulus.py EXPORTED_SLAB PREPARED_DIR')
    print(json.dumps(audit(Path(sys.argv[1]), Path(sys.argv[2])), sort_keys=True))
