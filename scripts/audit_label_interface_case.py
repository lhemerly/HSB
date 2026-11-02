#!/usr/bin/env python3
"""Check exact source-region facets and pressure sign in a prepared native case.

Independent XML/coordinate-set check; no nearest-point matching, anatomy inference
or physiological acceptance. Product parsing and selection remain Rust.
"""
import argparse
import base64
import hashlib
import json
import math
import struct
from pathlib import Path
import xml.etree.ElementTree as ET
import zlib

import numpy as np


def read(path):
    if path.stat().st_size > 100_000_000:
        raise ValueError('audit input limit')
    return path.read_bytes()


def arrays(path, kind):
    raw = read(path)
    assert b'<!DOCTYPE' not in raw.upper() and b'<!ENTITY' not in raw.upper()
    root = ET.fromstring(raw)
    piece = root.find('./' + kind + '/Piece')
    nodes = list(piece.iter('DataArray'))
    appended = root.find('AppendedData')
    def decode(node):
        types = {'Float32':'<f4','Float64':'<f8','Int32':'<i4','Int64':'<i8','UInt32':'<u4','UInt64':'<u8'}
        if node.get('format') == 'ascii':
            return np.fromstring(node.text, sep=' ', dtype=types[node.get('type')])
        assert root.get('byte_order') == 'LittleEndian' and root.get('header_type') == 'UInt64'
        assert root.get('compressor') == 'vtkZLibDataCompressor' and node.get('format') == 'appended'
        assert appended.get('encoding') == 'base64'
        text = appended.text.strip(); assert text.startswith('_'); encoded = text[1:]
        assert encoded == ''.join(encoded.split())
        start = int(node.get('offset')); offsets = sorted(int(n.get('offset')) for n in nodes if n.get('format') == 'appended')
        assert len(offsets) == len(set(offsets)) and all(0 <= x < len(encoded) for x in offsets)
        end = next((n for n in offsets if n > start), len(encoded)); payload = encoded[start:end]
        blocks, size, last = struct.unpack('<QQQ', base64.b64decode(payload[:32], validate=True))
        assert 0 < blocks <= 10000 and 0 < size <= 1000000 and 0 < last <= size
        expected = (blocks - 1) * size + last; assert expected <= 64000000
        header_bytes = (3 + blocks) * 8; prefix = 4 * ((header_bytes + 2) // 3)
        header = base64.b64decode(payload[:prefix], validate=True); assert len(header) == header_bytes
        lengths = struct.unpack_from('<' + 'Q' * blocks, header, 24)
        compressed = base64.b64decode(payload[prefix:], validate=True); assert sum(lengths) == len(compressed)
        chunks, cursor = [], 0
        for i, length in enumerate(lengths):
            limit = last if i + 1 == blocks else size; decoder = zlib.decompressobj()
            chunk = decoder.decompress(compressed[cursor:cursor + length], limit + 1)
            assert len(chunk) == limit and decoder.eof and not decoder.unused_data and not decoder.unconsumed_tail
            chunks.append(chunk); cursor += length
        dtype = types[node.get('type')]
        data = b''.join(chunks); assert len(data) == expected
        return np.frombuffer(data, dtype=dtype)
    points = piece.find('./Points/DataArray')
    xyz = decode(points).reshape(-1, 3)
    if not np.isfinite(xyz).all():
        raise ValueError('invalid source coordinates')
    if kind == 'PolyData':
        data = {a.get('Name'): a for a in piece.findall('./Polys/DataArray')}
        conn = decode(data['connectivity'])
        offsets = decode(data['offsets'])
        if not np.array_equal(offsets, np.arange(1, len(offsets) + 1) * 3):
            raise ValueError('source must contain triangles only')
        return raw, xyz, conn.reshape(-1, 3)
    return raw, xyz, None


def audit(report_path, surface_path, mesh_path, case_path, adjacent_label, pressure):
    report_raw = read(report_path)
    report = json.loads(report_raw)
    case_raw = read(case_path)
    case = json.loads(case_raw)
    surface_raw, surface, faces = arrays(surface_path, 'PolyData')
    mesh_raw, points, _ = arrays(mesh_path, 'UnstructuredGrid')
    sha = lambda raw: hashlib.sha256(raw).hexdigest()
    assert report['surface']['sha256'] == sha(surface_raw)
    assert case['coordinate_units'] == 'm' and math.isfinite(pressure) and pressure > 0
    meta = report['surface_interfaces']
    assert meta['schema'] == 'heart-labelmap-surface-interfaces-v1'
    assert meta['triangle_range_format'] == 'zero-based half-open [start,end)'
    seen, expected_ids, unknown_ids = set(), [], []
    groups = meta['groups'] + [{'triangle_ranges': meta['unclassified_triangle_ranges'], 'triangles': meta['unclassified_triangles'], 'adjacent_label': None}]
    for group in groups:
        ids = []
        for start, end in group['triangle_ranges']:
            assert isinstance(start, int) and isinstance(end, int) and 0 <= start < end <= len(faces)
            ids.extend(range(start, end))
        assert len(ids) == group['triangles'] and len(set(ids)) == len(ids)
        assert not seen.intersection(ids)
        seen.update(ids)
        if group['adjacent_label'] == adjacent_label:
            expected_ids.extend(ids)
        if group['adjacent_label'] is None:
            unknown_ids.extend(ids)
    assert len(seen) == len(faces) and expected_ids
    key = lambda xyz: tuple(sorted(tuple(float(x) for x in p) for p in xyz))
    expected = {key(surface[faces[i]]) for i in expected_ids}
    unknown = {key(surface[faces[i]]) for i in unknown_ids}
    actual, load_types = set(), set()
    for group in case['boundaries']:
        if group['type'] not in ('normal_traction', 'follower_pressure'):
            continue
        load_types.add(group['type'])
        if group['type'] == 'follower_pressure':
            assert case['schema'] in ('heart-native-neo-hookean-solid-case-v1', 'heart-native-transient-neo-hookean-solid-case-v1', 'heart-native-active-transient-solid-case-v1')
            assert group['pressure_pa'] == pressure, 'wrong follower-pressure sign'
        else:
            assert group['outward_pa'] == -pressure, 'wrong pressure sign or unexpected additional load'
        for face in group['faces']:
            assert len(face) == 3 and all(isinstance(i, int) and 0 <= i < len(points) for i in face)
            k = key(points[face])
            assert k not in actual
            actual.add(k)
    assert actual == expected, 'pressure facets differ from exact supplied-region interface'
    assert not actual.intersection(unknown), 'unclassified facets must not be pressure-loaded'
    xyz = surface[faces[expected_ids]]
    area = float(np.linalg.norm(np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]), axis=1).sum() / 2)
    declared = next(g['area_m2'] for g in meta['groups'] if g['adjacent_label'] == adjacent_label)
    assert math.isclose(area, declared, rel_tol=1e-12, abs_tol=1e-16), 'source interface area mismatch'
    assert len(load_types) == 1
    load_type = next(iter(load_types))
    load_metadata = ({'native_follower_pressure_pa': pressure} if load_type == 'follower_pressure'
                     else {'native_outward_traction_pa': -pressure})
    return {'schema': 'heart-label-interface-pressure-binding-audit-v1',
            'scope': 'independent coordinate-set source-interface/pressure binding; not anatomy or medical validation',
            'passed': True, 'adjacent_label': adjacent_label, 'positive_pressure_pa': pressure,
            'load_type': load_type, **load_metadata, 'exact_pressure_facets': len(actual),
            'source_interface_area_m2': area, 'unclassified_facets_pressure_loaded': 0,
            'report_sha256': sha(report_raw), 'surface_sha256': sha(surface_raw),
            'mesh_sha256': sha(mesh_raw), 'case_sha256': sha(case_raw), 'clinical_validation': False}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ['report', 'surface', 'mesh', 'case', 'output']:
        p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--adjacent-label', type=int, required=True)
    p.add_argument('--pressure-pa', type=float, required=True)
    a = p.parse_args()
    result = audit(a.report, a.surface, a.mesh, a.case, a.adjacent_label, a.pressure_pa)
    with a.output.open('x') as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write('\n')
    print(json.dumps({'passed': True, 'pressure_facets': result['exact_pressure_facets']}))


if __name__ == '__main__':
    main()
