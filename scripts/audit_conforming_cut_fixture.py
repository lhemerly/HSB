#!/usr/bin/env python3
"""Independent scalar topology and P1 audit of the synthetic cube export."""
import argparse
from collections import Counter
import hashlib
import itertools
import json
import math
from pathlib import Path

POINTS = [(0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.),
          (0., 0., 1.), (1., 0., 1.), (1., 1., 1.), (0., 1., 1.)]
CELLS = [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6),
         (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]
VALUES = [3., -1., 4., 1., 5., -9., 2., 6.]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def volume(p):
    return abs(dot(sub(p[1], p[0]), cross(sub(p[2], p[0]), sub(p[3], p[0])))) / 6.


def area(p):
    v = cross(sub(p[1], p[0]), sub(p[2], p[0]))
    return math.sqrt(dot(v, v)) / 2.


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('fixture', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    groups = {side: {'v': {}, 'c': {}, 'b': {}} for side in ('positive', 'negative')}
    for line in args.fixture.read_text().splitlines():
        items = line.split()
        if len(items) < 4 or items[0] not in ('v', 'c', 'b') or items[1] not in groups:
            raise ValueError('invalid fixture row')
        kind, side, index = items[0], items[1], int(items[2])
        if index in groups[side][kind]:
            raise ValueError('duplicate fixture index')
        groups[side][kind][index] = items[3:]
    original_count = Counter(tuple(sorted(face)) for cell in CELLS for face in itertools.combinations(cell, 3))
    original_boundary = sorted(face for face, n in original_count.items() if n == 1)
    parent_volume = [0.] * len(CELLS); parent_integral = [0.] * len(CELLS)
    boundary_area = [0.] * len(original_boundary); cap_sets = {}; side_volume = {}
    max_vertex_error = 0.; max_cell_error = 0.; max_field_error = 0.
    for side, group in groups.items():
        for entries in group.values():
            if sorted(entries) != list(range(len(entries))):
                raise ValueError('noncontiguous output indices')
        vertices = {}; values = {}; supports = {}
        for i, row in group['v'].items():
            xyz = tuple(map(float, row[:3])); kind = row[3]
            if not all(map(math.isfinite, xyz)):
                raise ValueError('nonfinite vertex')
            if kind == 'o' and len(row) == 5:
                index = int(row[4]); weights = {index: 1.}
            elif kind == 'e' and len(row) == 7:
                lo, hi, fraction = int(row[4]), int(row[5]), float(row[6])
                if not (0 <= lo < hi < len(POINTS) and 0 < fraction < 1):
                    raise ValueError('bad edge source')
                weights = {lo: 1-fraction, hi: fraction}
            elif kind == 'i' and len(row) == 9:
                parent = int(row[4]); w = list(map(float, row[5:]))
                if not 0 <= parent < len(CELLS) or any(x < 0 or not math.isfinite(x) for x in w) or abs(sum(w)-1) > 1e-13:
                    raise ValueError('bad interior source')
                weights = dict(zip(CELLS[parent], w))
            else:
                raise ValueError('invalid source')
            expected = tuple(sum(POINTS[j][k]*w for j, w in weights.items()) for k in range(3))
            error = max(abs(x-y) for x, y in zip(xyz, expected)); max_vertex_error = max(max_vertex_error, error)
            if error > 1e-13 or (sum(xyz) - 1.37) * (1 if side == 'positive' else -1) < -1e-13:
                raise ValueError('vertex correspondence or side mismatch')
            vertices[i] = xyz; values[i] = sum(VALUES[j]*w for j, w in weights.items()); supports[i] = set(weights)
        faces = Counter(); owner = {}; side_volume[side] = 0.
        for i, row in group['c'].items():
            if len(row) != 5:
                raise ValueError('invalid cell row')
            cell = tuple(map(int, row[:4])); parent = int(row[4])
            if len(set(cell)) != 4 or not 0 <= parent < len(CELLS) or any(v not in vertices for v in cell):
                raise ValueError('invalid cell')
            if any(not supports[v].issubset(CELLS[parent]) for v in cell):
                raise ValueError('cell source mismatch')
            v = volume([vertices[j] for j in cell])
            if not math.isfinite(v) or v <= 0:
                raise ValueError('degenerate cell')
            side_volume[side] += v; parent_volume[parent] += v
            parent_integral[parent] += v * sum(values[j] for j in cell) / 4
            for face in itertools.combinations(cell, 3):
                key = tuple(sorted(face)); faces[key] += 1; owner[key] = parent
        if any(n not in (1, 2) for n in faces.values()):
            raise ValueError('nonmanifold face')
        expected_boundary = {key for key, n in faces.items() if n == 1}
        reported = set(); cap_sets[side] = set()
        for row in group['b'].values():
            face = tuple(map(int, row[:3])); key = tuple(sorted(face))
            if key in reported or key not in expected_boundary:
                raise ValueError('boundary topology mismatch')
            reported.add(key); points = [vertices[j] for j in face]
            if row[3] == 'cap' and len(row) == 4:
                if any(abs(sum(point)-1.37) > 1e-13 for point in points):
                    raise ValueError('cap is not planar')
                direction = dot(cross(sub(points[1], points[0]), sub(points[2], points[0])), (1., 1., 1.))
                if direction * (1 if side == 'negative' else -1) <= 0:
                    raise ValueError('cap orientation mismatch')
                cap_sets[side].add(tuple(sorted(points)))
            elif row[3] == 'o' and len(row) == 5:
                index = int(row[4]); original = original_boundary[index]
                if any(not supports[v].issubset(original) for v in face) or not set(original).issubset(CELLS[owner[key]]):
                    raise ValueError('boundary provenance mismatch')
                boundary_area[index] += area(points)
            else:
                raise ValueError('invalid boundary source')
        if reported != expected_boundary:
            raise ValueError('incomplete boundary listing')
    if not cap_sets['positive'] or cap_sets['positive'] != cap_sets['negative']:
        raise ValueError('cap triangulations differ')
    for i, cell in enumerate(CELLS):
        original_volume = volume([POINTS[v] for v in cell]); expected_integral = original_volume * sum(VALUES[v] for v in cell) / 4
        max_cell_error = max(max_cell_error, abs(parent_volume[i]-original_volume))
        max_field_error = max(max_field_error, abs(parent_integral[i]-expected_integral))
    for face, observed in zip(original_boundary, boundary_area):
        if abs(observed - area([POINTS[v] for v in face])) > 1e-12:
            raise ValueError('boundary area mismatch')
    negative = (1.37**3 - 3*(1.37-1)**3)/6
    if max_vertex_error > 1e-13 or max_cell_error > 1e-12 or max_field_error > 1e-12 or abs(side_volume['negative']-negative) > 1e-12 or abs(side_volume['positive']-(1-negative)) > 1e-12:
        raise ValueError('volume or P1 conservation mismatch')
    report = {'schema': 'conforming-cut-cube-audit-v1', 'status': 'passed', 'clinical_validation': False,
              'fixture_sha256': sha(args.fixture), 'audit_script_sha256': sha(Path(__file__)),
              'side_volumes': side_volume, 'cap_triangles': len(cap_sets['positive']),
              'max_vertex_error_m': max_vertex_error, 'max_parent_volume_error_m3': max_cell_error,
              'max_parent_p1_integral_error': max_field_error,
              'counts': {side: {kind: len(entries) for kind, entries in group.items()} for side, group in groups.items()}}
    with args.output.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False); out.write('\n')


if __name__ == '__main__':
    main()
