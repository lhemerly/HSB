#!/usr/bin/env python3
"""Independently audit the generated pipe tetrahedra and shared interface."""
import argparse
from collections import Counter
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from vtk_inline_reference import InlineVtk


def triangle_key(vertices):
    return tuple(sorted(tuple(map(float, p)) for p in vertices))


def read_output(path):
    root = ET.parse(path).getroot()
    piece = root.find('./UnstructuredGrid/Piece')
    n, m = int(piece.get('NumberOfPoints')), int(piece.get('NumberOfCells'))
    point_node = piece.find('./Points/DataArray')
    nodes = {x.get('Name'): x for x in piece.findall('./Cells/DataArray')}
    points = np.fromstring(point_node.text, sep=' ').reshape(-1, 3)
    cells = np.fromstring(nodes['connectivity'].text, dtype=np.int64, sep=' ').reshape(-1, 4)
    offsets = np.fromstring(nodes['offsets'].text, dtype=np.int64, sep=' ')
    kinds = np.fromstring(nodes['types'].text, dtype=np.int64, sep=' ')
    if (points.shape != (n, 3) or cells.shape != (m, 4) or not np.isfinite(points).all()
            or not np.array_equal(offsets, 4 * np.arange(1, m + 1)) or not np.all(kinds == 10)
            or np.min(cells) < 0 or np.max(cells) >= n):
        raise ValueError('malformed tetrahedral output')
    return points, cells


def boundary_triangles(points, cells):
    faces = Counter()
    opposite = {}
    for a, b, c, d in cells:
        for face, other in (((a, b, c), d), ((a, b, d), c), ((a, c, d), b), ((b, c, d), a)):
            key = tuple(sorted(map(int, face)))
            faces[key] += 1
            opposite[key] = int(other)
    if not all(count in (1, 2) for count in faces.values()):
        raise ValueError('non-manifold tetrahedral face')
    boundary = {face: opposite[face] for face, count in faces.items() if count == 1}
    return boundary


def expected_interface(path):
    reader = InlineVtk(path.read_bytes())
    points = reader.array('Points').astype(float)
    conn = reader.array('Polys', 'connectivity').reshape(-1, 4)
    triangles = set()
    for quad in conn:
        vertices = points[quad]
        center = np.mean(np.asarray(sorted(map(tuple, vertices))), axis=0)
        for i in range(4):
            triangles.add(triangle_key((center, vertices[i], vertices[(i + 1) % 4])))
    if len(triangles) != 4 * len(conn):
        raise ValueError('duplicate interface triangle')
    return triangles


def audit_domain(root, output, domain):
    reader = InlineVtk((root / 'mesh' / domain / 'mesh-complete.mesh.vtu').read_bytes())
    original = reader.array('Points').astype(float)
    hexes = reader.array('Cells', 'connectivity').reshape(-1, 8).astype(np.int64)
    points, cells = read_output(output / (domain + '.vtu'))
    parents = json.loads((output / (domain + '-parents.json')).read_text())
    if len(parents) != len(points) or len(cells) != 24 * len(hexes):
        raise ValueError('wrong parent or tetrahedron count')
    if not np.array_equal(points[:len(original)], original):
        raise ValueError('original points changed')
    for i, (parent, kind) in enumerate(parents):
        if kind not in ('original', 'face', 'cell') or len(parent) != {'original': 1, 'face': 4, 'cell': 8}[kind]:
            raise ValueError('invalid parent record')
        coords = original[parent]
        expected = np.mean(np.asarray(sorted(map(tuple, coords))), axis=0) if kind == 'face' else np.mean(coords, axis=0)
        if not np.array_equal(points[i], expected):
            raise ValueError('point does not match parents')
    xyz = points[cells]
    determinants = np.linalg.det(xyz[:, 1:] - xyz[:, :1])
    if not np.all(np.isfinite(determinants)) or np.any(determinants <= 0):
        raise ValueError('nonpositive tetrahedron')
    # Every block of 24 tetrahedra must belong to its original hexahedron,
    # and each tetrahedron must contain the correct cell center, one face
    # center and two distinct adjacent original vertices.
    for i, hexahedron in enumerate(hexes):
        block = cells[24*i:24*(i+1)]
        center_indices = set(block[:, 0])
        if len(center_indices) != 1:
            raise ValueError('cell center mismatch')
        center = int(block[0, 0])
        if parents[center][1] != 'cell' or parents[center][0] != hexahedron.tolist():
            raise ValueError('cell parent mismatch')
        face_groups = Counter()
        face_edges = {}
        for cycle in ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4),
                      (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)):
            corners = [int(hexahedron[k]) for k in cycle]
            face_edges[frozenset(corners)] = {frozenset((corners[k], corners[(k + 1) % 4])) for k in range(4)}
        seen_edges = {}
        for _, face_id, a, b in block:
            face_parent, kind = parents[face_id]
            if kind != 'face' or a == b or a not in face_parent or b not in face_parent:
                raise ValueError('invalid face subdivision')
            if not set(face_parent) <= set(hexahedron):
                raise ValueError('face belongs to another cell')
            face_key = frozenset(face_parent)
            edge = frozenset((int(a), int(b)))
            if face_key not in face_edges or edge not in face_edges[face_key]:
                raise ValueError('non-edge tetrahedron')
            seen_edges.setdefault(face_key, set()).add(edge)
            face_groups[int(face_id)] += 1
        if len(face_groups) != 6 or any(count != 4 for count in face_groups.values()):
            raise ValueError('wrong face subdivision')
        if seen_edges != face_edges:
            raise ValueError('missing or duplicate face edge')
    boundary = boundary_triangles(points, cells)
    tagged = json.loads((output / (domain + '-boundary-tags.json')).read_text())
    names = {'start', 'end', 'interface'} if domain == 'fluid' else {'start', 'end', 'interface', 'outside'}
    if set(tagged) != names:
        raise ValueError('incorrect boundary tag names')
    all_tagged = set()
    for name, triangles in tagged.items():
        actual = set()
        for triangle in triangles:
            if len(triangle) != 3 or min(triangle) < 0 or max(triangle) >= len(points):
                raise ValueError('invalid tagged triangle')
            key = tuple(sorted(triangle))
            if key not in boundary or key in all_tagged:
                raise ValueError('boundary tag missing or duplicated')
            a, b, c = points[triangle]
            if np.dot(np.cross(b - a, c - a), points[boundary[key]] - a) >= 0:
                raise ValueError('boundary tag orientation not outward')
            all_tagged.add(key)
            actual.add(triangle_key((a, b, c)))
        expected = expected_interface(root / 'mesh' / domain / 'mesh-surfaces' / (name + '.vtp'))
        if actual != expected:
            raise ValueError('tag triangles do not match upstream surface')
    if all_tagged != boundary.keys():
        raise ValueError('boundary tags do not cover mesh')
    interface = expected_interface(root / 'mesh' / domain / 'mesh-surfaces/interface.vtp')
    boundary_coords = {triangle_key(points[list(face)]) for face in boundary}
    return boundary_coords, interface, {'points': len(points), 'tetrahedra': len(cells),
                                'boundary_triangles': len(boundary),
                                'minimum_six_volume': float(determinants.min()),
                                'volume_source_cubed': float(determinants.sum() / 6)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case_root', type=Path)
    parser.add_argument('output_directory', type=Path)
    parser.add_argument('new_report', type=Path)
    args = parser.parse_args()
    fluid_boundary, fluid_expected, fluid = audit_domain(args.case_root, args.output_directory, 'fluid')
    solid_boundary, solid_expected, solid = audit_domain(args.case_root, args.output_directory, 'solid')
    common = fluid_boundary & solid_boundary
    if common != fluid_expected or common != solid_expected:
        raise ValueError('triangulated fluid/solid interface mismatch')
    report = {'schema': 'heart-svmultiphysics-pipe-tetra-audit-v1', 'fluid': fluid,
              'solid': solid, 'matched_interface_triangles': len(common),
              'physical_units_verified': False, 'nonadjacent_overlap_certified': False,
              'scientific_acceptance': False}
    with args.new_report.open('x') as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write('\n')


if __name__ == '__main__':
    main()
