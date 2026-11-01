#!/usr/bin/env python3
"""Audit a zero-based triangular SMESH and TetGen output without modifying either."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np


def cross2(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def polygon_area(poly):
    if len(poly) < 3:
        return 0.0
    return abs(sum(cross2(poly[(i + 1) % len(poly)] - poly[i], poly[0] - poly[i]) for i in range(1, len(poly) - 1))) / 2


def triangle_overlap(first, second):
    poly = list(first)
    for i in range(3):
        a, b = second[i - 1], second[i]
        output = []
        for j, point in enumerate(poly):
            previous = poly[j - 1]
            dp, dq = cross2(b - a, previous - a), cross2(b - a, point - a)
            if (dp >= 0) != (dq >= 0):
                output.append(previous + (point - previous) * dp / (dp - dq))
            if dq >= 0:
                output.append(point)
        poly = output
        if not poly:
            break
    return polygon_area(poly)


def subdivision_check(original, nodes, missing, added):
    """Check changed boundary triangles cover the same planar parent facets."""
    if not missing:
        return {'preserved': not added, 'changed_parent_triangles': 0, 'maximum_plane_error_m': 0.0, 'maximum_relative_area_error': 0.0}
    if len(missing) > 10000 or len(added) > 20000 or len(missing) * len(added) > 2_000_000:
        return {'preserved': False, 'reason': 'boundary subdivision audit work limit'}
    parents, groups = [], []
    for ids in sorted(missing):
        v = original[list(ids)]
        u = v[1] - v[0]
        normal = np.cross(u, v[2] - v[0])
        area = np.linalg.norm(normal) / 2
        if area <= 0:
            return {'preserved': False, 'reason': 'zero-area parent facet'}
        u, normal = u / np.linalg.norm(u), normal / (2 * area)
        w = np.cross(normal, u)
        parent = np.column_stack(((v - v[0]) @ u, (v - v[0]) @ w))
        parents.append((v[0], u, w, normal, parent, area))
        groups.append([])
    max_plane = 0.0
    for ids in sorted(added):
        child = nodes[list(ids)]
        candidates = []
        for i, (origin, u, w, normal, parent, area) in enumerate(parents):
            delta = child - origin
            plane = float(np.max(np.abs(delta @ normal)))
            if plane > 1e-12:
                continue
            xy = np.column_stack((delta @ u, delta @ w))
            # Oriented half-plane distances scaled by the parent's area.
            sides = [cross2(parent[k] - parent[k - 1], xy - parent[k - 1]) for k in range(3)]
            if min(float(s.min()) for s in sides) >= -2 * area * 1e-7:
                candidates.append((i, xy, plane))
        if len(candidates) != 1:
            return {'preserved': False, 'reason': 'child has no unique containing parent facet'}
        i, xy, plane = candidates[0]
        if cross2(xy[1] - xy[0], xy[2] - xy[0]) < 0:
            xy = xy[[0, 2, 1]]
        groups[i].append(xy)
        max_plane = max(max_plane, plane)
    max_area_error = 0.0
    for (_, _, _, _, _, area), children in zip(parents, groups):
        error = abs(sum(polygon_area(p) for p in children) - area) / area
        max_area_error = max(max_area_error, error)
        if not children or error > 1e-7:
            return {'preserved': False, 'reason': 'child areas do not cover parent facet'}
        for i in range(len(children)):
            for j in range(i):
                if triangle_overlap(children[i], children[j]) > area * 1e-7:
                    return {'preserved': False, 'reason': 'child facets have overlapping interiors'}
    return {'preserved': True, 'changed_parent_triangles': len(missing), 'maximum_plane_error_m': max_plane, 'maximum_relative_area_error': max_area_error}


def rows(path):
    if path.stat().st_size > 200_000_000:
        raise ValueError('input exceeds audit size limit')
    for line in path.read_text().splitlines():
        words = line.split('#', 1)[0].split()
        if words:
            yield words


def points(lines, header):
    count, dim, attrs, markers = map(int, header)
    if not 4 <= count <= 1_000_000 or dim != 3 or attrs != 0 or markers not in (0, 1):
        raise ValueError('unsupported node header')
    out = np.empty((count, 3))
    seen = np.zeros(count, dtype=bool)
    for _ in range(count):
        row = next(lines)
        i = int(row[0])
        if len(row) != 4 + markers or not 0 <= i < count or seen[i]:
            raise ValueError('unsupported or duplicate point identifier')
        out[i] = list(map(float, row[1:4]))
        seen[i] = True
    if not np.isfinite(out).all():
        raise ValueError('nonfinite point')
    return out


def audit(surface_path, prefix):
    src = iter(rows(surface_path))
    original = points(src, next(src))
    count, markers = map(int, next(src))
    if not 4 <= count <= 5_000_000 or markers:
        raise ValueError('unsupported SMESH facets')
    triangles = np.empty((count, 3), dtype=np.int64)
    for i in range(count):
        row = next(src)
        if len(row) != 4 or row[0] != '3':
            raise ValueError('SMESH facet must be a triangle')
        triangles[i] = list(map(int, row[1:]))
    if next(src) != ['0'] or next(src) != ['0'] or list(src):
        raise ValueError('holes, regions or extra records are unsupported by this audit')
    if triangles.min() < 0 or triangles.max() >= len(original):
        raise ValueError('source facet index out of range')
    node_path, ele_path, face_path = [Path(str(prefix) + suffix) for suffix in ('.node', '.ele', '.face')]
    lines = iter(rows(node_path))
    nodes = points(lines, next(lines))
    if list(lines):
        raise ValueError('extra node records')
    lines = iter(rows(ele_path))
    count, width, attrs = map(int, next(lines))
    if not 1 <= count <= 5_000_000 or width != 4 or attrs != 0:
        raise ValueError('unsupported tetrahedron header')
    cells = np.empty((count, 4), dtype=np.int64)
    seen = np.zeros(count, dtype=bool)
    for _ in range(count):
        row = next(lines)
        i = int(row[0])
        if len(row) != 5 or not 0 <= i < count or seen[i]:
            raise ValueError('invalid tetrahedron record')
        cells[i] = list(map(int, row[1:]))
        seen[i] = True
    if list(lines) or cells.min() < 0 or cells.max() >= len(nodes):
        raise ValueError('invalid tetrahedron connectivity')
    vertices = nodes[cells]
    determinants = np.einsum('ij,ij->i', vertices[:, 1] - vertices[:, 0], np.cross(vertices[:, 2] - vertices[:, 0], vertices[:, 3] - vertices[:, 0]))
    signed_volumes = determinants / 6
    shift = original.mean(axis=0)
    corners = original[triangles] - shift
    surface_volume = float(np.einsum('ij,ij->i', corners[:, 0], np.cross(corners[:, 1], corners[:, 2])).sum() / 6)
    tet_volume = float(signed_volumes.sum())
    faces = np.concatenate([cells[:, [0, 1, 2]], cells[:, [0, 1, 3]], cells[:, [0, 2, 3]], cells[:, [1, 2, 3]]])
    unique, multiplicity = np.unique(np.sort(faces, axis=1), axis=0, return_counts=True)
    boundary = {tuple(face) for face in unique[multiplicity == 1]}
    lines = iter(rows(face_path))
    face_count, markers = map(int, next(lines))
    if not 1 <= face_count <= 10_000_000 or markers not in (0, 1):
        raise ValueError('unsupported boundary face header')
    reported = set()
    for _ in range(face_count):
        row = next(lines)
        if len(row) != 4 + markers:
            raise ValueError('invalid boundary face')
        ids = tuple(sorted(map(int, row[1:4])))
        if len(set(ids)) != 3 or min(ids) < 0 or max(ids) >= len(nodes):
            raise ValueError('invalid boundary connectivity')
        reported.add(ids)
    if list(lines) or len(reported) != face_count:
        raise ValueError('extra or duplicate boundary records')
    original_faces = {tuple(sorted(face)) for face in triangles}
    point_delta = float(np.max(np.abs(nodes[:len(original)] - original))) if len(nodes) >= len(original) else None
    relative_volume_error = abs(tet_volume - surface_volume) / abs(surface_volume) if surface_volume else None
    coverage = subdivision_check(original, nodes, original_faces - boundary, boundary - original_faces) if point_delta == 0.0 else {'preserved': False, 'reason': 'source points changed'}
    maximum_edge = np.max(np.stack([np.linalg.norm(vertices[:, i] - vertices[:, j], axis=1) for i in range(4) for j in range(i)]), axis=0)
    scaled_determinants = np.divide(determinants, maximum_edge ** 3, out=np.zeros_like(determinants), where=maximum_edge > 0)
    checks = {'positive_finite_tetrahedra': bool(np.isfinite(signed_volumes).all() and np.all(signed_volumes > 0)),
              'manifold_tetrahedral_faces': bool(np.all(multiplicity <= 2)),
              'boundary_file_matches_tetrahedra': reported == boundary,
              'source_vertices_unchanged': point_delta == 0.0,
              'boundary_geometry_preserved_by_subdivision': coverage['preserved'],
              'within_heart_default_relative_determinant_limit': bool(np.all(scaled_determinants > 1e-12)),
              'relative_volume_error_within_1e_minus_8': relative_volume_error is not None and relative_volume_error <= 1e-8,
              'within_heart_preview_size_limits': len(nodes) <= 5000 and len(cells) <= 25000}
    files = [surface_path, node_path, ele_path, face_path]
    return {'scope': 'geometric and size checks only; no anatomical, mechanical or clinical validation',
            'sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
            'input_points': len(original), 'input_triangles': len(triangles), 'mesh_points': len(nodes), 'mesh_tetrahedra': len(cells),
            'boundary_faces': len(boundary), 'missing_source_triangles': len(original_faces - boundary), 'new_boundary_triangles': len(boundary - original_faces),
            'source_triangles_preserved_exactly': boundary == original_faces,
            'source_point_max_component_change_m': point_delta, 'signed_surface_volume_m3': surface_volume,
            'signed_tetrahedron_volume_m3': tet_volume, 'relative_volume_error': relative_volume_error,
            'minimum_signed_tetrahedron_volume_m3': float(signed_volumes.min()),
            'minimum_determinant_over_maximum_edge_cubed': float(scaled_determinants.min()),
            'tetrahedra_with_determinant_over_maximum_edge_cubed_below_1e_minus_8': int(np.count_nonzero(scaled_determinants < 1e-8)),
            'tetrahedra_at_or_below_heart_default_1e_minus_12': int(np.count_nonzero(scaled_determinants <= 1e-12)),
            'boundary_subdivision_audit': coverage, 'checks': checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('surface', type=Path)
    parser.add_argument('mesh_prefix', type=Path, help='prefix before .node/.ele/.face')
    args = parser.parse_args()
    result = audit(args.surface, args.mesh_prefix)
    print(json.dumps(result, indent=2, allow_nan=False))
    if not all(result['checks'].values()):
        sys.exit(1)


if __name__ == '__main__':
    main()
