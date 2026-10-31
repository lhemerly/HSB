#!/usr/bin/env python3
"""Convert the pinned svMultiPhysics pipe's hexes to conforming tetrahedra.

Geometry preparation only: no inferred units, pressure field, or FSI result.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from vtk_inline_reference import InlineVtk

EXPECTED = {
    'fluid/mesh-complete.mesh.vtu': 'bff21b54094fe528e6f7cd9b57dafc5863b530e112e08f8a62a04431ec14a7a3',
    'solid/mesh-complete.mesh.vtu': '2527472b08ece18c95175c0661ca838f90ac8b97406d0c1c77459e94df620fe7',
    'fluid/mesh-surfaces/interface.vtp': '4c4a25e331d2c3ccbfa2ffcdd52e0ebbd37a8045989bec9abd7b2c0ed775e2b8',
    'solid/mesh-surfaces/interface.vtp': '9302a80f392f30ae07b98d0048cb7ad85f2fd3fcb0a86dbe50def69ba5a6cafc',
    'fluid/mesh-surfaces/start.vtp': 'd90d5fb5ce21d0889b27fd0a592aafa6121d19047bebd801710caf5cba6fb48a',
    'fluid/mesh-surfaces/end.vtp': '57511367796bab30c07b3b5dbd3b6ec596e433cb1aae2afe763f05ab357655bf',
    'solid/mesh-surfaces/start.vtp': '9c679e42882a1a2db6382133d896879e84468058870863e670fc31212d4e29c2',
    'solid/mesh-surfaces/end.vtp': 'abb10cc3c374742b481031050fd6ceb2af30b8a14bd5627d89f930a4df01708a',
    'solid/mesh-surfaces/outside.vtp': '29c18dc6c30b33a98016c3df4038433430307f05bc5fd3d2d39469b4a3d4bb63',
}

# Cyclic, outward-oriented VTK hexahedron faces.
FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
         (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
SIGNS = np.array(((-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1),
                  (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)), dtype=float)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def coord_key(points):
    return tuple(sorted(tuple(map(float, p)) for p in points))


def edges_key(points):
    vertices = [tuple(map(float, p)) for p in points]
    return frozenset(tuple(sorted((vertices[i], vertices[(i + 1) % 4]))) for i in range(4))


def read_volume(path):
    reader = InlineVtk(path.read_bytes())
    points = reader.array('Points').astype(np.float64)
    conn = reader.array('Cells', 'connectivity')
    offsets = reader.array('Cells', 'offsets')
    types = reader.array('Cells', 'types')
    count = int(reader.piece.attrib['NumberOfCells'])
    if (points.shape != (int(reader.piece.attrib['NumberOfPoints']), 3)
            or conn.size != 8 * count or not np.array_equal(offsets, np.arange(1, count + 1) * 8)
            or not np.all(types == 12) or np.min(conn) < 0 or np.max(conn) >= len(points)):
        raise ValueError('expected bounded VTK hexahedron volume')
    cells = conn.reshape(-1, 8).astype(np.int64)
    if len({tuple(p) for p in points}) != len(points) or any(len(set(row)) != 8 for row in cells):
        raise ValueError('duplicate point or cell vertex')
    return points, cells


def read_interface(path):
    reader = InlineVtk(path.read_bytes())
    points = reader.array('Points').astype(np.float64)
    conn = reader.array('Polys', 'connectivity')
    offsets = reader.array('Polys', 'offsets')
    count = int(reader.piece.attrib['NumberOfPolys'])
    if (conn.size != 4 * count or not np.array_equal(offsets, np.arange(1, count + 1) * 4)
            or np.min(conn) < 0 or np.max(conn) >= len(points)):
        raise ValueError('expected quadrilateral interface')
    faces = {coord_key(points[row]): edges_key(points[row]) for row in conn.reshape(-1, 4)}
    if len(faces) != count:
        raise ValueError('duplicate interface face')
    return faces


def gauss_volume(points, cells):
    """Independent 2x2x2 quadrature of trilinear VTK hex Jacobians."""
    xyz = points[cells]
    volume = 0.0
    signs = []
    for a in (-1 / np.sqrt(3), 1 / np.sqrt(3)):
        for b in (-1 / np.sqrt(3), 1 / np.sqrt(3)):
            for c in (-1 / np.sqrt(3), 1 / np.sqrt(3)):
                deriv = np.column_stack((
                    SIGNS[:, 0] * (1 + SIGNS[:, 1] * b) * (1 + SIGNS[:, 2] * c),
                    SIGNS[:, 1] * (1 + SIGNS[:, 0] * a) * (1 + SIGNS[:, 2] * c),
                    SIGNS[:, 2] * (1 + SIGNS[:, 0] * a) * (1 + SIGNS[:, 1] * b),
                )) / 8
                det = np.linalg.det(np.einsum('nvi,vj->nij', xyz, deriv))
                if not np.all(np.isfinite(det)) or np.any(det <= 0):
                    raise ValueError('invalid hexahedral Gauss Jacobian')
                signs.append(float(np.min(det)))
                volume += float(det.sum())
    return volume, min(signs)


def subdivide(points, cells):
    vertices = [p.copy() for p in points]
    face_nodes = {}
    face_counts = {}
    face_coords = {}
    face_edges = {}
    face_orders = {}
    parents = [([i], 'original') for i in range(len(points))]
    tets = []
    minimum_six_volume = float('inf')
    for row in cells:
        center_id = len(vertices)
        vertices.append(np.mean(points[row], axis=0))
        parents.append((row.tolist(), 'cell'))
        signs = []
        pending = []
        for face in FACES:
            ids = tuple(int(row[j]) for j in face)
            key = tuple(sorted(ids))
            face_counts[key] = face_counts.get(key, 0) + 1
            if face_counts[key] > 2:
                raise ValueError('non-manifold hexahedral face')
            if key not in face_nodes:
                face_nodes[key] = len(vertices)
                # Sort by coordinates so the separate fluid/solid meshes agree bit-for-bit.
                order = sorted(key, key=lambda i: tuple(points[i]))
                vertices.append(np.mean(points[order], axis=0))
                parents.append((list(key), 'face'))
                face_coords[key] = coord_key(points[list(key)])
                face_edges[key] = edges_key(points[list(ids)])
                face_orders[key] = ids
            elif face_edges[key] != edges_key(points[list(ids)]):
                raise ValueError('inconsistent shared face cycle')
            face_id = face_nodes[key]
            for i in range(4):
                a, b = ids[i], ids[(i + 1) % 4]
                p, q, x, y = (vertices[j] for j in (center_id, face_id, a, b))
                six_volume = float(np.dot(q - p, np.cross(x - p, y - p)))
                if not np.isfinite(six_volume) or abs(six_volume) < 1e-18:
                    raise ValueError('degenerate tetrahedron')
                if i == 0 and face_counts[key] == 1 and six_volume < 0:
                    face_orders[key] = tuple(reversed(ids))
                signs.append(np.sign(six_volume))
                pending.append((center_id, face_id, a, b, six_volume))
                minimum_six_volume = min(minimum_six_volume, abs(six_volume))
        if min(signs) != max(signs):
            raise ValueError('inconsistent cell orientation or non-star-shaped hex')
        for center, face, a, b, signed in pending:
            tets.append((center, face, a, b) if signed > 0 else (center, face, b, a))
    boundary = {face_coords[k]: (k, face_nodes[k], face_edges[k], face_orders[k]) for k, count in face_counts.items() if count == 1}
    if len(boundary) != sum(count == 1 for count in face_counts.values()):
        raise ValueError('coincident boundary faces')
    return np.asarray(vertices), np.asarray(tets, dtype=np.int64), boundary, parents, minimum_six_volume


def write_vtu(path, points, cells):
    with path.open('x') as f:
        f.write(f'<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian"><UnstructuredGrid><Piece NumberOfPoints="{len(points)}" NumberOfCells="{len(cells)}"><Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">\n')
        np.savetxt(f, points, fmt='%.17g')
        f.write('</DataArray></Points><Cells><DataArray type="Int64" Name="connectivity" format="ascii">\n')
        np.savetxt(f, cells, fmt='%d')
        f.write('</DataArray><DataArray type="Int64" Name="offsets" format="ascii">\n')
        np.savetxt(f, 4 * np.arange(1, len(cells) + 1), fmt='%d')
        f.write('</DataArray><DataArray type="UInt8" Name="types" format="ascii">\n')
        np.savetxt(f, np.full(len(cells), 10), fmt='%d')
        f.write('</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case_root', type=Path)
    parser.add_argument('new_output_directory', type=Path)
    args = parser.parse_args()
    mesh = args.case_root / 'mesh'
    for name, expected in EXPECTED.items():
        if digest(mesh / name) != expected:
            raise ValueError('upstream source hash mismatch: ' + name)
    args.new_output_directory.mkdir(parents=True, exist_ok=False)
    domains = {}
    receipt = {'schema': 'heart-svmultiphysics-pipe-tetra-v1', 'source_sha256': EXPECTED,
               'units': 'unchanged source units, physical units unverified',
               'scientific_acceptance': False, 'domains': {}}
    for domain in ('fluid', 'solid'):
        points, cells = read_volume(mesh / domain / 'mesh-complete.mesh.vtu')
        gauss, min_jac = gauss_volume(points, cells)
        vertices, tets, boundary, parents, min_six = subdivide(points, cells)
        tet_xyz = vertices[tets]
        tet_volume = float(np.linalg.det(tet_xyz[:, 1:] - tet_xyz[:, :1]).sum() / 6)
        error = abs(tet_volume - gauss) / gauss
        if error > 1e-10:
            raise ValueError('tetrahedral and isoparametric volumes differ')
        names = ('start', 'end', 'interface') if domain == 'fluid' else ('start', 'end', 'interface', 'outside')
        surfaces = {name: read_interface(mesh / domain / 'mesh-surfaces' / (name + '.vtp')) for name in names}
        seen = set()
        tags = {}
        for name, faces in surfaces.items():
            if not faces.keys() <= boundary.keys() or seen & faces.keys():
                raise ValueError('missing or overlapping boundary surface')
            if any(boundary[key][2] != edges for key, edges in faces.items()):
                raise ValueError('surface face cycle differs from volume boundary')
            seen.update(faces)
            triangles = []
            for key in sorted(faces):
                _, face_id, _, cycle = boundary[key]
                triangles.extend([[face_id, cycle[i], cycle[(i + 1) % 4]] for i in range(4)])
            tags[name] = triangles
        if seen != boundary.keys():
            raise ValueError('boundary surfaces do not cover volume')
        interface = surfaces['interface']
        path = args.new_output_directory / (domain + '.vtu')
        write_vtu(path, vertices, tets)
        # Parent indices allow later interpolation without inventing field units.
        parent_path = args.new_output_directory / (domain + '-parents.json')
        parent_path.write_text(json.dumps(parents, separators=(',', ':')) + '\n')
        tags_path = args.new_output_directory / (domain + '-boundary-tags.json')
        tags_path.write_text(json.dumps(tags, separators=(',', ':')) + '\n')
        domains[domain] = (vertices, boundary, interface)
        receipt['domains'][domain] = {'original_points': len(points), 'original_hexes': len(cells),
            'points': len(vertices), 'tetrahedra': len(tets), 'boundary_quads': len(boundary),
            'interface_quads': len(interface), 'gauss_volume_source_cubed': gauss,
            'tetra_volume_source_cubed': tet_volume, 'relative_volume_difference': error,
            'minimum_gauss_jacobian': min_jac, 'minimum_six_tetra_volume': min_six,
            'vtu_sha256': digest(path), 'parents_sha256': digest(parent_path),
            'boundary_tags_sha256': digest(tags_path),
            'boundary_tag_triangles': {name: len(triangles) for name, triangles in tags.items()}}
    fvertices, fboundary, finterface = domains['fluid']
    svertices, sboundary, sinterface = domains['solid']
    shared = set(fboundary) & set(sboundary)
    if shared != finterface.keys() or shared != sinterface.keys():
        raise ValueError('fluid/solid boundary intersection differs from interface surfaces')
    for key in shared:
        if not np.array_equal(fvertices[fboundary[key][1]], svertices[sboundary[key][1]]):
            raise ValueError('interface face centers differ')
        if fboundary[key][2] != sboundary[key][2]:
            raise ValueError('fluid and solid interface edge cycles differ')
    receipt['shared_interface_quads'] = len(shared)
    receipt['shared_interface_triangles'] = 4 * len(shared)
    (args.new_output_directory / 'receipt.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
