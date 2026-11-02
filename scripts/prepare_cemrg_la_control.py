#!/usr/bin/env python3
"""Prepare a source-preserving CT-derived LA geometry control (development only).

This is not the published nonlinear four-chamber simulation: it isolates tag 3,
fixes all interfaces with removed tissue and applies a 1 Pa endocardial pressure
to arbitrary isotropic E=100 kPa, nu=0.3 material. No exam identity is invented.
CARP points are micrometres; axes are retained without claiming patient LPS.
"""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import stat
import zipfile

import numpy as np

ARCHIVE_BYTES = 252624665
ARCHIVE_SHA256 = '64ec70dd26b1c31dac10c8af2e04b6206e13c607593124e1357cd8a6db947f24'
PREFIX = 'CTW6MAJL/'
BASE = PREFIX + 'myocardium_AV_FEC_BB_lvrv'
FACE_SLOTS = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])


def sha(data):
    return hashlib.sha256(data).hexdigest()


def points(data):
    first, rest = data.split(b'\n', 1)
    count = int(first)
    if not 4 <= count <= 400000:
        raise ValueError('point count outside this control budget')
    result = np.loadtxt(io.BytesIO(rest), dtype=np.float64, ndmin=2)
    if result.shape != (count, 3) or not np.isfinite(result).all():
        raise ValueError('invalid CARP point rows')
    return result * 1e-6


def indices(data, kind, width, maximum):
    first, rest = data.split(b'\n', 1)
    count = int(first)
    if not 0 < count <= maximum:
        raise ValueError('element/surface count outside this control budget')
    rows = rest.splitlines()
    if len(rows) != count or any(len(row.split()) != width + 1 or
                                 row.split()[0] != kind for row in rows):
        raise ValueError('unexpected CARP row kind or width')
    result = np.loadtxt(io.BytesIO(rest), dtype=np.int64,
                        usecols=tuple(range(1, width + 1)), ndmin=2)
    if result.shape != (count, width) or np.any(result < 0):
        raise ValueError('invalid CARP indices/tags')
    return result


def keys(faces):
    ordered = np.ascontiguousarray(np.sort(faces.astype(np.uint32), axis=1))
    return ordered.view(np.dtype((np.void, 12))).reshape(-1)


def select_la(p, cells, tags, endo):
    if (cells.shape != (len(tags), 4) or len(p) > 400000 or
            np.any(cells < 0) or cells.max() >= len(p) or
            np.any(endo < 0) or endo.max() >= len(p)):
        raise ValueError('mesh/surface indices outside source')
    selected = np.flatnonzero(tags == 3)
    if not 0 < len(selected) <= 500000:
        raise ValueError('LA outside native control cell budget')
    c = cells[selected]
    if len(np.unique(np.sort(c, axis=1), axis=0)) != len(c):
        raise ValueError('duplicate selected tetrahedra')
    faces = c[:, FACE_SLOTS].reshape(-1, 3)
    face_keys = keys(faces)
    _, first, counts = np.unique(face_keys, return_index=True, return_counts=True)
    if np.any(counts > 2):
        raise ValueError('nonmanifold LA face')
    boundary = faces[first[counts == 1]]
    boundary_keys = keys(boundary)
    rest = cells[tags != 3]
    cut = np.isin(boundary_keys, keys(rest[:, FACE_SLOTS].reshape(-1, 3)))
    pressure = np.isin(boundary_keys, keys(endo))
    if np.any(cut & pressure) or not np.any(cut) or not np.any(pressure):
        raise ValueError('missing or overlapping cut support/endocardial load')
    ids = np.unique(c)
    if len(ids) > 100000:
        raise ValueError('LA outside native control vertex budget')
    mapping = np.full(len(p), -1, dtype=np.int64)
    mapping[ids] = np.arange(len(ids))
    return {'points': p[ids], 'cells': mapping[c], 'source_vertex_ids': ids,
            'source_cell_ids': selected, 'fixed': mapping[boundary[cut]],
            'pressure': mapping[boundary[pressure]], 'boundary_faces': len(boundary),
            'free_faces': int(np.sum(~cut & ~pressure)),
            'source_endo_faces': len(endo),
            'source_endo_faces_selected': int(np.sum(pressure))}


def mesh_xml(model):
    p, c = model['points'], model['cells']
    def array(name, dtype, values, components=1):
        text = ' '.join(format(float(x), '.17g') if dtype == 'Float64' else str(int(x))
                        for x in np.asarray(values).ravel())
        return (f'<DataArray Name="{name}" type="{dtype}" '
                f'NumberOfComponents="{components}" format="ascii">{text}</DataArray>')
    return ('<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">'
            f'<UnstructuredGrid><Piece NumberOfPoints="{len(p)}" NumberOfCells="{len(c)}">'
            '<PointData>' + array('source_vertex_id', 'Int32', model['source_vertex_ids']) +
            '</PointData><CellData>' + array('source_cell_id', 'Int32', model['source_cell_ids']) +
            '</CellData><Points>' + array('coordinates', 'Float64', p, 3) +
            '</Points><Cells>' + array('connectivity', 'Int32', c) +
            array('offsets', 'Int32', np.arange(1, len(c) + 1) * 4) +
            array('types', 'UInt8', np.full(len(c), 10)) +
            '</Cells></Piece></UnstructuredGrid></VTKFile>\n').encode()


def prepare(archive, output, face_complex=False):
    if archive.stat().st_size != ARCHIVE_BYTES:
        raise ValueError('incomplete or different source archive')
    raw = archive.read_bytes()
    if sha(raw) != ARCHIVE_SHA256:
        raise ValueError('source archive SHA-256 mismatch')
    sources = {}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        members = z.infolist()
        if (len(members) != 61 or sum(i.file_size for i in members) > 700000000 or
                len({i.filename for i in members}) != len(members)):
            raise ValueError('unexpected archive inventory')
        for item in members:
            path = PurePosixPath(item.filename)
            if (path.is_absolute() or '..' in path.parts or
                    not item.filename.startswith(PREFIX) or
                    stat.S_ISLNK(item.external_attr >> 16)):
                raise ValueError('unsupported archive member')
        for name in [BASE + '.pts', BASE + '.elem', PREFIX + 'LA_endo.surf']:
            sources[name] = z.read(name)  # ZipFile checks each read member CRC.
    p = points(sources[BASE + '.pts'])
    e = indices(sources[BASE + '.elem'], b'Tt', 5, 2000000)
    s = indices(sources[PREFIX + 'LA_endo.surf'], b'Tr', 3, 200000)
    model = select_la(p, e[:, :4], e[:, 4], s)
    boundary = model['cells'][:, FACE_SLOTS].reshape(-1, 3)
    u, n = np.unique(keys(boundary), return_counts=True)
    exterior = np.sort(boundary, axis=1)[np.isin(keys(boundary), u[n == 1])]
    edges = np.sort(exterior[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    _, incidences = np.unique(edges, axis=0, return_counts=True)
    irregular_edges = int(np.sum(incidences != 2))
    if irregular_edges and not face_complex:
        raise ValueError('source LA boundary has singular edges; manifold admission cannot accept it; explicit --solid-face-complex is required for that separate research contract')
    mesh = mesh_xml(model)
    if len(mesh) > 100000000:
        raise ValueError('converted mesh outside native input budget')
    case = {'schema': ('heart-native-solid-face-complex-v1' if face_complex else
                       'heart-native-solid-case-v1'), 'mesh': 'mesh.vtu',
            'coordinate_units': 'm', 'young_modulus_pa': 100000., 'poisson_ratio': .3,
            'boundaries': [
                {'type': 'zero_displacement', 'directions': [True, True, True],
                 'faces': model['fixed'].tolist()},
                {'type': 'normal_traction', 'outward_pa': -1.,
                 'faces': model['pressure'].tolist()}]}
    case_bytes = (json.dumps(case, separators=(',', ':'), allow_nan=False) + '\n').encode()
    receipt = {'schema': 'heart-cemrg-la-control-preparation-v1',
               'source_doi': '10.5281/zenodo.19351401', 'source_case': 'CTW6MAJL',
               'source_license': 'CC-BY-4.0', 'archive_sha256': ARCHIVE_SHA256,
               'source_files': [{'file': name, 'bytes': len(data), 'sha256': sha(data)}
                                for name, data in sources.items()],
               'source_vertices': len(p), 'source_tetrahedra': len(e),
               'selected_tag': 3, 'selected_region': 'LA',
               'vertices': len(model['points']), 'tetrahedra': len(model['cells']),
               'boundary_faces': model['boundary_faces'],
               'fixed_interface_faces': len(model['fixed']),
               'pressure_faces': len(model['pressure']), 'free_faces': model['free_faces'],
               'source_endo_faces': model['source_endo_faces'],
               'case_schema': case['schema'],
               'boundary_edges_without_two_faces': irregular_edges,
               'maximum_boundary_faces_per_edge': int(incidences.max()),
               'preparer_sha256': sha(Path(__file__).read_bytes()),
               'mesh_sha256': sha(mesh), 'case_sha256': sha(case_bytes),
               'coordinate_mapping': 'CARP micrometres to metres, factor 1e-6; original axes retained; not asserted LPS',
               'identity_mapping': 'VTU source_vertex_id and source_cell_id are zero-based original CARP indices; no cell deletion within tag 3, smoothing, remeshing or coordinate snapping',
               'assumptions': [
                   'Isolated LA tag 3; coupling to all removed tissue replaced by fixed shared faces.',
                   'Arbitrary linear isotropic E=100000 Pa, nu=0.3; no fibre or calibrated tissue model.',
                   '1 Pa pressure on the intersection of published LA endocardium and selected volume boundary; all other exterior faces traction-free.',
                   'This is a geometry/solver control, not the published Guccione/NeoHookean whole-heart inflation or a reconstructed exam workflow.'],
               'published_benchmark_reproduced': False, 'clinical_validation': False}
    os.umask(0o077)
    output.mkdir(mode=0o700)  # New destination only; failed trials are never replaced.
    (output / 'mesh.vtu').write_bytes(mesh)
    (output / 'case.json').write_bytes(case_bytes)
    (output / 'preparation.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--solid-face-complex', action='store_true',
                        help='explicitly select the separate solid-only boundary contract; native constraints must remove rigid modes per face-connected body')
    args = parser.parse_args()
    prepare(args.archive, args.output, args.solid_face_complex)
