#!/usr/bin/env python3
"""Independently decode the pinned VMR case and verify exact mesh/boundary identity.

Research reference preparation, not an inference model or patient validation.
Uses existing NumPy and Python's XML/zlib decoders independently of Rust/VTK IO.
Source units and step-to-time interpretation remain explicit hypotheses.
"""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import re
import struct
import sys
import time
import xml.etree.ElementTree as ET
import zipfile
import zlib

import numpy as np

ASSETS = Path('data/phase-operator-validation/research/vmr-assets')
PROJECT = ('0140_H_CORO_KD.zip', '9ed57201cd4b5531285cc0d1e7a8e15ef7d2d7895cba9edb889f46ccf8551d52')
RESULT = ('0140_H_CORO_KD_3D_RIGID_VTU.zip', '85f41b28f9e2821ea7cb75c40f01a24275ec8e83d55440a9e577d6ed636f4807')
PREFIX = '0140_H_CORO_KD/Meshes/'


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


class VtkReference:
    """Bounded decoder for the actual pinned raw-appended zlib reference files."""
    def __init__(self, raw, *, maximum_input_bytes=200_000_000, maximum_decoded_bytes=500_000_000):
        assert 0 < maximum_input_bytes <= 1_000_000_000
        assert 0 < maximum_decoded_bytes <= 2_000_000_000
        assert len(raw) < maximum_input_bytes
        self.maximum_decoded_bytes = maximum_decoded_bytes
        marker = re.search(rb'<AppendedData\s+encoding="raw"\s*>\s*_', raw)
        assert marker is not None
        end = raw.rfind(b'</AppendedData>')
        assert end >= marker.end()
        xml = raw[:marker.end()] + raw[end:]
        assert b'<!DOCTYPE' not in xml and b'<!ENTITY' not in xml
        self.root = ET.fromstring(xml)
        assert self.root.tag == 'VTKFile'
        assert self.root.get('byte_order') == 'LittleEndian'
        assert self.root.get('header_type', 'UInt32') == 'UInt32'
        assert self.root.get('compressor') == 'vtkZLibDataCompressor'
        self.appended = memoryview(raw)[marker.end():end]
        pieces = self.root.findall('./' + self.root.get('type') + '/Piece')
        assert len(pieces) == 1
        self.piece = pieces[0]
        self.offsets = sorted(int(x.attrib['offset']) for x in self.root.iter('DataArray'))
        assert len(set(self.offsets)) == len(self.offsets)
        self.types = {'Int32': '<i4', 'Int64': '<i8', 'UInt8': '|u1', 'Float32': '<f4', 'Float64': '<f8'}
        self.decoded_bytes = 0

    def array(self, section, name=None):
        nodes = self.piece.findall(section + '/DataArray')
        if name is not None:
            nodes = [n for n in nodes if n.get('Name') == name]
        assert len(nodes) == 1
        node = nodes[0]
        assert node.get('format') == 'appended'
        offset = int(node.attrib['offset'])
        stop = next((x for x in self.offsets if x > offset), len(self.appended))
        data = self.appended[offset:stop]
        blocks, size, last = struct.unpack_from('<III', data)
        assert 0 < blocks < 100_000 and 0 < size < 1_000_000 and last <= size
        last = last or size
        expected = (blocks - 1) * size + last
        self.decoded_bytes += expected
        assert self.decoded_bytes <= self.maximum_decoded_bytes
        sizes = struct.unpack_from('<' + 'I' * blocks, data, 12)
        cursor = 12 + 4 * blocks
        output = bytearray()
        for i, length in enumerate(sizes):
            limit = last if i + 1 == blocks else size
            decoder = zlib.decompressobj()
            chunk = decoder.decompress(data[cursor:cursor + length], limit + 1)
            assert len(chunk) == limit and decoder.eof and not decoder.unused_data and not decoder.unconsumed_tail
            output.extend(chunk)
            cursor += length
        assert not bytes(data[cursor:]).strip() and len(output) == expected
        array = np.frombuffer(output, dtype=self.types[node.attrib['type']])
        components = int(node.get('NumberOfComponents', '1'))
        assert array.size % components == 0 and np.isfinite(array).all()
        return array.reshape(-1, components) if components > 1 else array

    def geometry(self):
        points = self.array('Points').astype(np.float64)
        assert points.shape == (int(self.piece.attrib['NumberOfPoints']), 3)
        volume = self.root.get('type') == 'UnstructuredGrid'
        section, attr, width = ('Cells', 'NumberOfCells', 4) if volume else ('Polys', 'NumberOfPolys', 3)
        count = int(self.piece.attrib[attr])
        connectivity = self.array(section, 'connectivity')
        offsets = self.array(section, 'offsets')
        assert np.array_equal(offsets, np.arange(1, count + 1) * width)
        assert connectivity.size == count * width
        assert connectivity.min() >= 0 and connectivity.max() < len(points)
        if volume:
            assert np.all(self.array('Cells', 'types') == 10)
        cells = connectivity.reshape(-1, width).astype(np.uint32)
        ids = self.array('PointData', 'GlobalNodeID')
        assert len(ids) == len(points) and len(np.unique(ids)) == len(ids)
        cell_ids = self.array('CellData', 'GlobalElementID')
        assert len(cell_ids) == count
        return points, cells, ids, cell_ids


def member(archive, name):
    info = archive.getinfo(name)
    assert info.file_size < 200_000_000
    data = archive.read(info)  # ZIP CRC checked by the standard library.
    assert len(data) == info.file_size
    return data


def prepare(output):
    start = time.monotonic()
    assert not output.exists(), 'new output directory required'
    for name, expected in [PROJECT, RESULT]:
        assert sha(ASSETS / name) == expected
    output.mkdir(parents=True)
    with zipfile.ZipFile(ASSETS / RESULT[0]) as archive:
        raw = member(archive, 'KDR13_rigid.vtu')
    (output / 'result.vtu').write_bytes(raw)
    result = VtkReference(raw)
    points, cells, node_ids, element_ids = result.geometry()
    assert len(np.unique(element_ids)) == len(element_ids)
    fields = {'GlobalNodeID': node_ids}
    suffixes = [f'{x:05}' for x in range(4000, 5000, 50)]
    for suffix in suffixes:
        for name, width in [('pressure', 1), ('velocity', 3), ('vWSS', 3)]:
            field = result.array('PointData', name + '_' + suffix)
            assert field.shape == ((len(points), width) if width > 1 else (len(points),))
            fields[name + '_' + suffix] = field
    np.savez(output / 'fields.npz', **fields)
    # Build unoriented topology independently; orient the boundary by the opposite vertex.
    faces = np.concatenate([cells[:, [i for i in range(4) if i != j]] for j in range(4)])
    owners = np.tile(np.arange(len(cells)), 4)
    opposite = np.concatenate([cells[:, j] for j in range(4)])
    faces.sort(axis=1)
    unique, first, counts = np.unique(faces, axis=0, return_index=True, return_counts=True)
    assert np.all(counts <= 2)
    exterior = counts == 1
    boundary = unique[exterior]
    bowners, bopposite = owners[first[exterior]], opposite[first[exterior]]
    area_vectors = np.cross(points[boundary[:, 1]] - points[boundary[:, 0]], points[boundary[:, 2]] - points[boundary[:, 0]]) / 2
    side = np.einsum('ij,ij->i', area_vectors, points[bopposite] - points[boundary[:, 0]])
    assert np.all(side != 0)
    area_vectors[side > 0] *= -1
    boundary_lookup = {tuple(face): i for i, face in enumerate(boundary)}
    node_lookup = {int(value): i for i, value in enumerate(node_ids)}
    labels = np.zeros(len(boundary), dtype=np.uint32)
    ports = []
    with zipfile.ZipFile(ASSETS / PROJECT[0]) as archive:
        project = VtkReference(member(archive, PREFIX + 'mesh-complete/mesh-complete.mesh.vtu'))
        pp, pc, pn, pe = project.geometry()
        point_order = np.array([node_lookup[int(value)] for value in pn])
        assert len(pp) == len(points) and np.array_equal(points[point_order], pp)
        er, ep = np.argsort(element_ids), np.argsort(pe)
        assert np.array_equal(element_ids[er], pe[ep])
        assert np.array_equal(np.sort(node_ids[cells[er]], axis=1), np.sort(pn[pc[ep]], axis=1))
        svpre = member(archive, PREFIX + 'KDR13.svpre').decode()
        selections = re.findall(r'^set_surface_id_vtp (\S+) (\d+)$', svpre, re.M)
        assert len(selections) == 9
        for path, label in selections:
            label = int(label)
            surface = VtkReference(member(archive, PREFIX + path))
            sp, sc, sn, se = surface.geometry()
            mapped = np.array([node_lookup[int(value)] for value in sn])
            assert np.array_equal(points[mapped], sp)
            mapped_faces = np.sort(mapped[sc], axis=1)
            selected = np.array([boundary_lookup[tuple(face)] for face in mapped_faces])
            assert len(np.unique(selected)) == len(selected) and np.all(labels[selected] == 0)
            assert np.array_equal(element_ids[bowners[selected]], se)
            labels[selected] = label
            ports.append({'id': label, 'name': Path(path).stem, 'faces': len(selected), 'points': len(sp),
                          'area_source_units_squared': float(np.linalg.norm(area_vectors[selected], axis=1).sum())})
        assert np.all(labels != 0)
        for name in ['LICENSE', PREFIX + 'KDR13.svpre', '0140_H_CORO_KD/Simulations/Rigid/solver.inp',
                     '0140_H_CORO_KD/Simulations/Rigid/coronaryModel.txt']:
            actual = name if name in archive.namelist() else '0140_H_CORO_KD/' + name
            (output / Path(name).name).write_bytes(member(archive, actual))
    np.savez(output / 'mesh.npz', positions=points, cells=cells, global_node_ids=node_ids,
             global_element_ids=element_ids, boundary_faces=boundary, boundary_owner_cells=bowners,
             boundary_outward_area_vectors=area_vectors, boundary_labels=labels)
    diagnostics = []
    for suffix in suffixes:
        velocity = fields['velocity_' + suffix]
        pressure = fields['pressure_' + suffix]
        flux = np.einsum('ij,ij->i', velocity[boundary].mean(axis=1), area_vectors)
        mean_pressure = pressure[boundary].mean(axis=1)
        row = {'source_step_suffix': int(suffix), 'pressure_range_source_units': [float(pressure.min()), float(pressure.max())],
               'maximum_speed_source_units': float(np.linalg.norm(velocity, axis=1).max()),
               'net_outward_flow_source_units_cubed_per_source_time': float(flux.sum()), 'ports': []}
        for port in ports:
            mask = labels == port['id']
            area = np.linalg.norm(area_vectors[mask], axis=1)
            row['ports'].append({'id': port['id'], 'outward_flow_source_units': float(flux[mask].sum()),
                                 'area_mean_pressure_source_units': float(np.dot(mean_pressure[mask], area) / area.sum())})
        diagnostics.append(row)
    request = {'schema': 'hemo-vtu-import-v1', 'point_arrays': [{'name': k, 'components': 1 if v.ndim == 1 else v.shape[1]} for k, v in fields.items()],
               'metres_per_source_unit': 0.01}
    (output / 'native-request.json').write_text(json.dumps(request, indent=2) + '\n')
    report = {'schema': 'hemo-coronary-reference-v1', 'case': '0140_H_CORO_KD', 'input_archives': dict([PROJECT, RESULT]),
              'points': len(points), 'tetrahedra': len(cells), 'boundary_faces': len(boundary), 'snapshots': len(suffixes),
              'selected_field_arrays': len(fields), 'project_result_coordinates_exact_by_global_id': True,
              'project_result_cells_exact_by_global_id': True, 'boundary_partition_complete_disjoint': True,
              'boundary_owner_global_element_ids_exact': True, 'boundaries': ports, 'diagnostics': diagnostics,
              'physical_units_verified': False, 'timestamps_verified': False,
              'declared_si_admission_scale': 0.01,
              'scale_status': 'CGS hypothesis from solver density 1.06 and viscosity 0.04; not embedded unit metadata',
              'scientific_model_acceptance': False, 'full_system_complete': False,
              'wall_seconds': time.monotonic() - start, 'python': sys.version, 'numpy': np.__version__,
              'script_sha256': sha(__file__)}
    report['output_sha256'] = {p.name: sha(p) for p in sorted(output.iterdir()) if p.is_file()}
    (output / 'reference.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: v for k, v in report.items() if k not in ['diagnostics', 'output_sha256']}, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    prepare(args.output)
