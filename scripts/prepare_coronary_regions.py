#!/usr/bin/env python3
"""Bind published coronary ROI cell selections to admitted parent geometries.

No CFD field or boundary waveform is read. ROI coordinates may be rounded to
Float32 by the publisher; weights always use the admitted parent's coordinates.
Region names are source labels, not independently verified anatomical labels.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import struct
import subprocess
import time
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from prepare_coronary_reference import sha


def save(path, value):
    with path.open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')


def decode_roi(raw):
    """Strict, bounded decoder for the publisher's uncompressed raw UInt64 VTU."""
    assert 0 < len(raw) < 100_000_000
    marker = re.search(rb'<AppendedData\s+encoding="raw"\s*>\s*_', raw)
    assert marker is not None
    end = raw.rfind(b'</AppendedData>')
    assert end > marker.end()
    xml = raw[:marker.end()] + raw[end:]
    assert len(xml) < 65_536 and b'<!DOCTYPE' not in xml and b'<!ENTITY' not in xml
    root = ET.fromstring(xml)
    assert root.tag == 'VTKFile' and root.get('type') == 'UnstructuredGrid'
    assert root.get('byte_order') == 'LittleEndian' and root.get('header_type') == 'UInt64'
    assert root.get('compressor') is None
    pieces = root.findall('./UnstructuredGrid/Piece')
    assert len(pieces) == 1
    piece = pieces[0]
    points, cells = int(piece.attrib['NumberOfPoints']), int(piece.attrib['NumberOfCells'])
    assert 4 <= points <= 600_000 and 1 <= cells <= 4_000_000
    arrays = list(root.iter('DataArray'))
    assert 6 <= len(arrays) <= 16
    payload = memoryview(raw)[marker.end():end]
    offsets = sorted(int(a.attrib['offset']) for a in arrays)
    assert len(set(offsets)) == len(offsets) and offsets[0] == 0
    blocks = {}
    for i, offset in enumerate(offsets):
        stop = offsets[i + 1] if i + 1 < len(offsets) else len(payload)
        assert 0 <= offset <= stop - 8 <= len(payload) - 8
        length = struct.unpack_from('<Q', payload, offset)[0]
        assert 0 < length <= stop - offset - 8
        assert (length == stop - offset - 8 if i + 1 < len(offsets)
                else not bytes(payload[offset + 8 + length:stop]).strip())
        blocks[offset] = payload[offset + 8:offset + 8 + length]
    types = {'Int32': '<i4', 'Int64': '<i8', 'UInt8': '|u1', 'Float32': '<f4', 'Float64': '<f8'}

    def array(section, name, count, components=1):
        selected = piece.findall(section + '/DataArray')
        if name is not None:
            selected = [a for a in selected if a.get('Name') == name]
        assert len(selected) == 1
        a = selected[0]
        assert a.get('format') == 'appended' and int(a.get('NumberOfComponents', '1')) == components
        dtype = np.dtype(types[a.attrib['type']])
        data = blocks[int(a.attrib['offset'])]
        assert len(data) == count * components * dtype.itemsize
        value = np.frombuffer(data, dtype=dtype)
        assert np.isfinite(value).all()
        return value.reshape(count, components) if components > 1 else value

    p = array('Points', None, points, 3)
    assert p.dtype.kind == 'f'
    t = array('Cells', 'connectivity', cells * 4)
    offsets = array('Cells', 'offsets', cells)
    kinds = array('Cells', 'types', cells)
    assert t.dtype.kind == offsets.dtype.kind == 'i' and kinds.dtype.kind == 'u'
    np.testing.assert_array_equal(offsets, np.arange(1, cells + 1) * 4)
    assert np.all(kinds == 10) and t.min() >= 0 and t.max() < points
    node_ids = array('PointData', 'GlobalNodeID', points)
    cell_ids = array('CellData', 'GlobalElementID', cells)
    for ids in [node_ids, cell_ids]:
        assert ids.dtype.kind == 'i' and ids.min() > 0 and len(np.unique(ids)) == len(ids)
    return p, t.reshape(-1, 4), node_ids, cell_ids


def lookup(parent_ids, ids):
    order = np.argsort(parent_ids)
    assert len(np.unique(parent_ids)) == len(parent_ids)
    indices = np.searchsorted(parent_ids[order], ids)
    assert np.all(indices < len(order))
    result = order[indices]
    np.testing.assert_array_equal(parent_ids[result], ids)
    return result


def bind_region(parent, sample, geometry):
    positions, cells, node_ids, cell_ids = geometry
    point_map = lookup(parent['global_node_ids'], node_ids)
    cell_map = lookup(parent['global_element_ids'], cell_ids)
    # Explicitly verify the source's rounding, never use rounded ROI coordinates
    # to alter parent geometry or compute physical volume.
    np.testing.assert_array_equal(parent['positions'][point_map].astype(positions.dtype), positions)
    np.testing.assert_array_equal(np.sort(point_map[cells], axis=1),
                                  np.sort(parent['cells'][cell_map], axis=1))
    tetrahedra = parent['cells'][cell_map]
    p = parent['positions']
    volume = np.abs(np.linalg.det(p[tetrahedra[:, 1:]] - p[tetrahedra[:, :1]])) / 6
    assert np.all(volume > 0) and np.isfinite(volume).all()
    nodal = np.zeros(len(p))
    np.add.at(nodal, tetrahedra.ravel(), np.repeat(volume / 4, 4))
    np.testing.assert_allclose(nodal.sum(), volume.sum(), rtol=2e-14, atol=0)
    weights = nodal[sample]
    return cell_map, weights, float(volume.sum())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--native', type=Path, default=Path('target/release/examples/vtu_import'))
    args = parser.parse_args()
    start = time.monotonic()
    manifest = json.loads(args.manifest.read_text())
    root = Path(manifest['output_root'])
    admission = json.loads((root / 'native/validation.json').read_text())
    assert admission['passed']
    assert not args.output.exists()
    args.output.mkdir(parents=True)
    shutil.copyfile(__file__, args.output / 'prepare_script.py')
    records = []
    for item in manifest['cases']:
        if item['split'] == 'evaluation_reserved':
            continue
        assert item['split'] in ['train', 'validation']
        folder = root / 'prepared' / item['case']
        prepared = json.loads((folder / 'preparation.json').read_text())
        assert prepared['manifest_sha256'] == sha(args.manifest)
        assert prepared['native_geometry_admission']['exit_code'] == 0
        for name in ['mesh.npz', 'geometry.npz']:
            assert sha(folder / name) == prepared['output_sha256'][name]
        with np.load(folder / 'mesh.npz', allow_pickle=False) as a:
            parent = {name: a[name] for name in ['positions', 'cells', 'global_node_ids', 'global_element_ids']}
        with np.load(folder / 'geometry.npz', allow_pickle=False) as a:
            sample = a['volume_node_ids']
        assert len(sample) <= 8192 and len(np.unique(sample)) == len(sample)
        parent_volume = float((np.abs(np.linalg.det(parent['positions'][parent['cells'][:, 1:]] -
                              parent['positions'][parent['cells'][:, :1]])) / 6).sum())
        receipt = prepared['source_archives']['project']
        assert sha(receipt['path']) == receipt['sha256']
        out = args.output / item['case']; out.mkdir()
        regions = []
        with zipfile.ZipFile(receipt['path']) as archive:
            prefix = item['case'] + '/Meshes/mesh-complete/ROIs/'
            members = sorted(x for x in archive.namelist() if x.startswith(prefix) and x.endswith('_ROI.vtu'))
            assert 1 <= len(members) <= 16 and len(set(members)) == len(members)
            for member in members:
                name = member.removeprefix(prefix)
                assert re.fullmatch('[a-z0-9]+_ROI.vtu', name)
                info = archive.getinfo(member)
                assert 0 < info.file_size < 100_000_000
                raw = archive.read(info)
                assert len(raw) == info.file_size
                geometry = decode_roi(raw)
                selected_cells, weights, volume = bind_region(parent, sample, geometry)
                region = out / name.removesuffix('.vtu'); region.mkdir()
                (region / 'source.vtu').write_bytes(raw)
                request = region / 'native-request.json'
                save(request, {'schema': 'hemo-vtu-import-v1',
                               'point_arrays': [{'name': 'GlobalNodeID', 'components': 1}],
                               'metres_per_source_unit': None})
                command = [str(args.native), str(region / 'source.vtu'), str(request), str(region / 'native')]
                with (region / 'native.log').open('x') as log:
                    result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
                assert result.returncode == 0, (member, result.returncode)
                p, t, ids, _ = geometry
                np.testing.assert_array_equal(np.fromfile(region / 'native/positions.f64', '<f8').reshape(-1, 3), p)
                np.testing.assert_array_equal(np.fromfile(region / 'native/cells.u32', '<u4').reshape(-1, 4), t)
                np.testing.assert_array_equal(np.fromfile(region / 'native/array-000.f64', '<f8'), ids)
                np.savez_compressed(region / 'selection.npz', parent_cell_indices=selected_cells,
                                    sampled_node_indices=sample, sampled_nodal_volume_source_cubed=weights)
                row = {'source_label': name.removesuffix('_ROI.vtu'), 'source_member': member,
                       'source_sha256': hashlib.sha256(raw).hexdigest(),
                       'points': len(p), 'cells': len(t), 'coordinate_dtype': str(p.dtype),
                       'parent_ids_cells_and_quantized_coordinates_match': True,
                       'native_decoder_arrays_exact': True,
                       'sampled_nodes_with_positive_weight': int(np.count_nonzero(weights)),
                       'parent_volume_source_cubed': parent_volume,
                       'region_volume_source_cubed': volume,
                       'region_parent_volume_fraction': volume / parent_volume,
                       'native_command': command, 'native_exit_code': result.returncode,
                       'selection_sha256': sha(region / 'selection.npz'),
                       'directory': str(region),
                       'output_sha256': {str(p.relative_to(region)): sha(p) for p in region.rglob('*') if p.is_file()}}
                regions.append(row)
                print(json.dumps({'case': item['case'], **{k: row[k] for k in [
                    'source_label', 'cells', 'sampled_nodes_with_positive_weight', 'region_parent_volume_fraction']}}), flush=True)
        records.append({'case': item['case'], 'split': item['split'], 'regions': regions,
                        'input_sha256': {str(folder / name): sha(folder / name)
                            for name in ['mesh.npz', 'geometry.npz', 'preparation.json']},
                        'project_archive': receipt['path'], 'project_sha256': receipt['sha256']})
    save(args.output / 'preparation.json', {'schema': 'hemo-coronary-published-regions-v1',
        'manifest': str(args.manifest), 'manifest_sha256': sha(args.manifest),
        'native_admission_sha256': sha(root / 'native/validation.json'), 'cases': records,
        'script_sha256': sha(__file__), 'decoder_helper_sha256': sha(Path(__file__).with_name('prepare_coronary_reference.py')),
        'native_binary': str(args.native), 'native_binary_sha256': sha(args.native),
        'target_arrays_loaded': False, 'boundary_traces_loaded': False, 'evaluation_assets_loaded': False,
        'anatomical_labels_independently_verified': False, 'regions_may_overlap': True,
        'weight_definition': 'P1 lumped volumes of source-selected parent tetrahedra at existing uniformly sampled interior nodes; parent coordinates, no ROI remeshing',
        'physical_units_verified': False, 'scientific_acceptance': False,
        'wall_seconds': time.monotonic() - start})


if __name__ == '__main__':
    main()
