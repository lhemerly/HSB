#!/usr/bin/env python3
"""Check forward-only VTU decoding against authored arrays and the older decoder."""
import argparse
import base64
import hashlib
from dataclasses import replace
import io
import json
from pathlib import Path
import re
import struct
import time
import xml.etree.ElementTree as ET
import zlib

import numpy as np

from prepare_coronary_reference import VtkReference, sha
from vtk_stream_reference import Limits, StreamVtk, write_geometry, copy_encoded_arrays
from vtk_inline_reference import InlineVtk


class Fragmented(io.BytesIO):
    def __init__(self, value, limit=97):
        super().__init__(value); self.limit = limit; self.maximum_request = 0

    def read(self, size=-1):
        assert 0 <= size <= self.limit
        self.maximum_request = max(self.maximum_request, size)
        return super().read(min(size, 7))

    def seek(self, *args):
        raise AssertionError('decoder sought on a forward-only stream')


def fixture():
    arrays = {('PointData', 'pressure'): np.arange(5, dtype='<f8')/3,
              ('PointData', 'velocity'): np.arange(15, dtype='<f4').reshape(5, 3)/7,
              ('PointData', 'GlobalNodeID'): np.arange(1, 6, dtype='<i4'),
              ('CellData', 'GlobalElementID'): np.array([1, 2], dtype='<i4'),
              ('Points', 'Points'): np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]], dtype='<f8'),
              ('Cells', 'connectivity'): np.array([0, 1, 2, 3, 0, 2, 1, 4], dtype='<i8'),
              ('Cells', 'offsets'): np.array([4, 8], dtype='<i8'),
              ('Cells', 'types'): np.array([10, 10], dtype='u1')}
    types = {'<f8': 'Float64', '<f4': 'Float32', '<i4': 'Int32', '<i8': 'Int64', '|u1': 'UInt8'}
    sections = []; payload = bytearray()
    for section in ['PointData', 'CellData', 'Points', 'Cells']:
        nodes = []
        for (kind, name), value in arrays.items():
            if kind != section:
                continue
            raw = value.tobytes(); parts = [zlib.compress(raw[i:i+32]) for i in range(0, len(raw), 32)]
            offset = len(payload)
            payload.extend(struct.pack('<III', len(parts), 32, len(raw)%32))
            payload.extend(struct.pack('<'+'I'*len(parts), *(len(p) for p in parts)))
            for p in parts:
                payload.extend(p)
            payload.extend(b'\n')
            components = 1 if value.ndim == 1 else value.shape[1]
            nodes.append(f'<DataArray type="{types[value.dtype.str]}" Name="{name}" NumberOfComponents="{components}" format="appended" offset="{offset}"/>')
        sections.append('<'+section+'>'+''.join(nodes)+'</'+section+'>')
    prefix = ('<VTKFile type="UnstructuredGrid" byte_order="LittleEndian" header_type="UInt32" compressor="vtkZLibDataCompressor">'
              '<UnstructuredGrid><Piece NumberOfPoints="5" NumberOfCells="2">'+''.join(sections)+
              '</Piece></UnstructuredGrid><AppendedData encoding="raw">_').encode()
    return prefix+payload+b'</AppendedData></VTKFile>', arrays


def checks(output):
    raw, expected = fixture(); (output/'fixture.vtu').write_bytes(raw)
    checks = []; limits = replace(Limits(), read_bytes=97)
    source = Fragmented(raw); reader = StreamVtk(source, len(raw), limits)
    for key, value in reader.arrays(reversed(list(expected))):
        np.testing.assert_array_equal(value, expected[key]); checks.append('exact_fixture_'+str(key))
    stats = reader.finish(); assert stats['maximum_read_bytes'] <= 97 and source.maximum_request <= 97
    checks.append('fragmented_forward_only_reads')
    source = Fragmented(raw); reader = StreamVtk(source, len(raw), limits)
    key = ('PointData', 'pressure'); selected = dict(reader.arrays([key])); stats = reader.finish()
    np.testing.assert_array_equal(selected[key], expected[key])
    assert stats['decoded_bytes'] == expected[key].nbytes and stats['input_bytes'] == len(raw)
    checks.append('unselected_arrays_skipped_without_decoding')

    def reject(name, operation):
        try:
            operation()
        except (AssertionError, zlib.error, ET.ParseError, ValueError, struct.error):
            checks.append(name)
        else:
            raise AssertionError('accepted malformed VTU: '+name)

    def decode(value, selected=None, custom=limits, declared=None):
        r = StreamVtk(Fragmented(value), len(value) if declared is None else declared, custom)
        list(r.arrays(list(expected) if selected is None else selected)); r.finish()

    reject('input_bound', lambda: decode(raw, custom=replace(limits, input_bytes=len(raw)-1)))
    reject('header_bound', lambda: decode(raw, custom=replace(limits, header_bytes=100)))
    reject('point_bound', lambda: decode(raw, custom=replace(limits, points=4)))
    reject('cell_bound', lambda: decode(raw, custom=replace(limits, cells=1)))
    reject('array_count_bound', lambda: decode(raw, custom=replace(limits, arrays=7)))
    reject('array_allocation_bound', lambda: decode(raw, [key], replace(limits, array_bytes=39)))
    reject('cumulative_decode_bound', lambda: decode(raw, custom=replace(limits, decoded_bytes=100)))
    reject('block_bound', lambda: decode(raw, custom=replace(limits, block_bytes=16)))
    reject('missing_selection', lambda: decode(raw, [('PointData', 'absent')]))
    reject('duplicate_selection', lambda: decode(raw, [key, key]))
    reject('empty_selection', lambda: decode(raw, []))
    reject('second_iteration', lambda: list(reader.arrays([key])))
    reject('unsupported_compressor', lambda: decode(raw.replace(b'vtkZLibDataCompressor', b'vtkLZ4DataCompressor')))
    reject('unsupported_byte_order', lambda: decode(raw.replace(b'LittleEndian', b'BigEndian')))
    reject('external_entities', lambda: decode(b'<!DOCTYPE VTKFile [<!ENTITY x "y">]>'+raw))
    offsets = re.findall(rb'offset="(\d+)"', raw.split(b'<AppendedData')[0])
    reject('duplicate_offsets', lambda: decode(raw.replace(b'offset="'+offsets[1]+b'"', b'offset="0"', 1)))
    reject('shape_disagreement', lambda: decode(raw.replace(b'Name="pressure" NumberOfComponents="1"', b'Name="pressure" NumberOfComponents="2"')))
    reject('truncated_source', lambda: decode(raw[:-15], declared=len(raw)))
    reject('trailing_bytes', lambda: decode(raw+b'garbage'))
    marker = raw.index(b'<AppendedData encoding="raw">_')+len(b'<AppendedData encoding="raw">_')
    bad = bytearray(raw); struct.pack_into('<I', bad, marker, 100_001)
    reject('block_count_bound', lambda: decode(bytes(bad)))
    bad = bytearray(raw); bad[marker+20] ^= 0x7f
    reject('corrupt_zlib_payload', lambda: decode(bytes(bad)))
    geometry = {key: value for key, value in expected.items() if key[1] not in ['pressure', 'velocity']}
    compact = output/'geometry.vtu'; write_geometry(compact, geometry, 5, 2)
    old = VtkReference(compact.read_bytes())
    with compact.open('rb') as source:
        r = StreamVtk(source, compact.stat().st_size)
        for key, value in r.arrays(geometry):
            np.testing.assert_array_equal(value, geometry[key])
            np.testing.assert_array_equal(value, old.array(*key)); checks.append('compact_geometry_'+str(key))
        r.finish()
    encoded_copy = output/'encoded-copy.vtu'
    r = StreamVtk(io.BytesIO(raw), len(raw))
    copied = copy_encoded_arrays(r, expected, encoded_copy)
    assert copied['source_stream']['decoded_bytes'] == 0 and not copied['numerical_arrays_decoded']
    for receipt in copied['arrays']:
        start = marker+receipt['source_appended_offset']; end = start+receipt['encoded_bytes']
        assert hashlib.sha256(raw[start:end]).hexdigest() == receipt['sha256']
    old = VtkReference(encoded_copy.read_bytes())
    for key, value in expected.items():
        np.testing.assert_array_equal(old.array(*key), value)
    checks += ['source_compressed_blocks_copied_exactly', 'native_input_copy_does_not_decode_fields']
    reject('encoded_copy_bound', lambda: copy_encoded_arrays(StreamVtk(io.BytesIO(raw), len(raw)), expected,
                                                           output/'never-written.vtu', maximum_payload_bytes=1))
    assert not (output/'never-written.vtu').exists()

    # Independent inline fixture: VTK encodes the compression header and payload separately.
    r = StreamVtk(io.BytesIO(raw), len(raw)); xml = r.root
    for section in ['PointData', 'CellData', 'Points', 'Cells']:
        for node in xml.findall('./UnstructuredGrid/Piece/'+section+'/DataArray'):
            offset = int(node.attrib.pop('offset')); start = marker+offset
            blocks = struct.unpack_from('<I', raw, start)[0]; h = 4*(3+blocks)
            sizes = struct.unpack_from('<'+'I'*blocks, raw, start+12); end = start+h+sum(sizes)
            node.attrib['format'] = 'binary'
            node.text = (base64.b64encode(raw[start:start+h])+base64.b64encode(raw[start+h:end])).decode()
    inline = ET.tostring(xml); (output/'inline.vtu').write_bytes(inline)
    reader_inline = InlineVtk(inline)
    for key, value in expected.items():
        np.testing.assert_array_equal(reader_inline.array(*key), value); checks.append('inline_fixture_'+str(key))
    p, t, ids, elements = InlineVtk(inline).geometry()
    np.testing.assert_array_equal(p, expected[('Points', 'Points')])
    np.testing.assert_array_equal(t.ravel(), expected[('Cells', 'connectivity')])
    np.testing.assert_array_equal(ids, expected[('PointData', 'GlobalNodeID')])
    np.testing.assert_array_equal(elements, expected[('CellData', 'GlobalElementID')])
    checks.append('inline_tetrahedral_geometry')
    reject('inline_input_limit', lambda: InlineVtk(inline, maximum_input_bytes=len(inline)-1))
    reject('inline_decode_limit', lambda: InlineVtk(inline, maximum_decoded_bytes=1).array('PointData', 'pressure'))
    reject('inline_entities', lambda: InlineVtk(b'<!DOCTYPE VTKFile [<!ENTITY x "y">]>'+inline))
    bad = inline.replace(b'format="binary">', b'format="binary">~', 1)
    reject('inline_bad_base64', lambda: InlineVtk(bad).array('PointData', 'pressure'))

    appended_xml = ET.fromstring(inline); encoded_payload = bytearray()
    for node in appended_xml.iter('DataArray'):
        text = node.text.encode(); node.text = None
        node.attrib['format'] = 'appended'; node.attrib['offset'] = str(len(encoded_payload))
        encoded_payload.extend(text+b'\n')
    prefix = ET.tostring(appended_xml)[:-len(b'</VTKFile>')]+b'<AppendedData encoding="base64">_'
    base64_raw = prefix+encoded_payload+b'</AppendedData></VTKFile>'
    (output/'base64-appended.vtu').write_bytes(base64_raw)
    reader = StreamVtk(Fragmented(base64_raw), len(base64_raw), limits)
    for key, value in reader.arrays(expected):
        np.testing.assert_array_equal(value, expected[key]); checks.append('base64_appended_'+str(key))
    assert reader.finish()['encoding'] == 'base64'
    copied_path = output/'base64-copy.vtu'
    copied = copy_encoded_arrays(StreamVtk(io.BytesIO(base64_raw), len(base64_raw)), expected, copied_path)
    assert copied['source_stream']['decoded_bytes'] == 0
    for receipt in copied['arrays']:
        begin = len(prefix)+receipt['source_appended_offset']; end = begin+receipt['encoded_bytes']
        assert hashlib.sha256(base64_raw[begin:end]).hexdigest() == receipt['sha256']
    with copied_path.open('rb') as source:
        reader = StreamVtk(source, copied_path.stat().st_size)
        for key, value in reader.arrays(expected):
            np.testing.assert_array_equal(value, expected[key])
        reader.finish()
    checks.append('base64_source_blocks_copied_exactly')
    reject('base64_appended_bad_header', lambda: decode(base64_raw[:len(prefix)]+b'~'+base64_raw[len(prefix)+1:]))
    bounded = InlineVtk(base64_raw)
    for key, value in expected.items():
        np.testing.assert_array_equal(bounded.array(*key), value)
        checks.append('bounded_appended_'+str(key))

    def polydata(ids=None, appended=True, extra_vertices=0):
        ids = np.array([101, 102, 103], dtype='<f4') if ids is None else np.asarray(ids, dtype='<f4')
        values = {('PointData', 'GlobalNodeID'): ids,
                  ('CellData', 'GlobalElementID'): np.array([91], dtype='<i8'),
                  ('Points', 'Points'): np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype='<f4'),
                  ('Polys', 'connectivity'): np.array([0, 1, 2], dtype='<i8'),
                  ('Polys', 'offsets'): np.array([3], dtype='<i8')}
        xml = ET.Element('VTKFile', type='PolyData', byte_order='LittleEndian', header_type='UInt32',
                         compressor='vtkZLibDataCompressor')
        piece = ET.SubElement(ET.SubElement(xml, 'PolyData'), 'Piece', NumberOfPoints='3',
                              NumberOfPolys='1', NumberOfVerts=str(extra_vertices), NumberOfLines='0', NumberOfStrips='0')
        payload = bytearray()
        for section in ['PointData', 'CellData', 'Points', 'Polys']:
            parent = ET.SubElement(piece, section)
            for (kind, name), value in values.items():
                if kind != section:
                    continue
                raw = value.tobytes(); packed = zlib.compress(raw)
                encoded = base64.b64encode(struct.pack('<IIII', 1, 32768, len(raw), len(packed)))+base64.b64encode(packed)
                attributes = {'Name': name, 'type': 'Float32' if value.dtype.kind == 'f' else 'Int64',
                              'NumberOfComponents': str(value.shape[1] if value.ndim == 2 else 1)}
                if appended:
                    attributes.update(format='appended', offset=str(len(payload)))
                    payload.extend(encoded+b'\n')
                else:
                    attributes['format'] = 'binary'
                node = ET.SubElement(parent, 'DataArray', **attributes)
                if not appended:
                    node.text = encoded.decode('ascii')
        if appended:
            ET.SubElement(xml, 'AppendedData', encoding='base64').text = '\n   _'+payload.decode('ascii')
        return ET.tostring(xml)

    for appended in [False, True]:
        raw = polydata(appended=appended)
        (output/('surface-appended.vtp' if appended else 'surface-inline.vtp')).write_bytes(raw)
        reader = InlineVtk(raw); points, triangles, ids, owners = reader.geometry()
        np.testing.assert_array_equal(points, [[0, 0, 0], [1, 0, 0], [0, 1, 0]])
        np.testing.assert_array_equal(triangles, [[0, 1, 2]])
        np.testing.assert_array_equal(ids, [101, 102, 103]); np.testing.assert_array_equal(owners, [91])
        assert ids.dtype.kind == 'i' and reader.identifier_conversions == [
            {'name': 'GlobalNodeID', 'from_dtype': '<f4', 'to_dtype': '<i8', 'exact': True}]
        checks.append('surface_exact_float_ids_'+str(appended))
    for label, ids in [('fractional', [101, 102.5, 103]), ('negative', [-1, 102, 103]),
                       ('duplicate', [101, 101, 103]), ('inexact_range', [101, 102, 2**24+2]),
                       ('nonfinite', [101, 102, np.nan])]:
        reject('surface_ids_'+label, lambda ids=ids: InlineVtk(polydata(ids)).geometry())
    reject('surface_mixed_cells', lambda: InlineVtk(polydata(extra_vertices=1)).geometry())
    raw = polydata()
    offsets = re.findall(rb'offset="(\d+)"', raw)
    reject('bounded_duplicate_offsets', lambda: InlineVtk(raw.replace(b'offset="'+offsets[1]+b'"', b'offset="0"', 1)))
    reject('bounded_wrong_appended_encoding', lambda: InlineVtk(raw.replace(b'encoding="base64"', b'encoding="raw"')))
    reject('bounded_missing_appended_marker', lambda: InlineVtk(raw.replace(b'\n   _', b'\n   ')))
    reject('bounded_corrupt_appended_payload', lambda: InlineVtk(raw.replace(b'\n   _', b'\n   _~')).geometry())
    return checks


def compare_real(path, output):
    raw = path.read_bytes()
    old = VtkReference(raw, maximum_input_bytes=1_000_000_000, maximum_decoded_bytes=2_000_000_000)
    reader = StreamVtk(io.BytesIO(raw), len(raw)); selected = []
    for key in reader.specs:
        if key[0] in ['Points', 'Cells'] or key[1] in ['GlobalNodeID', 'GlobalElementID']:
            selected.append(key)
    for prefix in ['pressure_', 'velocity_']:
        choices = sorted(k for k in reader.specs if k[0] == 'PointData' and k[1] and k[1].startswith(prefix))
        if choices:
            selected.append(choices[0]); selected.append(choices[-1])
    selected = list(dict.fromkeys(selected)); compared = []
    for key, value in reader.arrays(selected):
        reference = old.array(*key); np.testing.assert_array_equal(value, reference)
        compared.append({'section': key[0], 'name': key[1], 'shape': list(value.shape), 'dtype': value.dtype.str})
    stats = reader.finish()
    return {'path': str(path), 'sha256': sha(path), 'arrays_exact': compared, 'stream': stats}


def main():
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--reference', action='append', type=Path, default=[])
    args = parser.parse_args(); args.output.mkdir(parents=True, exist_ok=False); start = time.monotonic()
    result = {'passed': True, 'checks': checks(args.output),
              'real_comparisons': [compare_real(path, args.output) for path in args.reference],
              'sources_sha256': {str(p): sha(p) for p in [Path(__file__), Path(__file__).with_name('vtk_stream_reference.py'), Path(__file__).with_name('vtk_inline_reference.py')]}}
    result['wall_seconds'] = time.monotonic()-start
    (args.output/'checks.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'passed': True, 'checks': len(result['checks']), 'real_files': len(result['real_comparisons']), 'wall_seconds': result['wall_seconds']}), flush=True)


if __name__ == '__main__':
    main()
