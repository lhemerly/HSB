#!/usr/bin/env python3
"""Independent bounded reader for inline/appended-base64 zlib project geometry."""
import base64
import struct
import xml.etree.ElementTree as ET
import zlib

import numpy as np

from vtk_stream_reference import TYPES


class InlineVtk:
    def __init__(self, raw, maximum_input_bytes=200_000_000, maximum_decoded_bytes=500_000_000,
                 maximum_block_bytes=1_000_000, maximum_compressed_block_bytes=1_065_536):
        assert 0 < len(raw) <= maximum_input_bytes <= 500_000_000
        assert 0 < maximum_decoded_bytes <= 2_000_000_000
        assert 0 < maximum_block_bytes <= maximum_decoded_bytes
        assert 0 < maximum_compressed_block_bytes <= maximum_input_bytes
        self.maximum_block_bytes = maximum_block_bytes
        self.maximum_compressed_block_bytes = maximum_compressed_block_bytes
        assert b'<!DOCTYPE' not in raw.upper() and b'<!ENTITY' not in raw.upper()
        self.root = ET.fromstring(raw)
        assert self.root.tag == 'VTKFile' and self.root.get('type') in ['UnstructuredGrid', 'PolyData']
        assert self.root.get('byte_order') == 'LittleEndian'
        assert self.root.get('header_type', 'UInt32') == 'UInt32'
        assert self.root.get('compressor') == 'vtkZLibDataCompressor'
        pieces = self.root.findall('./'+self.root.get('type')+'/Piece'); assert len(pieces) == 1
        self.piece = pieces[0]; self.maximum_decoded_bytes = maximum_decoded_bytes; self.decoded_bytes = 0
        arrays = list(self.root.iter('DataArray')); assert len(arrays) <= 1024
        appended = self.root.findall('AppendedData'); assert len(appended) <= 1
        self.appended = None; self.appended_offsets = []; self.identifier_conversions = []
        if appended:
            assert appended[0].get('encoding') == 'base64'
            encoded = (appended[0].text or '').lstrip(); assert encoded.startswith('_')
            self.appended = encoded[1:].rstrip().encode('ascii')
            offsets = [int(node.attrib['offset']) for node in arrays if node.get('format') == 'appended']
            assert offsets and len(set(offsets)) == len(offsets)
            assert all(0 <= offset < len(self.appended) for offset in offsets)
            self.appended_offsets = sorted(offsets)
        field_nodes = self.root.findall('./'+self.root.get('type')+'/FieldData/DataArray') + self.piece.findall('FieldData/DataArray')
        assert all(node.get('format') == 'binary' or
                   (node.get('format') == 'appended' and self.appended is not None) or
                   (node.get('format') == 'ascii' and node in field_nodes and node.get('Name') == 'TimeValue')
                   for node in arrays)

    def array(self, section, name=None):
        nodes = self.piece.findall(section+'/DataArray')
        if name is not None:
            nodes = [n for n in nodes if n.get('Name') == name]
        assert len(nodes) == 1
        return self.array_node(nodes[0])

    def array_node(self, node):
        assert node.get('type') in TYPES
        components = int(node.get('NumberOfComponents', '1')); assert 1 <= components <= 16
        if node.get('format') == 'ascii':
            assert node.get('Name') == 'TimeValue' and node.get('type') in ('Float32', 'Float64') and components == 1
            content = node.text or ''; assert len(content) <= 128
            words = content.split(); assert len(words) == 1
            value = np.array([float(words[0])], dtype=np.float64)
            assert np.isfinite(value).all()
            self.decoded_bytes += value.nbytes; assert self.decoded_bytes <= self.maximum_decoded_bytes
            return value
        if node.get('format') == 'binary':
            encoded = ''.join((node.text or '').split()).encode('ascii')
        else:
            start = int(node.attrib['offset'])
            end = next((x for x in self.appended_offsets if x > start), len(self.appended))
            encoded = self.appended[start:end].strip()
        assert len(encoded) >= 16
        blocks, size, last = struct.unpack('<III', base64.b64decode(encoded[:16], validate=True))
        assert 0 < blocks <= 100_000 and 0 < size <= self.maximum_block_bytes and last <= size
        last = last or size; expected = (blocks-1)*size+last
        assert 0 < expected <= 256_000_000 and self.decoded_bytes+expected <= self.maximum_decoded_bytes
        header_bytes = 4*(3+blocks); prefix = 4*((header_bytes+2)//3)
        header = base64.b64decode(encoded[:prefix], validate=True); assert len(header) == header_bytes
        lengths = struct.unpack_from('<'+'I'*blocks, header, 12)
        assert all(0 < n <= self.maximum_compressed_block_bytes for n in lengths)
        payload_bytes = sum(lengths)
        assert len(encoded)-prefix == 4*((payload_bytes+2)//3)
        payload = base64.b64decode(encoded[prefix:], validate=True); assert len(payload) == payload_bytes
        output = bytearray(expected); cursor = 0; written = 0
        for i, length in enumerate(lengths):
            limit = last if i+1 == blocks else size
            decoder = zlib.decompressobj(); chunk = decoder.decompress(payload[cursor:cursor+length], limit+1)
            assert len(chunk) == limit and decoder.eof and not decoder.unused_data and not decoder.unconsumed_tail
            output[written:written+limit] = chunk; written += limit; cursor += length
        assert written == expected and cursor == len(payload)
        dtype = np.dtype(TYPES[node.attrib['type']]); assert expected % (components*dtype.itemsize) == 0
        value = np.frombuffer(output, dtype=dtype); assert np.isfinite(value).all()
        self.decoded_bytes += expected
        return value.reshape(-1, components) if components > 1 else value

    def geometry(self):
        points = self.array('Points').astype(np.float64)
        assert points.shape == (int(self.piece.attrib['NumberOfPoints']), 3)
        volume = self.root.get('type') == 'UnstructuredGrid'
        section, attr, width = ('Cells', 'NumberOfCells', 4) if volume else ('Polys', 'NumberOfPolys', 3)
        count = int(self.piece.attrib[attr]); assert 0 < len(points) <= 1_000_000 and 0 < count <= 5_000_000
        if not volume:
            assert all(int(self.piece.get(name, '0')) == 0 for name in ['NumberOfVerts', 'NumberOfLines', 'NumberOfStrips'])
        connectivity = self.array(section, 'connectivity'); offsets = self.array(section, 'offsets')
        assert connectivity.dtype.kind in 'iu' and offsets.dtype.kind in 'iu'
        assert np.array_equal(offsets, np.arange(1, count+1)*width)
        assert connectivity.size == count*width and connectivity.min() >= 0 and connectivity.max() < len(points)
        if volume:
            assert np.all(self.array('Cells', 'types') == 10)
        cells = connectivity.reshape(-1, width).astype(np.uint32)
        ids = self.array('PointData', 'GlobalNodeID'); element_ids = self.array('CellData', 'GlobalElementID')
        def identifiers(values, name):
            if values.dtype.kind == 'f':
                # Legacy VTK surfaces encode IDs as floats. Accept only the exact
                # integer range, never round, interpolate, or infer missing IDs.
                limit = 2**(24 if values.dtype.itemsize == 4 else 53)
                assert np.all(values >= 0) and np.all(values <= limit)
                assert np.array_equal(values, np.trunc(values))
                converted = values.astype(np.int64)
                assert np.array_equal(converted.astype(values.dtype), values)
                self.identifier_conversions.append({'name': name, 'from_dtype': values.dtype.str,
                                                    'to_dtype': '<i8', 'exact': True})
                return converted
            assert values.dtype.kind in 'iu'
            return values
        ids = identifiers(ids, 'GlobalNodeID'); element_ids = identifiers(element_ids, 'GlobalElementID')
        assert len(ids) == len(points) and len(np.unique(ids)) == len(ids) and len(element_ids) == count
        return points, cells, ids, element_ids
