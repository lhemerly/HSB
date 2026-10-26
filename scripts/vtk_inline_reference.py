#!/usr/bin/env python3
"""Independent bounded reader for inline-base64 zlib VTK project geometry."""
import base64
import struct
import xml.etree.ElementTree as ET
import zlib

import numpy as np

from vtk_stream_reference import TYPES


class InlineVtk:
    def __init__(self, raw, maximum_input_bytes=200_000_000, maximum_decoded_bytes=500_000_000):
        assert 0 < len(raw) <= maximum_input_bytes <= 500_000_000
        assert 0 < maximum_decoded_bytes <= 2_000_000_000
        assert b'<!DOCTYPE' not in raw.upper() and b'<!ENTITY' not in raw.upper()
        self.root = ET.fromstring(raw)
        assert self.root.tag == 'VTKFile' and self.root.get('type') in ['UnstructuredGrid', 'PolyData']
        assert self.root.get('byte_order') == 'LittleEndian'
        assert self.root.get('header_type', 'UInt32') == 'UInt32'
        assert self.root.get('compressor') == 'vtkZLibDataCompressor'
        pieces = self.root.findall('./'+self.root.get('type')+'/Piece'); assert len(pieces) == 1
        assert self.root.find('AppendedData') is None
        self.piece = pieces[0]; self.maximum_decoded_bytes = maximum_decoded_bytes; self.decoded_bytes = 0
        assert len(list(self.root.iter('DataArray'))) <= 1024

    def array(self, section, name=None):
        nodes = self.piece.findall(section+'/DataArray')
        if name is not None:
            nodes = [n for n in nodes if n.get('Name') == name]
        assert len(nodes) == 1; node = nodes[0]
        assert node.get('format') == 'binary' and node.get('type') in TYPES
        components = int(node.get('NumberOfComponents', '1')); assert 1 <= components <= 16
        encoded = ''.join((node.text or '').split()).encode('ascii'); assert len(encoded) >= 16
        blocks, size, last = struct.unpack('<III', base64.b64decode(encoded[:16], validate=True))
        assert 0 < blocks <= 100_000 and 0 < size <= 1_000_000 and last <= size
        last = last or size; expected = (blocks-1)*size+last
        assert 0 < expected <= 256_000_000 and self.decoded_bytes+expected <= self.maximum_decoded_bytes
        header_bytes = 4*(3+blocks); prefix = 4*((header_bytes+2)//3)
        header = base64.b64decode(encoded[:prefix], validate=True); assert len(header) == header_bytes
        lengths = struct.unpack_from('<'+'I'*blocks, header, 12)
        assert all(0 < n <= 1_065_536 for n in lengths)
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
        connectivity = self.array(section, 'connectivity'); offsets = self.array(section, 'offsets')
        assert connectivity.dtype.kind in 'iu' and offsets.dtype.kind in 'iu'
        assert np.array_equal(offsets, np.arange(1, count+1)*width)
        assert connectivity.size == count*width and connectivity.min() >= 0 and connectivity.max() < len(points)
        if volume:
            assert np.all(self.array('Cells', 'types') == 10)
        cells = connectivity.reshape(-1, width).astype(np.uint32)
        ids = self.array('PointData', 'GlobalNodeID'); element_ids = self.array('CellData', 'GlobalElementID')
        assert ids.dtype.kind in 'iu' and element_ids.dtype.kind in 'iu'
        assert len(ids) == len(points) and len(np.unique(ids)) == len(ids) and len(element_ids) == count
        return points, cells, ids, element_ids
