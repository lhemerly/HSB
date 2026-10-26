#!/usr/bin/env python3
"""Bounded forward-only research decoder for raw/base64-appended zlib tetrahedral VTU.

Selected arrays are yielded in file order. Unselected payloads are skipped, not
decoded or certified. This reference codec is separate from native API ingestion.
"""
from dataclasses import dataclass
import base64
import re
import struct
import hashlib
import xml.etree.ElementTree as ET
import zlib

import numpy as np


@dataclass(frozen=True)
class Limits:
    input_bytes: int = 8_000_000_000
    header_bytes: int = 2_000_000
    points: int = 1_000_000
    cells: int = 5_000_000
    arrays: int = 1024
    array_bytes: int = 256_000_000
    decoded_bytes: int = 8_000_000_000
    block_bytes: int = 1_000_000
    read_bytes: int = 65_536


TYPES = {'Int32': '<i4', 'Int64': '<i8', 'UInt32': '<u4', 'UInt64': '<u8',
         'UInt8': '|u1', 'Float32': '<f4', 'Float64': '<f8'}
MARKER = re.compile(rb'<AppendedData\s+encoding="(raw|base64)"\s*>\s*_')


class StreamVtk:
    def __init__(self, stream, size, limits=Limits()):
        assert isinstance(size, int) and 0 < size <= limits.input_bytes <= 16_000_000_000
        assert 0 < limits.header_bytes <= 4_000_000 and 0 < limits.read_bytes <= 1_000_000
        assert 0 < limits.block_bytes <= 1_000_000 and 0 < limits.array_bytes <= 512_000_000
        assert 0 < limits.decoded_bytes <= 16_000_000_000
        assert 0 < limits.points <= 2_000_000 and 0 < limits.cells <= 8_000_000
        assert 0 < limits.arrays <= 4096
        self.stream, self.size, self.limits = stream, size, limits
        self.source_bytes = self.position = self.decoded_bytes = 0
        self.buffer = bytearray(); self.completed = False; self.used = False
        self.maximum_read = self.maximum_array = self.maximum_block = 0
        raw = bytearray()
        while True:
            assert len(raw) < limits.header_bytes, 'VTU header limit'
            chunk = self._source_read(min(limits.read_bytes, limits.header_bytes-len(raw)))
            assert chunk, 'truncated VTU header'
            raw.extend(chunk); marker = MARKER.search(raw)
            if marker is not None:
                break
        xml = bytes(raw[:marker.start()])+b'</VTKFile>'
        assert b'<!DOCTYPE' not in xml.upper() and b'<!ENTITY' not in xml.upper()
        self.root = ET.fromstring(xml)
        assert self.root.tag == 'VTKFile' and self.root.get('type') == 'UnstructuredGrid'
        assert self.root.get('byte_order') == 'LittleEndian'
        assert self.root.get('header_type', 'UInt32') == 'UInt32'
        assert self.root.get('compressor') == 'vtkZLibDataCompressor'
        pieces = self.root.findall('./UnstructuredGrid/Piece'); assert len(pieces) == 1
        self.piece = pieces[0]
        self.points = int(self.piece.attrib['NumberOfPoints']); self.cells = int(self.piece.attrib['NumberOfCells'])
        assert 0 < self.points <= limits.points and 0 < self.cells <= limits.cells
        self.appended_start = marker.end(); self.position = marker.end()
        self.encoding = marker.group(1).decode('ascii')
        self.buffer = bytearray(raw[marker.end():]); self.header = bytes(raw[:marker.end()])
        self.specs = {}; offsets = []
        for section in ['PointData', 'CellData', 'Points', 'Cells']:
            for node in self.piece.findall(section+'/DataArray'):
                assert node.get('format') == 'appended' and node.get('type') in TYPES
                key = (section, node.get('Name')); assert key not in self.specs
                components = int(node.get('NumberOfComponents', '1'))
                assert 1 <= components <= 16
                offset = int(node.attrib['offset']); assert 0 <= offset < size-self.appended_start
                self.specs[key] = {'offset': offset, 'components': components,
                                   'type': node.attrib['type'], 'dtype': np.dtype(TYPES[node.attrib['type']])}
                offsets.append(offset)
        assert 0 < len(self.specs) <= limits.arrays and len(set(offsets)) == len(offsets)
        assert len(list(self.root.iter('DataArray'))) == len(self.specs)
        self.offsets = sorted(offsets)

    def _source_read(self, count):
        assert 0 <= count <= self.limits.read_bytes
        self.maximum_read = max(self.maximum_read, count)
        value = self.stream.read(count)
        assert isinstance(value, bytes) and len(value) <= count
        self.source_bytes += len(value); assert self.source_bytes <= self.size
        return value

    def _read(self, count):
        assert 0 <= count <= 4_000_000 and self.position+count <= self.size
        result = bytearray()
        if self.buffer:
            take = min(count, len(self.buffer)); result.extend(self.buffer[:take]); del self.buffer[:take]
        while len(result) < count:
            value = self._source_read(min(self.limits.read_bytes, count-len(result)))
            assert value, 'truncated VTU payload'
            result.extend(value)
        self.position += count
        return result

    def _skip_to(self, position):
        assert self.position <= position <= self.size, 'backward array access'
        while self.position < position:
            self._read(min(self.limits.read_bytes, position-self.position))

    def key(self, section, name=None):
        choices = [key for key in self.specs if key[0] == section and (name is None or key[1] == name)]
        assert len(choices) == 1
        return choices[0]

    def expected_bytes(self, key):
        section, name = key; spec = self.specs[key]; components = spec['components']
        if section in ['Points', 'PointData']:
            tuples = self.points
            if section == 'Points':
                assert components == 3 and spec['dtype'].kind == 'f'
        elif section == 'CellData':
            tuples = self.cells
        else:
            assert section == 'Cells' and components == 1 and name in ['connectivity', 'offsets', 'types']
            assert spec['dtype'].kind in 'iu'
            if name == 'types':
                assert spec['dtype'] == np.dtype('|u1')
            tuples = self.cells*(4 if name == 'connectivity' else 1)
        return tuples*components*spec['dtype'].itemsize

    def _compression_header(self):
        wire = self._read(12 if self.encoding == 'raw' else 16)
        first = wire if self.encoding == 'raw' else base64.b64decode(wire, validate=True)
        blocks, block_size, last = struct.unpack('<III', first)
        assert 0 < blocks <= 100_000 and 0 < block_size <= self.limits.block_bytes and last <= block_size
        header_bytes = 4*(3+blocks)
        header_wire_bytes = header_bytes if self.encoding == 'raw' else 4*((header_bytes+2)//3)
        wire.extend(self._read(header_wire_bytes-len(wire)))
        header = wire if self.encoding == 'raw' else base64.b64decode(wire, validate=True)
        assert len(header) == header_bytes
        lengths = struct.unpack_from('<'+'I'*blocks, header, 12)
        assert all(0 < n <= self.limits.block_bytes+65_536 for n in lengths)
        return blocks, block_size, last, lengths, wire

    def _payload_wire_bytes(self, lengths):
        count = sum(lengths)
        return count if self.encoding == 'raw' else 4*((count+2)//3)

    def _compressed_blocks(self, lengths):
        if self.encoding == 'raw':
            for length in lengths:
                yield self._read(length)
            return
        remaining = self._payload_wire_bytes(lengths); carry = b''
        for length in lengths:
            needed = max(0, length-len(carry)); count = 4*((needed+2)//3)
            assert count <= remaining
            decoded = base64.b64decode(self._read(count), validate=True) if count else b''
            available = carry+decoded; assert len(available) >= length
            carry = available[length:]; remaining -= count
            assert len(carry) <= 2
            yield available[:length]
        assert remaining == 0 and not carry

    def _array(self, key):
        spec = self.specs[key]; start = self.appended_start+spec['offset']
        end = next((self.appended_start+x for x in self.offsets if x > spec['offset']), self.size)
        self._skip_to(start)
        blocks, block_size, last, lengths, _ = self._compression_header()
        last = last or block_size; expected = (blocks-1)*block_size+last
        assert expected == self.expected_bytes(key) and expected <= self.limits.array_bytes
        assert self.decoded_bytes+expected <= self.limits.decoded_bytes
        assert self.position+self._payload_wire_bytes(lengths) <= end
        output = bytearray(expected); cursor = 0
        for index, compressed in enumerate(self._compressed_blocks(lengths)):
            count = last if index+1 == blocks else block_size
            decoder = zlib.decompressobj(); raw = decoder.decompress(compressed, count+1)
            assert len(raw) == count and decoder.eof and not decoder.unused_data and not decoder.unconsumed_tail
            output[cursor:cursor+count] = raw; cursor += count
            self.maximum_block = max(self.maximum_block, len(raw))
        assert cursor == expected
        if spec['offset'] != self.offsets[-1]:
            assert 0 <= end-self.position <= 4096 and not self._read(end-self.position).strip()
        self.decoded_bytes += expected; self.maximum_array = max(self.maximum_array, expected)
        value = np.frombuffer(output, dtype=spec['dtype'])
        assert np.isfinite(value).all()
        return value.reshape(-1, spec['components']) if spec['components'] > 1 else value

    def arrays(self, keys):
        assert not self.used and not self.completed
        keys = list(keys); assert keys and len(set(keys)) == len(keys) and all(k in self.specs for k in keys)
        assert sum(self.expected_bytes(k) for k in keys) <= self.limits.decoded_bytes
        assert all(self.expected_bytes(k) <= self.limits.array_bytes for k in keys)
        self.used = True
        for key in sorted(keys, key=lambda k: self.specs[k]['offset']):
            yield key, self._array(key)

    def finish(self):
        assert not self.completed
        tail = bytearray()
        while self.position < self.size:
            tail.extend(self._read(min(self.limits.read_bytes, self.size-self.position)))
            if len(tail) > 256:
                del tail[:-256]
        assert re.search(rb'</AppendedData>\s*</VTKFile>\s*\Z', tail)
        assert self.source_bytes == self.size and not self.stream.read(1)
        self.completed = True
        return {'input_bytes': self.source_bytes, 'decoded_bytes': self.decoded_bytes,
                'encoding': self.encoding,
                'maximum_read_bytes': self.maximum_read, 'maximum_array_bytes': self.maximum_array,
                'maximum_block_bytes': self.maximum_block, 'input_complete': True}


def write_geometry(path, arrays, points, cells):
    """Write a compact geometry-only VTU for the independent native importer."""
    assert set(k[0] for k in arrays) <= {'Points', 'Cells', 'CellData', 'PointData'}
    assert all(k[0] not in ['PointData', 'CellData'] or k[1] in ['GlobalNodeID', 'GlobalElementID'] for k in arrays)
    root = ET.Element('VTKFile', type='UnstructuredGrid', version='0.1', byte_order='LittleEndian',
                      header_type='UInt32', compressor='vtkZLibDataCompressor')
    grid = ET.SubElement(root, 'UnstructuredGrid'); piece = ET.SubElement(grid, 'Piece', NumberOfPoints=str(points), NumberOfCells=str(cells))
    payloads = []; offset = 0; reverse = {np.dtype(v): k for k, v in TYPES.items()}
    for section in ['PointData', 'CellData', 'Points', 'Cells']:
        parent = ET.SubElement(piece, section)
        for (kind, name), value in arrays.items():
            if kind != section:
                continue
            assert value.dtype in reverse and value.flags.c_contiguous and value.ndim in [1, 2]
            raw = memoryview(value).cast('B'); size = 32768
            chunks = [zlib.compress(raw[i:i+size]) for i in range(0, len(raw), size)]
            assert chunks
            block = struct.pack('<III', len(chunks), size, len(raw)%size or size)
            block += struct.pack('<'+'I'*len(chunks), *(len(c) for c in chunks))+b''.join(chunks)
            attributes = {'type': reverse[value.dtype], 'format': 'appended', 'offset': str(offset)}
            if name is not None:
                attributes['Name'] = name
            if value.ndim == 2:
                attributes['NumberOfComponents'] = str(value.shape[1])
            ET.SubElement(parent, 'DataArray', **attributes); payloads.append(block); offset += len(block)
    prefix = ET.tostring(root, encoding='utf-8')[:-len(b'</VTKFile>')]
    with path.open('xb') as output:
        output.write(prefix+b'<AppendedData encoding="raw">_')
        for block in payloads:
            output.write(block)
        output.write(b'</AppendedData></VTKFile>')


def copy_encoded_arrays(reader, keys, path, maximum_payload_bytes=500_000_000):
    """Copy original compressed blocks into a bounded VTU, without decoding fields.

    This supplies independent native decoders with source bytes, rather than
    re-encoding the numerical output being checked.
    """
    assert not reader.used and not reader.completed and 0 < maximum_payload_bytes <= 500_000_000
    keys = list(keys); assert keys and len(set(keys)) == len(keys) and all(k in reader.specs for k in keys)
    required = [reader.key('Points')]+[reader.key('Cells', n) for n in ['connectivity', 'offsets', 'types']]
    assert all(k in keys for k in required)
    reader.used = True; payloads = {}; receipts = []; total = 0
    for key in sorted(keys, key=lambda k: reader.specs[k]['offset']):
        spec = reader.specs[key]; offset = spec['offset']; reader._skip_to(reader.appended_start+offset)
        blocks, size, last, lengths, wire = reader._compression_header()
        expected = (blocks-1)*size+(last or size)
        assert expected == reader.expected_bytes(key) and expected <= reader.limits.array_bytes
        count = reader._payload_wire_bytes(lengths)
        end = next((reader.appended_start+x for x in reader.offsets if x > offset), reader.size)
        assert reader.position+count <= end
        total += len(wire)+count; assert total <= maximum_payload_bytes
        payload = wire
        while count:
            n = min(count, reader.limits.read_bytes); payload.extend(reader._read(n)); count -= n
        payloads[key] = payload
        receipts.append({'section': key[0], 'name': key[1], 'source_appended_offset': offset,
                         'encoded_bytes': len(payload), 'sha256': hashlib.sha256(payload).hexdigest()})
    stats = reader.finish(); assert reader.decoded_bytes == 0
    root = ET.Element('VTKFile', type='UnstructuredGrid', version='0.1', byte_order='LittleEndian',
                      header_type='UInt32', compressor='vtkZLibDataCompressor')
    piece = ET.SubElement(ET.SubElement(root, 'UnstructuredGrid'), 'Piece',
                          NumberOfPoints=str(reader.points), NumberOfCells=str(reader.cells))
    offset = 0; ordered = []
    for section in ['PointData', 'CellData', 'Points', 'Cells']:
        parent = ET.SubElement(piece, section)
        for key, payload in payloads.items():
            if key[0] != section:
                continue
            spec = reader.specs[key]
            attributes = {'type': spec['type'], 'format': 'appended', 'offset': str(offset),
                          'NumberOfComponents': str(spec['components'])}
            if key[1] is not None:
                attributes['Name'] = key[1]
            ET.SubElement(parent, 'DataArray', **attributes); offset += len(payload); ordered.append(payload)
    prefix = ET.tostring(root, encoding='utf-8')[:-len(b'</VTKFile>')]
    with path.open('xb') as output:
        output.write(prefix+b'<AppendedData encoding="'+reader.encoding.encode('ascii')+b'">_')
        for payload in ordered:
            output.write(payload)
        output.write(b'</AppendedData></VTKFile>')
    return {'arrays': receipts, 'source_stream': stats, 'encoded_payload_bytes': total,
            'numerical_arrays_decoded': False}
