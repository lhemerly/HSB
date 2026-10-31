#!/usr/bin/env python3
"""Exercise actual VTU decoding and comparison, including output time."""
import base64
from pathlib import Path
import struct
import sys
import tempfile
import unittest
from unittest import mock
import zlib

import numpy as np

import compare_svmultiphysics_upstream_run as comparison


def binary(values, dtype):
    raw = np.asarray(values, dtype=dtype).tobytes()
    zipped = zlib.compress(raw)
    header = struct.pack('<IIII', 1, len(raw), len(raw), len(zipped))
    return (base64.b64encode(header)+base64.b64encode(zipped)).decode('ascii')


def array(name, values, vtk_type='Float64', dtype='<f8', components=1):
    return (f'<DataArray Name="{name}" type="{vtk_type}" NumberOfComponents="{components}" format="binary">'
            f'{binary(values, dtype)}</DataArray>')


def vtu(time_data='', pressure=100., point=1., extra=''):
    points = array('points', [point, 0., 0.], components=3)
    cells = ''.join(array(n, [v], 'Int32', '<i4') for n, v in [('connectivity', 0), ('offsets', 1), ('types', 10)])
    cell_data = ''.join(array(n, [0], 'Int32', '<i4') for n in ('Domain_ID', 'Mesh_ID'))
    fields = array('Pressure', [pressure])+array('Displacement', [1., 2., 3.], components=3)+array('Velocity', [4., 5., 6.], components=3)
    return (f'<VTKFile type="UnstructuredGrid" byte_order="LittleEndian" header_type="UInt32" compressor="vtkZLibDataCompressor">'
            f'<UnstructuredGrid>{time_data}<Piece NumberOfPoints="1" NumberOfCells="1">'
            f'<Points>{points}</Points><Cells>{cells}</Cells><CellData>{cell_data}</CellData>'
            f'<PointData>{fields}{extra}</PointData></Piece></UnstructuredGrid></VTKFile>').encode()


def ascii_time(value):
    return f'<FieldData><DataArray Name="TimeValue" type="Float64" NumberOfTuples="1" format="ascii">{value}</DataArray></FieldData>'


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        self.reference = vtu()
        self.pin = mock.patch.object(comparison, 'REFERENCE_SHA256', comparison.sha(self.reference))
        self.pin.start(); self.addCleanup(self.pin.stop)

    def compare(self, actual):
        return comparison.compare(self.reference, actual)

    def test_missing_time_is_not_a_reproduction_pass(self):
        result = self.compare(self.reference)
        self.assertTrue(result['field_tolerances_passed'])
        self.assertEqual(result['time_metadata']['status'], 'absent')
        self.assertFalse(result['reproduction_passed'])

    def test_ascii_and_binary_time_and_wrong_time(self):
        times = [ascii_time('0.0005'),
                 '<FieldData>'+array('TimeValue', [.0005])+'</FieldData>',
                 '<FieldData>'+array('TimeValue', [.0005], 'Float32', '<f4')+'</FieldData>']
        for time in times:
            with self.subTest(time=time):
                report = self.compare(vtu(time))
                self.assertTrue(report['reproduction_passed'])
                self.assertEqual(report['time_metadata']['status'], 'verified')
        report = self.compare(vtu(ascii_time('.0004')))
        self.assertTrue(report['field_tolerances_passed'])
        self.assertFalse(report['reproduction_passed'])
        self.assertEqual(report['time_metadata']['status'], 'mismatch')

    def test_appended_time(self):
        time = '<FieldData><DataArray Name="TimeValue" type="Float64" format="appended" offset="0"/></FieldData>'
        raw = vtu(time).replace(b'</VTKFile>',
            ('<AppendedData encoding="base64">_'+binary([.0005], '<f8')+'</AppendedData></VTKFile>').encode())
        self.assertTrue(self.compare(raw)['reproduction_passed'])

    def test_bad_and_duplicate_times_are_rejected(self):
        for time in (ascii_time('nan'), ascii_time('1 2'), ascii_time('.0005')*2,
                     ascii_time('.0005').replace('NumberOfTuples="1"', 'NumberOfTuples="2"'),
                     '<FieldData>'+array('TimeValue', [1, 2])+'</FieldData>'):
            with self.subTest(time=time), self.assertRaises((ValueError, AssertionError)):
                self.compare(vtu(time))
        with self.assertRaises(ValueError):
            self.compare(vtu(extra=array('TimeValue', [.0005])))

    def test_changed_pressure_geometry_and_reference_are_rejected(self):
        report = self.compare(vtu(ascii_time('.0005'), pressure=101.))
        self.assertFalse(report['field_tolerances_passed'])
        self.assertFalse(report['reproduction_passed'])
        with self.assertRaises(ValueError):
            self.compare(vtu(point=2.))
        with self.assertRaises(ValueError):
            comparison.compare(b'not-the-pinned-reference', self.reference)

    def test_cli_retains_report_and_exits_nonzero_when_time_absent(self):
        with tempfile.TemporaryDirectory() as directory:
            p = Path(directory); (p/'ref.vtu').write_bytes(self.reference); (p/'out.vtu').write_bytes(self.reference)
            with mock.patch.object(sys, 'argv', ['compare', str(p/'ref.vtu'), str(p/'out.vtu'), str(p/'report.json')]):
                with self.assertRaises(SystemExit) as error:
                    comparison.main()
            self.assertEqual(error.exception.code, 1)
            self.assertIn('"status": "absent"', (p/'report.json').read_text())

    def test_nonfinite_and_shape_mismatch_are_rejected(self):
        for a, b in ((np.array([np.nan]), np.array([0.])), (np.array([0., 1.]), np.array([0.]))):
            with self.assertRaises(ValueError):
                comparison.field_metrics(a, b, 1e-6)


if __name__ == '__main__':
    unittest.main()
