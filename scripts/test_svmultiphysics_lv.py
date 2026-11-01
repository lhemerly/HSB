#!/usr/bin/env python3
"""Use real native output and independent mutated encodings to test LV gates."""
import base64
from pathlib import Path
import struct
import sys
import unittest
import xml.etree.ElementTree as ET
import zlib

import numpy as np

import compare_svmultiphysics_lv as comparison
from vtk_inline_reference import InlineVtk
from vtk_stream_reference import TYPES


def rewrite(raw, field=None, change=None, omit_time=False):
    reader = InlineVtk(raw)
    for node in list(reader.root.iter('DataArray')):
        values = reader.array_node(node).copy()
        if node.get('Name') == field:
            values = change(values)
        payload = values.astype(TYPES[node.get('type')]).tobytes()
        compressed = zlib.compress(payload)
        header = struct.pack('<IIII', 1, len(payload), len(payload), len(compressed))
        node.text = (base64.b64encode(header)+base64.b64encode(compressed)).decode()
        node.set('format', 'binary')
        node.attrib.pop('offset', None)
    for node in reader.root.findall('AppendedData'):
        reader.root.remove(node)
    if omit_time:
        field_data = reader.root.find('./UnstructuredGrid/FieldData')
        for node in list(field_data):
            if node.get('Name') == 'TimeValue':
                field_data.remove(node)
    return ET.tostring(reader.root)


class LvTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        root = Path(__file__).resolve().parents[1]
        cls.reference = (root/'examples/svmultiphysics-lv/result_005.vtu').read_bytes()
        cls.actual = Path(sys.argv[1]).read_bytes()

    def test_real_native_fields_and_reencoded_equivalent(self):
        self.assertTrue(comparison.compare(self.reference, self.actual)['reproduction_passed'])
        self.assertTrue(comparison.compare(self.reference, rewrite(self.actual))['reproduction_passed'])

    def test_changed_displacement_fails_fixed_field_gate(self):
        def changed(values):
            values[0, 0] += 1e-5
            return values
        result = comparison.compare(self.reference, rewrite(self.actual, 'Displacement', changed))
        self.assertFalse(result['reproduction_passed'])
        self.assertGreater(result['fields']['Displacement']['failed_components'], 0)

    def test_time_missing_wrong_and_strict_relative_roundoff(self):
        self.assertFalse(comparison.compare(self.reference, rewrite(self.actual, omit_time=True))['reproduction_passed'])
        for value in (.04, .05+1e-13):
            with self.subTest(value=value):
                result = comparison.compare(self.reference, rewrite(self.actual, 'TimeValue', lambda x: np.full_like(x, value)))
                self.assertTrue(result['field_tolerances_passed'])
                self.assertFalse(result['reproduction_passed'])
        self.assertTrue(comparison.compare(self.reference, rewrite(self.actual, 'TimeValue', lambda x: np.full_like(x, .05+1e-15)))['reproduction_passed'])

    def test_geometry_and_reference_byte_changes_reject(self):
        def changed(values):
            values[0, 0] += 1e-4
            return values
        with self.assertRaises(ValueError):
            comparison.compare(self.reference, rewrite(self.actual, 'Points', changed))
        with self.assertRaises(ValueError):
            comparison.compare(self.reference+b'\n', self.actual)

    def test_independent_inverted_deformation_detected(self):
        points = InlineVtk(self.actual).array('Points').astype(np.float64)
        result = comparison.compare(self.reference, rewrite(self.actual, 'Displacement', lambda x: -2*points))
        self.assertFalse(result['p1_jacobian']['positive'])
        self.assertFalse(result['reproduction_passed'])


if __name__ == '__main__':
    # Keep the actual native path out of unittest's test-name arguments.
    unittest.main(argv=[sys.argv[0]])
