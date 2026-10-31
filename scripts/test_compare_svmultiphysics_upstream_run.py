#!/usr/bin/env python3
"""Check that upstream comparison reports mismatches instead of hiding them."""
import unittest
from unittest import mock

import numpy as np

import compare_svmultiphysics_upstream_run as comparison


class FakeVtk:
    def __init__(self, raw):
        self.raw = raw
        self.root = self

    def iter(self, unused):
        return iter(())

    def array(self, section, name=None):
        if section == 'Points':
            return np.array([[1., 0., 0.]]) if self.raw != b'bad-geometry' else np.array([[2., 0., 0.]])
        if section in ('Cells', 'CellData'):
            return np.array([0])
        if name == 'Pressure':
            return np.array([100.]) if self.raw != b'bad-pressure' else np.array([101.])
        return np.array([[1., 2., 3.]])


class ComparisonTests(unittest.TestCase):
    def run_case(self, actual):
        with mock.patch.object(comparison, 'REFERENCE_SHA256', comparison.sha(b'reference')):
            with mock.patch.object(comparison, 'InlineVtk', FakeVtk):
                return comparison.compare(b'reference', actual)

    def test_matching_case_and_changed_field(self):
        self.assertTrue(self.run_case(b'matching')['field_tolerances_passed'])
        report = self.run_case(b'bad-pressure')
        self.assertFalse(report['field_tolerances_passed'])
        self.assertEqual(report['fields']['Pressure']['failed_components'], 1)
        self.assertEqual(report['time_metadata'], 'absent')

    def test_wrong_geometry_and_reference_are_rejected(self):
        with self.assertRaises(ValueError):
            self.run_case(b'bad-geometry')
        with self.assertRaises(ValueError):
            comparison.compare(b'not-the-pinned-reference', b'anything')

    def test_nonfinite_and_shape_mismatch_are_rejected(self):
        for a, b in ((np.array([np.nan]), np.array([0.])), (np.array([0., 1.]), np.array([0.]))):
            with self.assertRaises(ValueError):
                comparison.field_metrics(a, b, 1e-6)


if __name__ == '__main__':
    unittest.main()
