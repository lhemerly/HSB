#!/usr/bin/env python3
"""Regression tests for periodic cell-center Fourier interpolation."""
import unittest

import numpy as np
from audit_mixed_flow_reference import sample_centers


class CellCenterSamplingTests(unittest.TestCase):
    def test_frequencies_previously_truncated_are_preserved(self):
        n = 72
        q = (np.arange(n) + .5) * 2 * np.pi / n
        z, y, x = np.meshgrid(q, q, q, indexing='ij')
        for target, mode in ((24, 7), (48, 14)):
            with self.subTest(target=target, mode=mode):
                values = np.cos(mode*x + 2*y - z)
                actual, imaginary = sample_centers(values, target)
                q2 = (np.arange(target) + .5) * 2 * np.pi / target
                z2, y2, x2 = np.meshgrid(q2, q2, q2, indexing='ij')
                expected = np.cos(mode*x2 + 2*y2 - z2)
                np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=0)
                self.assertLess(imaginary, 1e-12)

    def test_constant_vector_field_preserves_components(self):
        values = np.broadcast_to(np.array([1., -2., 3.]), (72, 72, 72, 3))
        actual, imaginary = sample_centers(values, 12)
        np.testing.assert_allclose(actual, np.broadcast_to([1., -2., 3.], actual.shape), atol=1e-12)
        self.assertLess(imaginary, 1e-12)


if __name__ == '__main__':
    unittest.main()
