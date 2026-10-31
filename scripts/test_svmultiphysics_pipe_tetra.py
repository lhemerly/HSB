#!/usr/bin/env python3
"""Small analytic checks for the pipe hexahedron subdivision."""
import hashlib
import io
import unittest
from unittest.mock import patch

import numpy as np

from prepare_svmultiphysics_pipe_tetra import gauss_volume, subdivide
from fetch_svmultiphysics_pipe import fetch_data


class HexSubdivisionTest(unittest.TestCase):
    def setUp(self):
        self.points = np.array([
            [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
            [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
            [2, 0, 0], [2, 1, 0], [2, 0, 1], [2, 1, 1],
        ], dtype=float)
        self.cells = np.array([[0, 1, 2, 3, 4, 5, 6, 7],
                               [1, 8, 9, 2, 5, 10, 11, 6]])

    def test_two_adjacent_unit_cubes_share_a_face_center(self):
        points, cells, boundary, parents, _ = subdivide(self.points, self.cells)
        self.assertEqual((len(points), len(cells), len(boundary), len(parents)), (25, 48, 10, 25))
        self.assertEqual(sum(kind == 'face' for _, kind in parents), 11)
        volume, minimum_jacobian = gauss_volume(self.points, self.cells)
        self.assertAlmostEqual(volume, 2.0, places=13)
        self.assertGreater(minimum_jacobian, 0)
        xyz = points[cells]
        determinants = np.linalg.det(xyz[:, 1:] - xyz[:, :1])
        self.assertTrue(np.all(determinants > 0))
        self.assertAlmostEqual(determinants.sum() / 6, 2.0, places=13)

    def test_inverted_hex_is_rejected_by_jacobian_check(self):
        inverted = self.cells[:1, [1, 0, 3, 2, 5, 4, 7, 6]]
        with self.assertRaises(ValueError):
            gauss_volume(self.points, inverted)

    def test_degenerate_hex_is_rejected(self):
        broken = self.points.copy()
        broken[6] = broken[5]
        with self.assertRaises(ValueError):
            subdivide(broken, self.cells[:1])


class FetchIntegrityTest(unittest.TestCase):
    def test_exact_size_and_hash_required(self):
        payload = b'known fixture'
        expected = {'size': len(payload), 'sha256': hashlib.sha256(payload).hexdigest()}
        with patch('urllib.request.urlopen', return_value=io.BytesIO(payload)):
            self.assertEqual(fetch_data('https://example.invalid/artifact', expected), payload)
        for mutated in (payload[:-1], payload + b'x', b'x' * len(payload)):
            with patch('urllib.request.urlopen', return_value=io.BytesIO(mutated)):
                with self.assertRaises(ValueError):
                    fetch_data('https://example.invalid/artifact', expected)


if __name__ == '__main__':
    unittest.main()
