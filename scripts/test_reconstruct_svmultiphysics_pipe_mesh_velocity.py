#!/usr/bin/env python3
"""Small independent checks for the pipe mesh-velocity reconstruction."""
import unittest

import numpy as np

from reconstruct_svmultiphysics_pipe_mesh_velocity import harmonic, interface_velocity


class HarmonicReconstructionTests(unittest.TestCase):
    def setUp(self):
        self.points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.],
                                [0., 0., 1.], [.25, .25, .25]])
        self.cells = np.array([[4, 1, 2, 3], [0, 4, 2, 3],
                               [0, 1, 4, 3], [0, 1, 2, 4]])

    def test_affine_and_dense_reference(self):
        for values in (self.points @ np.array([[1., 2., -1.], [3., -2., 1.],
                                               [2., 1., 4.]]) + [2., -1., 3.],
                       np.array([[1., 0., 2.], [-3., 4., 2.], [7., -2., 0.],
                                 [2., 5., 3.], [0., 0., 0.]])):
            actual, rows, _ = harmonic(self.points, self.cells, {0, 1, 2, 3}, values, .1)
            # Assemble from shape functions by solving the interpolation system,
            # independently of the vectorized reconstruction implementation.
            matrix = np.zeros((5, 5))
            for cell in self.cells:
                coordinates = np.column_stack((np.ones(4), self.points[cell]))
                coeffs = np.linalg.solve(coordinates, np.eye(4))
                volume = np.linalg.det(coordinates) / 6
                matrix[np.ix_(cell, cell)] += volume * (coeffs[1:].T @ coeffs[1:])
            expected = values.copy()
            expected[4:] = np.linalg.solve(matrix[4:, 4:], -matrix[4:, :4] @ values[:4])
            np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)
            self.assertTrue(all(row['true_residual_norm'] <= row['tolerance'] for row in rows))

    def test_inverted_element_is_rejected(self):
        cells = self.cells.copy()
        cells[0, [0, 1]] = cells[0, [1, 0]]
        with self.assertRaises(ValueError):
            harmonic(self.points, cells, {0, 1, 2, 3}, np.zeros((5, 3)), .1)

    def test_interface_mapping_and_mutations(self):
        face = {'fluid_nodes': [0, 1, 2, 3, 4, 5], 'solid_vertices': [0, 1, 2],
                'weights': [[1., 0., 0.], [0., .5, .5], [0., 0., 1.]]}
        solid = np.array([[1., 2., 3.], [3., 4., 5.], [5., 6., 7.]])
        mapped = interface_velocity([face], 6, solid, {(0, 1, 2)})
        np.testing.assert_allclose(mapped[:3], [solid[0], (solid[1]+solid[2])/2, solid[2]])
        for faces, expected in (([], {(0, 1, 2)}), ([face, face], {(0, 1, 2)}),
                                ([{**face, 'weights': [[2., 0., 0.]]*3}], {(0, 1, 2)})):
            with self.assertRaises(ValueError):
                interface_velocity(faces, 6, solid, expected)


if __name__ == '__main__':
    unittest.main()
