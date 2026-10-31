#!/usr/bin/env python3
"""Analytic affine-flow checks for the ALE convection decomposition."""
import math
import unittest

from audit_tetra_p2_trace_energy import convection_decomposition


class ConvectionIdentityTest(unittest.TestCase):
    def setUp(self):
        normal = [1 / math.sqrt(3)] * 3
        self.meta = {
            'rho': 1.,
            'cells': [[0, 1, 2, 3]],
            'cell_nodes': [[0, 1, 2, 3, 4, 5, 6, 7, 8, 9]],
            'traction_faces': [3],
            'boundary_faces': [
                {'vertices': [0, 2, 1], 'normal': [0., 0., -1.]},
                {'vertices': [0, 1, 3], 'normal': [0., -1., 0.]},
                {'vertices': [0, 3, 2], 'normal': [-1., 0., 0.]},
                {'vertices': [1, 2, 3], 'normal': normal},
            ],
        }
        self.frame = {
            'vertices_m': [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            # u = (x, 0, 0) at the four vertices and six edge nodes.
            'velocity_m_s': [[x, 0., 0.] for x in (0., 1., 0., 0., 0.5, 0., 0., 0.5, 0.5, 0.)],
            'mesh_vertex_velocity_m_s': [[0., 0., 0.]] * 4,
        }

    def test_stationary_mesh_identity(self):
        result = convection_decomposition(self.meta, self.frame, 8)
        self.assertAlmostEqual(result['surface_power_w'], 1 / 40, places=12)
        self.assertAlmostEqual(result['fluid_divergence_correction_w'], 1 / 120, places=12)
        self.assertAlmostEqual(result['mesh_divergence_correction_w'], 0., places=12)
        self.assertAlmostEqual(result['reconstructed_convection_power_w'], 1 / 60, places=12)

    def test_moving_mesh_identity(self):
        self.frame['mesh_vertex_velocity_m_s'] = [[0., 0., 0.], [0.25, 0., 0.], [0., 0., 0.], [0., 0., 0.]]
        result = convection_decomposition(self.meta, self.frame, 8)
        self.assertAlmostEqual(result['surface_power_w'], 0.75 / 40, places=12)
        self.assertAlmostEqual(result['fluid_divergence_correction_w'], 1 / 120, places=12)
        self.assertAlmostEqual(result['mesh_divergence_correction_w'], 0.25 / 120, places=12)
        self.assertAlmostEqual(result['reconstructed_convection_power_w'], 0.75 / 60, places=12)


if __name__ == '__main__':
    unittest.main()
