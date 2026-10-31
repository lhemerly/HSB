#!/usr/bin/env python3
"""Analytic traction-work checks for constant and quadratic P2 faces."""
import copy
import unittest

from audit_tetra_p2_reaction import integrate_energy


class TractionEnergyTest(unittest.TestCase):
    def setUp(self):
        self.fixture = {
            'vertices': [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            'old_vertices': [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            'cells': [[0, 1, 2, 3]],
            'cell_nodes': [[0, 1, 2, 3, 4, 5, 6, 7, 8, 9]],
            'velocity': [[2., 0., 0.]] * 10,
            'initial_velocity': [[2., 0., 0.]] * 10,
            'mesh_velocity': [[0., 0., 0.]] * 10,
            'body_force': [[0., 0., 0.]] * 10,
            'momentum_residual_n': [[0., 0., 0.]] * 10,
            'pressure': [0.] * 4,
            'rho': 1., 'mu': 1., 'dt': 0.1,
            'boundary_faces': [{'vertices': [0, 1, 2], 'area': 0.5, 'normal': [0., 0., -1.]}],
            'traction_faces': [0],
            'traction': [[3., 0., 0.]],
        }

    def test_constant_traction_work(self):
        energy = integrate_energy(self.fixture, 8)
        self.assertAlmostEqual(energy['traction_power'], 3., places=12)

    def test_nodal_linear_traction_work(self):
        fixture = copy.deepcopy(self.fixture)
        # The six P2 nodes have y coordinates 0, 0, 1, 0, 1/2, 1/2.
        fixture['traction'] = [[[y, 0., 0.] for y in (0., 0., 1., 0., 0.5, 0.5)]]
        energy = integrate_energy(fixture, 8)
        self.assertAlmostEqual(energy['traction_power'], 1. / 3., places=12)

    def test_rejects_wrong_traction_shape(self):
        fixture = copy.deepcopy(self.fixture)
        fixture['traction'] = [[[0., 0., 0.]] * 5]
        with self.assertRaisesRegex(ValueError, 'traction shape'):
            integrate_energy(fixture, 8)

    def test_kinetic_pressure_traction_work(self):
        fixture = copy.deepcopy(self.fixture)
        fixture['velocity'] = [[0., 0., 2.]] * 10
        fixture['initial_velocity'] = [[0., 0., 2.]] * 10
        fixture['traction'] = [[0., 0., 0.]]
        fixture['kinetic_pressure_faces'] = [0]
        energy = integrate_energy(fixture, 8)
        # Area 1/2, rho 1, |u|=2, and outward u.n=-2.
        self.assertAlmostEqual(energy['traction_power'], -2., places=12)

    def test_rejects_undeclared_kinetic_face(self):
        fixture = copy.deepcopy(self.fixture)
        fixture['kinetic_pressure_faces'] = [1]
        with self.assertRaisesRegex(ValueError, 'invalid kinetic pressure faces'):
            integrate_energy(fixture, 8)


if __name__ == '__main__':
    unittest.main()
