#!/usr/bin/env python3
"""Cross-check batched pipe quadrature against the existing independent integrator."""
import unittest

import numpy as np

from audit_svmultiphysics_pipe_fsi_momentum import assemble_volume, boundaries, endpoint_mesh_velocity, velocity_nodes
from audit_tetra_p2_reaction import integrate
from audit_tetra_p2_backflow import backflow_load


class MomentumAuditTest(unittest.TestCase):
    def setUp(self):
        self.points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
        self.cells = np.array([[0, 1, 2, 3]])
        self.nodes, self.edges = velocity_nodes(self.cells, len(self.points))
        random = np.random.default_rng(718)
        self.u = random.normal(size=(10, 3))
        self.old = random.normal(size=(10, 3))
        self.mesh = random.normal(size=(10, 3))
        self.pressure = random.normal(size=4)

    def test_batched_volume_matches_independent_reference(self):
        data = {'vertices':self.points, 'cells':self.cells, 'cell_nodes':self.nodes,
                'velocity':self.u, 'initial_velocity':self.old, 'mesh_velocity':self.mesh,
                'body_force':np.zeros_like(self.u), 'pressure':self.pressure, 'rho':1., 'mu':0.04,
                'dt':0.1, 'viscous_form':'symmetric_gradient', 'boundary_faces':[],
                'traction_faces':[], 'traction':[]}
        for mode in ('stokes', 'nonlinear'):
            expected, _ = integrate(data, 6, mode=mode)
            low, _, weak_low = assemble_volume(self.points, self.cells, self.nodes, self.u, self.old,
                                               self.mesh, self.pressure, 1., 0.04, 0.1, mode, 4)
            high, _, weak_high = assemble_volume(self.points, self.cells, self.nodes, self.u, self.old,
                                                 self.mesh, self.pressure, 1., 0.04, 0.1, mode, 5)
            np.testing.assert_allclose(low, expected, rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(high, expected, rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(weak_low, weak_high, rtol=1e-12, atol=1e-12)

    def test_constant_traction_and_boundary_guards(self):
        tags = {'start':[[0, 2, 1]], 'end':[[1, 2, 3]], 'interface':[[0, 1, 3], [0, 3, 2]]}
        residual, scale = np.zeros((10, 3)), np.zeros((10, 3))
        fixed = boundaries(self.points, self.cells, self.edges, tags, residual, scale)
        self.assertIn(self.edges[(0, 1)], fixed)
        for edge in ((0, 2), (0, 1), (1, 2)):
            np.testing.assert_allclose(residual[self.edges[edge]], [0., 0., -50_000./6])
        self.assertAlmostEqual(float(residual[:, 2].sum()), -25_000.)
        tags['start'][0].reverse()
        with self.assertRaisesRegex(ValueError, 'orientation'):
            boundaries(self.points, self.cells, self.edges, tags, np.zeros((10, 3)), np.zeros((10, 3)))

    def test_ale_backflow_face_force_and_selection(self):
        tags = {'start':[[0, 2, 1]], 'end':[[1, 2, 3]], 'interface':[[0, 1, 3], [0, 3, 2]]}
        base, base_scale = np.zeros((10, 3)), np.zeros((10, 3))
        boundaries(self.points, self.cells, self.edges, tags, base, base_scale)
        velocity = np.tile([0., 0., 2.], (10, 1))
        mesh = np.tile([0., 0., 0.5], (10, 1))
        residual, scale = np.zeros((10, 3)), np.zeros((10, 3))
        boundaries(self.points, self.cells, self.edges, tags, residual, scale,
                   backflow_faces=[0], velocity=velocity, mesh_velocity=mesh, order=5)
        # Relative normal inflow is 1.5; beta*rho*inflow*relative = 0.45.
        self.assertAlmostEqual(float((residual-base)[:, 2].sum()), 0.225, places=10)
        with self.assertRaisesRegex(ValueError, 'start boundary'):
            boundaries(self.points, self.cells, self.edges, tags, np.zeros((10,3)), np.zeros((10,3)),
                       backflow_faces=[1], velocity=velocity, mesh_velocity=mesh)
        # Nonconstant face fields exercise the same term through an existing
        # independently written backflow quadrature implementation.
        velocity = self.u.copy()
        mesh = self.mesh.copy()
        residual = np.zeros((10, 3))
        boundaries(self.points, self.cells, self.edges, tags, residual, np.zeros((10, 3)),
                   backflow_faces=[0], velocity=velocity, mesh_velocity=mesh, order=5)
        reference_data = {'cells':self.cells, 'cell_nodes':self.nodes,
                          'mesh_velocity':mesh, 'rho':1., 'backflow_coefficient':0.2,
                          'backflow_faces':[0], 'boundary_faces':[{'vertices':[0,2,1],
                          'normal':[0.,0.,-1.], 'area':0.5}]}
        np.testing.assert_allclose(residual-base, backflow_load(reference_data, velocity, 5), rtol=1e-10, atol=1e-10)

    def test_invalid_cell_is_rejected(self):
        points = self.points.copy()
        points[1, 0] = -1.
        with self.assertRaisesRegex(ValueError, 'tetrahedron'):
            assemble_volume(points, self.cells, self.nodes, self.u, self.old, self.mesh,
                            self.pressure, 1., 0.04, 0.1, 'stokes', 4)

    def test_quadratic_mesh_velocity(self):
        displacement = np.tile([0.01, -0.02, 0.03], (4, 1))
        points, dt = self.points + displacement, 0.1
        old = np.zeros((10, 3))
        first = {'step_index':1, 'solid_vertices':4, 'old_solid_velocity':np.zeros((4, 3)).tolist()}
        expected = 2*displacement/dt
        np.testing.assert_allclose(endpoint_mesh_velocity(self.points, points, self.points, dt, first, old, False), expected)
        later = {'step_index':2, 'initial_mesh_velocity':np.ones((4, 3)).tolist(),
                 'endpoint_mesh_velocity':(expected-1).tolist()}
        np.testing.assert_allclose(endpoint_mesh_velocity(self.points, points, self.points, dt, later, old, False), expected-1)
        later['endpoint_mesh_velocity'][0][0] += 1.
        with self.assertRaisesRegex(ValueError, 'quadratic mesh velocity mismatch'):
            endpoint_mesh_velocity(self.points, points, self.points, dt, later, old, False)
        with self.assertRaisesRegex(ValueError, 'later coupled steps'):
            endpoint_mesh_velocity(self.points, points, self.points, dt, {'step_index':2}, old, False)


if __name__ == '__main__':
    unittest.main()
