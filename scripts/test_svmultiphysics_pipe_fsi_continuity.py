#!/usr/bin/env python3
"""Verify analytic continuity integration and its all-row acceptance gate."""
import unittest

import numpy as np

from audit_svmultiphysics_pipe_fsi_continuity import ContinuityFailure, audit, check, integrate, numbering
from audit_svmultiphysics_pipe_fsi_momentum import assemble_volume, velocity_nodes


class ContinuityAuditTest(unittest.TestCase):
    def setUp(self):
        self.points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
        self.cells = np.array([[0, 1, 2, 3]])
        self.nodes, self.count = numbering(self.cells, 4)
        self.node_points = np.vstack((self.points, [(self.points[a]+self.points[b])/2
                                                    for a, b in ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))]))

    def test_affine_exact_and_gate(self):
        divergence_free = np.column_stack((self.node_points[:, 0], -self.node_points[:, 1],
                                            np.full(self.count, 2.)))
        weak, scale = integrate(self.points, self.cells, self.nodes, divergence_free)
        np.testing.assert_allclose(weak, 0., atol=1e-15)
        self.assertLessEqual(check(weak, scale)['maximum_row_limit_ratio'], 1.)
        divergent = self.node_points.copy()
        weak, scale = integrate(self.points, self.cells, self.nodes, divergent)
        np.testing.assert_allclose(weak, [0.125]*4, atol=1e-15)
        with self.assertRaisesRegex(ValueError, 'weak continuity gate'):
            check(weak, scale)
        # A failure at the first pressure node must not be hidden by a gauge.
        with self.assertRaisesRegex(ValueError, 'pressure node 0'):
            check(np.array([1e-5, 0., 0., 0.]), np.zeros(4))

    def test_random_quadratic_matches_gauss_integrator(self):
        cases = [(self.points, self.cells),
                 (np.vstack((self.points, [1., 1., 1.])), np.array([[0, 1, 2, 3], [4, 1, 3, 2]]))]
        for points, cells in cases:
            nodes, count = numbering(cells, len(points))
            velocity = np.random.default_rng(591).normal(size=(count, 3))
            other_nodes, _ = velocity_nodes(cells, len(points))
            np.testing.assert_array_equal(nodes, other_nodes)
            weak, _ = integrate(points, cells, nodes, velocity)
            _, _, quadrature = assemble_volume(points, cells, nodes, velocity,
                                                np.zeros_like(velocity), np.zeros_like(velocity),
                                                np.zeros(len(points)), 1., .04, .1, 'stokes', 5)
            np.testing.assert_allclose(weak, quadrature, atol=1e-14, rtol=1e-13)

    def test_nonpositive_tetrahedron_and_bad_scale_rejected(self):
        points = self.points.copy()
        points[1, 0] = -1.
        with self.assertRaisesRegex(ValueError, 'nonpositive tetrahedron'):
            integrate(points, self.cells, self.nodes, np.zeros((10, 3)))
        with self.assertRaisesRegex(ValueError, 'invalid continuity residual'):
            check(np.zeros(4), np.array([0., 0., -1., 0.]))

    def test_failed_field_retains_diagnostics(self):
        tags = {'start': [[0, 1, 2]], 'end': [[0, 1, 3]],
                'interface': [[0, 2, 3], [1, 2, 3]]}
        trace = {'schema':'heart-svmultiphysics-pipe-fsi-probe-v1', 'completed':True,
                 'physical_units_verified':False, 'external_solver_comparison':False,
                 'fluid_vertices':4, 'fluid_cells':1, 'fluid_nodes':10,
                 'fluid_reference_points':self.points.tolist(),
                 'endpoint_fluid_points':self.points.tolist(), 'fluid_velocity':self.node_points.tolist()}
        report = audit(self.points, self.cells, tags, trace)
        self.assertFalse(report['checks_passed'])
        self.assertEqual(report['failed_row_count'], 4)
        self.assertGreater(report['maximum_row_limit_ratio'], 1.)
        with self.assertRaises(ContinuityFailure) as failure:
            check(np.array([1e-5, 0., 0., 0.]), np.zeros(4))
        self.assertEqual(failure.exception.diagnostics['failed_row_count'], 1)

    def test_fixed_wall_modes_and_configuration_guards(self):
        tags = {'start': [[0, 1, 2]], 'end': [[0, 1, 3]],
                'interface': [[0, 2, 3], [1, 2, 3]]}
        velocity = np.column_stack((self.node_points[:, 0], -self.node_points[:, 1],
                                    np.full(self.count, 2.))).tolist()
        base = {'schema':'heart-svmultiphysics-pipe-fluid-probe-v1', 'mode':'step',
                'physical_units_verified':False, 'external_solver_comparison':False, 'coupled_fsi':False,
                'fluid_vertices':4, 'fluid_tetrahedra':1, 'velocity_nodes':10,
                'source_coordinate_scale_for_probe':1., 'port_start_pressure':50_000.,
                'port_end_pressure':0., 'step':{'dt':1e-4, 'velocity':velocity}}
        self.assertTrue(audit(self.points, self.cells, tags, base)['checks_passed'])
        for mode, enabled in (('step_tight', False), ('step_continuity', True)):
            data = {**base, 'mode':mode, 'fluid_sparse_relative_tolerance':1e-11,
                    'weak_continuity_enabled':enabled, 'weak_continuity_absolute':1e-10,
                    'weak_continuity_relative':1e-7}
            report = audit(self.points, self.cells, tags, data)
            self.assertTrue(report['checks_passed'] and report['fixed_wall'])
            data['weak_continuity_enabled'] = not enabled
            with self.assertRaisesRegex(ValueError, 'continuity configuration'):
                audit(self.points, self.cells, tags, data)


if __name__ == '__main__':
    unittest.main()
