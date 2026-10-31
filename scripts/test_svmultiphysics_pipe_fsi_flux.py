#!/usr/bin/env python3
"""Exercise independent moving-mesh P2 flux integration and its guards."""
import copy
import unittest

import numpy as np

from audit_svmultiphysics_pipe_fsi_flux import audit


class FluxAuditTest(unittest.TestCase):
    def setUp(self):
        self.points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
        self.cells = np.array([[0, 1, 2, 3]])
        self.tags = {'start': [[0, 2, 1]], 'end': [[1, 2, 3]],
                     'interface': [[0, 1, 3], [0, 3, 2]]}
        self.trace = {'schema': 'heart-svmultiphysics-pipe-fsi-probe-v1', 'completed': True,
                      'external_solver_comparison': False, 'physical_units_verified': False,
                      'step_index': 1, 'fluid_vertices': 4, 'fluid_cells': 1, 'fluid_nodes': 10,
                      'fluid_reference_points': self.points.tolist(),
                      'endpoint_fluid_points': (self.points * 1.25).tolist(),
                      'fluid_velocity': [[2., -3., 4.]] * 10}

    def check(self):
        return audit(self.points, self.cells, self.tags, self.trace)

    def test_constant_flow_on_moving_mesh(self):
        report = self.check()
        self.assertAlmostEqual(report['net_flux'], 0., places=12)
        self.assertAlmostEqual(report['flux_by_boundary']['end'], 2.34375, places=12)

    def test_divergent_quadratic_nodes_rejected(self):
        points = np.asarray(self.trace['endpoint_fluid_points'])
        edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        nodes = np.vstack((points, [(points[a] + points[b]) / 2 for a, b in edges]))
        self.trace['fluid_velocity'] = nodes.tolist()
        with self.assertRaisesRegex(ValueError, 'flux gate'):
            self.check()

    def test_boundary_and_mesh_mutations_rejected(self):
        for mutate in ('missing', 'duplicate', 'inward', 'inverted', 'reference', 'nonfinite'):
            with self.subTest(mutation=mutate):
                original_tags, original_trace = copy.deepcopy(self.tags), copy.deepcopy(self.trace)
                if mutate == 'missing':
                    self.tags['interface'].pop()
                elif mutate == 'duplicate':
                    self.tags['interface'].append(self.tags['start'][0])
                elif mutate == 'inward':
                    self.tags['start'][0].reverse()
                elif mutate == 'inverted':
                    self.trace['endpoint_fluid_points'][1][0] = -1.
                elif mutate == 'reference':
                    self.trace['fluid_reference_points'][0][0] = 1.
                else:
                    self.trace['fluid_velocity'][0] = [float('nan'), 0., 0.]
                with self.assertRaises(ValueError):
                    self.check()
                self.tags, self.trace = original_tags, original_trace


if __name__ == '__main__':
    unittest.main()
