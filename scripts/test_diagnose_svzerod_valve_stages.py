#!/usr/bin/env python3
"""Check the stage reconstruction and endpoint-direction diagnostics."""
import unittest

from diagnose_svzerod_valve_stages import valve_diagnostics
from compare_svzerod_chamber_valve import reference
from refine_svzerod_valve_control import dense_reference


class StageTests(unittest.TestCase):
    def test_stage_can_satisfy_valve_while_endpoint_does_not(self):
        old = (1., 1., 0., 1., -0.2, 1.)
        new = (1., 1., 1., 0., 0.2, -0.1)
        result = valve_diagnostics([old, new], 0.5, 1)
        self.assertEqual(result['ab']['maximum_stage_residual'], 0.)
        self.assertAlmostEqual(result['ab']['maximum_endpoint_residual'], 0.9)

    def test_wrong_direction_and_nonfinite_are_not_hidden(self):
        old = (1., 1., 0., 1., -0.2, 1.)
        new = (1., 1., 1., 0., -0.1, -0.1)
        self.assertEqual(valve_diagnostics([old, new], 1., 1)['ab']['wrong_direction_count'], 1)
        with self.assertRaises(ValueError):
            valve_diagnostics([old, (1., 1., float('nan'), 0., 0., 0.)], 1., 1)
        with self.assertRaises(ValueError):
            valve_diagnostics([old], 0.5, 1)

    def test_dense_reference_preserves_common_sampling(self):
        self.assertEqual(dense_reference(6400, 3200), reference(6400))
        with self.assertRaises(ValueError):
            dense_reference(6401, 3200)


if __name__ == '__main__':
    unittest.main()
