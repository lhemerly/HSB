#!/usr/bin/env python3
"""Exercise conservation, valve direction and malformed-output guards."""
import unittest

import compare_svzerod_chamber_valve as comparison


class CircuitReferenceTests(unittest.TestCase):
    def test_initial_condition_and_opposed_valves(self):
        a, b, pa, pb, ab, ba = comparison.values(0.0, 1.2)
        self.assertAlmostEqual(a + b, 2.2)
        self.assertAlmostEqual(pa, 0.7)
        self.assertAlmostEqual(pb, 1.0)
        self.assertAlmostEqual(ab, -0.06)
        self.assertAlmostEqual(ba, 0.3)
        self.assertGreater(comparison.values(0.2, 1.2)[4], 0.)

    def test_refinement_and_conservation(self):
        a, b = comparison.reference(3200), comparison.reference(6400)
        self.assertLess(max(comparison.max_errors(a, b).values()), 1e-6)
        self.assertTrue(all(abs(row[0] + row[1] - 2.2) < 1e-14 for row in a))

    def test_malformed_data_rejected(self):
        with self.assertRaises(ValueError):
            comparison.max_errors([(float('nan'),)], [(0.,)])
        with self.assertRaises(ValueError):
            comparison.max_errors([], [])
        text = 'time,volume_a,volume_b,pressure_a,pressure_b,flow_ab,flow_ba\n'
        text += '\n'.join(f'{t},1,1,1,1,1,1' for t in ('nan', '0.3333333333333333',
                                                             '0.6666666666666666', '1'))
        with self.assertRaises(ValueError):
            comparison.read_heart(text, 1)


if __name__ == '__main__':
    unittest.main()
