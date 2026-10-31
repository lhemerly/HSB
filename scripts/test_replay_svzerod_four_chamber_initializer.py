#!/usr/bin/env python3
import math
import unittest

import replay_svzerod_four_chamber_initializer as replay


class ReplayGuards(unittest.TestCase):
    def test_stage_interpolation_and_invalid_inputs(self):
        self.assertEqual(replay.interpolate({'q': 1.}, {'q': 4.}, 2/3), {'q': 3.})
        with self.assertRaises(ValueError):
            replay.interpolate({'x': 1.}, {'y': 1.}, 2/3)
        with self.assertRaises(ValueError):
            replay.interpolate({'x': 1.}, {'x': 2.}, 1.1)

    def test_initial_field_comparison(self):
        baseline = {str(i): float(i) for i in range(48)}
        actual = dict(baseline); actual['9'] = 10.
        self.assertEqual(replay.compare_initial(actual, baseline)['9']['normalized_difference'], .1)
        actual['9'] = math.nan
        with self.assertRaises(ValueError):
            replay.compare_initial(actual, baseline)
        del actual['0']
        with self.assertRaises(ValueError):
            replay.compare_initial(actual, baseline)


if __name__ == '__main__':
    unittest.main()
