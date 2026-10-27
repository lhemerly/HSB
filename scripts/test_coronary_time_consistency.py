"""Tests for the predeclared source-time consistency diagnostic."""
import unittest

import numpy as np

from check_coronary_time_consistency import compare


class TimeConsistencyTests(unittest.TestCase):
    def setUp(self):
        self.steps = np.arange(10020, 11021, 5)
        times = np.linspace(0, 1, 101)
        values = 2 + np.sin(2*np.pi*times) + .3*np.sin(4*np.pi*times)
        self.waveform = np.column_stack((times, values))
        self.flow = np.interp(np.remainder(self.steps*.001, 1), times, values)

    def test_expected_phase_and_controls(self):
        result = compare(self.steps, self.flow, self.waveform, .001, 1.)
        self.assertTrue(result['consistent_with_hypothesis'])
        self.assertEqual(result['normalized_rmse'], 0.)
        self.assertGreater(result['phase_shift_control_normalized_rmse'], .1)
        self.assertGreater(result['double_timestep_control_normalized_rmse'], .1)

    def test_wrong_phase_does_not_pass(self):
        result = compare(self.steps, np.roll(self.flow, 20), self.waveform, .001, 1.)
        self.assertFalse(result['consistent_with_hypothesis'])

    def test_invalid_inputs_rejected(self):
        bad_steps = self.steps.copy()
        bad_steps[10] += 1
        with self.assertRaises(ValueError):
            compare(bad_steps, self.flow, self.waveform, .001, 1.)
        bad_wave = self.waveform.copy()
        bad_wave[-1, 1] += 1
        with self.assertRaises(ValueError):
            compare(self.steps, self.flow, bad_wave, .001, 1.)
        bad_flow = self.flow.copy()
        bad_flow[0] = np.nan
        with self.assertRaises(ValueError):
            compare(self.steps, bad_flow, self.waveform, .001, 1.)


if __name__ == '__main__':
    unittest.main()
