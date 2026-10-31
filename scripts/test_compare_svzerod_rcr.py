#!/usr/bin/env python3
"""Guard the independent reference and comparison's failure handling."""
import math
from pathlib import Path
import tempfile
import unittest

from compare_svzerod_rcr import exact_step, metrics, require_hash


class ReferenceChecks(unittest.TestCase):
    def test_exact_constant_flow_relaxes_to_equilibrium(self):
        self.assertAlmostEqual(exact_step(0.0, 2.2, 2.2, 0.05),
                               2200.0 * (1.0 - math.exp(-0.5)), places=10)

    def test_linear_flow_against_independent_quadrature(self):
        # Convolution of input flow with the RC impulse response; midpoint
        # quadrature is independent of the closed-form implementation.
        pc0, q0, q1, dt, n = 410.0, 1.2, 3.1, 0.07, 100_000
        h = dt / n
        integral = sum(math.exp(-(dt - (i + 0.5) * h) / 0.1)
                       * (q0 + (q1 - q0) * (i + 0.5) * h / dt)
                       for i in range(n)) * h / 0.0001
        expected = pc0 * math.exp(-dt / 0.1) + integral
        self.assertAlmostEqual(exact_step(pc0, q0, q1, dt), expected, delta=1e-7)

    def test_rejects_invalid_metrics_and_hash(self):
        for actual, expected in (([], []), ([1], [1, 2]), ([float("nan")], [1])):
            with self.assertRaises(ValueError):
                metrics(actual, expected)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "source"
            path.write_text("modified")
            with self.assertRaises(ValueError):
                require_hash(path, "0" * 64)


if __name__ == "__main__":
    unittest.main()
