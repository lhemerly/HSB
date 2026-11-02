#!/usr/bin/env python3
"""Analytical equilibrium, orientation and corruption controls for the audit."""
import unittest
import numpy as np
from audit_native_passive_solid import geometry, exterior, boundaries, evaluate


class PassiveAudit(unittest.TestCase):
    def test_hydrostatic_equilibrium_and_wrong_displacement_or_pressure(self):
        points = .01 * np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
        modulus, poisson, tension = 100000., .3, 10000.
        bulk = modulus / (3 * (1 - 2 * poisson))
        jacobian = tension / bulk + np.sqrt((tension / bulk) ** 2 + 1)
        u = points * (jacobian ** (1 / 3) - 1)
        for cell in [[0, 1, 2, 3], [1, 0, 2, 3]]:
            cells = np.array([cell])
            keys = exterior(points, cells)
            case = {'boundaries': [{'type': 'follower_pressure', 'pressure_pa': -tension,
                                    'faces': [list(key) for key in keys if key != (0, 1, 2)]}]}
            # Origin is motionless under uniform dilation; the audit's local
            # physics check does not rely on a solver's rigid-mode admission.
            fixed, loads = boundaries(points, cells, {
                'boundaries': case['boundaries'] + [{'type': 'zero_displacement',
                'faces': [[0, 1, 2]], 'directions': [False, False, True]}]}, keys)
            fixed[0] = True
            gradients, volumes = geometry(points, cells)
            result = evaluate(points, cells, u, gradients, volumes, fixed, loads, modulus, poisson)
            self.assertLess(result['free_residual_l2_n'], 1e-12)
            self.assertLess(result['reaction_force_error_n'], 1e-12)
            self.assertAlmostEqual(result['minimum_deformed_relative_jacobian'], jacobian, places=13)
            wrong = evaluate(points, cells, -u, gradients, volumes, fixed, loads, modulus, poisson)
            self.assertGreater(wrong['free_residual_l2_n'], .1)
            reversed_loads = [(face, normal, -pressure) for face, normal, pressure in loads]
            wrong = evaluate(points, cells, u, gradients, volumes, fixed, reversed_loads, modulus, poisson)
            self.assertGreater(wrong['free_residual_l2_n'], .1)


if __name__ == '__main__':
    unittest.main()
