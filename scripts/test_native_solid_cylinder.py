#!/usr/bin/env python3
"""Check the analytical field and retain original/follow-up scoring distinctions."""
import copy
from pathlib import Path
import sys

import numpy as np

from audit_native_solid_cylinder import audit, exact, study


def main():
    # Differentiate the displacement numerically, rather than copying the stress
    # expression, and compare with three-dimensional Hooke's law, epsilon_zz=0.
    e, nu, p, a, b = 100000., .3, 100., .005, .01
    angles = np.array([0., .4, .9, np.pi/2])
    radii = np.array([a, .006, .008, b])
    points = np.stack([radii*np.cos(angles), radii*np.sin(angles), np.full(4, .0025)], axis=1)
    _, stress = exact(points, e, nu, p, a, b)
    gradient = np.zeros((4, 3, 3))
    h = 1e-8
    for axis in range(3):
        delta = np.zeros(3)
        delta[axis] = h
        gradient[:, :, axis] = (exact(points+delta, e, nu, p, a, b)[0]-exact(points-delta, e, nu, p, a, b)[0])/(2*h)
    strain = (gradient+gradient.transpose(0, 2, 1))/2
    recovered = e/(1+nu)*strain+e*nu/((1+nu)*(1-2*nu))*np.trace(strain, axis1=1, axis2=2)[:, None, None]*np.eye(3)
    assert np.max(np.abs(recovered-stress)) < 1e-6
    for r, pressure in ((a, p), (b, 0.)):
        q = np.array([[r, 0., 0.]])
        _, s = exact(q, e, nu, p, a, b)
        assert abs(s[0, 0, 0]+pressure) < 1e-10
    original, followup = [Path(x) for x in sys.argv[1:3]]
    old = [audit(original/f'n{n}-run', original/f'n{n}-case'/'analytical.json') for n in (2, 4, 8)]
    new = [audit(followup/f'n{n}-run', followup/f'n{n}-case'/'analytical.json') for n in (4, 8, 16)]
    failed = study(old)
    assert not failed['passed'] and not failed['checks']['relative_stress_l2_fine']
    passed = study(new)
    assert passed['passed']
    changed = copy.deepcopy(new)
    changed[-1]['results'][0]['relative_stress_l2'] = .11
    assert not study(changed)['checks']['relative_stress_l2_fine']
    changed = copy.deepcopy(new)
    changed[-1]['balance_and_repeat_passed'] = False
    assert not study(changed)['passed']
    print('Analytical displacement differentiates to the reference stress and pressure boundaries; original failure stays failed; finer follow-up passes; stress and balance failures reject.')


if __name__ == '__main__':
    main()
