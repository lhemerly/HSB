#!/usr/bin/env python3
"""Independent piecewise Gaussian integration of the crossed-diagonal test."""
import json
import numpy as np

# The continuous fluid P1 pressure is 10 + 10 min(x,y). The solid basis
# changes at x+y=1, so integrate the four resulting polygon regions explicitly,
# splitting at x=1/2. Tensor Gauss quadrature integrates these low-degree
# polynomials exactly apart from floating-point roundoff.
g, w = np.polynomial.legendre.leggauss(4)
zero = lambda x: 0.0
one = lambda x: 1.0
identity = lambda x: x
opposite = lambda x: 1.0-x
regions = [
    (0., .5, zero, identity, 0, 0),
    (.5, 1., zero, opposite, 0, 0),
    (0., .5, identity, opposite, 1, 0),
    (.5, 1., opposite, identity, 0, 1),
    (0., .5, opposite, one, 1, 1),
    (.5, 1., identity, one, 1, 1),
]
integrals = np.zeros(4)
for left, right, lower, upper, fluid_upper, solid_upper in regions:
    for tx, wx in zip(g, w, strict=True):
        x = left+(right-left)*(tx+1.)/2.
        low, high = lower(x), upper(x)
        for ty, wy in zip(g, w, strict=True):
            y = low+(high-low)*(ty+1.)/2.
            pressure = 10.+10.*(x if fluid_upper else y)
            shape = (np.array([0., 1.-y, x+y-1., 1.-x]) if solid_upper
                     else np.array([1.-x-y, x, 0., y]))
            integrals += (right-left)*(high-low)*wx*wy/4.*pressure*shape
expected = np.array([15./8., 35./8., 65./24., 35./8.])
error = float(np.max(np.abs(integrals-expected)))
print(json.dumps({'independent_integrals_n': integrals.tolist(),
                  'rational_reference_n': expected.tolist(),
                  'maximum_absolute_error_n': error, 'passed': error <= 1e-12}, indent=2))
if error > 1e-12:
    raise SystemExit(1)
