#!/usr/bin/env python3
"""Check the FDA 3D monodomain exact solution against its equations.

This evaluates analytic derivatives independently of the Rust time step on a
small set of interior space-time points. It is not a convergence or clinical
validation test. The printed FDA document has u2 cubed in the u2 equation.
"""
import math


def check(x, y, z, t):
    f = math.cos(math.pi*x)*math.cos(2*math.pi*y)*math.cos(3*math.pi*z)
    g = 1 + x*y*y*z*z*z
    root = math.sqrt(1+t)
    v = root*f
    u1 = (1+t)*g + v
    u2 = 1/((1+t)*math.sqrt(g))
    gap = u1-v
    dv_dt = f/(2*root)
    du1_dt = g+dv_dt
    du2_dt = -1/((1+t)**2*math.sqrt(g))
    # D = sigma/(chi*Cm). The three cosines are eigenfunctions.
    diffusion = -(1.1+4*1.2+9*0.3)*v/6
    ionic = .5*gap*u2*u2*v + (8.6/6)*v
    rhs_u1 = gap*gap*u2*u2 + .5*gap*u2*u2*v
    rhs_u2 = -gap*u2*u2*u2
    return (dv_dt-diffusion-ionic, du1_dt-rhs_u1, du2_dt-rhs_u2)


points = [(0.1, 0.2, 0.3, 0.), (0.2, 0.3, 0.4, 0.05),
          (0.71, 0.43, 0.91, 0.5), (1., 1., 1., 1.)]
maximum = max(abs(r) for point in points for r in check(*point))
print(f"maximum exact-equation residual at {len(points)} points: {maximum:.3e}")
assert maximum < 1e-12
