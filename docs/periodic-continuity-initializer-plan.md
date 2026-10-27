# Periodic continuity initializer: formulation checks

Fix this plan before evaluating the formulation below. The goal is a reusable
research initializer for smooth, incompressible periodic initial fields; this
is not a boundary-aware, patient-specific, or generally accepted solver.
The original failed Beltrami gate remains unchanged.

For a periodic, divergence-free velocity field `u` in SI units, constant
physical density `rho0`, and kinematic viscosity `nu`, compute gauge-free
pressure and its initial derivative using the incompressible equations:

```text
laplacian(p) = -rho0 * sum_ij (partial_i u_j)(partial_j u_i)
a = -u dot grad(u) - grad(p)/rho0 + nu laplacian(u)
laplacian(p_t) = -2 rho0 * sum_ij (partial_i u_j)(partial_j a_i)
```

The lattice equation of state maps `p` to relative lattice density
`r = 1 + p/(rho0*c_s^2)` with physical `c_s^2 = (h/dt)^2/3`.
To satisfy leading continuum continuity at initialization, solve the periodic
zero-mean Poisson problem

```text
laplacian(phi) = -p_t/(rho0*c_s^2) - divergence(r*u)
delta_u = grad(phi)/r
```

There is no fitted coefficient. The correction changes the initial velocity
and does not automatically initialize non-equilibrium stress or account for
discrete streaming, moving walls, external forcing, or nonperiodic boundaries.
Use Fourier derivatives for this experimental reference; exclude the zero
mode of Poisson solves and reject a materially incompatible mean source.

Use N=16 and 32 grids, periodic box length 0.004 m, `rho0=1060 kg/m³`,
`nu=0.004/1060 m²/s`, and velocity amplitude 0.005 m/s. Set
`dt=0.05/ceil(0.05*nu/((L/N)^2/30))`. Check three analytic smooth fields:
the previous Beltrami field, two-dimensional Taylor–Green, and a fixed
three-dimensional divergence-free mixed field with unequal sinusoidal modes.
The mixed field must not be selected based on a solver outcome. Define it as
`u=A*(sin(z)+0.3*cos(2y), 0.7*sin(x)+0.2*cos(z),
0.4*sin(y)+0.1*cos(2x))`, with angles `2*pi*coordinate/L`.

Predeclared formulation checks: finite positive relative density; input
divergence normalized by `A*2*pi/L` <=1e-10; pressure and pressure-derivative
Poisson residual normalized by their nonzero source norms <=1e-10; zero mean
compatibility residual <=1e-10 relative to the RMS source; continuity residual
normalized by the RMS sum of the magnitudes of its two terms <=1e-10; and
maximum velocity correction <=5% of A. Independently check Beltrami and
Taylor–Green analytical `p` and `p_t` to 1e-10 relative L2. Independently
check `p_t` on all fields by differencing pressure reconstructed from `u±epsilon*a`
with `epsilon=1e-5 s`, relative L2 <=1e-8; because pressure is quadratic in
velocity this centered difference is exact up to floating-point roundoff.
Report the mixed-field behavior without claiming its finite-difference check
is an independent fluid solver.

Save source and plan hashes, exact per-case diagnostics, resource use and any
failed checks. Bound the process to 120 s and 2 GiB RSS, and output to 100 MiB.
Do not adopt the initializer into the production solver from these algebraic
checks. Subsequent experiments need separately fixed solver cases and CPU/GPU
acceptance criteria.
