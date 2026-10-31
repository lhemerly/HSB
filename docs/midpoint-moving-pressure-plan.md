# Moving-mesh manufactured midpoint pressure comparison

This prospective experiment tests the existing recursive endpoint pressure
and optional two- and three-stage estimates against an analytic moving-domain
Stokes solution. Freeze this plan, test, independent auditor and solver sources
before running. It does not alter accepted solver state or earlier FSI gates.

Start with the two-subdivision unit cube. Move the mesh by the volume-preserving
shear `x = X + 0.2 t Y`, `y = Y`, `z = Z`. Prescribe fluid and boundary velocity
`u = (0.2 y, 0, 0)`, equal to the mesh velocity. It is divergence-free and its
time derivative, nonlinear convective acceleration and Laplacian vanish.
Set pressure `p(x,y,z,t) = g(t) (0.4 x - 0.2 y + 0.1 z)`, gauge zero at the
fixed origin, and apply body force `g(t) (0.4, -0.2, 0.1)` at the midpoint.
Density is 2 kg/m³ and viscosity is 0.3 Pa s. This is a manufactured Stokes
solution on a shearing domain, not an elastic-wall or anatomical FSI case.

Use `g(t)=t²`, `t³`, and `sin(3.7t)`. Advance to one second with 4, 8, 16
and 32 equal steps, and with unequal steps 0.1, 0.2, 0.3, 0.4 seconds. Record
the actual endpoint mesh coordinates, P2 node coordinates, velocities,
midpoint and recursive endpoint pressure, both optional estimates, step
durations, volume, and algebraic diagnostics. Use the existing ALE mapping and
midpoint solver; no solver or stopping options are tuned after results.

The implemented solver assembles on the endpoint mesh. Therefore compare its
stage pressure with the stated pressure at the **midpoint time and endpoint
coordinates**, not with the continuous field at the midpoint mesh. Separately
compare all endpoint estimates with the exact pressure at the endpoint time
and endpoint coordinates. This distinction is part of the measurement, not a
claim that the endpoint-mesh scheme is temporally exact.

An independent auditor must reconstruct the reference mesh and shear from the
saved indices, verify all time grids, volume conservation, exact velocity,
stage pressure, recursive identity and both estimation formulae, and compute
all endpoint pressure L2 errors. Require maximum component velocity and stage
pressure errors below 1e-8, maximum coordinate and volume errors below 1e-12,
and reconstruction and estimator formula residuals below 1e-12. Report all
errors and adjacent ratios without requiring any pressure estimator to win or
claiming that refinement differences are exact errors. Failed solves and
partial traces are failures, not passes.

This verifies only a spatially linear manufactured pressure and affine shear
on one moving mesh. It does not validate structural coupling, nonlinear
anatomical flow, pressure-driven wall motion, patient predictions or clinical
use. The earlier failed FSI gates remain unchanged.
