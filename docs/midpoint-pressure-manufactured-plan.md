# Manufactured midpoint pressure comparison plan

This prospective synthetic test compares the recursive endpoint pressure and
the optional two-stage estimate with a known fixed-mesh pressure field. It is
not an anatomical or FSI validation. Freeze the test, independent auditor,
solver sources and this plan before observing the output.

On the P2/P1 unit-cube mesh with two subdivisions per direction, impose zero
velocity on the whole boundary and zero initial velocity. Let
`p(x,y,z,t) = g(t) * (0.4 x - 0.2 y + 0.1 z)`, with zero gauge at the origin,
and apply the spatially constant body force `g(t) * (0.4, -0.2, 0.1)` at
each midpoint. Density is 2 kg/m³ and viscosity is 0.3 Pa s. The exact
continuum and spatially representable discrete velocity is zero. Use three
independently specified time functions `g(t)=t²`, `g(t)=t³`, and
`g(t)=sin(2.3t)`. Start with the exact zero pressure at time zero.

Advance to one second with 2, 4, 8, 16 and 32 equal steps; also run one
unequal sequence of 0.1, 0.2, 0.3 and 0.4 seconds. Record node coordinates,
each stage and recursive endpoint pressure, endpoint velocity, stage and
endpoint times, and the optional two-stage estimate. The estimate starts at
the second step. Record every run even when an accuracy check fails.

Before drawing conclusions, independently compute exact pressure, stage and
endpoint errors from saved arrays and verify time sequences, gauge, zero
velocity, vector dimensions and finite values. Require maximum stage-pressure
error below 1e-8 Pa, maximum velocity below 1e-8 m/s, and maximum reconstruction
residual below 1e-12 Pa. On the equal-step quadratic series require the
two-stage endpoint error to decrease by a factor below 0.3 at each refinement,
and require the even-step recursive endpoint error below 1e-8 Pa. The latter
is a cancellation specific to this manufactured time history; it is not a
general claim of exact recursive pressure. Report both errors and their ratio
for every function and sequence without requiring either estimator to win.

An independent auditor must reconstruct all formulae and reject modified
results. A passing result covers this static-mesh, zero-velocity, exactly
representable manufactured pressure and does not validate moving meshes,
nonlinear flow, coupled FSI, pressure sensitivity on anatomical geometry,
the earlier failed gates, or clinical predictions.
