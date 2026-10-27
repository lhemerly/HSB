# Experimental wall-aware pressure-ghost velocity

Test a cap-first boundary alternative on the saved planar aligned synthetic
cases. Keep every pull source, pressure node, cap fraction, initial population
and pressure target unchanged. For a pressure ghost whose selected interior
and ghost centers straddle a planar y wall, linearly extrapolate the selected
interior velocity through zero at that wall: `u_ghost = u_interior * d_g/d_i`,
where signed `d_i > 0` and `d_g < 0` are wall distances. Build the ghost as
`eq(target_density, u_ghost) + adjacent - eq(interior_density, u_interior)`.
Other ghosts retain the existing velocity. The pressure target and fractional
cap interpolation remain unchanged. This is an experimental local linear
wall profile and nonequilibrium extrapolation, not an established general
mixed-boundary method; it does not enforce all wall or cap constraints.

Before observation test the x-phase 0 / shifted-wall, x-phase +0.17 /
shifted-wall, and x-phase +0.17 / unshifted-wall synthetic states, each at
363, 726 and 1452 steps on CPU f64. The last case is a different phase
control, not a clinical or independent anatomical holdout. Use the previously
saved unchanged f64 baseline for the first group and run paired unchanged f64
baselines for the other two. Preserve the exact archived f32 initial states,
f32 weights and relaxation widened to f64; do not alter the prior data.

Require the unchanged f64 runs to match archived f32 CPU central velocity and
mean-free pressure within 1% of their analytic norms. For all candidate runs
require central velocity error <=5%, pressure error <=10%, each port-flow
error <=10%, transverse velocity <=1%, sampled Mach <=0.15, finite positive
sampled populations and storage-aware relative mass residual <=1e-8. For
each geometry require successive velocity differences <=2% of the analytic
norm and the second no larger than the first. Reconstruct geometry, wall
distance ratios, first f64 step and a selected final ledger independently;
verify cap density and linear wall-zero interpolation at the saved first and
final ghost states. Report all failed gates and compare against the unchanged
f64 baseline without changing older failures. A pass is necessary evidence for
further testing, not proof of physical validity or a production-ready fix.

Preserve compressed first/final populations and full per-step ledgers,
code/input hashes and resource measurements. Limits: 180 s and 2 GiB RSS per
process, 100 MiB/file, 32 MiB total output, 1800 s campaign; stop before
another process when workspace free space is below 24 MiB. No GPU, oblique,
anatomical, patient or clinical result follows.
