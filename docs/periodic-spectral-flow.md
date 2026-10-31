# Periodic incompressible flow reference

The optional `spectral-pressure` feature now provides
`hemo_solver_3d::periodic_flow::PeriodicFlow`, an experimental f64 CPU
reference for an unforced periodic cube with constant density and viscosity.
Velocity is specified in SI units on an x-fastest cell-centered grid. The
solver uses a strict componentwise two-thirds Fourier cutoff, projects the
rotational nonlinear term onto divergence-free modes, and integrates
viscosity exactly within an integrating-factor RK4 step. Its pressure method
uses the separate mean-free incompressible Poisson recovery routine.

Construction rejects inputs that differ from their projected and filtered
field by more than `1e-10` in relative spectral L2 norm. Grids have at least
eight points per axis and cannot exceed the existing 131,072-cell limit. Each
stage enforces `dt * max(|u|) * pi * N / L <= 0.5`; this is a work and
stability guard, not an accuracy guarantee. A cancelled, invalid, or rejected
step leaves the state and clock unchanged. The caller chooses the timestep,
monitors convergence, and retains responsibility for the physical assumptions.

The fixed analytical checks cover shear and Beltrami flow on 8³, 16³ and
32³ grids. The Beltrami run uses the original benchmark's 0.05 s duration and
its analytical velocity and mean-free pressure, but uses this different
incompressible model; it does not change the failed lattice benchmark. A
translated unequal-amplitude Beltrami field on 12³ and 24³ satisfies the
declared fourth-order timestep checks.

A separately coded conservative-momentum-flux, classical RK4 Fourier solver
audited a fully nonlinear 12³ Taylor–Green case. The 256- and 512-step
reference velocities differ by `1.90e-12` of the initial velocity norm.
For the new solver, halving the timestep reduced velocity error by factors of
15.35 and 15.90; the finest velocity and pressure differences from the
512-step reference were `5.35e-12` and `1.16e-11` of their respective
normalization norms. The audit also checked mean momentum, divergence, energy
decrease and analytical shear at two other grid sizes. The
[run and verification record](../../validation/periodic-spectral-flow-verification-v2.json)
pins the tested executable, outputs and selected sources. Those sources do
not include the complete dependency closure. The reference and implementation
both use a periodic Fourier discretization, though their nonlinear forms and
time integrators differ; this is not a comparison to a different spatial
method or experimental flow.

This solver has no walls, pressure ports, body forcing, moving boundaries,
circulation coupling or GPU backend. It is not an anatomical or clinical
model. The oblique pressure-boundary failure, the original lattice pressure
refinement failure and the broader implementation and validation work remain
open.
