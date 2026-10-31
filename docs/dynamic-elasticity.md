# Dynamic small-strain elasticity

`hemo_mechanics::dynamics` advances an undamped isotropic P1 tetrahedral solid
in its fixed reference configuration. It uses the existing linear elastic
stiffness and a positive, uniform-density lumped mass. The average-acceleration
Newmark step solves the effective acceleration system with bounded,
preconditioned conjugate gradients and checks the true free-degree force
residual and maximum small strain.

`DynamicBody::new` borrows the admitted tetrahedral mesh and accepts material,
density, stationary zero-displacement degrees of freedom and work limits.
Free rigid-body motion is allowed. `initial_state` takes nodal displacement,
velocity and endpoint force in SI units and computes the consistent initial
acceleration. `trial_step` accepts the next endpoint force and returns a trial
with force residual, reactions, kinetic and strain energies, trapezoidal load
work and the discrete energy residual. A caller-supplied energy tolerance must
pass before `commit` returns the next state. Failed solves, rejection and
cancellation leave the original state unchanged.

The tests include a single-degree analytical oscillator with second-order
timestep convergence and unforced energy conservation, prescribed-force work,
free rigid translation, force reactions, split replay and rejection paths. A
separate two-tetrahedron, ten-free-degree fixture was checked at every one of
50 steps against an independently assembled dense stiffness and mass system
and a dense Newmark solve. Its largest displacement difference was
`3.11e-19 m`, force residual `6.95e-14 N`, and cumulative energy discrepancy
`3.44e-19 J`. The [verification record](../../validation/dynamic-elasticity-verification-v2/verification.json)
pins the fixture, executable and selected sources and repeats the independent
audit. Those snapshots do not include the complete dependency closure.

An integration test maps prescribed sample forces through the existing
work-conjugate surface transfer and verifies the resulting structural work
against sample-space work and the solid's energy change. The input forces are
prescribed; no fluid solver supplies them. There is no moving mesh, nonlinear
tissue, damping, active contraction, coupled fluid feedback or clinical
validation. Near-incompressible displacement elements can lock, and the
small-strain limit must remain appropriate for the intended use.
