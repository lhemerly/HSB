# Experimental nonlinear quadratic multiscale coupling

`tetra_p2_multiscale::Coupler::new_nonlinear` adds a nonlinear fluid option to
the rigid 0D–1D–3D adapter. Every candidate port-pressure vector receives a
fresh bounded P2 Picard solve and a fresh 0D–1D integration from the same old
joint state. A bounded finite-difference Newton solve matches the endpoint
pressures using those actual flows; it does not assume an affine nonlinear
pressure–flow map. The accepted candidate is checked for pressure, clock and
volume consistency before joint commit. Fluid evaluations, inner linear solves,
network evaluations and network work are counted; limits and cancellation
reject the trial without changing the old state. Stokes and lagged modes keep
their existing affine-response path.

On a synthetic two-compartment case with a 2 mmHg initial pressure difference,
tests cover both flow directions, nonzero advection, independent triangular
face-flow integration, direct nonlinear fluid replay, separately constructed
1D/circuit source replay, multiple steps, limits and rollback. The two
accepted first steps used four fluid evaluations and 20 inner linear solves
each. The largest endpoint pressure mismatch was 3.64e-12 Pa; the reported
nonlinear convection defects were below 2.40e-17 N. Their maximum velocity
differences from the lagged result were 0.000309 and 0.000319 m/s. A separate
three-pressure probe showed a nonzero pressure–flow second difference of
1.52e-13 m³/s on this fixture.

Against an eight-step numerical reference, 1/2/4-step endpoint compartment
volume differences were 3.29e-12, 1.42e-12 and 4.76e-13 m³ over 0.0002 s.
The finest difference is below the 1e-12 m³ ledger tolerance, so this is a
limited numerical comparison rather than a demonstrated convergence rate.
The [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-p2-nonlinear-multiscale-plan.md),
[bounded run](../../validation/tetra-p2-nonlinear-multiscale-v1/run.json), and
[verification](../../validation/tetra-p2-nonlinear-multiscale-verification-v1/verification.json)
retain the tests and prior default-GMRES failure. Verification checks selected
source and binary hashes and process records; it does not independently
rebuild the binary or establish physical validity.

The 3D flow source remains constant over each 1D interval; this is not a
stage-matched implicit coupling. The tests do not establish high-flow
convergence, moving-wall behavior, anatomical accuracy or clinical validity.
The earlier default-GMRES and duct-series failures remain unchanged.
