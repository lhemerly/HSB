# Experimental quadratic 0D–1D–3D coupling

`tetra_p2_multiscale` connects the quadratic-velocity tetrahedral solver to
the existing closed 0D–1D `Circulation`. It shares the bounded pressure
matcher and network work accounting with the MINI adapter, but integrates
each 3D port's flow from the quadratic face trace. The caller selects Stokes
or lagged convection; both have an affine pressure response for the fixed old
fluid state. A separate [nonlinear option](tetra-p2-nonlinear-multiscale.md)
evaluates the fluid afresh at each pressure candidate. In the affine modes,
final fluid and circulation states are re-solved with the
actual endpoint flows and committed together only after pressure, source,
volume and clock checks pass.

Synthetic tests cover both flow directions, changes in all three domains,
nonzero lagged advection, independent triangular face quadrature, direct
fluid replay, a separately constructed 1D/circuit source replay, density and
mapping rejection, work limits, cancellation and rollback. For a 2 mmHg
initial pressure difference, endpoint compartment-volume differences for
1/2/4 coupling intervals against an 8-step reference were 3.29e-12,
1.42e-12 and 4.77e-13 m³. The finest difference is below the 1e-12 m³
volume-ledger tolerance; this is a limited numerical comparison, not a
conclusive convergence rate.

For a separate 60 mmHg initial pressure-difference case, the default GMRES
restart of 40 exhausted its iteration budget on the second lagged step; the
first-step maximum velocity was about 2.10 m/s. With restart 128 and the same
GMRES iteration, work and residual limits, that two-step case completed; the
final pressure mismatch was 5.46e-12 Pa and the volume checks passed. The
default failure remains recorded. These observations do not establish general
high-flow convergence.

The [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-p2-multiscale-plan.md),
[bounded run](../../validation/tetra-p2-multiscale-v1/run.json), and
[integrity verification](../../validation/tetra-p2-multiscale-verification-v1/verification.json)
retain the default failure, restart follow-up and refinement output. The
verification reconciles selected source and binary hashes and process records;
it does not independently rebuild the binary or validate the physics.

The 3D flow source is held constant during each 1D interval, and lagged
convection is not a fully nonlinear fluid step. Moving walls, stage-matched
coupling, service integration, anatomical and clinical validation remain
open. The earlier MINI and duct-series failed checks remain unchanged.
