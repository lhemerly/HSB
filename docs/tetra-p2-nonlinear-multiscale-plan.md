# Nonlinear quadratic multiscale plan

Add an opt-in nonlinear fluid path to the P2 0D–1D–3D adapter. For each
candidate port-pressure vector, solve the bounded nonlinear P2 step from the
same old fluid state, integrate the 0D–1D circulation from the same old
circulation using the actual returned endpoint flows as constant sources, and
evaluate the endpoint pressure mismatch. Use bounded finite-difference Newton
and line search without assuming an affine fluid response. Count all fluid
evaluations, Picard linear solves, network evaluations and network work;
reject exhausted limits or failed convergence without joint commit. Check
pressure, source/volume balance and clocks on the actual accepted candidate.
Preserve the existing Stokes and lagged paths and their results.

Test nonzero advection, both flow directions, direct nonlinear fluid and
independent 1D/circuit replay, exact P2 face-flow quadrature, nonlinear defect,
pressure and volume checks, work exhaustion, cancellation and rollback. Test
multiple steps and a time-refinement comparison in a moderate synthetic case.
Retain the prior high-pressure default-GMRES failure and the duct-series
failure. This remains a partitioned constant-source time coupling, not a
stage-matched implicit fluid–network method or clinical validation.
