# Limited finite-volume wavefront experiment

The prior fixed 0.060 s follow-up failed its midpoint sensitivity gate. To
investigate numerical dispersion, implement an opt-in conservative MUSCL
finite-volume method with minmod slopes, local Rusanov flux and SSPRK2. Keep
the existing network boundary face fluxes at both stages and preserve the
existing MacCormack default. The method must retain stage-synchronous ODE
coupling, transactionality, positivity rejection, bounded work and energy
accounting, and its scheme must participate in checkpoint configuration
identity. Evaluate reconstructed-state speeds at both stages and restrict
its CFL to <=0.5.

Before observing results, run the same fixture, 0.060 s duration, 24 outer
steps, 0.000025 s maximum network substep, 128/256/512 cells and four phase
times as the prior follow-up. Compare against the same qualified frozen
wavefront-subtracted Laplace reference using the same scales. Preserve the
prior failure. Require every individual pressure, port-flow, midpoint-flow and
wall error <=0.05; both flow errors decrease strictly across grids; both
adjacent differences <=0.01 and decrease; and the original pressure, source,
inventory, interface-energy and positivity checks pass. Compare the limited
scheme to the recorded MacCormack errors at each grid. Report failed gates as
failures without revising them. Separately test equilibrium, conservation,
nontrivial wave propagation, checkpoint identity, rollback and both Rust
versions. This synthetic experiment cannot establish anatomical, clinical,
nonlinear generality or resolved 3D fluid accuracy.
