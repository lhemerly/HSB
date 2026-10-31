# Under-relaxed converted-pipe FSI experiment

The [instrumented repeat](evidence/svmultiphysics-pipe-fsi-energy-diagnostic.json)
of the original full-pipe trial reproduced a second-iteration structural
energy failure and a large increase in trial kinetic energy. A strongly
under-relaxed coupling update is a hypothesis to test, not a demonstrated
root-cause fix. Run the same converted mesh, material, numerical unit
convention, initial state, inlet and outlet pressures, timestep, fluid mode,
structural and coupled energy tolerances, pressure iteration tolerance,
geometry and kinematic acceptance checks as the original plan.

Use bounded positive Aitken relaxation, starting at `0.02` and constrained
to `[0.005, 0.05]`, for at most 30 fixed-point iterations. Raise only aggregate
work reservations in proportion to the larger iteration budget: 3 trillion
sparse operations, 6 billion structural cell applications, 3.1 billion
harmonic cell applications and 30 million Jacobian subintervals. Per-solve
and per-extension budgets stay unchanged. Record every iteration and
structural trial, including failures. These algorithm parameters are chosen
after observing the failure; this is not a blind test.

If a coupled step is accepted, apply the original plan's independent solid,
Newmark and interface-force reassembly without loosening its thresholds.
An accepted single step still does not establish upstream equivalence, temporal
convergence, accuracy or clinical validity. If it fails or times out, retain
the diagnostics and report the failure; do not report a completed simulation.

## Observed result

The run exited with a nonconvergence error after 30 iterations. All 30
structural trials passed their energy gate, but the final displacement residual
was `1.447327441e-4 m` against an absolute tolerance of `1e-9 m`. No coupled
step was accepted. The [receipt](evidence/svmultiphysics-pipe-fsi-aitken-result.json)
records the log digest and scope.
