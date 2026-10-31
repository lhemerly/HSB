# Quadratic 0D–1D–3D coupling plan

Reuse the bounded 0D–1D pressure-matching and work accounting with the P2/P1
fluid solver. Apply uniform `-P n` traction per port and integrate flow from
the actual quadratic face trace. Support explicit Stokes and lagged-convection
steps only: both are affine in endpoint traction for a fixed old fluid state.
Re-solve the fluid and network with actual final port flows, check pressure,
source accounting, closed volume, density and clocks, and jointly commit or
roll back. Keep the previously validated MINI adapter behavior unchanged.

Test both flow directions, changes to all three domains, exact quadratic face
flow, independent fluid and network/source replay, finite budgets, cancellation
and rollback, and temporal refinement. Include a nonzero lagged advector and
both solver modes. This remains a partitioned rigid-wall synthetic coupling;
it is not a fully nonlinear or stage-matched 0D–1D–3D solver and does not
establish clinical or anatomical validity. Preserve earlier test verdicts.

The initially tested 60 mmHg pressure difference reaches the sparse GMRES
iteration limit on the second lagged-convection step, at a first-step maximum
velocity of approximately 2.10 m/s. Preserve this limitation. A separate
0.02 mmHg difference completed 1/2/4/8-step trajectories, but its endpoint volume
differences (3.29e-14, 1.42e-14 and 4.77e-15 m³ relative to 8 steps) lie
below the 1e-12 m³ ledger tolerance. Test a 2 mmHg difference separately; do
not infer that the higher-pressure case has been resolved.
The 2 mmHg case produced 1/2/4-step endpoint volume differences of
3.29e-12, 1.42e-12 and 4.77e-13 m³ against 8 steps. Separately retry the
60 mmHg case with GMRES restart 128 and the same convergence tolerance and
work limits. Retain the default-restart failure regardless of retry outcome.
