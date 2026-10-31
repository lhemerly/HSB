# Active-wall cycle on a two-subdivision mesh

The original one-subdivision fixture failed before the first accepted step.
An [instrumented replay](active-cycle-matrix-diagnostic.md) identified a
pressure null mode and incompatible right-hand side in that captured fluid
system. A larger matching mesh is a candidate for avoiding that specific
discretization problem; its rank and performance are not assumed in advance.

This prospective experiment uses two subdivisions in each coordinate for
both fluid and solid (`HEART_ACTIVE_CYCLE_GRID_N=2`), with the same
16-step, `0.008 s`, `0.5 Pa` prescribed activation, pressure/volume and
solver residual tolerances, and eight-cell MacCormack vessel as the original
[protocol](active-matching-cycle-plan.md). Keep the opt-in dense fallback
limit at 512, which retains the same residual check. The curved interface is
piecewise linear, so refining both meshes also changes its discrete geometry;
this is not a controlled convergence study or proof of the original failure's
cause. Record source and binary hashes before starting, use fresh output paths,
preserve failures and accepted prefixes, and bound wall time to 7200 seconds.

Acceptance requires all 16 steps plus the independent solid/fluid/port audit,
discrete network replay and corruption guards declared in the original
protocol. A failure remains a failure; do not adjust tolerances after seeing
results. Even a pass covers only this synthetic fixture and does not establish
periodic convergence, spatial accuracy, physiological behavior, external
solver agreement or clinical validation.
