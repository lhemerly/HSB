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

## Observed result

The [predeclared run](evidence/active-matching-cycle-v3-predeclared.json) used
source commit `8ef1213c4dbef511f605a0b99cebe5795fc4d6c3`. It completed all
16 steps and one `0.008 s` prescribed activation period on 48 fluid and 48
solid tetrahedra. The peak prescribed fiber coefficient was `0.5 Pa`. The
[physics reconstruction](evidence/active-matching-cycle-v3-physics-audit.json),
[discrete network replay](evidence/active-matching-cycle-v3-network-audit.json),
and an additional independent [solid mass and force audit](evidence/active-matching-cycle-v3-solid-audit.json)
passed. The [guards](evidence/active-matching-cycle-v3-audit-guards.txt)
rejected selected altered tension, force, fluid velocity, compartment, vessel,
substep-duration and mass data. The largest reconstructed free solid residual
was `3.02e-15 N`, fluid momentum reassembly error `1.13e-22 N`, and cumulative
fluid-plus-circuit volume deviation `1.91e-23 m³`.

The [receipt](evidence/active-matching-cycle-v3-result.json) hashes the
[compressed trace](evidence/active-matching-cycle-v3-trace.json.gz),
[event stream](evidence/active-matching-cycle-v3-partial.jsonl.gz) and audit
reports. No dense fallback was reported in the final accepted FSI candidate
for any step; fallback use in discarded pressure probes was not recorded.
The independent checks do not reassemble the interface transfer itself, and
the network replay uses recorded substeps and sources. This is one accelerated
synthetic period, not a spatial/time refinement, periodic steady state,
anatomical or clinical validation. The earlier one-cell failures remain valid
for their own configuration.
