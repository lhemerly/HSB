# Active-wall cycle with bounded dense fallback

The [first active-wall attempt](active-matching-cycle-plan.md#observed-first-attempt)
stopped at the fluid GMRES iteration limit before an accepted step. Its saved
initial state has 27 velocity nodes and eight pressure nodes: at most 89
scalar unknowns before constraints. The fluid solver has an opt-in pivoted
dense fallback for small systems that still checks the configured true
residual and charges work. This does not identify why GMRES failed and is not
evidence that the larger pipe problem will behave similarly.

This is a new prospective experiment. Use the same 16-step, `0.008 s`,
`0.5 Pa` prescribed-tension protocol, physics, pressure/volume tolerances,
FSI displacement tolerance, network scheme, GMRES settings, and independent
audits as the [original plan](active-matching-cycle-plan.md), but set
`HEART_ACTIVE_CYCLE_DENSE_FALLBACK_DIMENSION=512`. The prior failed attempt and
its gates remain unchanged. Record the new source commit and binary hash before
running, and use fresh output paths and a 7200-second wall-time bound. Preserve
all partial results and report fallback use and any failure. A completed run
must pass the original physics reconstruction, discrete network replay and
audit guards. Success would cover this synthetic case only, not refinement,
physiological behavior, external-solver agreement or clinical accuracy.

## Observed result

The [predeclared fallback attempt](evidence/active-matching-cycle-v2-predeclared.json)
used source commit `2e9fb6da90e70690ecd7467debde122088ef4417`. It also stopped
before an accepted step: the dense solve failed its true-residual check. The
[partial event stream](evidence/active-matching-cycle-v2-partial.jsonl) and
[receipt](evidence/active-matching-cycle-v2-result.json) preserve the failure.
This does not establish why the matrix is difficult or whether another mesh
would solve it; no completed cycle or accuracy claim follows.

An [instrumented replay](active-cycle-matrix-diagnostic.md) subsequently
identified a pressure null mode and incompatible right-hand-side component
in the captured one-cell fluid system. Other meshes remain untested by that
diagnostic.
