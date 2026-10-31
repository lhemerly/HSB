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
