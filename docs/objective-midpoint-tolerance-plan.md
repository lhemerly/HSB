# Objective midpoint coupling-tolerance follow-up

This separate sensitivity study reuses the exact synthetic pressure-ramp geometry, fields, loads, timesteps, and work limits of the [failed baseline](objective-midpoint-temporal-plan.md). It does not revise that result. For each of 1, 2, 4, 8, and 16 steps, rerun with two coupling tolerances:

| Case | Absolute displacement tolerance | Absolute wall-velocity tolerance | History displacement / velocity | Old fluid geometry tolerance |
| --- | --- | --- | --- | --- |
| tight-10 | 1e-12 m | 1e-9 m/s | 1e-10 m / 1e-8 m/s | 1e-10 m |
| tight-100 | 1e-13 m | 1e-10 m/s | 1e-11 m / 1e-9 m/s | 1e-11 m |

Both cases set relative displacement tolerance to zero; all other baseline limits, model settings, and the 0.8 adjacent-difference gate remain unchanged. This tests only the coupled fixed-point and history admission tolerances; the fluid algebraic residual tolerances, geometry and time discretization are unchanged. All runs must finish and meet their declared wall and power limits. A failure is retained as such.

For each endpoint field, report the four within-case adjacent differences and gate, plus differences between tight-10 and tight-100 endpoints at every matched timestep. At 16 steps, compare that tolerance difference to the corresponding tight-10 temporal difference between 8 and 16 steps. A sensitivity check passes when the former is at most one quarter of the latter and the latter is nonzero. These checks are prespecified diagnostics, not exact-error or second-order proofs. A reduction in sensitivity is evidence about these tolerances only and does not identify all causes of a failed temporal gate or validate a full cardiac cycle.
