# Objective midpoint tighter coupling follow-up

This fixed-grid follow-up repeats the [algebraic-tolerance study](objective-midpoint-algebraic-plan.md), including its 1e-13 sparse relative residual target, but changes the coupling convergence limits. It tests two profiles over 1, 2, 4, 8, and 16 steps:

| Case | Absolute displacement | Absolute wall velocity | History displacement / velocity | Old fluid geometry |
| --- | --- | --- | --- | --- |
| tight-1000 | 1e-14 m | 1e-11 m/s | 1e-12 m / 1e-10 m/s | 1e-12 m |
| tight-10000 | 1e-15 m | 1e-12 m/s | 1e-13 m / 1e-11 m/s | 1e-13 m |

Both use zero relative displacement tolerance and the existing 30-iteration, geometry, load, force, stage, endpoint and work limits. All other physical and numerical settings are unchanged. The predeclared gate requires every run to finish and each field's adjacent endpoint differences to shrink by at least 20% at every refinement. At 16 steps, each matched difference between the two profiles must also be no more than one quarter of the tight-1000 8-to-16-step temporal difference. Report all fields, limits, residuals, iterations and failed attempts without revising these gates.

This is a tolerance diagnostic on one synthetic fixed spatial mesh. It does not alter the [original failure](objective-midpoint-temporal.md), identify a unique cause, prove exact temporal order or establish anatomical or clinical accuracy.
