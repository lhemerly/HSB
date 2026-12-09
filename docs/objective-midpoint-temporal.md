# Objective midpoint temporal refinement result

The predeclared [pressure-ramp study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/objective-midpoint-temporal-plan.md) completed all five timestep levels, but **failed its overall refinement gate**. Structural displacement and velocity passed; fluid velocity and pressure failed.

| Endpoint field | Adjacent L2 differences, from coarse to fine | Gate |
| --- | --- | --- |
| Fluid velocity | 1.058e-6, 2.643e-7, 6.207e-8, 5.628e-8 | Failed: last ratio 0.907 exceeds 0.8 |
| Fluid pressure | 2.807e-6, 1.539e-5, 5.545e-5, 1.270e-5 | Failed: differences are non-monotonic |
| Structural displacement | 1.837e-8, 4.593e-9, 1.148e-9, 2.871e-10 | Passed |
| Structural velocity | 3.461e-9, 8.578e-10, 2.175e-10, 7.482e-11 | Passed |

The maximum accepted endpoint wall mismatch was 9.436e-9 m/s against the 1e-8 m/s limit; this proximity motivates a separate tolerance sensitivity study but does not establish the cause of the fluid failures. The independently recomputed norms and five corrupted-trace checks are in the [local validation record](../../validation/objective-midpoint-temporal-v1/run.json). The Rust test reports the gate outcome; its successful exit means all cases ran and the trace was produced, not that the scientific gate passed.

This is one synthetic, fixed-spatial-grid startup. Adjacent differences are not exact errors. It establishes neither spatial nor full-cycle convergence, anatomy, or clinical accuracy. The existing midpoint flow assembly uses endpoint mesh geometry.
