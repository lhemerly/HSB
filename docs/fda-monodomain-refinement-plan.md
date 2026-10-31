# FDA monodomain: separated refinement protocol

This follow-up investigates the rates in the [original combined study](fda-monodomain-3d-plan.md). It uses the same FDA 3D case, final time, artificial ionic model, nodal mass-lumped norms, reference geometry, no-flux boundary and explicit Euler method. It does not change the original study or its acceptance gates.

Before observing results, run two studies:

1. **Space:** 6, 12, 24 and 48 subdivisions per cube side, each with exactly 2,304 equal steps to time 0.05. Report absolute endpoint L2 errors against the analytic FDA solution for V, u1 and u2. Compute adjacent log2 error ratios. The targeted voltage check is an observed rate of at least 1.8 from 24 to 48; report it as failed if it is lower. This fixed nonzero time step can contaminate spatial errors, so even a pass does not by itself prove a limiting second-order spatial rate. The u1 and u2 rates are diagnostic and have no prespecified acceptance gate.
2. **Time:** Fix the 12-subdivision mesh and use 36, 72, 144, 288 and 576 equal steps. Calculate mass-lumped L2 differences between each pair of successive endpoint fields at the same nodes. For each of V, u1 and u2, the final two successive-difference ratios (72–144 over 144–288, and 144–288 over 288–576) must be between 1.8 and 2.2, inclusive, as a check for first-order explicit Euler convergence to a semi-discrete solution. The comparison is not an exact-error bound: it does not validate spatial accuracy or independently establish that the limiting trajectory solves the intended equations.

Retain and report all observations, including failure or cancellation, and verify every chosen step against the diffusion bound. No gate will be adjusted after observing the data. This is a numerical study, not clinical validation or a physical cardiac propagation benchmark.

## Observed results

Both declared checks passed on Rust 1.95.0 and Rust 1.88.0. On the fixed-time-step spatial
sequence, the nodal mass-lumped L2 errors were:

| Cells per side | V | u1 | u2 |
| --- | ---: | ---: | ---: |
| 6 | 4.177391789609e-3 | 1.612264095252e-4 | 8.360449954279e-5 |
| 12 | 1.605540722886e-3 | 6.437001421538e-5 | 3.440925243463e-5 |
| 24 | 5.208617700557e-4 | 2.272975099621e-5 | 1.224214229851e-5 |
| 48 | 1.396180036971e-4 | 6.537546956029e-6 | 3.606588220203e-6 |

The last adjacent observed orders were 1.8994 for V, 1.7978 for u1 and
1.7631 for u2. The voltage rate passed its predeclared 1.8 gate. The cell
variable rates were diagnostic and have no corresponding gate. At 6, 12 and
24 subdivisions, the fixed-step voltage errors differ from the previous
combined-study errors by less than 0.08%; this comparison suggests time-step
selection did not explain the lower coarse-grid voltage rates in this case,
but does not establish their cause or bound temporal error at every resolution.

The final two temporal successive-difference ratios were 2.00674 and 2.00336
for V, 1.99173 and 1.99585 for u1, and 2.00194 and 2.00097 for u2. All
passed the declared 1.8–2.2 range. This establishes the selected first-order
refinement behavior against successive discrete solutions, not a reference
solution for the fixed mesh.

Run with:

```sh
cargo test -p hemo-electrophysiology --release fda_three_dimensional_separate_refinement --locked -- --ignored --nocapture
```

The [receipt](evidence/fda-monodomain-separated.json) records the current
source and logs. Fixed nonzero temporal error, mass-lumped nodal metrics,
limited resolution and the artificial cell model constrain these results.
Additional asymptotic refinement, physiological models and independent
cardiac-suite and clinical validation remain open.
