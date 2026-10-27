# Oblique wall-velocity strength diagnostic

A fixed [strength sweep](pressure-oblique-blend-diagnostic-plan.md) tested whether reducing the experimental wall-aware pressure-ghost velocity extrapolation changes the early instability on the existing N=16 oblique cases. It does, but **none of the completed cases meets both the existing velocity and pressure accuracy limits**, and the intermediate strengths do not impose the intended zero-velocity wall interpolation. They are diagnostics, not candidate boundary fixes.

| Strength | 1x timestep | 2x timestep | 4x timestep |
| --- | --- | --- | --- |
| 0 (unchanged) | completed | completed | completed |
| 0.25 | completed | completed | completed |
| 0.50 | completed | completed | completed |
| 0.75 | completed | completed | completed |
| 1 (full wall-aware) | completed | Mach limit at step 195 | Mach limit at step 143 |

Each run checks finite positive populations and Mach every step and stops on the first violation. For the completed 2x cases with strengths 0 through 0.75, velocity errors range from 10.32% to 10.47%, and pressure errors from 20.59% to 21.16%; the corresponding 4x ranges are 14.43–14.55% and 46.54–46.97%. The earlier limits were 5% and 10%, respectively. At 1x, even the full wall-aware update has velocity error 7.46% and pressure error 10.97%. These are reused development cases, not independent validation. Port-flow, full-history mass ledger and timestep-sensitivity gates were not evaluated in this diagnostic.

The final interpolated wall-speed residual for strength 0.75 was approximately 0.001060, 0.000531 and 0.000244 lattice velocity units at 1x, 2x and 4x; the full-strength 1x result was approximately 3.05e-11. These values are not directly comparable across timesteps as physical velocities. The results show that weakening this extrapolation changes the bounded behavior, but do not establish a stable no-slip replacement, a stability boundary between the sampled strengths, or the cause of the full nonlinear instability. The previously identified N=32 selection remains a no-op, with its earlier pressure failures unresolved.

The [independent audit](evidence/pressure-oblique-blend-audit.json) rebuilt exact-decimal wall ratios, reconstructed the first and terminal steps in full 3D, and independently recalculated completed-case field errors and wall interpolation residuals. The largest step discrepancy was 6.25e-17 population units; archived unchanged endpoints and full-strength Mach-crossing states differed by at most 1.20e-15. Those checks do not independently replay every intermediate step. The [results](evidence/pressure-oblique-blend-results.json) and [run manifest](evidence/pressure-oblique-blend-run.json) contain all case metrics and hashes. Fifteen runs took 10.48 s in total with maximum per-process RSS 105,092 KiB; the audit took 2.28 s and peaked at 687,728 KiB.

The first attempt stopped during import because its hard resource limits conflicted with an existing helper; no numerical result was generated. A preliminary completed sweep and the final audit-enhanced rerun are both retained. The [raw archive](../data/direct-flow-validation/pressure-oblique-blend-diagnostic.tar.zst) contains all three attempts, snapshots, states, logs and audits. All 217 archive files were checked against their source path, size and SHA-256. Its SHA-256 is `9a7fff6db9e2c287e5c14d2220d3bd97f3b3e64f3b142361a9cbaf9dc0d9d9ed`. No GPU, anatomical, patient or clinical validation follows.
