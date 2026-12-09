# Synthetic pressure-reservoir precision diagnostic

The original [corrected-initializer coupling campaign](pressure-reservoir-initialization-followup.md)
failed its pressure timestep-sensitivity trend. This separately planned
[diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-precision-diagnostic-plan.md) investigates
whether f32 arithmetic explains that observation. It does not replace the
frozen campaign or change its acceptance criteria.

A separate CPU implementation evolves the same centered D3Q19 scheme and two
reservoirs in f64, starting from each exact saved f32 state. To keep the
comparison focused, it retains the f32-rounded lattice weights, relaxation
coefficient and boundary target conversions; the latter can still contribute
rounding effects. It is a numerical cross-check of the same discretization,
not an independent physical reference or a production coupling solver.

At the 363 common times, the largest f64–f32 discrepancies in pressure
difference and port flow, normalized by the initial pressure difference and
peak reference phase flow, were:

| N=16 steps | Pressure difference | Port flow difference | f64 CPU time |
| ---: | ---: | ---: | ---: |
| 363 | 8.97e-8 | 9.59e-7 | 0.44 s |
| 726 | 2.18e-7 | 1.79e-6 | 0.87 s |
| 1452 | 3.97e-7 | 3.41e-6 | 1.72 s |

The f64 pressure sensitivity values are `5.0290e-5` from 363 to 726 steps
and `5.1367e-5` from 726 to 1452 steps. The finer comparison remains larger,
so it fails the same predeclared non-increasing trend. The f64 and f32 values
are close compared with the original sensitivity differences, and the trend
persists in both. This argues against per-step f32 population arithmetic as the
primary explanation here; it does not isolate the effect of f32-rounded weights,
relaxation, boundary target conversion, or the changing lattice relaxation and
flow discretization. The cause remains unresolved. The f64 flow-sensitivity
trend passes, as in the original run.

Each case satisfies the declared positive-population, positive-volume, Mach and
collision-adjusted mass checks. The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-precision-audit.json)
recomputes the first streaming/collision and link transfers from the saved
seed, checks the full recorded mass ledgers and final stored mass, and
reproduces the trend and both-port phase comparisons. Maximum first-step
transfer or collision disagreement is `2.08e-25 kg`; maximum saved-final mass
comparison disagreement is `1.85e-18 kg`. The audit confirms the implemented
scheme and recorded results, not independent clinical validity.

The [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-precision.json) records
source and binary hashes, measurements and all case outcomes. Full f64 final
fields, step histories, logs, and source snapshots are in
`data/direct-flow-validation/pressure-reservoir-precision-v1`. The diagnostic
example passes Rust 1.88 checking and Rust 1.99 Clippy with warnings denied.
All new work remains local. The original failed coupling criterion, the separate
failed 3D pressure-refinement benchmark, and the lack of general 3D/0D/1D or
clinical validation remain unchanged.
