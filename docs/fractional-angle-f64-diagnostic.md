# N=16 fractional-pressure f64 diagnostic

The [fixed diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/fractional-angle-f64-diagnostic-plan.md) re-evolved the
saved N=16 angle-holdout states at 1x, 2x and 4x steps with an independent f64
stream/collision and fractional-pressure implementation. It widened the exact
archived f32 initial populations, lattice weights, relaxation coefficients,
pressure targets and bounded fractions; it did not reinitialize the flow or
fit the result. The two implementations use different operation order, and the
f64 replay is not an independent continuum solver.

**The observed sensitivity persists in f64.** CPU results relative to the
same analytical reference were:

| Steps | f64 velocity error | f32 velocity error | f64 pressure error | f32 pressure error |
| --- | ---: | ---: | ---: | ---: |
| 1x | 7.3604% | 7.3604% | 11.3263% | 11.3263% |
| 2x | 10.3216% | 10.3215% | 21.1640% | 21.1640% |
| 4x | 14.4324% | 14.4322% | 46.9656% | 46.9655% |

The largest f64–f32 velocity-field difference was **0.000227%** of the
analytical velocity norm; the largest pressure-field difference was **0.00139%**
of the analytical pressure norm. All met the predeclared 1% agreement limits.
The f64 velocity differences between successive step counts were 3.25% and
4.47% of the reference norm, closely reproducing the frozen f32 sensitivity.
This makes f32 evolution alone an insufficient explanation for this N=16
case. It does not determine the roles of the boundary scheme, relaxation,
initial acoustic state, clamping or other numerical effects, and it cannot be
extended to N=32 without a separate check.

A separate component-wise audit reconstructed the first f64 step to within
4.78e-18 population units, rebuilt the final-step transfers and collision, and
verified the full storage-aware mass ledger. The largest relative ledger
residual was below 1.5e-16. Maximum Mach was sampled every 64 steps and at the
end; it was not independently checked on every f64 step. The
[run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-angle-f64-run.json),
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-angle-f64-audit.json), and
[reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-angle-f64-reports.json) retain parameters,
measurements and hashes. The three processes took approximately 5.50 s in
aggregate; the audit took 0.33 s and about 672 MiB peak RSS. Raw f64 arrays,
per-step ledger and source snapshots remain local.

The previously failed angle-refinement and fixed-grid sensitivity gates remain
failed. This diagnostic does not validate anatomical ports or clinical use.
