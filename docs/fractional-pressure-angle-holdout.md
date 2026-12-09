# Fractional pressure: synthetic angle and phase holdout

The [fixed holdout](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/fractional-pressure-angle-holdout-plan.md) tested the
unchanged bounded fractional pressure method on a previously unrun channel at
atan(2/3), with the lattice shifted by (+0.17h, -0.23h). It used the same
fluid properties, pressure schedule, grid sizes, joint space/time refinement,
and acceptance gates as the observed atan(1/2) case. This is a new synthetic
angle and grid phase, not an independent patient, experimental measurement, or
anatomical geometry.

**The holdout failed its predeclared refinement gate.** The CPU fractional
results below match the same gate outcomes on Vulkan:

| N | Velocity L2 | Pressure L2 | Worst cap flow | Clamped / nodes |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 7.40% | 13.94% | 6.83% | 48 / 92 |
| 16 | 7.36% | 11.33% | 7.60% | 76 / 180 |
| 32 | 2.73% | 7.22% | 2.89% | 108 / 356 |

The fine-grid velocity, pressure, flow and transverse checks passed, but the
velocity error barely decreased between N=8 and N=16; its improvement ratio
was about 1.005, below the fixed 1.25 limit. The fine-grid candidate was better
than the matched uniform-pressure control's 3.66% velocity and 3.91% worst
flow errors. CPU–Vulkan parity and mass/Mach checks passed for all completed
fractional runs. Fractions below 0.25 were bounded as planned, so the actual
cap pressure is only approximate for those links. The earlier observed-grid
pass remains valid for its own fixed gates; neither result establishes general
oblique or anatomical accuracy.

The N=8 uniform control was rejected at the existing acceptance step on both
backends, so that control's full-run physics and parity checks are unavailable.
A separate [diagnostic replay](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-angle-failed-control-probe.json)
used identical saved pre-trial inputs, solver code and acceptance limits. It
recorded maximum Mach **0.15608**, exceeding the fixed 0.15 limit; the mass
residual was within its limit. The rejected state was not committed, and the
original failed run is preserved. The overall holdout result is failed; it is
not replaced by the diagnostic replay.

The independent audit reconstructed shifted geometry, candidate links,
fractions, topology, seed, first f64 step, second-step mass ledger, final
fields and analytical metrics. The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-pressure-angle-holdout-run.json),
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-pressure-angle-holdout-audit.json), and
[reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-pressure-angle-holdout-reports.json) preserve
completed cases and failures. Twelve processes took 29.19 s; the audit took
2.86 s and about 672 MiB peak RSS. Raw arrays, sources, executables and logs
remain local. Anatomy, independent physical references, pure time/grid
sensitivity, clamping effects and interface flux/energy mapping remain open.
