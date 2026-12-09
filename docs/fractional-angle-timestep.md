# Fixed-grid timestep and relaxation sensitivity

The [fixed follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/fractional-angle-timestep-plan.md) reran the new-angle
synthetic channel at the same geometry and physical duration with half and
quarter time steps. It compared the fractional boundary at N=16 and N=32 with
the saved holdout states, and reran the rejected N=8 uniform control. Changing
the time step also changes BGK relaxation, so this is a combined sensitivity
study, not a measured pure temporal order.

**The sensitivity study failed its declared gates on both CPU and Vulkan.**
Velocity differences are L2 norms on the same central original-fluid cells,
normalized by the analytical velocity norm:

| Grid | Original to half step | Half to quarter step | Fixed sensitivity gate |
| ---: | ---: | ---: | --- |
| 16 | 3.25% | 4.47% | Failed: each exceeds 2%, and the second grew |
| 32 | 1.55% | 0.52% | Passed |

On N=32, the fractional candidate's analytical pressure error rose from
**7.22%** in the saved holdout to **12.69%** at half step and **21.32%** at
quarter step, exceeding the unchanged 10% pressure gate in both reruns.
Velocity and port-flow errors stayed within their fine-grid limits. On N=16,
mean-free pressure differences were 5.87% and 10.11% of the reference norm for
the two successive step changes. The cause of these sensitivities has not
been isolated; this result does not by itself establish whether boundary
formulation, relaxation, precision, acoustics or another effect dominates.

The N=8 uniform control completed at both smaller time steps, with maximum CPU
Mach numbers 0.08294 and 0.04356. That does not alter its original rejected
1x result at Mach 0.15608. All completed CPU–Vulkan parity and storage-aware
mass checks passed. The original angle holdout's velocity-refinement failure
also remains unchanged.

The independent audit reconstructed the fixed geometry, fractions, seed,
modified first f64 step, selected mass ledger, final fields and analytical
metrics, and verified the frozen holdout hashes. The
[run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-angle-timestep-run.json),
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-angle-timestep-audit.json), and
[reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-angle-timestep-reports.json) preserve all cases
and gate outcomes. Twelve processes took 85.03 s; the audit took 2.96 s and about
672 MiB peak RSS. Raw arrays, executable, source snapshots and logs remain
local. This synthetic result does not validate anatomical pressure ports.
