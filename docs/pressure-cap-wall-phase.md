# Aligned pressure-channel cap and wall phase sweep

The [predeclared sweep](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-cap-wall-phase-plan.md) varied cap and wall
grid phase separately on the N=16 aligned synthetic pressure channel. It used
four phase combinations, three timestep/relaxation settings and both CPU and
Vulkan. The prior `+0.17/-0.23` case reproduced the saved inputs and outputs
exactly on both backends at all three settings.

**The sweep failed its overall sensitivity gate.** All 24 individual velocity,
pressure, port-flow, transverse, Mach and mass checks passed, as did all 12
CPU/Vulkan parity comparisons. Both y-phase-zero cases passed the successive
velocity-sensitivity check; both y-phase-`−0.23` cases failed it on both
backends because the second difference increased:

| Cap phase x/h | Wall phase y/h | CPU velocity change 1x→2x | CPU velocity change 2x→4x | CPU pressure error at 4x |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 0.254% | 0.060% | 0.323% |
| +0.17 | 0 | 0.293% | 0.220% | 2.737% |
| 0 | −0.23 | 0.445% | 0.608% | 2.456% |
| +0.17 | −0.23 | 0.432% | 0.608% | 4.659% |

Velocity differences are normalized by each case's own analytic velocity norm;
the pressure error uses that case's physical cap coordinates. The y-shifted
cases remained close to the 5% individual velocity limit, with CPU errors
between 4.72% and 4.86% across timesteps. The observed pattern makes the wall
phase a useful next target, while the cap phase also affects the measured
pressure error.

The original interior masks were identical across phase combinations, but
the augmented masks and selected pressure-node lists differed between most
comparisons. In particular, changing y phase from zero to −0.23 changed the
pressure-node topology in both cap settings. The two y-shifted cases shared
the augmented topology while using different cap fractions and initial
pressure seeds. Consequently this experiment does **not** distinguish physical
wall-position error from changed end-corner treatment, or establish a general
boundary fix. Changing timestep also changes BGK relaxation.

The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-cap-wall-phase-run.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-cap-wall-phase-audit.json) preserve
the phase-specific topology comparisons, all gates, outputs and hashes. The
audit reconstructed geometry, candidate links, cap fractions, initial seed,
first f64 step, selected ledger and final fields, and verified both earlier
archives. Its maximum first-step discrepancy was `3.55e-9` population units.
Full raw arrays, executable and source snapshots remain in
`data/direct-flow-validation/pressure-cap-wall-phase-v1`. The 24 processes
took 25.98 s, used at most 57,784 KiB RSS and retained at least 7.75 GB GPU
memory headroom; the audit took 2.57 s and 162,468 KiB peak RSS. Release
Clippy passed for the example. The earlier oblique, anatomical and clinical
limitations remain unchanged.
