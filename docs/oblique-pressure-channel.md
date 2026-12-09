# Synthetic oblique pressure-channel challenge

The fixed [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/oblique-pressure-channel-plan.md) tested the current
single-axis pressure-node method on an aligned planar channel and on the same
channel rotated by atan(1/2). Both use an independent transient Poiseuille
reference, a periodic spanwise direction, a strict analytic source-link
classification, and three jointly refined space/time grids. This synthetic
fixture builds its pressure-node candidates independently; it is not a run of
the tetrahedral anatomical mapper.

**The aligned control passed the declared physics gates; the oblique case
failed them on both CPU and Vulkan.** The independently reconstructed CPU
errors are shown below. Flow is the worse of the two end-port errors. All
values are relative to the declared continuous reference.

| Channel | N | Velocity L2 | Pressure L2 | Port flow | Admitted nodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Aligned | 8 | 5.00% | 7.05% | 4.80% | 64 |
| Aligned | 16 | 1.99% | 1.21% | 2.06% | 128 |
| Aligned | 32 | 0.88% | 0.96% | 0.91% | 256 |
| Oblique | 8 | 74.21% | 88.93% | 74.48% | 40 |
| Oblique | 16 | 92.01% | 102.03% | 92.07% | 64 |
| Oblique | 32 | 97.67% | 95.69% | 97.91% | 120 |

The oblique fine-grid velocity, pressure and port-flow errors exceed their
predeclared 5%, 10% and 10% gates; the velocity and pressure refinement gates
also fail. The transverse metric and mass/Mach checks pass, but the small
transverse velocity must be read alongside the nearly stagnant axial result.
At N=32 the oblique candidates included 120 admitted, 120 without an axis link,
and 112 with multiple axis links. This is evidence of an important failure of
this particular oblique setup, not proof that the axis policy alone caused it:
staircase walls, port geometry, finite pressure ends and the chosen transient
also differ from the continuous fully developed reference. Their contributions
have not been isolated. Time step changes with spacing, so this is not a pure
spatial or temporal convergence study.

All six CPU–Vulkan comparisons passed their fixed software-parity limits, and
the storage-aware mass ledgers passed. Independent checks reconstructed the
original and augmented masks, every selected and rejected candidate, pull
sources, initial linear-pressure state, first f64 step, selected port and
collision transfers, and final fields. The reference series was checked against
its initial and steady limits and an independent flow integral. Agreement
between backends does **not** overcome the oblique physics failure.

The campaign took 28.12 s across all twelve processes. The N=32 oblique CPU and
Vulkan processes took 12.24 s and 0.49 s respectively on this machine, using
an AMD Radeon RX 6600 XT with RADV/Mesa 26.2.3 for Vulkan; these are individual
process timings, not an optimized or general speed claim. The Vulkan full solve
reported approximately 13.0 MiB of explicit buffers. The audit took 3.21 s and
approximately 672 MiB peak RSS. The initial audit failed when serializing a NumPy
boolean; that [failure](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-pressure-channel-early-audit-failure.json)
and the corrected independent rerun are retained.

The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-pressure-channel-run.json),
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-pressure-channel-audit.json), and
[per-step reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-pressure-channel-reports.json) preserve the
fixed gates, observations and source hashes. Raw arrays, binary, snapshots and
logs remain in the local ignored validation directory. The earlier anatomical
mapping remains ineligible; no patient or anatomical flow simulation was run.
The next useful step is to isolate the failed oblique pressure boundary from
staircase-wall and finite-end effects before changing the admission rule.
