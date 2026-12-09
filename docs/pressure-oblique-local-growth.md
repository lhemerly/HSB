# Local growth in the oblique pressure-ghost replay

The [predeclared comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-local-growth-plan.md) replays
the two failed oblique f64 cases with unchanged and wall-aware ghost updates
from identical initial populations. It records the velocity difference at one
scaled pressure ghost, its selected interior cell, and a second pressure ghost
sharing that interior. The comparison stops at the previously verified first
invalid step; it does not run or validate the trajectory beyond that point.

Over the 40 steps immediately before the first Mach-limit crossing, the
three-cell velocity-difference norm grew from **0.0202 to 0.1181** lattice
units in the half-timestep case and from **0.00702 to 0.1179** in the
quarter-timestep case. A log-linear fit over those fixed windows gives
per-step multipliers of 1.048 and 1.076, with fit R² values of 0.996 and
0.999. The comparison uses two different boundary updates throughout, so the
fit describes their forced difference; it is **not** a solver eigenvalue or
proof of the instability's mathematical cause.

The audit independently evolved the unchanged baseline through every
compared step and found all populations positive, with minimum physical
populations of 0.0270 and 0.0276 in the two cases. That is a bounded control,
not a general stability claim. The candidate's saved first Mach-crossing and
first-invalid states matched the earlier chronology exactly, and independent
component-wise reconstructions checked both boundary modes at the crossing
and the candidate's first-invalid step.

The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-local-growth-run.json) and
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-local-growth-audit.json) record the fixed
windows, per-step metrics, source hashes and checks. The earlier
[successful audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-local-growth-audit-v1.json) is
retained. An intermediate re-audit [failed during reporting](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-local-growth-audit-early-failure.json)
because a loop variable overwrote a path; the final audit repeated the checks
and independent baseline evolution without changing either replay. The two
paired processes took 2.03 s and at most 48,172 KiB RSS; the final audit took
1.45 s and 52,480 KiB. Full traces, selected compressed states and source
snapshots remain in `data/direct-flow-validation/pressure-oblique-local-growth-v1`.
No GPU, anatomical or clinical validation follows.
