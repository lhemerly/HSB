# Oblique challenge for the wall-aware pressure ghost

The [predeclared challenge](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-wall-velocity-plan.md) applies the
aligned f64 candidate to the previously studied `atan(2/3)` planar oblique
channel. It preserves the saved cap-first links and computes wall distance in
the rotated transverse coordinate. Four pressure ghosts were affected at
N=8 and N=16; their signed velocity ratios were approximately `−1.21` and
`−1.29`, respectively. No clipping was applied.

**The oblique challenge failed.** At N=8, the candidate's velocity and
pressure errors were 7.46% and 14.31%, and its transverse fraction was 2.47%,
all above the declared limits. At N=16 with the original timestep, velocity
and pressure errors were 7.46% and 10.97%, also above their limits. The
half- and quarter-timestep candidate runs stopped on nonpositive sampled
populations; their final fields and timestep-sensitivity result are
unavailable. Unchanged f64 baselines agreed with the saved f32 CPU fields
within the declared 1% bounds.

At N=32, no selected pressure ghosts lie beyond the planar wall, so the
selection rule would change no nodes. The experimental script admits only N=8
and N=16; no N=32 candidate replay was run. The previously recorded N=32
half- and quarter-step pressure errors of 12.69% and 21.32% remain failed.
The aligned passes therefore do not establish an oblique fix.

An independently audited [failure probe](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-ghost-failure-probe-audit.json)
reproduced the first **sampled** nonpositive states at step 257 for the
half-step run and step 193 for the quarter-step run, corresponding to about
0.0708 s and 0.0266 s. At each sample, 64 populations were nonpositive. The
first reported invalid population was in a pressure ghost that was **not**
one of the four velocity-scaled ghosts. The recorded Mach estimates at those
invalid states exceeded 1.35 and are diagnostic values outside the solver's
valid regime. The 64-step sampling does not locate the first invalid
intermediate step or prove where the instability originated.

A later [every-step replay](pressure-oblique-failure-chronology.md) detected
the first nonpositive populations earlier, at steps 200 and 144, after the
first Mach-limit crossings at steps 195 and 143. It reproduced the saved
sampled states exactly; the shared pressure-node/interior relationships are
diagnostic leads rather than a proven cause.

The [challenge manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-velocity-f64-run.json)
and [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-velocity-f64-audit.json) retain
all completed cases, failures and hashes. For completed cases, independent
f64 first-step reconstruction differed by at most `1.74e-17` population units;
the largest checked ghost-density discrepancy corresponded to `6.62e-8 Pa`.
The first audit [failed](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-velocity-audit-early-failure.json)
because it inherited a tighter lattice-density bound from the aligned
experiment. The separate v2 audit reports both units and uses the earlier
`1e-4 Pa` cap-pressure tolerance; the failed forward runs were not rerun.

The failure probe's [manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-ghost-failure-probe-run.json)
and [final audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-ghost-failure-probe-audit.json)
identify compressed before/failure states archived locally and independently
reconstructed sampled steps. Its [initial successful audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-ghost-failure-probe-audit-v1.json)
is retained; an intermediate audit [failed](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-ghost-failure-probe-audit-early-failure.json)
on a reporting-variable error before the final recheck. The five challenge
processes took 2.40 s, with at most 44,260 KiB RSS; the challenge audit took
0.51 s and 111,132 KiB. The two probe processes took 1.05 s, with at most
46,444 KiB RSS; the final audit took 0.05 s and 47,572 KiB. Full logs, code
snapshots and data remain in the corresponding
`data/direct-flow-validation/pressure-oblique-*` local directories. No GPU,
anatomical or clinical validation follows.
