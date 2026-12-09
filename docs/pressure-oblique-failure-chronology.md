# Oblique wall-aware ghost failure chronology

The [every-step replay](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-every-step-plan.md) reexamined the
two failed N=16 oblique f64 cases. It checked population positivity and Mach
after every timestep, then continued only to the previously saved invalid
64-step sample. The reproduced sampled states matched the earlier saved
states exactly. Continuing after an invalid state was for diagnosis only and
does not make that trajectory valid.

| Setting | First Mach above 0.15 | First nonpositive population | Previously recorded sampled failure |
| --- | --- | --- | --- |
| Half timestep | Step 195, 0.05372 s | Step 200, 0.05510 s | Step 257 |
| Quarter timestep | Step 143, 0.01970 s | Step 144, 0.01983 s | Step 193 |

At the first Mach-limit crossing in both replays, the maximum was at the same
velocity-scaled pressure ghost. The half-step run's first nonpositive
population appeared in that ghost's selected interior cell. In the
quarter-step run it appeared in a different, unscaled pressure ghost that
uses the same selected interior cell. This localized relationship is a lead
for further investigation, not proof of the instability's cause.

A subsequent [paired local comparison](pressure-oblique-local-growth.md)
found growing differences between the wall-aware and unchanged trajectories
at those three cells before the Mach crossings. Its fitted growth rates are
descriptive forced-response summaries, not eigenvalues.

The [earlier sampled-state decomposition](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-failure-states.json)
also found that the timestep immediately before the old sampled failure was
already invalid: 124 populations were nonpositive in the half-step case and
176 in the quarter-step case. At the first reported invalid ghost in those
sampled states, the reconstructed physical population was the sum of a
positive ghost-equilibrium component and a larger negative copied
nonequilibrium component. This describes an already unstable state; it does
not establish what initiated the growth.

The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-every-step-run.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-every-step-audit.json) identify
the saved every-step trace, first-invalid location, saved-state comparison and
hashes. The audit reconstructed the first-invalid step, recomputed Mach from
the saved crossing state, checked trace ordering and verified the original
sampled states. Its [first audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-every-step-audit-v1.json)
is retained; the second adds the shared-interior-node relationship and
reproduces the earlier numerical results. The two replay processes took
1.52 s and at most 46,992 KiB RSS; the final audit took 0.06 s and 48,676 KiB.
Compressed states, traces and source snapshots remain in
`data/direct-flow-validation/pressure-oblique-every-step-v1`. No GPU,
anatomical or clinical validation follows.
