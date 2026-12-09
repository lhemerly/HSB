# Matched pressure-end collision correction

The [fixed experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-ledger-rest-correction-plan.md) replayed the
same archived initial populations, geometry, pressure schedules, step counts
and hardware backends with the existing opt-in rest-population collision
correction. It tested aligned and oblique synthetic N=16 channels at three
timesteps, for twelve runs. The correction is a research option, not a new
default or an anatomical flow solution.

**The experiment failed its pressure-improvement and timestep-sensitivity
gates.** It did meet the separate collision-reduction gate: across all twelve
runs, absolute net collision mass was at most `4.21e-6` of the matched legacy
amount. All fixed CPU/Vulkan parity, mass-ledger and Mach checks passed. The
independent first-step comparison differed by at most `7.45e-9` in population
units.

| CPU case | Legacy pressure error | Corrected pressure error | Corrected velocity error |
| --- | ---: | ---: | ---: |
| Aligned, 1x | 1.55% | 1.55% | 4.73% |
| Aligned, 2x | 2.18% | 2.12% | 4.75% |
| Aligned, 4x | 4.66% | 4.47% | 4.86% |
| Oblique, 1x | 11.33% | 11.33% | 7.36% |
| Oblique, 2x | 21.16% | 21.13% | 10.32% |
| Oblique, 4x | 46.97% | 46.78% | 14.43% |

The predeclared 4x pressure gate required at least a 20% reduction in error;
neither geometry achieved it on either backend. Successive corrected velocity
changes were 0.43% and 0.61% aligned, and 3.25% and 4.46% oblique. All four
geometry/backend sensitivity checks failed: the aligned second difference
increased, while the oblique differences also exceeded 2%.

A post-hoc ledger decomposition helps explain why removing collision drift
alone did not reduce the observed mean shift. At 4x on CPU, the legacy aligned
net port and collision contributions were `-0.0391` and `+0.0480 Pa`; after
correction they were `+0.00845` and approximately zero. The oblique values
changed from `+0.0502` and `+0.0480 Pa` to `+0.0979` and approximately zero.
The altered trajectory changes the port exchange, so these terms cannot be
treated as independent corrections. This observation motivates investigating
the pressure boundary and its transient response; it does not prove a unique
cause or validate a particular replacement boundary.

The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-ledger-rest-correction-run.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-ledger-rest-correction-audit.json)
preserve the inputs, hashes, metrics and failed gates. The audit reconstructs
the geometry, first corrected step, selected ledger, final fields and continuum
comparison. Its v3 additionally records the post-hoc port decomposition and
checks the original numerical results against the retained
[v2 audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-ledger-rest-correction-audit-v2.json). An
[earlier audit attempt](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-ledger-rest-correction-audit-early-failure.json)
failed while constructing its report because a hash helper received the wrong
path type; it did not rerun or change the simulations. The twelve runs took
13.80 s, used at most 61,060 KiB process RSS and retained at least 7.77 GB GPU
memory headroom; the final audit took 1.18 s and about 130 MiB peak RSS. The
exact executable, fields, logs, histories and source snapshots remain local in
`data/direct-flow-validation/pressure-rest-correction-replay-v1`. Release
Clippy passed for the replay example. No anatomical or clinical claim follows.
