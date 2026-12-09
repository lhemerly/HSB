# Reversed-flow asymmetric-reservoir holdout

A separately specified [synthetic holdout](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-holdout-plan.md)
tests the opt-in collision correction with a 3.6 mm square channel, reversed
pressure gradient, nonzero gauge pressure and unequal reservoir compliances.
These settings and grids were not part of the earlier symmetric coupling
campaign. The holdout uses the same CPU staggered coupling and does not provide
an independent patient or physical experiment.

The incompressible modal [reference](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-holdout-reference.json)
was computed and frozen before the lattice runs. Its 32-versus-64 mode and
16,000-versus-32,000 RK4-step checks passed the fixed `0.001` normalized limits
for both reservoir pressures, their difference and the midpoint flow. An
independent matrix-eigendecomposition audit reproduces its 64-mode phases to
within `6.64e-13` normalized pressure and `9.50e-13` normalized flow.

All four holdout cases passed their step, collision, reversed-flow and
predeclared refinement and sensitivity checks. The maximum phase errors below
include each reservoir pressure and their difference, normalized by the initial
pressure difference; flow error compares both ports to the reference and is
normalized by the maximum absolute reference phase flow.

| Grid / steps over 0.12 s | Pressure error | Flow error | CPU time |
| --- | ---: | ---: | ---: |
| 12³ / 123 | 0.04303% | 0.4576% | 0.21 s |
| 24³ / 492 | 0.01026% | 0.1127% | 4.92 s |
| 24³ / 984 | 0.01078% | 0.1007% | 9.82 s |
| 24³ / 1968 | 0.01123% | 0.1033% | 19.97 s |

For the 24³ cases, normalized final pressure-difference changes were
`5.289e-6` from nominal to 2x steps and `4.424e-6` from 2x to 4x. The
corresponding outlet-flow changes were `3.093e-4` and `1.157e-4`. Each meets
the fixed absolute and non-increasing checks. Timestep and lattice relaxation
change together, so this is a sensitivity check rather than proof of temporal
order. The 24³/492 final outlet flow was `−1.427e-7 m³/s`, opposite in sign to
the saved prior positive-flow case.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-holdout-audit.json)
reconstructs the seed and final field masses, per-step transfers and
reservoir pressures, collision-adjusted ledgers, phase metrics and verdicts.
The largest absolute net collision change was `1.79e-10` of initial channel
mass, below the fixed `1e-8` limit; the audit also confirms that the earlier
legacy coupling and Beltrami failures remain recorded. The
[campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-holdout.json) contains all
outcomes and source, reference and executable hashes. The four runs took
38.11 s including build; maximum process RSS was about 24.4 MiB. Full saved
fields, histories, logs and source snapshots are in
`data/direct-flow-validation/pressure-reservoir-holdout-v1` and the frozen
reference is in `data/direct-flow-validation/pressure-reservoir-holdout-reference-v1`.
The saved executable matches the current release binary and the source hashes
match the campaign snapshot.

The coupling tests and strict Clippy pass on Rust 1.88 and 1.99, and the current
workspace check passes. The result covers one new synthetic parameter family,
not general anatomy, patient accuracy, general GPU coupling, moving walls or the
separate failed Beltrami pressure-refinement test. All new work remains local.
