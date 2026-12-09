# Live reservoir coupling with collision correction

An opt-in rest-population correction has now been tested in the live synthetic
channel/two-reservoir exchange, using a separately fixed
[follow-up plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-conservative-collision-plan.md). The same
saved initial populations, physical parameters, four reference phases and
numerical thresholds as the failed legacy campaign were used. Reservoir
pressures evolved from the channel transfers; this was not a prescribed-history
replay. The original failed initialization and legacy sensitivity results
remain unchanged.

All five corrected CPU runs passed their per-step checks, collision-source
reduction, paired legacy comparisons and the previously specified numerical
refinement and sensitivity gates. Maximum phase errors are normalized by the
initial pressure difference and peak reference phase flow:

| Grid / steps over 0.2 s | Pressure error | Flow error | Legacy collision | Corrected collision |
| --- | ---: | ---: | ---: | ---: |
| 8³ / 91 | 0.2115% | 0.6274% | +1.153e-10 kg | −3.056e-15 kg |
| 16³ / 363 | 0.04815% | 0.1439% | +5.351e-10 kg | −7.682e-16 kg |
| 32³ / 1450 | 0.01141% | 0.03447% | +2.291e-9 kg | −2.639e-16 kg |
| 16³ / 726 | 0.05301% | 0.1579% | +1.168e-9 kg | −4.816e-16 kg |
| 16³ / 1452 | 0.05779% | 0.1767% | +2.447e-9 kg | +3.455e-17 kg |

The largest corrected-to-legacy absolute net collision ratio is `2.65e-5`.
The maximum difference from the matched legacy pressure or either flow at the
frozen phases is `7.38e-5` of its normalization. Those totals are net changes,
not a claim that every collision is exact.

The corrected normalized pressure differences are `4.8564e-5` from 363 to 726
steps and `4.7839e-5` from 726 to 1452: they satisfy the fixed non-increasing
criterion by only `7.26e-7`. The corresponding flow differences are
`3.4594e-4` and `5.2260e-5`, also passing. The legacy pressure values were
`5.0162e-5` and `5.1188e-5`, which failed. The margin is narrow, the cases
were already observed, and changing steps changes lattice relaxation as well
as timestep. This follow-up does not establish temporal order, general 3D
coupling or a causal explanation of the legacy failure.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-conservative-collision-audit.json)
checks stored population and source hashes, reconstructs channel/reservoir
mass changes, signed transfer and collision budgets, independently evaluates
the frozen finite-mode reference, and reproduces every reported numerical
gate. Maximum collision-adjusted global residual was `7.68e-17` relative to
initial total mass; maximum uncorrected total-mass change minus the summed
collision term was `3.75e-16 kg`. Maximum pressure roundtrip error was 1.70 µPa.
The reference is a converged incompressible channel model, not an independent
physical experiment.

A new coupled-mode test verifies opt-in persistence across trial, split, commit,
explicit restoration and cancellation. The coupling tests and strict Clippy
pass on Rust 1.88 and 1.99, and the current workspace checks successfully.
The [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-conservative-collision.json)
contains source, binary, seed and reference hashes, all measured comparisons
and resource use. The finest case took 32.92 s; the five-case campaign took
46.08 s including build, with maximum process RSS about 43.2 MiB. Full fields,
histories, logs and source snapshots are in
`data/direct-flow-validation/pressure-reservoir-conservative-collision-v1`.
The checked executable matches the saved campaign binary and the current source
hashes match its snapshot.

The correction remains opt-in. The channel-to-reservoir method is CPU-only,
one-step staggered, restricted to aligned synthetic rectangular channels and
vascular reservoirs. General 3D/0D/1D integration, iterative interface
convergence, broader GPU coupling, failure-matrix coverage, anatomy, clinical
validation, and the separate failed Beltrami pressure-refinement benchmark
remain open. All new work is local.
