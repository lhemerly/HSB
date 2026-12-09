# Paired oblique pressure and mass-ledger accounting

The [fixed diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-oracle-ledger-plan.md) uses the previously saved unchanged and manufactured-velocity oblique runs. For every original fluid cell, it reconstructs the global mean lattice pressure from the initial and terminal populations and converts the cumulative inlet, outlet and collision mass terms into equivalent changes of global mean pressure. Outward mass is positive, so its pressure contribution has the opposite sign. The mean here covers all original fluid cells; the earlier [pressure-error decomposition](pressure-oblique-error-decomposition.md) used a central region.

| Case | Boundary | Global mean error (Pa) | Inlet contribution (Pa) | Outlet contribution (Pa) | Collision contribution (Pa) |
| --- | --- | ---: | ---: | ---: | ---: |
| N=8, 1x | unchanged | 0.01415 | 1.50658 | -1.49248 | 0.00004 |
| N=8, 1x | oracle | 0.03037 | 1.54456 | -1.51423 | 0.00004 |
| N=16, 1x | unchanged | 0.01465 | 6.02273 | -6.00874 | 0.00066 |
| N=16, 1x | oracle | 0.02064 | 6.25526 | -6.23528 | 0.00066 |
| N=16, 2x | unchanged | 0.03707 | 23.47892 | -23.44758 | 0.00572 |
| N=16, 2x | oracle | 0.00079 | 25.10396 | -25.10890 | 0.00572 |
| N=16, 4x | unchanged | 0.09824 | 90.62188 | -90.57163 | 0.04798 |
| N=16, 4x | oracle | -0.01902 | 100.96372 | -101.03072 | 0.04797 |

At N=16, 4x, replacing the copied velocity with the analytical oracle changes the inlet contribution by `+10.34184 Pa` and the outlet contribution by `-10.45909 Pa`; their net change is `-0.11726 Pa`. The collision contribution changes by only `-0.00000339 Pa` in this pair. Those large opposing values are cumulative pressure-equivalent mass exchanges, not local surface pressures. Their cancellation accounts for the observed global mean change, but the trajectories and both port exchanges change together. This identity does not identify a causal correction, and the oracle velocity is unavailable in a general flow.

All eight identities agree within `1.43e-13 Pa`; the largest relative full-ledger mass residual is `2.53e-16`. The independently reconstructed global mean error and the prior central-region mean error are different quantities. The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-oracle-ledger-results.json) preserve both, plus signed paired differences and initial/reference means.

The earlier [CPU ledger study](pressure-ledger-transient.md) used f32 saved states and a pressure convention that omitted the fixed widened-f32 lattice-weight offset. After accounting for that constant, the three N=16 baseline terminal means differ from its values by at most `3.43e-7 Pa`; individual cumulative port terms differ by up to `1.47e-4 Pa`. This comparison characterizes a precision/convention difference, not an exact replay.

An [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-oracle-ledger-audit.json) reconstructed the original-cell geometry, used scalar compensated sums of saved populations and every ledger entry, and checked all eight states and their paired differences. The analysis took 0.75 s and the audit 0.27 s, with recorded process peak RSS 687,728 KiB. These checks do not replay intermediate states. The [archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-oracle-ledger-archive.json) binds the scripts and reports; previously verified oracle archives retain the original states. Selected source snapshots do not cover the entire dependency closure.

The original oblique pressure, velocity and timestep gates remain failed. This retrospective accounting does not establish a boundary fix, anatomical accuracy, GPU behavior or clinical validity.
