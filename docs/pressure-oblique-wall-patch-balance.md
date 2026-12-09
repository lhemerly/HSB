# Wall-patch balance in the oblique channel

The [fixed diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-wall-patch-balance-plan.md) changes
only the placement of the interpolated wall's rest-population correction.
Instead of cancelling each cell's wall-link change independently, it spreads
the total change evenly over the cells adjacent to each of the two planar
walls. It preserves zero net change on each wall to floating-point precision,
but introduces nonlocal numerical redistribution and does not establish local
impermeability. The earlier per-cell wall-balance gate is retained and fails.

All four runs completed and passed the other declared physical-field,
positivity, Mach, mass, aggregate wall/collision and timestep checks on these
reused synthetic cases. The predeclared overall result is **failed** because
all four fail the earlier per-cell wall-balance gate. This is not an accepted
boundary or a basis for the conditional finer and aligned promotion tests.

| Case | Velocity error | Pressure error | Worst cap-flow error | Transverse fraction | Maximum per-cell wall imbalance |
| --- | ---: | ---: | ---: | ---: | ---: |
| N=8, 1x | 2.585% | 3.061% | 2.053% | 0.457% | 0.00428 |
| N=16, 1x | 0.972% | 1.148% | 1.071% | 0.120% | 0.00187 |
| N=16, 2x | 1.005% | 1.597% | 0.985% | 0.121% | 0.000901 |
| N=16, 4x | 1.068% | 1.806% | 0.987% | 0.123% | 0.000439 |

The last column is the maximum absolute net wall-associated population
change per cell over the run; the earlier cell limit is `1e-12`. In the
matched local-correction [control](pressure-oblique-halfway-link.md), the
corresponding N=8 transverse and pressure errors were 1.042% and 6.526%.
With patch redistribution they were 0.457% and 3.061%. For N=16 the successive
velocity differences were 0.261% and 0.0895%, both below 2% and nonincreasing.
This paired comparison demonstrates sensitivity to how the numerical wall
correction is distributed on these geometries; it does not establish a unique
physical cause, local mass transport, or validity in a different geometry.

Each planar wall has 44 corrected cells per periodic plane at N=8 and 89 at
N=16. The maximum per-wall summed imbalance per step was `1.78e-17` population
units, and the maximum unsubtracted terminal mass imbalance was `1.06e-16` of
initial mass. The adjustment has zero immediate lattice momentum because it
uses the rest population; changing density can nevertheless change later flow
and pressure. Cancellation over an entire wall does not rule out spurious
mass transfer between distant wall cells.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-patch-balance-audit.json)
rebuilt wall-side classifications and reconstructed the first and terminal
updates on all four planes, per-wall correction, first/last port ledgers and
reference metrics. Its largest population difference was `3.82e-17` and
largest ledger difference `1.33e-22 kg`. It reuses the earlier wall-geometry
audit and does not replay every intermediate step; the forward run checks
positivity, Mach and wall-patch balance at each step. A repeated audit
reproduced the checks and metrics.

The four runs took 3.37 s total with maximum child RSS 108,828 KiB; the repeat
audit took 2.59 s and 115,084 KiB. The [run](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-patch-balance-run.json),
[audit resource record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-patch-balance-audit-resource.json),
[archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-patch-balance-archive.json) and
[verified archive](../data/direct-flow-validation/pressure-oblique-wall-patch-balance.tar.gz)
preserve states, ledgers, selected source snapshots and logs. An initial archive
verification used the wrong prior-member prefix and stopped before archive
creation; its failure record is included. The corrected archive verifies all 61
members and selected prior-control members. Selected source snapshots are not a
complete dependency closure.

Future work needs a physically justified local transport or cut-cell account,
plus independent geometry and grid challenges. No production solver was
changed, and no GPU, anatomical, patient-specific or clinical validation is
claimed.
