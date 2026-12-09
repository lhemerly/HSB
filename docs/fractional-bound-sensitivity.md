# N=16 pressure-fraction bound sensitivity

The [fixed comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/fractional-bound-sensitivity-plan.md) tested the
previously observed synthetic N=16 channel at three time-step/relaxation
settings. It compared the archived 0.25 fraction floor with a 0.5 floor and
uniform pressure at each ghost node. Geometry, node choices, physical inputs,
initial populations and schedules were matched within each step count. The
0.5 floor capped 148 of 180 nodes; the archived 0.25 floor capped 76. The
uniform policy uses fraction one and no fractional extrapolation.

**All three policies failed the fixed velocity-sensitivity gate on CPU and
Vulkan.** The table shows CPU L2 velocity differences on the central fluid
cells, normalized by the same analytical velocity norm:

| Policy | Original to half step | Half to quarter step |
| --- | ---: | ---: |
| Floor 0.25, archived | 3.25% | 4.47% |
| Floor 0.5 | 3.41% | 4.60% |
| Uniform ghost pressure | 4.50% | 5.96% |

The fixed limit was 2% for each difference, with the second no greater than
the first. The sensitivity persists even when fractional extrapolation is
removed, so low-fraction amplification is not necessary for this behavior in
this test. The policy affects its magnitude, but this comparison does not
separate the remaining contributions of pressure-node reconstruction, BGK
relaxation, staircase walls or transients. Time-step changes also change
relaxation, so these are not pure temporal-order measurements.

Mean-free pressure changes likewise grew with decreasing step size. For the
uniform policy they were 8.08% and 12.14% of the reference pressure norm; the
0.5 floor produced 6.23% and 10.29%. These were explanatory metrics, not new
acceptance thresholds. The original 0.25-floor study and angle-holdout failures
remain unchanged; no new boundary policy is adopted from this diagnostic.

The independent audit reconstructed source links, chosen neighbors, true and
bounded fractions, seed, first f64 step, second-step mass ledger and final
fields. All completed mass/Mach and CPU–Vulkan parity checks passed. The new
uniform 1x cases reproduced the archived masks, topology and saved
populations bit for bit on each backend. The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-bound-sensitivity-run.json),
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-bound-sensitivity-audit.json), and
[reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-bound-sensitivity-reports.json) preserve results
and hashes. Twelve processes took 13.14 s; the audit took 2.03 s and about
672 MiB peak RSS. Raw arrays, source snapshots, executable and logs remain
local. This N=16 synthetic comparison does not validate anatomical ports or
clinical use.
