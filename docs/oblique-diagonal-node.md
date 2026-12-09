# Experimental diagonal-neighbor pressure nodes

The [fixed follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/oblique-diagonal-node-plan.md) extends the compact
pressure-domain API with an explicitly named experimental constructor. It
allows a direct, unblocked, nonwrapping D3Q19 face-diagonal interior neighbor;
the existing constructor remains axis-only. The pressure reconstruction uses
the same extrapolation at the longer diagonal distance, without a distance
correction. This is an experimental numerical option, not an accepted oblique
boundary condition. The tetrahedral source mapper still uses the axis-only
constructor and the coronary domain remains ineligible.

In the previously observed synthetic channel, the fixture admitted additional
diagonal-only candidates only when all fluid-to-solid links carried the same
unambiguous port label. It chose the incident diagonal most aligned with the
known cap normal; the earlier axis and multi-axis choices were preserved. The
fixed comparison and independent audit produced these CPU results:

| N | Velocity L2 error | Pressure L2 error | Worst port-flow error | Admitted nodes |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 13.77% | 14.25% | 13.15% | 80 |
| 16 | 12.07% | 12.59% | 12.88% | 168 |
| 32 | 6.67% | 9.07% | 7.16% | 352 |

**The overall oblique benchmark still failed.** At N=32 the pressure and
port-flow errors meet their unchanged 10% gates, and the velocity and worst
port-flow errors are each less than half the prior multi-axis candidate's
errors. Velocity remains above the 5% gate, however, and its refinement ratio
from N=8 to 16 is below the required 1.25. The error trend is joint space/time
refinement, not a pure spatial order. Both CPU and Vulkan gave the same gate
outcomes. This supports the importance of diagonal-only candidates in this
fixture but does not establish the cause of all error or validate the method
for other orientations, curved surfaces, anatomy or clinical use.

All previously admitted node triples and original masks were preserved, and
aligned masks, nodes, pull sources and saved population arrays reproduced the
multi-axis baseline bit for bit on each backend. The audit independently
reconstructed each candidate and chosen link, initial state, topology, first
f64 step, second-step mass ledger and final fields. CPU–Vulkan parity, mass and
Mach gates passed. Structural tests verify that the axis-only constructor still
rejects diagonals and that the experimental path rejects blocked, wrapped,
long and three-axis links, cancellation and invalid input.

The twelve-run campaign took 28.79 s; the independent audit took 3.36 s and
about 672 MiB peak RSS. The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-diagonal-node-run.json),
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-diagonal-node-audit.json), and
[per-step reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-diagonal-node-reports.json) retain the
results and hashes. Raw arrays, executable, source snapshots and logs remain
local. The result remains exploratory on already observed grids; a corrected
boundary formulation and independent geometry and refinement are still needed.
