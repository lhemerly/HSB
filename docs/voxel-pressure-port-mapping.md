# Exploratory voxel pressure-node mapping

The opt-in mapper converts complete, classified fluid-to-solid source links into
pressure-node candidates under the restrictive rule in the [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/voxel-pressure-port-mapping-plan.md).
It admits only same-port incident links with one axis-adjacent original fluid
center, preserves the original fluid mask, and blocks classified or uncertain
fluid-to-fluid intersections in both directions. It reports every rejection and
returns no usable pressure domain when any declared port fails the explicit
coverage threshold. This is a research mapping, not a validated pressure
boundary, port-area quadrature, or physiological acceptance criterion.

For the 192³ public development volume the independently reconstructed result is
5,510 candidates: 1,694 admitted; 1,927 without an axis link; 1,755 with multiple
axis links; 105 with mixed or unresolved labels; and 29 on the outer grid.
All 59 previously classified fluid-fluid hits were retained as reciprocal
barriers. Only ports 2, 3, 6, 10 and 17 reach the illustrative minimum of four
admitted nodes; the other 21 do not. **No pressure domain was returned and no
anatomical pressure run was performed.** The threshold was selected after
reviewing preliminary counts and is not evidence of adequate physical port
resolution. The source-unit conversion remains an assumption; the underlying
triangle-intersection audit independently sampled link geometry rather than
checking every intersection.

A separately planned 4 mm synthetic mapped cube passed eight-step CPU and
hardware-Vulkan comparisons in both legacy and corrected collision modes. The
independent audit reconstructs the mapping, pull topology, first f64 step,
second-step per-port transfer and collision ledger, fields and split restart.
Maximum CPU–Vulkan population difference was 6.99e-10, maximum velocity
difference 5.05e-11 m/s, maximum pressure difference 2.84e-9 Pa, and maximum
per-step ledger difference 2.27e-15 kg. These software checks do not establish
anatomical accuracy or clinical validity.

An earlier 1 m cube comparison **failed** the unchanged 1e-11 kg absolute
transfer-difference gate: the second-step port-2 difference was 5.43e-10 kg.
The later scaled case is separate and does not repair or explain that failure.
The earlier observed values are [recorded](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-pressure-mapping-failed-preflight.json),
but standalone original logs and an exact original test-source snapshot were
not retained. The ignored 1 m hardware test remains a known failing test.

The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-pressure-map-run.json),
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-pressure-map-audit.json),
[complete source candidate report](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-pressure-map-source-report.json)
and [synthetic reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-pressure-map-synthetic-reports.json)
retain the observed results and hashes. Archived raw inputs and output arrays
remain in ignored local data directories. Exact triangle geometry for every
source link, adequate anatomical port sampling, flow accuracy, and coupled
multiphysics validation remain open.
