# Shifted aligned pressure-end timestep control

The [fixed aligned control](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/aligned-pressure-timestep-control-plan.md) uses the
same N=16 physical inputs, time-step settings and coordinate-shift parameters
as the failed oblique pressure-end study, with the channel aligned to the
lattice. The sampled wall and cap topology and pressure-node fractions change
with orientation, so this is not an exact one-variable attribution.

All individual analytical velocity, pressure, port-flow, transverse-velocity,
mass and Mach checks passed on CPU and Vulkan. **The control nevertheless
failed its fixed timestep-sensitivity gate**: successive CPU velocity changes
were **0.43%** and **0.61%** of the reference velocity norm. Both were below
the 2% magnitude limit, but the second increased rather than decreased. The
oblique pressure-ended case had much larger changes of 3.25% and 4.47%; the
central regions and their lattice samples differ, so the figures are not an
exact error subtraction.

Aligned CPU pressure errors were 1.55%, 2.18% and 4.66% at 1x, 2x and 4x
steps, versus 11.33%, 21.16% and 46.97% in the archived oblique case. No
aligned pressure-node fractions required the 0.25 bound. This supports further
investigation of orientation-dependent geometry and boundary treatment, but
it does not prove which part of the oblique configuration caused the larger
sensitivity. Timestep changes also change BGK relaxation, and the periodic
body-force control uses different forcing and topology.

The independent audit rebuilt geometry, candidate links, fractions, seed,
topology, first f64 step, second-step ledger and final fields; CPU–Vulkan parity
passed. Its first attempt incorrectly reused a cached oblique geometry and
failed; that [audit failure](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/aligned-pressure-timestep-control-early-audit-failure.json)
and the corrected separate rerun are retained. The
[run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/aligned-pressure-timestep-control-run.json),
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/aligned-pressure-timestep-control-audit.json), and
[reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/aligned-pressure-timestep-control-reports.json) preserve
all results and hashes. Six processes took 6.51 s; the audit took 1.47 s and
about 672 MiB peak RSS. Raw arrays, source snapshots, executable and logs
remain local. Earlier oblique failures are unchanged; no anatomical or clinical
pressure validation is implied.
