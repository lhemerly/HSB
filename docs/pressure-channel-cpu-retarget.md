# Reusing the validated CPU channel interior

The CPU pressure-channel coupling now keeps the complete one-step probe and
validates it before advancing the reservoir or circuit, as before. Instead of
repeating streaming and collision from the same committed channel state, it
reconstructs the corrected pressure boundary on the accepted trial's retained
interior. The trial preserves the original and post-collision interior Mach
peak so the corrected boundary receives the same acceptance check. Link
transfers, collision source, interior mass and the conservative work limit are
unchanged. This applies to both the two-reservoir and experimental 3D/0D/1D
CPU paths. At the time of that study, Vulkan still ran two complete GPU trials;
a later [compact Vulkan retarget](pressure-channel-vulkan-retarget.md) changes
that execution path.

The reusable single-step CPU trial supports boundary retargeting with explicit
pressure validation and cancellation. Only single-step CPU trials can use that CPU operation; multi-step and GPU
trials are rejected. Focused tests
cover nonuniform fields, both collision modes, exact comparison with a fresh
full CPU trial, invalid targets, cancellation, rejection, split restart and
rollback. A simulated unacceptable probe is rejected before correction.

The [predeclared paired replay](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-cpu-retarget-plan.md) compared
the archived old executable with the new one on the matched-length, 512-cell
vessel cases. Every run reproduced the archived step records, final vessel
cells and initial/final channel fields. An independent [bit-level audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-cpu-retarget-bit-audit.json)
checked every saved f64 trajectory value, including signed zero, while a
separate [scientific audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-cpu-retarget-audit-v2.json)
reconstructed the mass/source ledgers, pressure laws, ports, final fields and
reference metrics.

| CPU case | Old process wall | New process wall | Samples |
| --- | ---: | ---: | --- |
| 24×24×24 / 492 | 4.86 s | 2.81 s | median of three alternating pairs |
| 47×48×48 / 1968 | 130.21 s | 68.69 s | one old/new pair |

The observed reductions were 42.2% and 47.2%, respectively. The fine result is
one pair, not a timing distribution; these results do not imply a GPU speedup
or a general performance guarantee. The peak RSS across runs was 69,040 KiB.
The [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-cpu-retarget.json) preserves
individual runs, exact executable hashes, timing and reference results.

The first benchmark attempt stopped after one old-executable run because its
Python harness omitted an import; no optimized run was made in that attempt.
The [development record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-cpu-retarget-development.json)
and local partial artifacts preserve that error. The corrected, separately
recorded campaign and both audits passed.

Scoped solver, network and coupling tests, hardware Vulkan regressions and
strict Clippy and formatting passed on Rust 1.88 and 1.99; see the
[build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-cpu-retarget-build.json) and
[Rust 1.88 formatting check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-cpu-retarget-format-188.json).
This optimization does not alter the earlier failed vessel and Beltrami gates
or establish general anatomy, FSI or clinical accuracy. Full old/new
executables, trajectories, fields, logs and source snapshots remain local in
`data/direct-flow-validation/pressure-channel-cpu-retarget-v2`.
