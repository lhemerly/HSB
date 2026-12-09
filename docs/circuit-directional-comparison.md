# Directional transfer comparisons

Synthetic comparison manifests can opt in to gross flow information by adding
`"include_directional_transfers": true` at the top level. Omission or `false`
keeps the existing net-only computation and output; `false` is omitted from the
normalized manifest serialization. The option is available through local replay,
the existing authenticated HTTP route, and the MCP comparison tool. It creates
no retained case or twin. The Rust interface is
`comparison::compare_with_directional_transfers`.

Each run retains cumulative forward and reverse transfers in m³ under
`trajectory.directional`. These raw arrays use the run's connection order, so
a closed candidate has one fewer entry. `summary.directional` contains the
last-cycle forward and reverse mean flows in m³/s in the original baseline
connection order; a closed connection has zero for both directions. A
candidate's directional difference is candidate minus baseline and is present
only when both runs pass. Net flow remains forward minus reverse. The reported
values retain numerical roundoff and are not evidence of valve mechanics,
anatomical correctness, or clinical benefit.

The mode retains the usual volume, periodicity and node-balance checks and
adds a check for negative directional interval transfers beyond the existing
interval balance tolerance. Rejected runs retain their traces and do not
produce differences. Integration and trace budgets account for the extra
states and arrays. The service retains its 12-run, work and 100,000-scalar
trace caps. In particular, the full nine-run example with 200 samples per
cycle exceeds the directional trace cap; submit its scenarios separately to
HTTP or MCP. Response-size and transport limits still apply.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-directional-comparison-plan.md) replayed all nine
archived synthetic shunt cases locally at the original 250,000-attempt budget.
All passed. Across all sampled points, the largest volume difference from the
archived net-only runs was 1.17e-11 m³, and the largest cycle-mean net-flow
difference was 3.85e-12 m³/s. The extra integrated states can alter adaptive
steps, so exact equality is not expected. The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-directional-comparison.json)
and [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-directional-comparison-audit.json)
retain the outcomes, hashes and reconstructed means, candidate differences,
node balances and directional checks. This is a replay of observed synthetic
cases, not independent physiological validation.

The [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-directional-comparison-build.json) covers
solver and replay tests, authenticated HTTP, MCP tool and stdio parity,
response limits, schemas, Clippy, formatting and workspace checks. Focused
tests passed on Rust 1.88 and 1.99. The local release comparison took 3.32 s
and peaked at 26,472 KiB RSS. No network deployment, patient data or clinical
validation is claimed. The separate 3D pressure-refinement failure remains
unresolved.
