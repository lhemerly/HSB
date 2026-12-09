# Directional sensitivity for circuit comparisons

The local `hemo-research sensitivity` command can now compare last-cycle gross
forward and reverse connection flows across the same explicit scenarios used
for baseline and candidate runs. Select `forward_connection_flow` or
`reverse_connection_flow` with the connection index in the original baseline
graph. The quantities are separate m³/s values; net flow remains a separate
metric. A closed connection has zero gross flows in the candidate summary.
Numerical values are not clamped, and a reverse value follows the solver's
direction convention and numerical tolerance.

The input manifest must enable `include_directional_transfers`. Passing runs
must have finite, correctly sized forward and reverse summaries; failed runs
remain visible without a fabricated value. As with existing metrics, the
paired-difference envelope appears only when every requested scenario has a
passing baseline and candidate. It is a range over those scenarios, not a
probability interval, ranking, or prediction of clinical benefit. The command
still verifies the input bundle, writes a new separate output, and leaves the
source unchanged. Net-only selections keep their existing behavior.

For example, with a previously created directional bundle:

```sh
target/release/hemo-research sensitivity /path/to/bundle \
  examples/synthetic-circuit-directional-sensitivity.json /path/to/sensitivity.json
```

The [example selection](../examples/synthetic-circuit-directional-sensitivity.json)
includes shunt forward, reverse and net flow, plus both directions on connection
6, where this particular synthetic fixture exhibits reversal. The
[predeclared plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-directional-sensitivity-plan.md) was extended after
inspecting that already-observed connection; this is a replay, not a new holdout.

Across the three existing scenarios, the fourfold-resistance candidate's
shunt-forward difference was −36.024 to −29.171 mL/s, while shunt reverse flow
was zero in these simulations. For connection 6, the same candidate changed
gross forward flow by −25.852 to −20.255 mL/s and gross reverse flow by
+0.332 to +0.764 mL/s. Those directions would be obscured by a net-only summary.
The values describe the toy circuit and the selected scenarios only.

The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-directional-sensitivity-v2.json) independently
reconstructed all 24 candidate/scenario/direction comparisons from the raw
cumulative transfer arrays, including closure remapping, and checked scenario
identities and envelope endpoints to `1e-12 m³/s`. The saved bundle was reused;
its numerical solver was not rerun. The local analysis and audit took 0.12 s
and the analysis child peaked at about 27.3 MiB RSS. The first audit attempt
stopped before analysis because `/usr/bin/time` was unavailable; it is retained
in `data/circuit-directional-sensitivity-v1`, followed by Python resource
measurement in the next attempts. Source snapshots, old results, executable,
raw output and logs remain under `data/circuit-directional-sensitivity-v3`.

Rust 1.88 and 1.95 tests and strict Clippy passed, including an actual directional
bundle with a closed connection and failed candidate. A workspace check also
passed. This adds no HTTP/MCP endpoint and does not validate anatomy, patient
physiology, repair durability or the separate 3D solver pressure gates.
