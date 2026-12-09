# Scenario sensitivity for synthetic circuit comparisons

The local `hemo-research sensitivity` command summarizes paired candidate
differences across the scenarios in an existing comparison bundle. It accepts
an explicit list of metrics and reports each scenario's baseline value,
candidate value, difference and numerical statuses. A minimum-to-maximum
difference envelope is present only when every baseline and candidate run for
that metric passed numerical checks. If a run failed or was rejected, its
status remains visible and the envelope is absent. There is no candidate
ranking or benefit judgment.

For an existing verified synthetic bundle and a fresh output file:

```sh
target/release/hemo-research sensitivity /path/to/bundle \
  examples/synthetic-circuit-sensitivity.json /path/to/sensitivity.json
```

The [example selection](../examples/synthetic-circuit-sensitivity.json) asks for
the last-cycle mean signed flow on connection 8, sampled peak pressures in
compartments 0 and 4, and final compartment 0 volume. Other selections can use
`mean_connection_flow`, `sampled_pressure_minimum`,
`sampled_pressure_maximum`, or `final_volume` with an index from the original
baseline graph. The result records SI units, scenario and candidate identities,
and hashes for the exact manifest, comparison report, selection and executable.
Pressure extrema are over recorded samples, not continuous-time extrema.
The paired values are reconstructed from the two run summaries rather than
the report's stored differences.

An optional [directional sensitivity extension](circuit-directional-sensitivity.md) reports separately integrated forward and reverse flow when the source manifest enabled it.

A [guarded net-flow ratio](circuit-flow-ratio-sensitivity.md) can also compare explicitly selected connections while preserving undefined ratios and incomplete scenario coverage.

The command checks bundle integrity, report identity and shape, numerical
statuses, cycle times and metric indices before writing. It refuses to overwrite
the destination or create it inside the source bundle. A successful command can
still contain incomplete comparisons; inspect `complete` and the run statuses.
Bundle checksums are not signatures and do not prove provenance or that an
untrusted report's scientific claims are true. The result itself is not a
signed or crash-recoverable bundle.

The [fixed verification plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-sensitivity-plan.md) reused the three
synthetic shunt scenarios and two restrictions. An independent calculation
from the saved volumes, integrated transfers and pressure laws reproduced all
24 paired differences and their scenario envelope endpoints. For illustration,
the partial restriction changed the signed shunt flow by **−36.02 to −29.17
mL/s** across these three chosen scenarios. This is an observation about the
toy circuit, not a prediction of benefit or safety. The envelopes cover only
the specified scenarios; they are not probability intervals or bounds for
other physiological conditions.

Rejection tests cover incomplete comparisons, invalid metrics, malformed
summaries, missing identities, corrupted bundles and overwrite attempts. The
[numerical evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-sensitivity.json) and
[build evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-sensitivity-build.json) record the run,
source and executable hashes and passing Rust 1.88 and 1.99 tests and strict
Clippy. The comparison process took 2.90 s and the analysis 0.031 s on the
recorded local machine. Raw artifacts are in `data/circuit-sensitivity-v2`.
This work is local after the private checkpoint. It does not establish patient
validity, anatomical repair, coupled 3D flow, or resolution of the existing 3D
pressure-refinement failure.
