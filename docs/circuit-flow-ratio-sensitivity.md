# Guarded flow-ratio sensitivity

The local `hemo-research sensitivity` command now supports a dimensionless
`mean_connection_flow_ratio`. The selection specifies the numerator connection
as `index`, a `denominator_index`, and a positive finite
`minimum_denominator_flow_m3_s`. Indices refer to the original baseline graph,
and each flow is signed in its declared connection direction. The ratio uses
last-cycle integrated **net** mean flows; it is not an instantaneous ratio or a
ratio of gross forward flows.

The caller must identify suitable connections and orientations. For example,
the [synthetic selection](../examples/synthetic-circuit-flow-ratio-sensitivity.json)
chooses pulmonary connection 5 over systemic connection 1 with a denominator
floor of `1e-8 m³/s`. The software does not infer pulmonary or systemic anatomy,
choose a floor, or validate its physiological appropriateness.

```sh
target/release/hemo-research sensitivity /path/to/bundle \
  examples/synthetic-circuit-flow-ratio-sensitivity.json /path/to/sensitivity.json
```

A run can pass its numerical checks while its ratio is undefined. The output
then has a null ratio and an explicit metric status: denominator at or below the
floor, negative numerator, nonfinite or underflowing division, or a run that did
not pass. A zero numerator is valid with a sufficient positive denominator. A
candidate-minus-baseline ratio difference is computed only when both ratios are
available. An envelope is emitted only when every specified scenario has a
valid pair. Existing metric outputs retain their prior structure.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-flow-ratio-sensitivity-plan.md) reuses the previously
observed three-scenario, eight-compartment toy shunt bundle. Independently
reconstructing the cycle-mean flows from saved cumulative net transfers gave:

| Scenario | Baseline ratio | Fourfold resistance | Closed shunt |
| --- | ---: | ---: | ---: |
| Low systemic resistance | 1.39994 | 1.10997 | 1.00000 |
| Nominal | 1.48427 | 1.13325 | 1.00000 |
| High systemic resistance | 1.56798 | 1.15632 | 1.00000 |

Across these scenarios, candidate-minus-baseline ratio differences ranged from
−0.41165 to −0.28998 for fourfold resistance and −0.56798 to −0.39994 for
closure. These are toy-model outputs, not a ranking or a treatment conclusion;
the ranges are not probability intervals or bounds beyond the chosen scenarios.

The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-flow-ratio-sensitivity.json) checks all six pairs
and their envelope endpoints within `1e-10`, verifies source and input hashes,
and replays the previous net-only and directional-only analyses with identical
results except for the executable hash. The source bundle is reused; the circuit
solver was not rerun. The analysis, replays and audit took 0.18 s locally, with
27.4 MiB peak child RSS. Raw outputs, selected source snapshots and the exact
executable are retained in `data/circuit-flow-ratio-sensitivity-v1`; hashes do
not cover the full dependency closure.

Focused tests cover invalid indices and floors, zero and reversed denominators,
negative numerator, division overflow and underflow, failed runs and a real
closed-edge bundle. Rust 1.88 and 1.95 tests and strict Clippy passed, along with
a workspace check. This is a local research analysis, not a new HTTP/MCP API,
clinical validation, or resolution of the existing 3D pressure failures.
