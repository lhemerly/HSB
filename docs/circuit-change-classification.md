# Caller-defined classification of paired changes

The local `hemo-research sensitivity` command can optionally classify each candidate-minus-baseline difference using a caller-specified `change_tolerance` in that metric's output unit. Differences strictly greater than the tolerance are `above_tolerance`; differences strictly less than its negative are `below_tolerance`; the inclusive interval between them is `within_tolerance`. The tolerance must be finite and nonnegative; zero is allowed. It is a user-selected comparison threshold, not a clinical significance threshold or an uncertainty estimate.

For each selected metric, the optional output includes scenario-level `change_class`, counts and a `change_summary`. A uniform class or `mixed` is reported only when every requested scenario has a valid pair. When a run fails or a metric such as a flow ratio is undefined, that pair's class is null, the unavailable count increases, and the overall classification is null. Existing paired envelopes remain subject to their original completeness rule. Selections without `change_tolerance` retain their earlier output structure. Units, connection orientation, model assumptions and choice of scenarios remain the caller's responsibility. No classification infers benefit or ranks interventions.

For example, after building `hemo-research`, the [illustrative selection](../examples/synthetic-circuit-change-classification.json) uses a dimensionless pulmonary-to-systemic flow-ratio tolerance of 0.01:

```sh
hemo-research sensitivity BUNDLE_DIR examples/synthetic-circuit-change-classification.json OUTPUT.json
```

In the previously audited nine-scenario synthetic pulmonary/RV bundle, all nine paired partial-restriction differences and all nine closure differences were below that illustrative tolerance band. This is a mathematical description of these specified numerical cases, not evidence that either intervention is beneficial, safe or applicable to a patient. No new solver simulation was performed.

The [predeclared check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-change-classification-plan.md) and [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-change-classification-audit.json) recomputed all 18 ratios, differences and classifications from the archived report and found zero discrepancy. The prior and new executables produced identical output for the original selection except for their executable hashes. The audit took 3.85 s with peak child RSS 31,620 KiB. The [raw archive](../data/circuit-change-classification.tar.zst) retains the exact new executable, outputs and selected source snapshots; all 21 archived files were verified by path, size and SHA-256. Its source snapshots do not cover the complete dependency closure.

Focused `hemo-research` sensitivity tests pass on Rust 1.88 and 1.95, including equality at both tolerance boundaries, zero tolerance, invalid tolerances, mixed and uniform classes, unavailable runs and undefined ratios. Rust 1.88 strict Clippy and workspace formatting checks passed. This adds a local analysis option; it is not a new API endpoint, patient validation or a resolution of the failed 3D pressure benchmarks.
