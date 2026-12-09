# Version-2 synthetic circuit actions

A version-2 synthetic manifest supports explicitly typed `restrict_connection`, `scale_chamber_elastance`, and `scale_vascular_compliance` candidates. A chamber action supplies an index and separate minimum and maximum multipliers, applied to each scenario's own baseline chamber. Initial volumes, activation timing and other parameters remain unchanged. Invalid candidates are isolated and cannot produce a paired difference. The existing version-1 connection-only manifest and interfaces retain their previous format.

For local reproducible bundles, the existing commands accept either version. The [example manifest](../examples/synthetic-circuit-actions-manifest.json) and [selection](../examples/synthetic-circuit-actions-selection.json) can be used as follows:

```sh
hemo-research run examples/synthetic-circuit-actions-manifest.json BUNDLE_DIR
hemo-research verify BUNDLE_DIR
hemo-research replay BUNDLE_DIR REPLAY_DIR
hemo-research sensitivity BUNDLE_DIR examples/synthetic-circuit-actions-selection.json OUTPUT.json
```

Replay requires the exact same executable hash. Checksums establish integrity, not authenticity. Sensitivity reconstructs pressure-volume work using the candidate's changed chamber law; a failed or rejected run cannot supply the metric. The caller chooses the pressure datum, numerical scenarios and any classification tolerance. These are synthetic model comparisons, not evidence of treatment benefit or clinical validity.

The authenticated HTTP endpoints are `POST /v1/research/circuit-action-comparisons` and `POST /v1/research/circuit-action-sensitivity`; the equivalent MCP tools are `compare_synthetic_circuit_actions` and `analyze_synthetic_circuit_actions`. The sensitivity request wraps `manifest` and `selection`; see the [example request](../examples/synthetic-circuit-actions-sensitivity.json). Both operations use the existing service budgets and input/output limits, validate selections before solving, and create no twin or retained case. Cancellation or disconnect does not preempt an already-running bounded solve. Synthetic is a caller declaration, not a consent or de-identification test; do not submit patient data through these interfaces. The [OpenAPI](openapi.json) and [MCP catalog](mcp-tools.json) include their contracts.

The [fixed validation plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-action-manifest-plan.md) ran one previously observed synthetic scenario for 500 cycles with a connection restriction and a separate 10% LV-elastance increase. Bundle verification and same-executable replay passed. An [independent reconstruction](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-action-manifest-audit.json) computed pressure-volume work directly from saved volumes and the activation formula, matching both candidate results within `1e-10 J`. For the changed chamber, using the incorrect baseline law would have yielded about `1.269 J` instead of `1.396 J`; this difference is a check of model-law propagation, not a clinical conclusion. The run, replay and audit took 31.31 s, with peak child RSS 18,100 KiB.

A [version-1 regression replay](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-action-manifest-v1-regression.json) reproduced the prior net and directional reports exactly with the updated executable. The [raw archive](../data/circuit-actions-manifest.tar.zst) retains the version-2 manifest, bundles, exact executable, logs and selected source snapshots; all 40 files were verified by path, size and SHA-256. The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-action-manifest-checks.json) lists tests, toolchains and source hashes; the snapshots do not cover the entire dependency closure. In-process HTTP and MCP tests cover complete and failed candidates, version/selection errors, authentication, limits and schemas. No service was deployed, and these results do not resolve the separate 3D pressure failure.

The [vascular-compliance action](circuit-vascular-action.md) also carries its candidate-specific pressure law through work analysis.
