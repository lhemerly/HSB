# Resection through REST and MCP

Both transports now expose the [native resection revision](resection-revisions.md) through the same strict `hemo_service::inputs::ResectionInput` conversion. The adapters add no clipping, flow or publication implementation of their own. Generated [OpenAPI](openapi.json) and [MCP tool schemas](mcp-tools.json) describe the actual input and response types.

## Input contract

REST uses the existing owned `POST /v1/twins/{id}/intervene` batch:

```json
{
  "interventions": [{
    "kind": "resection",
    "parameters": {
      "planes": [{"point_mm": [0, 0, 25.13], "normal": [0, 0, 1]}]
    }
  }]
}
```

MCP uses the existing `apply_intervention` tool:

```json
{
  "twin_id": "<owned session UUID>",
  "intervention_type": "resection",
  "parameters": {
    "planes": [{"point_mm": [0, 0, 25.13], "normal": [0, 0, 1]}]
  }
}
```

These coordinates are for the synthetic 40 mm tube fixture. `point_mm` contains absolute `[x,y,z]` coordinates in the uploaded mesh frame, always in millimetres regardless of upload units. `normal` is dimensionless and is normalized during conversion. Each plane retains `normal · (position − point) <= 0`; the operation retains the intersection of all supplied halfspaces and every surviving component.

There must be 1–64 planes. Each point component must be finite and within ±1e9 mm. Normal components must be finite and within ±1e6, and their magnitude must exceed 1e-30. Missing fields, unknown fields and vectors with the wrong number/type of components fail strict parsing. Count, normal, coordinate and geometry checks also run in the shared/native implementations. Schema-valid input can still be rejected for ambiguous contact, an empty result, invalid cap/terminal correspondence, numerical resolution or exhausted work limits.

New cut terminals are always sealed. The operation does not add a reservoir or infer reconnection. Repeated resection and occlusion are supported after a cut. [Stent/angioplasty after resection](post-resection-expansion.md) preserves tagged lumen roles; [bypass after resection](post-resection-bypass.md) preserves caps and terminal conditions. A coupled circulation must retain at least one circuit port; an entirely disconnected arterial exchange is rejected before commit.

REST reports malformed input as 400, invalid geometry/model/work limits as 422 and unavailable post-resection operations as 501. MCP reports the corresponding structured tool error, with `isError: true`. The existing policy acknowledgment, ownership, cancellation, atomicity, capacity, checkpoint and uncertain-mutation rules continue to apply. HTTP batches are ordered against their intermediate revisions; a later action failure rolls back the whole candidate batch.

## Terminal status and capabilities

Owned create/status responses now include `terminals`:

```json
{
  "branch_id": 1,
  "at_end": true,
  "sealed_by_resection": true,
  "condition": "closed"
}
```

`at_end: false` addresses the branch start. Conditions are `flow`, `pressure`, `transmissive`, `closed`, `rcr` or `circuit`. They describe the configured terminal law; branch resistance/closure restrictions are applied separately. Private terminal ancestry UUIDs are not exposed. Read REST twin status or `hemo://twins/{id}/status` after each operation to discover current branch addresses, endpoints and conditions. Every retained branch remains present, including disconnected components.

When cut terminals exist, `model.outlets` is `sealed_cuts_and_retained_original_conditions`. Existing uncut models retain their previous outlet descriptions. The two capability surfaces now share solver/intervention lists in `hemo-service`; both advertise `wave1d`, `coupled0d1d`, stent, angioplasty, occlusion, bypass and resection. This also corrects stale lists that omitted previously implemented bypass and REST cardiac coupling. Listed actions remain subject to geometry-dependent combination limits.

The existing individual-case disclosure and acknowledgment remain unchanged. Final local publication contains the approved rounded anatomy, current intervention intervals and sampled hemodynamic summaries. Plane points/normals, meshes, raw session/revision identities and terminal ancestry do not enter the retained record. Retention-limit preflight still precedes a live revision commit.

## Evidence

```sh
cargo test --release -p hemo-service --test resection --locked
cargo test --release -p hemo-api --test http --test openapi -p hemo-mcp --test mcp --locked
cargo build --release -p hemo-api -p hemo-mcp --bins --examples --locked
data/mcp-validation/venv/bin/python scripts/validate_resection_adapters.py
```

The [release workflow](evidence/resection-adapter-workflow.json) runs three synthetic bypass cases through actual HTTP and the official MCP SDK:

| Case | Model | Retained branches/components | Sealed cut ends / surviving original ports |
|---|---|---|---|
| Distal truncation followed by a second cut | Explicit cardiac 0D/1D circuit | 3 / 1 | 2 / 1 |
| Retained middle vessels | Prescribed 1D model | 2 / 2 | 4 / 0 |
| Graft-middle removal | Prescribed 1D/RCR model | 5 / 1 | 2 / 2 |

Both transports produce identical mesh arrays, branch/terminal status, numerical run summaries and scientific cases after excluding their independent case IDs. Independent arithmetic checks float32 GLB topology, orientation, components, halfspaces and connected cut caps, plus rounded trapezoidal pressure/flow means. Export halfspace checks allow 20 nm for float32 conversion. The disconnected vessels have zero external exchange and conserve storage; the distal case conserves combined cardiac/arterial volume. The cases preserve the prior synthetic model inputs: the distal case explicitly uses the cardiac circuit, while the middle/graft cases use the existing prescribed-flow fixture.

The workflow also checks served schema snapshots, field/count validation, failed-plan/batch rollback, repeated cuts, preservation of a committed run after an unsupported action, policy disclosure, final publication receipts, public download bytes and checkpoint/outbox cleanup. Real-clock status comparisons exclude only the changing lease countdown. The record includes source/binary hashes, GLB/case hashes and process wall/CPU/RSS observations.

The [final check record](evidence/resection-adapter-checks.json) pins 203 source/contract/fixture/script files, 12 successful commands and two release artifacts, including the [existing post-bypass regression](evidence/bypass-adapters-resection-api.json). **265 full-workspace release tests pass on Rust 1.95.0 with default features and 265 on Rust 1.88.0 CPU-only**, with full-workspace Clippy warnings denied on both and formatting checked. Both release-generated contracts match their snapshots. Source/log/artifact/current-executable, GLB and retained-case hashes were verified. Native geometry, interventions, solvers, twin state, retention and IO sources are unchanged from the preceding revision snapshot. Its hardware evidence remains historical; this adapter change claims no new GPU run.

These are local synthetic integration and arithmetic checks. Agreement between adapters shares the same native engine and does not establish independent physical or patient accuracy. External dataset hosting/licensing and trained 3D fields remain unfinished; [bypass after resection](post-resection-bypass.md) is now implemented. The accepted approximately 85 ms standalone bypass observation is unchanged.
