# Generated HTTP contract

`GET /v1/openapi.json` serves an OpenAPI **3.1.1** document without authentication, on the same origin as the API. The document is generated once at host construction with the actual `ApiOptions`, serialized once, and served from a shared immutable byte buffer. It contains no session data, uploaded values, credentials or deployment-specific addresses. The [checked-in JSON](openapi.json) describes the default options.

The route inventory in `hemo-api/src/routes.rs` drives both Axum registration and contract generation. Request schemas derive from the strict Serde DTOs in `hemo-service::inputs` (re-exported by the API). Response schemas derive in serialization mode from the records that actually produce HTTP JSON, including required nullable fields. The dataset module supplies its own public case, receipt and policy types. IO enum schemas serialize the real IO variants; the clinical JSON profile is declared in the adapter and checked against the independent IO parser. Numerical and geometry modules acquire no HTTP/OpenAPI dependencies.

To regenerate the default contract:

```sh
cargo run -p hemo-api --example export_openapi --locked > docs/openapi.json
cargo test -p hemo-api --test openapi --test http --locked
```

The snapshot test detects a stale checked-in contract. Do not edit the generated JSON directly. The source uses JSON Schema 2020-12, including nullable type unions, `const`, strict tagged unions and local component references. No network reference resolution is needed to use the document.

## Disclosed behavior

All 77 explicit operations are described, including reconstruction prediction, immutable corrections, anatomy selection and artifact retrieval, alongside: creation, status, close, intervention, simulation, cancellation, result pages, geometry export, streaming upgrade, browser tickets, retention policy, dataset schema/listing/download, capabilities and the contract itself. Axum also provides HEAD for ordinary GET resources; it sends no response body. The WebSocket route requires an upgrade.

The full individual-case retention disclosure appears in `info.description`, `x-hemo-data-policy`, the creation acknowledgment header and the policy response. The policy schema pins the actual current disclosure. Close describes verified publication versus pending finalization and makes clear that ending a session does not erase a retained scientific case. The software license is not asserted as the dataset license.

Security requirements distinguish public scientific resources, owner-authenticated operations and the stream-only ticket alternative. The browser ticket is represented as the `Sec-WebSocket-Protocol` header credential and explicitly requires both the public protocol and the scoped secret protocol. It cannot authorize REST mutations. POST mutations do not offer idempotency keys; after a lost response clients must reconcile observable state before retrying.

The contract documents multipart field encoding, limits and deadline, units, explicit cardiac-output provenance, unsupported 3D simulation requests, result continuation rules, binary export media types, optional gzip, policy/revision headers and adapter errors. `x-hemo-limits` reflects the running host. Schema validation is an input-shape check: relational conditions such as systolic > diastolic, topology, wall/material consistency, input-size limits and numerical work budgets remain runtime checks. A schema-valid `neural3d` or non-null LVEF request remains explicitly unavailable. Bypass and resection are implemented subject to their geometry and ordered-action constraints. The [resection adapter contract](resection-adapters.md) describes plane units/limits, sealed-terminal status and current post-resection exclusions.

OpenAPI describes the HTTP WebSocket handshake. The `x-hemo-websocket` extension lists the separate protocol's message kinds and references its pressure/flow sample schema; [streaming.md](streaming.md) defines packet identities, provisional/committed semantics, gaps and closure. OpenAPI is not presented as a complete WebSocket protocol schema or a hard real-time guarantee.

## Verification boundary

The tests validate the document against the pinned [OpenAPI 3.1 structural schema](https://spec.openapis.org/oas/3.1/schema/2025-09-15), then independently validate every component as JSON Schema 2020-12, resolve all local references, check unique operation IDs and verify authentication/disclosure requirements. The structural schema intentionally does not validate Schema Objects; the separate component validation covers that boundary. Its exact downloaded bytes and license are retained in the test fixtures.

Existing HTTP scenario tests validate their JSON successes and errors against the contract, including creation, real 1D simulation, result pages, intervention, cancellation, expiry, closing/published states, exact retained cases and capacity failures. Headers are checked where present. Tests also cover all request union variants, unknown-field rejection, forbidden clinical metadata, configured limits and the actual public contract route. Deliberate malformed response examples demonstrate that required fields and field types are enforced. The existing binary export and real TCP WebSocket tests remain separate checks of those representations.

`python3 scripts/validate_api_workflow.py` fetches the release server's contract over loopback HTTP, checks equality with the exported default contract, verifies the full policy, and records the served bytes' hash alongside the synthetic retained-case workflow. This verifies local contract/implementation agreement. It does not establish interoperability with every code generator, external deployment, clinical accuracy, complete memory erasure or trained 3D inference.

The original [frozen check record](evidence/openapi-checks.json) records 163 default tests, Clippy and formatting on each of Rust 1.88 and 1.95, plus 49 CPU adapter tests and the production dependency check. The [release HTTP record](evidence/api-workflow-openapi.json) records 15 calls, an exact match for the 107,775-byte served contract, a verified immutable scientific case and graceful shutdown. The [release stream record](evidence/stream-workflow-openapi.json) verifies all 92 delivered frames and 4909 explicit gaps against the 5001-frame canonical run after the response-DTO change. These are synthetic local checks; the earlier REST and streaming records remain historical snapshots.

The [MCP integration pass](evidence/mcp-checks.json) subsequently moved common scientific inputs, IO enum schemas and serialized records into `hemo-service`, leaving the generated OpenAPI bytes unchanged. Its [HTTP regression](evidence/api-workflow-mcp.json), [stream regression](evidence/stream-workflow-mcp.json) and both-toolchain snapshot/standards tests cover that historical source snapshot. MCP uses its own [generated JSON-schema catalog](mcp-tools.json) over the same shared model types.

The active-checkpoint implementation adds required nullable checkpoint status and its sequence/case receipt to `SessionInfo`, and discloses recovery of the last saved snapshot in the policy. The [checkpoint check record](evidence/checkpoint-checks.json) pins the updated generated contract and actual response validation, including HTTP 503 `retention_pending` followed by inspection and repair. The [updated release HTTP workflow](evidence/api-workflow-checkpoints.json) verifies equality with the current exported contract; the older byte counts above apply only to their frozen artifacts.

The host contract advertises CT, short-axis cine MR and 3D whole-heart MR reconstruction separately, with an explicit available-profile catalog.
The [reconstruction API](exam-reconstruction-api.md) documents model coverage,
MRI acquisition attestation, profile-dependent class-44 meaning, corrections and
pending-review semantics. The default checked-in contract has both external
model runtimes disabled; an installed host reports its actual configuration.
