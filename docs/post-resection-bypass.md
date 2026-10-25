# Bypass after resection

Native revisions, REST and MCP now support an explicit bypass in a tagged lumen. Joining two sites in one component adds a loop; joining sites in different components connects those remnants without adding a cycle. Every existing original port and sealed cut remains present. Landing on an external terminal, consuming a cap or producing unresolved geometry fails before commit.

## Module boundary and transaction

`hemo-intervene::lumen_binding` provides a shared graph/cap correspondence interface. It matches each terminal to one boundary patch, each graph component to one closed shell, and graph cycle ranks to shell handle counts. Resection uses the same implementation and retains its combined input/output work accounting. Embedding, containment and physical-wall clearance validation remain separate prerequisites.

The revision engine calls the [tagged geometry primitive](lumen-bypass.md), attaches the sampled graft through interval correspondence, measures final physical-wall radii, and binds the final graph to its caps. It checks that retained terminal addresses still reach the same boundary patches. Material patches, restrictions and historical intervals follow the split branches; the new graft receives the requested effective wall. Artificial closures remain distinct from physical wall, including for subsequent expansion or resection.

Stable terminal identities transfer unchanged. The original extraction request contains old open-loop indices and is not reinterpreted as tagged patch indices. `BypassDiagnostics.tagged` records cap preservation, final terminal bindings, component joining and correspondence work. The legacy open-loop mapping is empty for this path. Ordinary bypass history omits the optional tagged diagnostics.

The existing twin/lifecycle transaction assembles the candidate network and checks the individual-case projection before commit. Success cancels stale work and invalidates prior results and regions. Failure leaves the previous revision, solver state and completed run available. Revision selection restores saved original boundary laws by terminal identity. Joining sealed remnants does not reopen their cut ends or invent a reservoir.

## Transport and retention

The existing `bypass_graft` input is unchanged: two current branch landing sites, two absolute control points in millimetres, lumen radius and effective wall. Read status after success because branch IDs can change. The [OpenAPI](openapi.json) and [MCP catalog](mcp-tools.json) describe loops and component joining. A geometry rejection uses the established error response; the service never retries with a modified user plan.

The retained scientific record still contains individual de-identified cases with rounded branch measurements, relabeled topology, retained intervention intervals and numerical summaries. Exact meshes, control points, cap identities, private terminal UUIDs and revision/session IDs are excluded. Disclosure and acknowledgment remain mandatory. These checks publish only into the local dataset store; external hosting and licensing remain unfinished.

## Validation and limits

The [native workflow](evidence/post-resection-bypass-native-workflow.json) covers a loop after distal resection, joining two sealed remnants, and a loop after removing an earlier graft's middle. Independent arithmetic checks cap vertices/rims and areas, component/cycle counts, host paths, physical-wall radii, terminal laws, annotation ancestry, conservation and retained-value rounding. It also exercises stale-job rejection, revision selection, checkpoints and final local publication.

The [HTTP/MCP workflow](evidence/post-resection-bypass-adapter-workflow.json) uses release hosts and the official MCP SDK. The distal case includes repeated cuts and an explicit cardiac circuit. Both transports must produce identical exported geometry, current branch/terminal status, numerical summaries and scientific cases. Independent checks cover export topology, exact float32 cap/port coordinates, sampled means, invalid-plan rollback, receipts and cleanup. Native tests also cover nonplanar caps, later stenting/resection, work limits, material transfer and failed later actions in a batch.

These are selected synthetic fixtures and reused integration cases, not independent patient or CFD validation. The pinned Boolean backend rejects some otherwise valid input solids when its output has unresolved triangle contacts. Development failures and an explicit rejection regression are retained. No embedding tolerance or Boolean kernel was weakened, and no automatic plan substitution was introduced. General Boolean robustness remains unfinished.

The subsequent [planar recovery module](boolean-recovery.md) recovers ten of eleven preserved contact failures with fixed coordinates and unchanged final validation. It adds separate native and HTTP/MCP workflows for formerly rejected plans. One unresolved native contact remains an explicit failure; the evidence below remains the earlier integration snapshot.

The [check record](evidence/post-resection-bypass-checks.json) pins sources, commands, release artifacts and frozen regressions. The final check record pins **214 source/contract/fixture/script files, 17 successful commands and six release artifacts**. **281 workspace release tests pass on both Rust 1.95.0 default features and Rust 1.88.0 CPU-only**, with Clippy warnings denied on both, formatting, generated-contract equality and **three actual RX 6600 XT GPU regressions**. Prior native anatomy arrays and resection correspondence diagnostics remain exact; source, log, artifact, retained-case and final-executable hashes are verified. Timings in the native workflow include the tagged revision operation and are observations, not a latency guarantee. The accepted approximately 85 ms ordinary standalone bypass baseline remains unchanged.

```sh
cargo build --release -p hemo-lifecycle --example resection_workflow --locked
python3 scripts/validate_resection_revision.py --bypass --output docs/evidence/post-resection-bypass-native-workflow.json
cargo build --release -p hemo-api -p hemo-mcp --bins --examples --locked
data/mcp-validation/venv/bin/python scripts/validate_resection_adapters.py --bypass --output docs/evidence/post-resection-bypass-adapter-workflow.json
```
