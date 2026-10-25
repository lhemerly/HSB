# Live pressure and flow streams

`GET /v1/twins/{id}/stream` upgrades an authenticated owned session to a WebSocket. The transport uses a nominal **60 Hz** timer and emits actual 1D solver samples in bounded packets. Simulation-relative sample time and connection elapsed time are separate fields. It does not manufacture intermediate samples, repeat old samples as new measurements, or claim trained 3D/WSS output.

The interface is additive: REST simulation still returns after a run commits, and `/result` provides the full latest committed trace. A WebSocket can stay connected across multiple runs and interventions. Streaming alone, including ping/pong traffic, does not refresh the idle lease. Establishing an authorized connection does count as activity.

## Authentication and browser clients

Native clients may send the same `Authorization: Bearer …` header as REST. The optional negotiated subprotocol is `hemo.waveforms.v1`. Unauthorized and foreign-session handshakes return 401 and 404 respectively.

The [browser WebSocket constructor](https://developer.mozilla.org/en-US/docs/Web/API/WebSocket/WebSocket) accepts a URL and subprotocols, not custom authorization headers. Browser clients first make an authenticated, empty-body `POST /v1/twins/{id}/stream-ticket`. The response supplies `websocket_path`, `protocols`, `expires_in_seconds`, and `single_use: true`:

```javascript
const response = await fetch(`/v1/twins/${twinId}/stream-ticket`, {
  method: "POST",
  headers: { Authorization: `Bearer ${apiToken}` },
});
if (!response.ok) throw new Error("Stream ticket request failed");
const ticket = await response.json();
const url = new URL(ticket.websocket_path, location.href);
url.protocol = location.protocol === "https:" ? "wss:" : "ws:";
const socket = new WebSocket(url, ticket.protocols);
socket.onmessage = ({ data }) => consumeWaveformEvent(JSON.parse(data));
```

This assumes a same-origin API/UI; deployment-level cross-origin policy and TLS are separate host configuration. The example illustrates the handshake contract, not a shipped browser UI. Native loopback tests exercise the same ticket/subprotocol headers.

A ticket has 244 random bits from two UUIDv4 values; only its digest, owner, target twin and expiration remain in the server cache. It authorizes **one stream handshake for that twin**, cannot authorize another REST operation, and expires after 30 seconds or the configured idle TTL, whichever is shorter. Exact expiration, replay rejection, session binding and bounded ticket capacity are tested. Failed handshake attempts consume an otherwise valid ticket too; obtain a new ticket for a retry. The server selects only the public protocol name in its reply, never the secret ticket. Neither API keys nor tickets are accepted through URL query parameters. Ticket expiry limits the handshake; an established connection follows the session lease.

## Numerical and lifecycle interfaces

```mermaid
flowchart LR
  Worker[1D worker snapshot] -->|borrowed provisional frames| Observer[Runtime-independent observer]
  Observer --> Buffer[Bounded per-session history]
  Commit[Lifecycle commit or failure] --> Buffer
  Lifecycle[Nonblocking session observation] --> Gate[Revision and lease check]
  Buffer --> Gate
  Gate -->|packets on 60 Hz ticks| Socket[Authenticated WebSocket]
```

`SimulationJob::execute_observed` calls a synchronous observer after each completed output interval, including the initial frame. The observer receives an immutable frame, its index, twin/revision IDs, source state generation, run ID and reservation sequence. It runs outside the twin lock and must not block on clients. The original `execute` method remains a no-op-observer wrapper; the numerical solver and lifecycle have no Tokio/WebSocket dependency.

Run reservation sequences increase even for cancelled or failed runs. The transport discards updates from older reservations, so a late cancelled worker cannot replace a newer stream. Successful lifecycle commit explicitly marks the buffered run committed; failure/unwind marks it failed and clears buffered provisional samples. The scientific dataset still projects only the matching completed result from the twin, never the stream's provisional buffer.

`SessionRegistry::observe` uses nonblocking lock attempts, checks owner, revision, generation and exact monotonic expiration, and does not extend TTL or perform publication IO. A busy entry suppresses data until it can be checked. The reaper/explicit close remains responsible for de-identified finalization. Changes after a check can race with an already queued packet; clients must process the subsequent state invalidation. Session closure is not a recall of data already delivered or buffered outside the application.

## Messages

All messages are JSON text. Client text/binary commands are rejected; use authenticated REST mutations. WebSocket control ping/pong/close frames are supported.

| `type` | Meaning |
|---|---|
| `hello` | Protocol, twin ID, solver, nominal cadence, buffer/packet limits and the complete individual-case retention disclosure. |
| `state` | Current revision, state generation, in-flight run ID and latest committed run ID. `discard_provisional` invalidates previously displayed provisional samples after cancellation/reconfiguration/revision changes. |
| `waveforms` | A run-status update and zero or more actual source frames. |
| `heartbeat` | Connection elapsed time and remaining idle lease, emitted roughly once a second when there are no updates. It does not keep the session alive. |
| `session_closed` | Expired, closed or unavailable session. Publication status must be inspected through authenticated REST; this message does not assert that persistence succeeded. |

Each waveform packet has:

- `packet_sequence`, increasing for this connection, and `connection_elapsed_seconds` from a monotonic clock.
- `identity`: `twin_id`, `revision_id`, `source_generation`, `run_id`, `run_sequence`.
- `run_status`: `running`, `committed` or `failed`; `committed_generation` is present only after commit, and `error_code` is a static code on failure.
- `frames`: each entry has `frame_index` and `sample`. A sample contains `time_seconds` and branch records with `branch_id`, `inlet_pressure_pa`, `outlet_pressure_pa`, `inlet_flow_m3_s`, `outlet_flow_m3_s`, `lumen_volume_m3`.
- `skipped_source_frames`: exact gap before this packet's first frame relative to this connection's cursor. Samples produced before subscription can contribute to this count.
- `caught_up`: all currently buffered frames for this run have been delivered. `complete` additionally means the run is committed or failed; **complete alone does not mean success**.

A failed run's earlier provisional values must be discarded. Successful completion must match the run identity and committed generation. Revision changes reset the cursor. A connection made after completion initially receives the latest completed sample, not an unbounded replay; fetch `/result` pages to recover the full trace. The stream does not average, interpolate or silently resample dropped source frames.

A terminal `failed` packet with `error_code: "retention_pending"` can follow a numerical result committed in live state whose checkpoint could not be verified. The packet carries no samples or committed-generation acknowledgment; it does not assert rollback. Inspect authenticated session checkpoint status and fetch `/result` to reconcile that exact run. Checkpoint repair does not replay the simulation. Older failures remain suppressed after a replacement reservation or unrelated state change.

## Bounds and closure

Defaults are 32 simultaneous connections, 128 buffered frames shared by subscribers to each twin, and up to eight frames per packet. The history is removed when the last subscriber leaves; no background stream histories accumulate for unobserved twins. Every subscriber has a cursor rather than a private unbounded queue. Slow readers cause explicit source-frame gaps and do not stall the numerical worker.

The send deadline is two seconds; a socket that cannot finish a write is dropped and its connection permit released. A successful close sends a close frame and drains a bounded peer handshake, avoiding a TCP reset caused by unread ping data. Peer close replies are explicitly flushed. No half-finished timed-out write is reused. Inbound messages/frames are limited to 4096 bytes, outbound JSON to 1 MiB, and incoming control traffic to 64 messages per second. The default ticket cache has 128 slots. All limits are bounded by `StreamOptions` validation.

The timer uses [Tokio's skipped-missed-tick behavior](https://docs.rs/tokio/latest/tokio/time/enum.MissedTickBehavior.html), avoiding catch-up bursts after a delayed sender. This is a nominal transport cadence, not a hard real-time latency or throughput guarantee. Network/framework buffers lie outside the in-process history budget. Deployment connection/TLS limits, pending HTTP upgrade handling and blocking storage behavior still matter to whole-server shutdown latency.

Idle expiry, explicit deletion and server shutdown end active streams. Cancellation ends the affected provisional run but leaves the connection available. An entry that cannot be observed for five seconds closes with 1013; this can occur during an expensive intervention that holds the session lock. Ordinary session/shutdown closure uses 1001, and disallowed client commands/rates use 1008. A transport write failure may end without a close frame. Scientific finalization/retry behavior remains the [lifecycle contract](lifecycle.md).

## Verification

Tests cover exact observer/committed-frame parity, cancellation without commit, ordered reservations, bounded history and gap accounting, owner isolation, session observation without lease extension/storage IO, timer cadence without bursts, real loopback WebSocket sample parity, revision invalidation, expiry/pings, shutdown, browser tickets and real TCP backpressure. The backpressure test reduces local TCP buffers, stops reading during an actual simulation, and verifies that another connection can acquire the released slot while the run still completes.

Build `cargo build --release -p hemo-api --example stream_workflow --locked`, then run `python3 scripts/validate_stream_workflow.py`. The example uses a fixed synthetic tube and actual loopback HTTP/WebSocket clients. It writes complete committed frames and received packets only to a new ignored validation directory. The Python wrapper independently compares every delivered sample to its canonical index, checks exact gaps and the retained scientific case receipt, and records source/binary/artifact hashes and timings. It does not publish to an external service or establish clinical accuracy. [The earlier header-auth run](evidence/stream-workflow-header-auth.json) is preserved as a historical snapshot before browser tickets and the close-handshake fix.

The [streaming-module workflow record](evidence/stream-workflow.json) authenticates with a single-use browser ticket and records 23 packets: 19 provisional and four committed. Every one of the 92 delivered frames matches its canonical sample; the remaining 4909 of 5001 source frames are explicitly accounted for as gaps. Observed server packet intervals were 15.138–17.367 ms, with a 17.100 ms median, in this one loopback run. Closure produced one 874-byte de-identified synthetic case, verified against the public download and receipt, with an empty outbox. These observations establish transport consistency for this fixture, not clinical accuracy or a real-time deadline.

The [check record](evidence/stream-checks.json) pins all source and log hashes: 159 default tests on each of Rust 1.88 and 1.95, Clippy and formatting on both, 45 CPU-only adapter tests on Rust 1.88, and ten repetitions of the expiry/ping/close regression. The [REST regression record](evidence/api-workflow-streaming.json) independently exercises the server binary and verifies policy acknowledgment, unsupported 3D rejection, simulation/revision, exports, idempotent case retention and graceful shutdown.

After introducing typed HTTP responses and the generated contract, the [OpenAPI module stream regression](evidence/stream-workflow-openapi.json) again verified 92 delivered samples and 4909 explicit gaps against the full 5001-frame result, plus retained-case bytes and an empty outbox. Its [check record](evidence/openapi-checks.json) covers the newer source; the streaming-module record above preserves the earlier measured timings.

After the shared-service/MCP integration, the [MCP-era stream regression](evidence/stream-workflow-mcp.json) verifies 88 delivered samples and 4913 explicit gaps against the 5001-frame canonical result, closure and a verified retained case with an empty outbox. The [MCP-era check record](evidence/mcp-checks.json) pins the source and logs. Counts vary with producer/transport scheduling; the invariant is exact delivered-sample parity and complete gap accounting, not a fixed number of packets.

The [checkpoint-era stream regression](evidence/stream-workflow-checkpoints.json) repeats exact frame/gap comparison and verifies final checkpoint/outbox cleanup. The [checkpoint checks](evidence/checkpoint-checks.json) pin its source and command logs. Active checkpoint I/O can hold the session entry lock; observation remains nonblocking and follows the existing busy/timeout behavior. A run can be committed in live state while its checkpoint is pending, so stream commitment alone is not a durable-retention receipt; inspect owned session checkpoint status.
