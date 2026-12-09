# Stateless synthetic circuit comparison over MCP

The `compare_synthetic_circuits` tool accepts the complete version-1 synthetic
manifest as its `arguments`; the [example manifest](../examples/synthetic-circuit-http-manifest.json)
uses the verified 250,000-attempt setting. The existing local MCP host supplies
the trusted owner and handles initialization and newline-delimited JSON-RPC.
This work did not deploy a network service.

The optional `include_directional_transfers` manifest field enables the same
[directional comparison](circuit-directional-comparison.md) as HTTP, subject
to the increased trace accounting and the whole-response limit.

The tool uses the same comparison engine, numerical work limits and response
data as the [HTTP route](circuit-http.md). `structuredContent.data` contains
the normalized manifest and its typed-serialization SHA-256, solver version,
per-run outcomes, summaries and trajectories. As with the other MCP tools, the
policy and data also appear as serialized text. `isError: false` means the tool
request completed; individual numerical failures can still appear in the
report. Differences are absent when either run fails its numerical checks.

This is a stateless research calculation: it creates no twin, checkpoint or
retained scientific case. The common policy envelope remains present but does
not imply that this tool retained a case. The synthetic classification is a
caller declaration, not a de-identification or consent check; do not submit
patient data. Numerical checks do not establish a safe or beneficial repair,
physiological validity, 3D flow or clinical accuracy.

After the generic MCP frame is parsed, the serialized manifest is limited to
the smaller of the service input limit and 1,000,000 bytes. The serialized
data payload is limited to the smaller of the service export limit and 16 MiB
(the default export limit is 16,000,000 bytes). The stdio transport separately
limits the **whole** JSON-RPC response, including both structured and text
copies; a lower host response limit can reject an otherwise valid result. The
post-parse manifest bound does not prevent the generic transport from buffering
its configured larger input frame.

Cancellation is checked before and after the calculation. An already running
solver does not support mid-solve preemption: cancellation or disconnect can
discard its response while the bounded worker continues and holds its permit.
The stdio host drains admitted workers on shutdown. The focused tests verify a
cancellation notification suppresses the response and ping remains responsive;
they do not prove an already running solve stops immediately.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-mcp-plan.md) exercised both saved synthetic budgets
through an in-process MCP stdio connection. At 200,000 attempts the nominal
baseline failed its work limit and both candidate differences were withheld.
At 250,000 attempts all nine runs passed the numerical gates. For both budgets
the complete MCP data matched the saved HTTP response, and the text copy
matched structured content. The independent [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-mcp-audit.json)
reconstructed the saved volume, periodicity, transfer-balance, flow and sampled
pressure checks. The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-mcp.json) preserve both
responses, source hashes, executable identity and resource measurements.

The stdio replay process took 5.97 s and peaked at 36,380 KiB RSS on this
machine. The complete validation, including the release build, took 54.56 s.
[Focused build checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-mcp-build-checks.json) passed on Rust
1.88 and 1.99, including tool and protocol schemas, cancellation, limits,
solver tests, Clippy and a workspace check. This is a replay of previously
observed synthetic cases, not independent physiological validation. The
separate 3D pressure-refinement failure remains unresolved.
