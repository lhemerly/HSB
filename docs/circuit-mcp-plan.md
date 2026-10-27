# Stateless synthetic circuit comparison over MCP: fixed plan

Expose the existing bounded synthetic comparison as
`compare_synthetic_circuits` on the current trusted-owner MCP connection. The
tool accepts the same version-1 manifest and returns the same normalized
manifest hash, solver version, numerical outcomes, summaries and traces as the
HTTP route inside the standard policy/tool-result envelope. It creates no twin,
case, checkpoint or durable run, and does not publish, deploy, rank candidates
or imply clinical validity. The synthetic label is a caller declaration, not a
consent or de-identification test. No patient data are introduced.

Reuse the HTTP service's fixed run, attempt, graph and trace-scalar limits.
After the generic MCP frame has been parsed, bound the serialized manifest to
the smaller of the service input limit and 1,000,000 bytes, and the serialized
data payload to the smaller of the service export limit and 16 MiB. The stdio
transport separately caps the **entire** JSON-RPC response, including both
structured content and its text duplicate; a lower host response limit can
therefore reject an otherwise valid result. Do not imply that the post-parse
manifest bound prevents the generic transport from buffering its configured
larger frame. Keep existing bounded worker admission and stdio write limits.

Check cancellation before and after execution. The underlying comparison does
not support mid-solve cancellation: cancellation or disconnect can discard the
response while the bounded worker continues and retains its permit until done.
Do not claim immediate preemption. Keep policy headers/envelopes consistent;
the common retention disclosure does not mean this stateless tool creates a
case. Mark the tool read-only and idempotent with respect to application state.
Generate and freeze strict input and output schemas in the tool catalog.

Verify the 200,000-attempt control and 250,000-attempt retry from the saved
synthetic HTTP plan through a real in-process MCP stdio connection. Require the
200,000 nominal baseline to fail with both differences withheld and all nine
250,000 outcomes to pass. Independently compare the complete structured data,
raw traces, manifest hash and numerical summaries with the saved HTTP response,
with the same volume, transfer, pressure and flow tolerances. Check schema
validation, unknown fields, unsupported case type/version, work/input/payload
caps, explicit candidate and numerical failures, cancellation/ping behavior,
bounded response fallback, no sessions/cases and current policy envelope.
Preserve source, exact executable, logs, responses and hashes. Use <=120 s per
benchmark process, <=2 GiB RSS, <=1800 s total and <=1 GiB output. Run focused
MCP and solver/research tests and Clippy on Rust 1.88 and 1.99. This is a local
synthetic replay, not independent physiological validation or a resolution of
the 3D pressure-refinement failure; no upload, publication or remote deployment.
