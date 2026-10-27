# Stateless synthetic circuit comparison over HTTP: fixed plan

Add one authenticated `POST /v1/research/circuit-comparisons` endpoint for the
existing version-1 synthetic manifest. It is stateless: it neither creates a
twin nor writes a scientific case, uploads files, publishes data or performs a
clinical assessment. The synthetic classification is a caller declaration, not
a de-identification or consent check. The original manifest and results remain
in the response; the local bundle tool remains the separate durable/replay path.

Authenticate before polling the body, require JSON with the existing configured
JSON byte limit and deadline, reject unknown fields and unsupported versions,
and reserve the existing work permit before reading. Keep the permit inside the
blocking worker if the client disconnects. This solver has no cooperative
mid-run cancellation: a disconnected request can continue until its bounded
work finishes. Do not claim a compute wall-clock timeout.

In addition to the local comparison limits, reject requests exceeding 12 total
runs, 2.4 million worst-case aggregate attempts, 60 million aggregate
attempt-times-graph-size, 100,000 retained trace scalars, 32 compartments or
64 connections per scenario. Bound the serialized response to the smaller of
the configured export limit and 16 MiB, returning an explicit error if exceeded.
Return the normalized manifest and its SHA-256, the solver package version,
and the existing full comparison report with per-run numerical-pass,
numerical-rejection and failure states. A completed HTTP response does not mean
all candidates passed. Do not expose patient data or silently turn failed
candidate comparisons into rankings. Follow the existing no-store, admission
and policy headers. Describe the request, response, limitations and errors in
the generated OpenAPI contract and update the frozen contract.

Before enabling the route, verify authentication precedes body polling, exact
JSON and unknown-field enforcement, input and response byte limits, all added
work caps, shutdown/capacity behavior, candidate failure/rejection isolation,
and no dataset or session creation. Exercise the previously archived
nine-case synthetic manifest with per-run attempts set to 200,000; independently
compare every trace and result to the local manifest bundle within the fixed
comparison tolerances and check normalized-manifest hash. Test schema validation
against the generated contract, with Rust 1.88 and 1.99 tests and Clippy, and
record source/output hashes, resources and errors. Use <=120 s per process,
<=2 GiB RSS, <=1800 s total, <=1 GiB output. No patient data, publication or
remote deployment; this remains an unvalidated 0D research interface. MCP
exposure, a persistent service-side run manifest, clinical validation and the
unresolved 3D pressure-refinement failure are separate work.
