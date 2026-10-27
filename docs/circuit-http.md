# Stateless synthetic circuit comparison over HTTP

The authenticated `POST /v1/research/circuit-comparisons` route runs the
version-1 synthetic 0D manifest through the existing comparison API. The
[service-compatible example](../examples/synthetic-circuit-http-manifest.json)
uses a 250,000-attempt per-run budget for the nine-case toy shunt comparison.
The route creates no twin, retained scientific case or local replay bundle.
It has not been deployed by this work.

Set the optional `include_directional_transfers` manifest field to `true` to
retain separate forward and reverse transfers; see the [directional comparison](circuit-directional-comparison.md)
for output ordering and the additional trace-budget implications.

Send the manifest as `application/json` with the server's provisioned Bearer
credential. The response contains the normalized manifest, its SHA-256 over
the compact typed serialization, the solver package version and the full
comparison report. That hash is not the hash of the incoming JSON bytes. Each
baseline and candidate has an explicit numerical-pass, numerical-rejection or
failure status; differences are absent unless both compared runs pass. A
successful HTTP status means the comparison request completed, not that every
run passed or that any candidate is clinically valid. The response is
`Cache-Control: no-store`.

In addition to the host's configured JSON input and export limits, admission
caps a request at 12 runs, 2.4 million aggregate worst-case attempts, 60 million
attempt-times-graph-size, 100,000 retained trace scalars, and 32 compartments
and 64 connections per scenario. The response is capped at the smaller of the
configured export limit and 16 MiB. Authentication occurs before the body is
polled, and the worker permit is reserved before reading. A disconnected
client does not interrupt an already running solver; the worker keeps its
permit until completion. There is no compute wall-clock timeout or durable
server-side run record. For local checksum and replay bundles, use the separate
[manifest tool](circuit-manifest.md).

The [original test plan](circuit-http-plan.md) used 200,000 attempts per run.
The nominal baseline exceeded that budget and the endpoint returned its
explicit failure while withholding both candidate differences. A separate
[predeclared retry](circuit-http-budget-replay-plan.md) used 250,000 attempts
without changing numerical tolerances or other case inputs. All nine runs
passed their numerical gates and matched the previously archived local bundle.
The [saved results](evidence/circuit-http.json) preserve both responses; an
independent [audit](evidence/circuit-http-audit.json) reconstructs the volume,
periodicity, transfer-balance, flow and sampled-pressure checks. Both tests
used the actual authenticated in-process router, not a deployed server.

The final focused [two-toolchain checks](evidence/circuit-http-build-checks.json)
cover the endpoint's authentication, JSON contract, timeout, work and response
limits, rejection/failure isolation, no retained records, formatting and Clippy,
as well as a workspace check. Earlier full API/research/solver suites also
passed on Rust 1.88 and 1.99 before the final error-description and additional
test changes; the 1.88 test process took 123.19 s, exceeding the planned
120-second per-process limit. Its [record](evidence/circuit-http-full-build-v1.json)
is retained. The final release replay took 5.95 s and 36,132 KiB peak RSS for
the process on this machine.

The synthetic classification is a caller declaration, not a de-identification
or consent check. Do not submit patient data under this research interface.
The [MCP tool](circuit-mcp.md) exposes the same stateless synthetic comparison
through the local stdio adapter. Independent physiological validation, clinical
applicability, 3D interface coupling and the separate 3D pressure-refinement
failure remain open.
