# Directional flow sensitivity on prescribed circuit comparisons

Extend the existing local, bounded scenario-sensitivity analysis with explicit
`forward_connection_flow` and `reverse_connection_flow` metrics. They use the
last-cycle gross directional mean flows in m³/s and original baseline connection
order from a manifest that opted into directional integration. Reverse is a
positive-direction magnitude under the solver's declared conventions, subject to
its accepted numerical tolerance; do not clamp numerical values. A removed
connection has zero gross flows in its candidate summary. Keep net flow as a
separate metric. Never infer either gross flow from net flow.

Require a directional manifest when directional metrics are selected; validate
both directional arrays for each numerically passing baseline and candidate,
including length and finite numbers, and preserve existing numerical status,
missing-result, complete-scenario envelope and output-overwrite behavior. Failed
runs may lack summaries. Preserve default net-only behavior and JSON output for
existing selections. This is local analysis, not a new HTTP/MCP API or clinical
ranking; envelopes cover only specified scenarios.

Verify with unit and actual bundle tests covering a closed connection, mixed
forward/reverse flow, multi-scenario envelopes, incomplete statuses, missing and
malformed directional fields, invalid indices and net-only requests. Analyze the
existing nine-run directional synthetic shunt bundle; independently reconstruct
all 24 candidate/scenario directional pairs for connections 8 and 6 from raw cumulative
forward/reverse transfers over the final cycle, remapping removed connections
according to the manifest, and compare within 1e-12 m³/s. Connection 6 is included after observing nonzero reverse flow in the archived fixture; this is a replay, not a prospective case. Check input and raw
artifact hashes, per-scenario identifiers, envelope endpoints and SI units.
Report any failed check and retain all outcomes; do not alter old evidence.
Run focused tests and strict Clippy on Rust 1.88 and default toolchain, plus
existing sensitivity tests and a workspace check. No patient data, publication,
clinical validation, or change to the failed 3D pressure gates is implied.
