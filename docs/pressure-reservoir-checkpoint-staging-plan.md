# Checkpoint staging guard follow-up

The initial checkpoint implementation exposed an edge case: `CoupledTrial`
provides read-only access to a candidate `CoupledState`, and the candidate could
therefore be encoded before the trial was explicitly committed. Preserve the
initial successful replay and the first failed Clippy run. Before further
validation, mark coupled states internally as committed or staged. Newly
constructed and restored states are committed; whole trial candidates are
staged; only `CoupledTrial::commit` promotes its candidate. Direct checkpoint
encoding and new public coupled trials from a staged candidate must fail with an
explicit invalid-input error. A staged state can still be inspected. Rebuilding
an independent state manually from public component values is an explicit
caller action and does not prove provenance or authenticity; checkpoint SHA-256
remains corruption detection only.

Test direct and cloned staged candidates in both collision modes, including
rejected advancement, checkpoint encoding, cancellation, original-state
immutability and successful encoding after commit. Repeat the full checkpoint
corruption/semantic tests, both Rust toolchains, Clippy and default dependency
checks. Repeat the separate-process holdout against the frozen continuous
history and budget; require identical fields, records and source ledger, and
independently audit the envelope. Record all source, binary and resource hashes.
No change to physical acceptance, data governance or clinical scope.
