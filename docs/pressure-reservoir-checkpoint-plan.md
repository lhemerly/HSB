# Versioned synthetic coupling checkpoints

Fix this contract before implementation. Add a bounded, versioned binary
checkpoint for the experimental CPU two-reservoir/channel state. It must
round-trip the exact channel configuration and f32 populations, physical step
count, explicit collision mode, both vascular reservoir laws and volumes,
and collision-source ledger together. The source budget limit remains a
caller-supplied trial policy, not a hidden checkpoint default. Decoding must
require a caller-supplied boundary pressure tolerance and revalidate all state,
geometry, material, time, populations, pressure consistency and ledger values.
Do not expose a partial or committable state on failure.

Use a canonical little-endian fixed-format envelope with magic, version,
reserved fields, exact lengths and SHA-256 digest over the full payload.
Bound inputs before allocation by the maximum permitted channel populations;
reject truncation, trailing bytes, unknown version or flags, invalid count,
overflow, corrupt checksum and semantically invalid values even if the sender
recomputes the digest. Digest detects accidental corruption only; it is not an
authentication mechanism. The caller remains responsible for trusted storage,
access control, provenance, atomic persistence and rollback protection. The
library encodes and decodes bytes only and does not write files or publish
patient data. Keep the checksum dependency optional behind the existing
pressure-channel feature so default consumers do not acquire the 3D or
checksum backend.

Test both collision modes, nonzero physical time, unequal compliances and
reference pressures, budget persistence, exact byte stability and populations,
clone isolation, cancellation, bad policy, explicit error classes and bounded
size. Compare continuous and checkpoint-resumed histories, states and source
budgets, including rejection when the retained budget is already exceeded.
Exercise both corruption and rehashed semantic-invalid payloads; prove unknown
versions, flags, lengths and values fail before returning a state. Run affected
tests and strict Clippy on Rust 1.88 and 1.99, verify the default dependency
tree, and perform a separate-process writer/reader replay of the frozen
24³/492 reversed-flow holdout: split at step 246, continue from checkpoint with
the same 1e-8 collision budget, and require exactly identical concatenated step
history, initial/final populations and source ledger to a continuous run.
Compare both against the frozen pre-checkpoint holdout and reference; record
hashes, output sizes, runtime and failures under the existing 120 s/2 GiB per
process, 1800 s/1 GiB campaign limits. The prior failed acceptance results and
CPU-only synthetic scope remain unchanged; no clinical or general 3D claim.
