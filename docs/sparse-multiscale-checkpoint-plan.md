# Compact multiscale checkpoint contract

Add a bounded, versioned, little-endian in-memory checkpoint for a committed
compact 3D/0D/1D state. Preserve exact f32 populations and collision mode,
3D step count, 0D compartment volumes, closed 1D network state and clock, port
bindings, and the original collision-source accounting window. Restoration
requires a caller-supplied committed model template and pressure tolerance.
Bind the checkpoint to the exact compact topology, all pressure-node links and
fractions, solver parameters, circulation model, bindings and 1D layout. A
matching checksum detects accidental corruption; it is not authentication,
anti-rollback, durable storage, de-identification, or publication approval.

Validate lengths before allocation, reject malformed or rehashed invalid
fields, invalid populations or volumes, bad clocks, topology/model mismatch,
pressure mismatch, invalid collision ledger and cancellation without returning
a partial state. Protect staged trials from direct encoding or advancement.
Maintain the exact collision-source ledger over split and resumed transactions;
the caller reapplies any policy limit after restoration. Support all existing
pressure-node modes, including fractional nodes, without reconstructing a mask
from unauthenticated input.

Test both collision modes, exact round trips and split/resume histories,
changed topology/parameters/port bindings, corrupt and rehashed invalid
headers and state, bounds, cancellation, template mismatch and accounting
budget persistence. Compare a new compact aligned synthetic trajectory against
the non-checkpoint continuous run, without claiming unavailable historical
archives or anatomical validation. Run affected tests and strict Clippy on
Rust 1.88 and 1.95, with workspace and format checks. This work does not fix
the failed oblique or Beltrami gates, establish GPU execution, solve anatomical
validation, or change dataset/clinical policy.

Before running the separate-process replay, fix it to the synthetic 8³ aligned
fixture in both collision modes: compare a continuous eight-step final envelope
with a fresh process restoring after three steps and advancing five. Independently
parse lengths, SHA-256, finite positive populations and volumes, clock,
collision ledger and byte identities. Limit each process to 120 s and 2 GiB RSS,
retained output to 256 MiB and free disk headroom to at least 2 GiB. This is a
checkpoint mechanism test, not an independent flow-accuracy benchmark.
