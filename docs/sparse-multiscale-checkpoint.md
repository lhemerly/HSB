# Compact multiscale checkpoint and restart

The experimental compact CPU 3D/0D/1D circulation state supports an in-memory,
versioned checkpoint. `MultiscaleState::to_checkpoint_bytes` encodes a committed
state; `MultiscaleState::from_checkpoint_bytes` restores it against a committed
model template and a caller-provided pressure tolerance. Neither operation
persists data. The caller is responsible for safe storage and applying its
chosen collision-source policy when advancing the restored state.

The little-endian envelope contains a versioned header and model fingerprint,
the exact compact f32 populations and 3D step count, 0D volumes, closed 1D
network state and clock, and the reference and accumulated collision-source
ledger. A SHA-256 trailer detects accidental corruption. It does not authenticate
the contents, prevent rollback, establish provenance, or protect sensitive data;
callers must provide those protections where needed. Recomputing the checksum
can conceal changes to the ledger or other fields.

Restore requires the same solver topology and model as the template: compact
cell and pull-link layout, pressure-node identities and fractions, collision
mode, parameters, port bindings, circulation model and network layout. The
template's dynamic state can differ. Input sizes, structure, values, clocks and
pressure consistency are checked before a state is returned. A staged trial
cannot be encoded, used as a template or advanced; commit it first. The
checkpoint preserves the collision accounting window, whereas constructing a
new state starts a new one. Cancellation is checked during traversal, but a
single digest operation and existing network restore and solver-admission calls
are bounded operations that cannot be interrupted partway through.

The [separate-process replay and verification](../../validation/sparse-multiscale-checkpoint-verification-v3.json)
compare an uninterrupted eight-step synthetic aligned-channel run with a
three-step checkpoint followed by five steps in a fresh process. Final envelopes
are byte-identical in both collision modes. An independent envelope audit and
deliberately rehashed invalid inputs exercise corruption checks; unit tests also
compare step histories, mismatch rejection and collision-budget continuity. The
record pins the executable and selected sources, not the full dependency closure.
This validates a restart mechanism for one synthetic CPU fixture; it does not
establish anatomical accuracy, GPU execution, or clinical validity. The known
oblique and Beltrami pressure accuracy gates remain unresolved.
