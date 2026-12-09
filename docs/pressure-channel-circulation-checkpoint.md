# Experimental joint channel/circulation checkpoints

`MultiscaleState::to_checkpoint_bytes` and
`MultiscaleState::from_checkpoint_bytes(bytes, template, pressure_tolerance_pa)`
now preserve the committed state of the experimental 3D-channel, 0D-circuit
and 1D-network transaction. The data include exact channel populations and
step count, collision mode and accumulated source ledger, all circuit volumes,
1D cell areas and flows, network time and channel-to-compartment bindings.
The caller supplies a committed model template on restore. Its canonical
fingerprint must match the stored channel configuration, circuit laws and
connections, port bindings and resistances, 1D topology, tube properties,
restrictions and solver options. Dynamic values come from the checkpoint.

The version-1 little-endian envelope has an 88-byte header, circuit volumes,
the existing nested channel/reservoir checkpoint, the 1D dynamic state and a
32-byte SHA-256 digest. The maximum accepted envelope is 89,962,824 bytes.
The closed-network state helpers reject fixed-RCR nodes, which are not allowed
by the existing closed `Circulation` contract. The decoder checks sizes,
versions, checksums, template identity, cell validity, clocks, duplicated
reservoir volumes and pressures, and reconstructed network boundaries before
returning a new state. Staged trial states cannot be encoded or used as the
restore template. The channel-only checkpoint cannot restore this joint state.

**The digest is not authentication or rollback protection.** A test confirms
that someone who can edit the payload and recompute both digests can reset the
source ledger. The caller is responsible for trusted configuration, authenticated
storage, anti-rollback, access control, atomic persistence and reapplying
runtime limits. The library only processes bytes; it performs no file I/O or
publication and does not establish a clinical recovery workflow.

A separate-process writer and reader split the frozen synthetic reversed-flow
12³/123-step case at step 61. The resumed and uninterrupted histories, final
channel field, 1D cells, circuit volumes, collision ledger, clock and complete
checkpoint bytes matched exactly; the history and final fields also matched the
prior saved 3D/0D/1D study. The checkpoint was 131,928 bytes. The
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-checkpoint-audit.json)
parses both envelopes and digests, reconstructs channel mass and vessel volume,
and checks the saved files, histories, source and executable hashes. The
[campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-checkpoint.json)
contains commands and resource measurements; raw files, logs and source
snapshots are local in
`data/direct-flow-validation/pressure-channel-circulation-checkpoint-v2`.

Tests cover deterministic encoding, exact split restart, staged-state refusal,
wrong model/topology/restriction/timestep templates, truncation, corruption,
rehashed invalid state, clock and volume mismatches, invalid 1D cells, size
bounds, and collision-ledger continuity. Network and coupling tests, hardware
Vulkan regression tests for the existing reservoir path, and strict Clippy
passed on Rust 1.88 and 1.99. The workspace and formatting checks passed on Rust
1.99; see the [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-checkpoint-build.json).
The separate experiment covers one synthetic CPU case. It does not resolve the orientation discrepancy, general
coupling, GPU restart, anatomical or clinical validation, or the original
Beltrami and legacy-coupling failures.
