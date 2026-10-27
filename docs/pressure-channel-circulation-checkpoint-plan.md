# Experimental 3D/0D/1D template-bound checkpoint

Freeze before implementation. Add bounded versioned byte checkpoints for the
committed experimental `MultiscaleState`, using an explicit caller-supplied
committed model template on restore. Preserve the exact 3D populations, channel
configuration, collision mode and persistent collision-source ledger; every
0D compartment volume; 1D cell area and flow, network and vessel clocks; and
the channel-to-compartment bindings. The template must exactly match a canonical
fingerprint of the channel configuration and collision mode, 0D compartment
laws and connections, port bindings and resistances, 1D topology, tube/material
parameters, restrictions, solver options and other configuration affecting the
next step. Dynamic values are restored, not borrowed from the template.

Reject staged states, malformed/truncated/oversized/trailing or unknown-version
payloads, bad digests, mismatched templates, invalid 1D cell values and clocks,
invalid circuit volumes, inconsistent duplicate reservoir volumes/pressures,
and failed network boundary reconstruction. Restore all participants as one
new state only after validation. 1D fixed-RCR nodes remain unsupported for this
closed-circulation path. SHA-256 detects accidental corruption and identifies
the configuration; it does not authenticate inputs or prevent ledger resets or
rollback. Caller supplies trusted template, authentication, storage, access
control and policy limits; no files or patient data are uploaded.

Test exact encode/decode, duplicate encoding, cloned state isolation,
staged-state rejection, corruption, rehashed semantic invalidity, wrong template
model/topology/parameters/options/restrictions, size bounds, mismatched clocks,
invalid 1D cell areas/flows, ledger preservation and split-step continuation.
Use separate writer and reader processes on the previously frozen 12³/123
reversed-flow 3D/0D/1D study with maximum 1D/circuit step 0.0005 s. Split after
61 lattice steps. Require the reassembled history and final checkpoint, channel
field, 1D cell values, circuit volumes, ledger and clock to exactly match an
uninterrupted 123-step run and the saved study. Independently parse lengths and
digest, reconstruct field and network storage, compare histories and audit
source/binary hashes. Preserve failed runs. Require focused tests and strict
Clippy on Rust 1.88 and 1.99, existing coupling regressions and workspace checks.
Apply 120 s and 2 GiB per process, 1800 s campaign and 1 GiB output limits.
This is a synthetic experimental restart contract, not clinical or general
coupling acceptance; original failures remain unresolved.
