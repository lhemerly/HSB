# Experimental pressure-reservoir checkpoints

The CPU channel/two-reservoir component now supports bounded, versioned byte
checkpoints through `CoupledState::to_checkpoint_bytes` and
`CoupledState::from_checkpoint_bytes(bytes, pressure_tolerance_pa)`. They keep
the channel configuration, exact f32 populations, physical step count,
collision mode, both vascular reservoir laws and volumes, and the persistent
collision-source ledger together. The collision-source **limit** and other
trial limits remain caller-supplied policy and must be reapplied on restart.

The encoder rejects a directly exposed staged trial state; a trial must be
explicitly committed before that state can be encoded or used for another
public trial. Read-only inspection remains available. A caller can manually
reconstruct a separate state from component values, so this guard does not
establish provenance or authorization. Failed decoding returns no state.
Decoding requires a caller-selected positive finite interface pressure
tolerance and revalidates the model, populations, reservoir pressures,
accounting ledger and ability to advance time.

The little-endian version-1 envelope contains an eight-byte magic, version and
flags, dimensions, collision mode and step count, five SI channel parameters,
two reservoir records, the source-ledger values, a population count and raw
f32 populations, followed by SHA-256 of the preceding bytes. The fixed header
is 168 bytes and the checksum is 32 bytes. Inputs are bounded to 9,961,672 bytes
before allocation. Unknown versions or flags, invalid lengths or parameters,
trailing/truncated data, checksum errors and rehashed semantically invalid
states are rejected.

**The digest detects accidental corruption; it does not authenticate data or
prevent rollback.** Tests explicitly demonstrate that a party able to rewrite
both payload and digest can reset a syntactically valid ledger. The caller must
supply trusted storage, access controls, authentication, anti-rollback and
atomic persistence as needed. The library only handles bytes; it does not write
files or publish data. It does not serialize a broader twin session or claim to
resume an interrupted clinical workflow.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-checkpoint-plan.md) and
[staging follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-checkpoint-staging-plan.md) cover both
collision modes, unequal reservoirs, nonzero time, retained source budgets,
corruption, rehashed invalid payloads, staged-state rejection and deterministic
continuation. A separate-process writer/reader split the frozen 24³/492
reversed-flow holdout at step 246. Its checkpoint was 1,050,824 bytes; resumed
and continuous runs had exactly identical step histories, final populations
and source ledger, and matched the earlier frozen holdout. The
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-checkpoint-audit.json) verifies
the envelope, checksum, reservoir pressures, stored field mass, source ledger,
source and executable hashes and replay. This is one synthetic CPU case, not
general coupling or clinical validation.

The [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-checkpoint-build.json) shows
coupling and checkpoint tests and strict Clippy passing on Rust 1.88 and 1.99,
plus formatting, workspace and default dependency checks. SHA-256 and the 3D
backend are optional behind the pressure-channel feature and absent from the
default normal dependency tree. The [replay record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-checkpoint-replay.json)
preserves commands, resource measurements and hashes. Its raw files and
source snapshots are in `data/direct-flow-validation/pressure-reservoir-checkpoint-v3`.
The [first build-check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-checkpoint-build-v1.json)
retains a Clippy failure in the fixture, subsequently fixed; the initial replay
and the pre-staging-guard [replay](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-checkpoint-replay-v2.json)
are also preserved. The prior legacy coupling and Beltrami refinement failures
remain open. All new work is local.
