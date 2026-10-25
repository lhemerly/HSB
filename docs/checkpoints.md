# Durable de-identified session checkpoints

Active sessions retain individual scientific snapshots through `hemo-dataset::CheckpointStore`. The public case schema remains version 2 and the acknowledgment remains `individual-cases-v1`: the publication unit and excluded fields are unchanged. Both adapters disclose that a crash may lead to publication of the last durable snapshot. Raw sessions and interrupted simulations are never reconstructed from these records.

## Acknowledgment and failure semantics

The initial checkpoint is sequence 0. A successful intervention, revision selection, boundary reconfiguration or completed simulation advances the sequence when it changes scientific state. Reads, ROI selection, worker reservation and failed simulations do not create a new scientific snapshot. Projection includes only a completed run matching the current revision/generation; changing anatomy excludes an earlier run from the new snapshot.

Creation and scientific mutation return success only after the checkpoint store acknowledges the expected sequence/hash/byte receipt and the registry reloads and compares its canonical envelope. The independent case UUID stays stable through checkpoints, final staging and publication. The receipt hashes the canonical public case bytes, excluding the private sequence envelope. It is a persistence receipt, not a certification of clinical accuracy or irreversible anonymity.

A storage error after a live mutation does not roll that mutation back. REST returns HTTP 503 `retention_pending`; MCP returns the same domain code. Owned status exposes `checkpoint.case_id`, `checkpoint.pending` and nullable `checkpoint.last_durable`, together with the current twin revision/run under one entry lock. Read status before retrying an intervention: the operation **may already have taken effect**. A new scientific mutation first repairs any pending checkpoint; if that repair fails, the new mutation does not run. Maintenance retries the same cached candidate bytes and sequence without applying the intervention again or renewing the idle lease.

If initial persistence fails, the registry retains a reserved pending session for maintenance, expiry or shutdown. Creation returns an error and may not have delivered its twin ID. The adapters do not implement creation idempotency keys; a fresh create request can create a separate case. A missing response never proves that creation or persistence did not occur.

## Storage and exclusive ownership

The local hosts use three separate directories below `HEMO_DATA_DIRECTORY`: `checkpoints`, `outbox`, and `dataset`. Only the immutable `dataset` records are exposed through public routes. A private checkpoint contains exactly `checkpoint_version`, `sequence` and one typed `DeidentifiedCase`; it never contains the raw twin or a patient/session/owner identifier.

`FileCheckpoints` serializes updates and compares the previous acknowledged receipt. A stale or different successor cannot overwrite a newer record. An exact retry repeats synchronization before success. New writes use a same-directory mode-0600 temporary file, file synchronization, atomic rename, and directory synchronization on Unix. Newly created directory ancestry is synchronized as well. The record limit is 16 MiB. Recovery rejects extra/duplicate fields, unknown versions, invalid generalized values and case/filename disagreement.

An OS advisory exclusive lock on `checkpoints/.lease` lasts for the host's storage lifetime and is released by process death. Do not remove that file while a host is running. Participating hosts must point to the same checkpoint directory; sharing a dataset/outbox while using different checkpoint directories is not a coordinated deployment. A second registry cannot claim the same store instance, even through another `Arc`. After acquiring the lease, opening the file store removes only abandoned recognized temporary files, preserving invalid checkpoint records for repair.

The implementation uses [fs2 file locking](https://docs.rs/fs2/0.4.3/fs2/trait.FileExt.html), [rename](https://www.man7.org/linux/man-pages/man2/rename.2.html) and [fsync](https://www.man7.org/linux/man-pages/man2/fsync.2.html). Local Linux process-crash behavior is tested. Remote filesystems, power loss and storage-controller behavior are outside the current evidence. Blocking storage calls have no hard deadline and hold the affected session's entry lock.

## Recovery and final publication

Hosts recover before opening the listener or reading MCP requests. Recovery requires an empty registry and merges bounded pages of checkpoint and final-outbox IDs. Any remaining startup record keeps new admission disabled. A malformed record needed for recovery is retained and fails host startup; neither its contents nor raw inputs are echoed to clients/logs.

When a final outbox record exists, it is authoritative even if an older checkpoint remains. Otherwise recovery stages the checkpoint case into the final outbox. Publication verifies the immutable receipt and exact reloaded case bytes. Cleanup durably removes the checkpoint **before** removing the final outbox. This ordering preserves the authoritative final case across a crash during cleanup. Repeated recovery returns the same public case, without duplicate records.

The retained case describes the last saved scientific state, which may come from an incomplete session and may have no simulation. An interrupted run does not replace the last completed matching run. Later unacknowledged changes may be absent; acknowledged changes remain subject to the underlying store's durability contract. Raw anatomy is not persisted to enable session resumption. Complete memory erasure and page locking remain unimplemented.

## Verification

Run `cargo test -p hemo-dataset -p hemo-lifecycle -p hemo-api --locked` for storage/registry/HTTP failure checks. Build both release hosts, then run `scripts/validate_checkpoint_workflow.py` with the isolated MCP validation environment described in [MCP validation](mcp.md).

The [crash workflow record](evidence/checkpoint-workflow.json) covers both hosts: acknowledged creation, intervention and simulation; a competing-host lock rejection; SIGKILL; preserved malformed-record rejection; two restarts; exact case bytes; and empty checkpoint/outbox records. MCP is killed while a new simulation is in flight, retaining the previous completed result. The [module check record](evidence/checkpoint-checks.json) pins source, contracts, logs, supported toolchains and REST/MCP/WebSocket/lifecycle regressions. All cases are synthetic and local; external hosting and patient-based validation remain pending.
