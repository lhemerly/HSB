# Session lifecycle and scientific publication

`hemo-lifecycle` owns concurrent sessions and coordinates twin state with the dataset repository. It depends on typed interfaces from Core, Interventions, Twin State and Dataset. Its registry contains no HTTP or authentication implementation and never writes raw anatomy to storage.

## Ownership, activity and expiry

Every session belongs to an `OwnerId` supplied by a trusted service adapter. The adapter must derive this from authentication, not accept an unverified request-body owner. Unknown sessions and foreign-owner access both return `NotFound`. Worker completions carry the owner and session identity reserved when their job began; twin state separately validates the job/revision/generation ticket.

During live service, the registry holds a short global map lock for lookup or membership changes, then locks an individual entry. Expensive simulation runs use independent worker snapshots. Final publication performs storage I/O outside entry locks. Active checkpoint writes hold their entry lock so a mutation and its retention receipt stay consistent; they can delay operations on that session. Startup recovery holds the admission lock and requires an empty registry.

Successful active operations refresh an inactivity deadline using an injected monotonic clock. The low-level `status` method and checkpoint retries do not refresh it. REST/MCP status uses `read_status`, which atomically returns the live twin view and retention status and refreshes an active lease. At `now >= expires_at`, active access expires the session instead of performing the requested operation. The default idle TTL is 15 minutes. Completed receipt tombstones remain for five minutes by default, then maintenance removes them without deleting the scientific case.

`sweep` processes a bounded batch of pending checkpoints and closures, skips entries with a busy mutation and rotates its retry cursor so persistent failures cannot starve later expirations. `start_reaper` runs these passes automatically on a stoppable thread. Its handle exposes pass/failure counters and whether the worker has stopped. Dropping the handle signals stop; explicit `stop` joins after any current storage operation finishes. This is not a hard I/O deadline. `close_all` provides explicit graceful shutdown finalization; dropping a registry is not equivalent to successfully finalizing it.

`maximum_entries` includes active, closing and published receipt entries. Failed storage can therefore apply backpressure to new sessions instead of silently dropping cases. Long simulations do not refresh activity on their own; service clients may perform an authenticated active read to keep a session alive. Expiry cancels outstanding work, and a later completion cannot resurrect a closed session.

## Worker ownership

`SessionJob` and `SessionCompletion` hold an atomic cancellation lease. Dropping either without committing cancels that particular reservation, allowing the next prepare to reap it. No entry lock is acquired from the lease destructor, and it cannot cancel a newer job. An explicit close cancels active work before preparing the retained case.

Cancellation remains cooperative at the solver checkpoints described in [twin state](twin-state.md). External copies of immutable anatomy/results and already-running worker allocations follow Rust ownership. Dropping the registry's raw state is not a claim that all copies, GPU allocations, swap pages or allocator memory have been scrubbed.

## Closing state machine

1. **Active → Closing:** reject further mutations, cancel the reserved worker and project the active anatomy plus its latest matching completed simulation into a fixed scientific record. Cases without a completed simulation retain their inputs, geometry measurements and interventions with an empty simulation list.
2. **Prepare once:** preserve the independent random case ID established by the initial checkpoint. A failed later operation retains this same prepared case. Projection failure leaves a closed, retryable entry with its raw state; it does not pretend publication succeeded.
3. **Durably stage:** write the de-identified case to a separate `PublicationOutbox`. Verify its receipt and reloaded bytes. Only after this succeeds does the registry drop its raw twin/context ownership. A staging failure retains raw state and the prepared record in memory for retry.
4. **Publish:** call the immutable repository with the exact prepared ID/bytes, verify the returned receipt and read back the stored bytes. An error can occur after the write took effect; the state remains pending and the next attempt repeats the identical operation.
5. **Complete:** after verified publication, durably remove the active checkpoint first, then the final outbox record. Keeping the final outbox until checkpoint removal succeeds prevents a crash from replaying an older snapshot. Cleanup failure is reported as `Published { cleanup_pending: true }`. Cleanup retries are idempotent. Successful completion retains only a receipt tombstone until its configured expiry.

Concurrent close requests observe the in-progress state instead of generating another case. Application-level publication retries use the same payload, and the repository contract supplies atomic, immutable idempotence. No transaction claims to cancel an uncertain external write.

## Durable recovery and its boundary

`SessionRegistry::new` requires a `CheckpointStore` alongside the repository and outbox. Creation and successful scientific mutations verify a durable de-identified checkpoint before acknowledging success. The [checkpoint contract](checkpoints.md) specifies sequences, compare-and-swap receipts, uncertain effects and host ownership. No session IDs, owner IDs, source filenames, raw coordinates, images or meshes enter these stores.

`FileOutbox` uses the same flushed-file/atomic-hard-link publication primitive as `FileDataset`, in a **separate directory**. Directory entries are synced on Unix. Startup-only `recover_pending` merges bounded pages from checkpoints and the final outbox. A final outbox record takes precedence. A checkpoint-only case is staged into the final outbox before publication; both paths verify the immutable stored bytes and clean up in the order above. Admission remains closed until both stores are empty. Recovery does not reconstruct a live twin or its owner mapping.

Recovery uses private strict DTOs and validates schema/policy versions, bounded generalized values, quantization, remapped topology indices, provenance enums and allowed fields. Nested checkpoint case JSON is decoded without first flattening duplicate keys. `DeidentifiedCase` still has no public deserializer. Invalid records selected for recovery remain on disk and produce explicit errors; production hosts fail startup before accepting requests. A verified final outbox case remains authoritative over its superseded checkpoint. Public dataset listing keeps at most the requested number of IDs in memory, although a file-backed page still scans the directory.

JSON parsing enables `serde_json`'s `float_roundtrip` feature. Strict recovery tests exercise every published 0.05-step fraction, because the default parsing path can shift some serialized values by one floating-point bit. Exact generalized-grid validation remains in place, including rejection of extra precision; the fix does not widen accepted numeric fields.

**Durability begins at the verified initial checkpoint.** A process crash can lose changes after the last durable checkpoint, including an in-flight run. Recovery publishes the last saved scientific snapshot; it does not resume interrupted work. An acknowledgment lost after persistence may still correspond to a retained change. These are local filesystem guarantees subject to successful flushes and the storage implementation; power loss and remote filesystem behavior have not been validated. Complete memory zeroization and OS page locking remain pending.

## Scientific projection

Projection uses sorted anatomical branch IDs, then the dataset boundary remaps endpoint identities and generalizes measurements. It samples 16 uniformly spaced radii along each current branch. Intervention history now records the actual applied interval, including balloon spans computed from the anatomy at action time. Those historical normalized coordinates refer to the pre-action anatomy; the retained radius profile describes the final active anatomy. A stiffness multiplier is omitted when an accurate comparison with prior overlapping material patches is unavailable.

Only the latest completed run whose twin, anatomy revision and state generation match the current state is included. Earlier runs for another revision are not attached to the final geometry. Pressure and inlet-flow means use the trapezoidal rule at actual output times over that run's observation window. They are not assumed to be full-cycle or steady-state means. WSS/OSI and neural weights are absent from these 1D records, and the hyperemic flag remains false.

Dataset schema **2** adds a simulation-relative observation window and a mean-flow location. Window times are rounded to 10 ms and bounded to one day; duration is clipped to at least 10 ms. Sample count is explicit. Schema 1 dataset files remain immutable and readable as their original bytes; they are not rewritten, and the new outbox accepts only schema 2. The retention acknowledgment remains `individual-cases-v1`: the publication unit and privacy exclusions have not changed. [Data policy](data-policy.md) describes all other generalization levels and their research limitations.

## Verification and remaining service work

```sh
cargo test -p hemo-lifecycle -p hemo-dataset --locked
cargo run --release -p hemo-lifecycle --example session_workflow --locked -- data/new-session-demo
python3 scripts/validate_session_workflow.py
```

The example requires a new output directory. It runs a synthetic twin, expires it, injects an error after the dataset write has taken effect, recreates the registry/storage adapters and recovers the pending case. It verifies one immutable dataset record, identical bytes across retry, no remaining checkpoint/outbox records and exclusion of session/owner identities. All files remain local; this is not external publication.

The [current local workflow](evidence/session-workflow-checkpoints.json) includes the generalized case, exact stored-byte receipt, source/binary hashes and process observations. This demonstrates recovery after reconstructing adapters/registry in one process. The separate [SIGKILL workflow](evidence/checkpoint-workflow.json) kills and restarts both actual hosts, verifies exact active-snapshot recovery, rejects malformed checkpoints and prevents competing host access. Neither experiment establishes power-loss or storage-controller durability. The [earlier workflow](evidence/session-workflow.json) remains a historical source snapshot.

Tests additionally cover exact TTL boundaries, activity refresh, foreign-owner isolation, receipt expiry, abandoned workers, staging and cleanup failures, receipt mismatch, blocked publication while another session remains responsive, retry fairness, automatic reaping, strict recovery and observation-window projection. Checkpoint tests cover pre/post-effect failures, exact retries, stale-write conflicts, initial-create failure, bounded recovery and final-outbox precedence. REST, WebSocket, OpenAPI and MCP use this layer. Dataset licensing, external deployment and complete raw-memory cleanup remain unfinished.

Streaming adds `SessionJob::identity` and `execute_observed` without introducing an async-runtime dependency. `SessionRegistry::observe` returns a bounded active identity snapshot using nonblocking locks, without refreshing TTL or invoking storage. Busy snapshots suppress transport data. Expiry is enforced by the observer while the reaper separately finalizes the case. See [streaming](streaming.md).
