# Individual scientific case retention

The user changed the specification's zero-retention requirement and selected **individual de-identified cases** rather than aggregate statistics. This document and `hemo-dataset::policy` supersede the ZDR portions of specification sections 2, 3.2, 4.3, 7 and 9. The original specification is preserved as supplied.

## Public record

Each case has a new random UUID unrelated to a patient or live session ID. The public schema includes:

- Clinical versus synthetic provenance and measured versus estimated cardiac output.
- Systolic/diastolic pressure rounded to 5 mmHg, heart rate to 5 bpm, and cardiac output to 0.5 L/min. Values outside published bounds are assigned to the nearest endpoint.
- Vessel connectivity with newly assigned junction indices, length rounded to 2 mm, and 16 normalized arc samples of radius rounded to 250 micrometres.
- Intervention category, branch index, location rounded to 5% of branch length, and generalized expansion/stiffness parameters.
- Solver family, engine version, model-weight digest for neural inference, hyperemic-condition flag, and per-branch pressure, flow, WSS, OSI and pressure-ratio summaries. Schema 2 also records the mean-flow location and a simulation-relative observation window, rounded to 10 ms and bounded to one day; these are not patient dates or a claim of cardiac-cycle averaging.

The schema excludes names, source patient/study/session identifiers, dates, source filenames, free text, original spatial coordinates, raw DICOM metadata, voxel data, source surfaces and arbitrary extension maps. Measurement generalization and clipping are part of the dataset definition and must be accounted for in research. There is no claim that a stored pressure ratio is FFR without hyperemic conditions.

The dataset contains individual cases with useful scientific measurements. De-identification is not a guarantee of irreversible anonymity: unusual measurements and outside information may still identify a person. Raw-anatomy publication would require a separate, explicitly designed de-identification policy; removing DICOM tags alone is insufficient. This implementation does not make legal compliance claims.

## Persistence contract

`ScientificCase` is a transient, non-serializable input. `CaseDeidentifier` projects it into `DeidentifiedCase`. The latter has private fields, no public deserializer, and a fixed JSON schema. `DatasetRepository` accepts only this type; it cannot persist arbitrary request bodies or a live twin.

[Read-time validation](dataset-read-validation.md) checks the strict current generalized-case schema and requested ID before returning file-backed or HTTP-served case bytes. Incompatible records fail closed; no old-schema migration is supplied. This does not establish consent, licensing or anonymity.

`FileDataset` writes complete records to a temporary file, flushes them, and atomically publishes via a non-replacing hard link. A SHA-256 receipt identifies the exact bytes. Repeating a write of the same prepared case is idempotent, including across restarts. A different file under the same ID causes a conflict and is never overwritten. Concurrent writers cannot expose partial records. Temporary files are omitted from the dataset index. On Unix, files have mode 0600 and the directory entry is synced before success; the API serves these records publicly without exposing filesystem paths.

`hemo-lifecycle` verifies an initial de-identified checkpoint before acknowledging creation, then saves scientific state changes before acknowledging success. Private checkpoints contain the same generalized fields as public cases, with a sequence envelope and an independent stable case ID. A storage error can leave a live mutation awaiting persistence; owned status reports the pending checkpoint and last durable receipt. See [checkpoint contracts](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/checkpoints.md) for retry and acknowledgment semantics.

On close/expiry, the registry cancels work, stages the final de-identified case in a separate outbox and releases its raw twin ownership after verified staging. After verified publication it removes the checkpoint, then the outbox. Startup recovery publishes the final outbox case or, if absent, the last durable active checkpoint. A recovered case can represent an incomplete session, with only its latest matching completed simulation or no simulation at all. Raw anatomy and interrupted work are not restored. Changes after the last durable checkpoint can be lost. The public schema stays version 2 and the acknowledgment stays `individual-cases-v1` because the publication unit and privacy exclusions are unchanged.

## API behavior and remaining integration

1. The REST adapter serves the current disclosure and version at `GET /v1/data-policy`, and the generated schema at `GET /v1/dataset/schema`. Every routed response carries a policy version and link.
2. Generated OpenAPI includes the disclosure and acknowledgment contract. MCP initialization, policy resource and tool outcomes disclose individual-case retention; `policy_ack` must match before base64 decoding/geometry ingestion. The JSON message is already received and parsed at that point.
3. Creation requires the HTTP header `X-Hemo-Data-Policy-Ack: individual-cases-v1`; mismatched or absent acknowledgment rejects creation before polling the upload body. Credentials are checked first.
4. Public cases and a paginated index are exposed at `/v1/dataset/cases`. Dataset license/attribution metadata and external hosting remain pending.
5. Explain that session deletion/TTL expiration removes transient session data but does not retract published scientific cases or downloaded copies.
6. Keep raw data out of request logs, error messages, telemetry, dataset files and temporary spooling. The dataset storage interface remains separate from session storage.
7. Report checkpoint/publication failures and reconcile them. Never acknowledge durable retention when verification failed; a missing acknowledgment can still follow a write that took effect.

The current policy discloses active checkpoints and publication after an unexpected stop. The application does not persist raw uploads, while in-memory anatomy, worker snapshots and response buffers can remain until their owners release them. `DigitalTwin::new` requires the policy acknowledgment before network assembly, in addition to the REST pre-body gate and MCP pre-decode check. See [the MCP contract](mcp.md) and [the API contract](api.md) for exact routes, failure states and limits. There has been no external publication or private patient upload. Transport/publication tests use synthetic cases. A separate pinned public anatomical research fixture is used only for geometric comparison and is not published to the case repository.


## Intervention annotations after branch splitting

Retained intervention entries describe locations on the final branch graph. A bypass can split one earlier action's interval across several descendant branches, producing one entry per affected piece. The list is not a count of clinical procedures. Bypass grafts retain their intervention kind and generalized target radius; controls, mesh/centerline coordinates, physical anchors and raw revision identifiers remain outside the allowlist. The lifecycle validates the candidate's complete scientific projection before committing an intervention, including the existing 256-entry bound after splitting.
