# REST adapter and local server

`hemo-api` connects the existing IO, intervention, twin, lifecycle and dataset interfaces. Those modules have no HTTP dependency. The server exposes the CPU 1D wave/RCR and explicitly configured closed 0D/1D solvers, plus a separate stateless synthetic 0D comparison route; live WebSocket streaming is implemented, and a generated OpenAPI 3.1 contract is served at `/v1/openapi.json`. The separate [MCP adapter](mcp.md) shares scientific types and construction through `hemo-service`. Learned 3D hemodynamics remains unavailable (`neural3d` returns 501). Separately configured [CT/MRI reconstruction workers](exam-reconstruction-api.md) provide anatomical segmentation. Geometry export contains the actual surface with no fabricated pressure or shear fields. These are research components without established clinical predictive accuracy.

For installation, feature configuration, service operation and deployment smoke checks, start with the [backend deployment guide](../README.md).

## Start locally

The same-origin [research workbench](workbench.md) is served at `/workbench`. It
uses the current private exam/anatomy/native APIs and the owner-scoped
`GET /v1/exams` study-summary list.

The host also enables the separate [private exam API](exam-api.md) for DICOM
uploads and asynchronous HTML/NRRD previews under `HEMO_DATA_DIRECTORY/exams`.
Raw images stay outside the scientific dataset/outbox and require the private
exam-policy acknowledgment. The [anatomy API](exam-anatomy-api.md) imports
aligned labelmaps and records caller review. The optional
[native static-solid exam API](exam-solid-api.md), enabled with
`HEMO_EXAM_NATIVE_CONFIG`, adds owned model preparation, bounded native jobs,
cancellation and private result artifacts. Accepted patient-heart mechanics and
browser/network acceptance of the [workbench](workbench.md) remain pending.

Build with `cargo build --release -p hemo-api --locked`. Supply a privately provisioned, random bearer token of at least 32 characters in `HEMO_API_TOKEN`, and a stable UUID identity in `HEMO_OWNER_ID`. Run `target/release/hemo-api`. The defaults bind `127.0.0.1:3000` and use separate `dataset`, `outbox` and `checkpoints` directories beneath `data/service`. `HEMO_BIND_ADDRESS` and `HEMO_DATA_DIRECTORY` override those defaults. No token is embedded in examples, returned by a route or logged.

The library accepts an `Authenticator`, repository, publication outbox, checkpoint store, monotonic clock and limits. `StaticTokens` supports multiple server-provisioned owners, stores only credential digests and compares digests with `subtle`. Tokens cannot select an owner through a request body. Unknown sessions and other owners' sessions return the same 404. Deployments must supply their identity provisioning and TLS boundary; the local host is not a production deployment configuration. No request-body/access-log middleware is installed. The exam module deliberately retains uploaded files in its private store; prepared twin uploads keep their existing retention behavior.

Startup holds an exclusive checkpoint-store lease and recovers de-identified checkpoints/final outbox records before listening; any unresolved recovery error fails startup. A one-second reaper repairs pending checkpoints and finalizes idle sessions. SIGINT/SIGTERM stops admission, drains admitted workers and closes sessions. If finalization fails, the process retains memory and retries before exiting. Forced termination recovers only the last durable scientific snapshot; raw sessions and later interrupted work are not resumed. See [checkpoints](checkpoints.md) and [lifecycle](lifecycle.md) for ownership, retry and cleanup limits.

Optional managed repair comparisons and private pair recovery use `HEMO_COMPARISON_RECOVERY=1`; see [comparison journal startup](comparison-journal.md#optional-host-startup). They are disabled by default.

Recovering a previously staged private study and enabling managed studies additionally requires `HEMO_STUDY_RECOVERY=1`. Recovery finishes before the listener starts. See [study startup recovery](study-journal.md).

## Managed sensitivity studies

With both recovery flags enabled, read `GET /v1/study-policy` and supply `X-Hemo-Study-Policy-Ack: comparison-studies-v1` on `POST /v1/twins/{id}/study`. The separate disclosure covers two to sixteen publicly retained generalized cases and their private associations. Authentication and acknowledgment are checked before the handler consumes the body. Cases can appear individually, including after interruption; releasing a result does not delete them.

The JSON body contains `interventions` (0–64), `duration_seconds`, `sample_interval_seconds`, and one to eight `scenarios`. Each scenario has a unique 1–48 character ASCII name using letters, digits, `_`, or `-`. Optional `flow_factor`, `rcr_resistance_factor`, `rcr_compliance_factor`, `density_factor`, `viscosity_factor`, `circuit_initial_volume_factor`, `circuit_resistance_factor`, `circuit_compliance_factor`, and `circuit_elastance_factor` default to 1 and must be between 0.1 and 10 inclusive. Optional `venous_pressure_offset_pa`, `capacitor_pressure_offset_pa`, and `reference_pressure_offset_pa` default to zero and must be between -100000 and 100000 Pa. Flow factors scale all prescribed flow waveforms; resistance factors scale both RCR resistances; the two RCR pressure offsets apply independently. Density, viscosity and reference pressure alter assembly options. Requested flow or RCR changes are rejected if the corresponding boundary is absent and are unsupported for closed circuits.

Closed-circuit factors scale, respectively, every initial compartment volume, both directional resistances of every internal circuit connection, every vascular compliance, and both minimum and maximum chamber elastances. They do not scale unstressed volumes, reference pressures, vessel-to-compartment resistances or cycle periods. Non-default circuit factors require a closed circuit; resistance, compliance and elastance changes are rejected if their corresponding targets are absent. These are explicit global scenarios, not inferred physiological uncertainty ranges or clinical recommendations.

Each scenario is derived from the current source configuration under the session lock, then applied equally to baseline and candidate; all pairs use one candidate revision. The pairs run sequentially and each run has its own existing limits, so eight scenarios can consume up to sixteen run budgets and retain sixteen sets of frames. A disconnected start request can continue: reconcile `GET /v1/twins/{id}/study` before retrying. `DELETE /v1/twins/{id}/study?job_id=…` requests cancellation of that exact running job. A `202` response contains the pending `study_id`; `POST /v1/twins/{id}/study/retry` with that ID retries retention, and `200` means all cases and associations are verified.

`GET /v1/twins/{id}/study/result?study_id=…&offset=0&limit=50` pages terminal minima and maxima of candidate-minus-baseline pressure and outward-flow changes across the selected scenarios. It also returns the scenario order, names, pair and case IDs, model, reference pressure, density and viscosity. These extrema are not confidence intervals or bounds outside the selected points. `GET .../study/scenario?study_id=…&scenario_index=0&offset=0&limit=50` pages the selected pair's terminal results and diagnostics; `GET .../study/frames?study_id=…&scenario_index=0&scenario=baseline&frame_index=0&section=branches&offset=0&limit=50` pages saved branch or compartment records. Each page is limited to 100 records and the host export-byte limit. Reads require the owner and exact published study ID and do not retry retention. `POST .../study/release` with the ID releases only the completed in-memory result. Results disappear after session expiry, closure or process restart; the private journal does not preserve the input factors or reconstruct numerical results. See [managed studies](managed-study.md).

`POST /v1/twins/{id}/study/uncertainty` analyzes an explicit probability for
each named scenario in an owner-scoped published study. The JSON body carries
`study_id`, `probabilities`, and optional `offset` and `limit`. The page
contains weighted terminal changes and normalized supplied probabilities;
weights are not retained. See [discrete study uncertainty](discrete-study-uncertainty.md)
for the request and scientific limits.

`GET /v1/twins/{id}/study/configuration?study_id=…&scenario_index=0` exports the resolved baseline configuration used for both runs of one scenario: assembly and solver options, terminal conditions and waveforms, and, when present, the closed circuit and initial volumes. The versioned JSON contains SI values and the study, pair, scenario and name. It can contain sensitive information; the owner must store and protect it separately. The export is bounded by 4096 terminals, 100000 waveform samples and the host export-byte limit. It does not contain geometry, intervention inputs, solver build, or results, and is not a complete replay archive. It is available only while the published result remains in memory.

`PUT /v1/twins/{id}/configuration` accepts `{"configuration": …}` containing that version-1 configuration object. It validates the record and assembles it against the owned twin's current anatomy. The imported configuration cannot change circulation mode or increase the current network and circuit work limits. Applying it resets numerical state, clears the latest simulation, cancels running work and advances the twin generation. Pending retention blocks mutation; a lost response or retention error can follow a committed change, so inspect twin status before retrying. The normal JSON request-size and timeout limits apply, which may be lower than the export limit.

The configuration export also returns `anatomy_sha256_v1`. To require the target's anatomy to match that exact representation, supply it as `expected_anatomy_sha256` when importing. A mismatch rejects the mutation. The digest covers the ordered surface, tagged lumen if present, centerlines, wall parameters, restrictions and sealed terminal locations; it excludes random IDs, prior intervention history, solver build and numerical state. Equivalent geometry reordered or recomputed with different floating-point values can have a different digest. The digest can be identifying, is not a signature, and must be protected with the exported configuration. Omitting the optional check retains the original behavior: terminal mapping and assembly are validated, but original anatomy equivalence is not checked. Neither mode establishes clinical validity or identical runs across builds.

See the [OpenAPI contract](openapi.md) for generation, schema checks and host-specific limits.

## Managed repair comparisons

Read `GET /v1/comparison-policy` before starting. Its `enabled` field reports host configuration, not recovery health. A previously created owned twin already requires the individual-case policy acknowledgment. In addition, `POST /v1/twins/{id}/comparison` requires `X-Hemo-Comparison-Policy-Ack: comparison-pairs-v1`; authentication and the separate acknowledgment are checked before the handler consumes the body. The disclosure covers two separately visible generalized cases and their private durable link. A proxy or network stack can still buffer bytes before the handler.

The JSON body has `interventions` (0–64 operations, using the same shapes as the intervention route), positive `duration_seconds`, and positive `sample_interval_seconds`. An empty intervention list is a control. Both scenarios use the source twin's configured model and freshly assembled initial conditions. Terminal identity and sealed status must match; changed external boundaries are rejected. Each scenario has its own run budget, so the pair can consume up to twice the single-run allowance. These are experimental sampled-window comparisons, not patient-specific clinical predictions.

The start response is `200` with `{"state":"published","pair_id":"…"}` only after both cases and the private association are verified, or `202` with `{"state":"pending","pair_id":"…"}` when retention needs retry. A disconnected request may continue running and may publish. Inspect `GET /v1/twins/{id}/comparison` before any retry: it returns `idle`, `running` with a `job_id`, `pending` with a `pair_id`, or `published` with a `pair_id`. This status read does not renew the session lease. `DELETE /v1/twins/{id}/comparison?job_id=…` requests cooperative cancellation of that exact running job; an old ID cannot cancel a replacement. Pending publication cannot be cancelled.

For a pending pair, `POST /v1/twins/{id}/comparison/retry` with `{"pair_id":"…"}` retries the same pair and returns `202` while pending or `200` when verified. Background maintenance can retry it too. A stale pair ID cannot retry a newer pair. A failure before durable staging followed by process death can still lose the pending result; journaled pairs are reconciled on restart.

`GET /v1/twins/{id}/comparison/result?pair_id=…&offset=0&limit=50` reads only a verified result, without performing a retention retry. It returns source and scenario provenance, individual case IDs, the observation window, per-scenario step and volume-balance diagnostics, and terminal mean pressures and outward flows with candidate-minus-baseline changes. `limit` is 1–100; `offset` may equal the terminal count, and `next_offset` is null at the end. Each response is also subject to the configured export-byte limit. Reads are repeatable while the session is active. Use `POST /v1/twins/{id}/comparison/release` with the exact `pair_id` after receiving the result; it frees the in-memory result and permits a new comparison, but does not erase either case or the private pair link. Results are lost on session closure, expiry or process restart; the de-identified journal does not reconstruct raw sessions or numerical results. Source-state changes after completion do not rewrite the result's captured provenance. See [repair comparisons](repair-comparisons.md) and the [pair journal](comparison-journal.md) for the numerical and retention limits.

To reconstruct a saved scenario frame, call `GET /v1/twins/{id}/comparison/frames?pair_id=…&scenario=baseline&frame_index=0&section=branches&offset=0&limit=50`. `scenario` is `baseline` or `candidate`; `frame_index` selects a saved sample; and `section` is `branches` or `compartments`. Follow `next_offset` within each section, then repeat for each frame up to `frame_count`. Every page carries the pair, source revision/generation, scenario run/revision, frame index and time. Branch records retain inlet/outlet pressure and flow and lumen volume; flow signs follow the branch orientation. Compartment records retain the original circuit index, pressure and volume, and the page carries total circulation volume. A frame without a circuit reports zero compartments and null total circulation volume. An offset equal to its section count returns an empty final page; a larger offset or nonexistent frame is rejected. At most 100 records are materialized per page and the configured export-byte limit still applies, so a low byte limit may require a smaller `limit` or a higher configured byte limit if even the fixed metadata cannot fit. These are the saved 0D/1D frames, not 3D fields. Reads require the exact published pair and do not retry retention.

## Synthetic comparison

`POST /v1/research/circuit-comparisons` accepts a Bearer-authenticated synthetic
circuit manifest and returns per-run numerical statuses, summaries and traces.
It does not create a twin or retained case. See the [comparison route](circuit-http.md)
for its example manifest, work limits, failure semantics and validation evidence.
The synthetic label is a declaration, not a patient-data or consent check.

## Retention and creation

Read `GET /v1/data-policy` before uploading. Every response carries `X-Hemo-Data-Policy: individual-cases-v1`, a policy link, `Cache-Control: no-store` and `X-Content-Type-Options: nosniff`. Creation requires both `Authorization: Bearer …` and **`X-Hemo-Data-Policy-Ack: individual-cases-v1`**. The handler checks credentials and acknowledgment before polling the upload body; absence/mismatch returns 401/428. This does not imply that a network stack or proxy cannot buffer transmitted bytes.

`POST /v1/twins` accepts `multipart/form-data` with exactly one `mesh`, `clinical` and `options` field, plus optional `inflow`. Unknown or duplicate fields are rejected. Filenames are ignored. The entire encoded body, including multipart overhead, is limited to 500,000,000 bytes; options/clinical default to 65,536 bytes each, inflow CSV to 8,000,000 bytes. JSON mutation requests share the 65,536-byte limit. Chunked bodies are limited too. Body consumption has a 120-second deadline; smaller trusted server limits can be configured. These input limits are separate from decoder, centerline and solver work budgets.

Example `options` field, with every modeling choice explicit:

```json
{
  "mesh_format": "glb",
  "geometry_units": "metres",
  "inlet_boundary": 0,
  "data_origin": "synthetic_fixture",
  "wall": {"young_modulus_pa": 300000, "thickness_mm": 0.2, "poisson_ratio": 0.5},
  "inflow": {"kind": "constant_cardiac_output"},
  "venous_pressure_mmhg": 5,
  "proximal_resistance_fraction": 0.1
}
```

Formats are `stl`, `ply`, `vtp`, `gltf`, `glb`; units are `metres` or `millimetres` (glTF/GLB require metres). Data origin is `clinical_input` or `synthetic_fixture`. The inlet index refers to deterministic half-edge boundary-loop ordering, not an inferred anatomical name. This adapter requires a surface with open inlet/outlet ports and a single inlet branch. This prepared-mesh route is separate from the DICOM and labelmap upload routes under `/v1/exams`.

The `clinical` field uses [clinical JSON](io-formats.md). Cardiac output and `measured`/`estimated` provenance are required: cuff pressure and heart rate do not determine output. LVEF input is rejected because LVEF-to-elastance fitting is not implemented. RCR outlets use cuff MAP, supplied cardiac output, terminal wall-clearance radii and Murray apportioning. Initial vessel flow is zero and pressure is cuff MAP, so the first run includes a startup transient. Circular area inferred from clearance is a modeling approximation.

The alternative inflow options are `{"kind":"flow_csv","periodic":true}` and `{"kind":"doppler_csv","periodic":true,"mean_to_measured_ratio":0.5}`; these require the `inflow` CSV field. Doppler conversion uses the explicitly supplied profile ratio and inlet circular area. Measured waveform means are not silently rescaled to the calibration cardiac output or to the supplied heart rate. Clients are responsible for consistency. A constant inflow is explicitly steady, not a generated cardiac pulse.

For `inflow.kind: closed_circulation`, use the [closed circulation contract](cardiac-integration.md): explicit compartment/connection parameters replace prescribed inflow and RCR calibration. The supplied CO remains input provenance, and chamber periods use the supplied heart rate. REST runs select `solver: coupled0d1d`.

Creation returns 201 only after verifying the initial checkpoint, with a `Location`, twin/revision IDs, branch IDs, modeling assumptions, the full retention policy and a default 900-second idle lease. Successful active reads/mutations refresh the lease. Status on a closed session is available through its short receipt tombstone. A failed initial checkpoint can leave a reserved session for maintenance even when the create response does not supply its ID; fresh creation is not an idempotent retry.

## Session routes

These REST routes require bearer authentication; the WebSocket upgrade also accepts a scoped single-use ticket. UUIDs and numerical/model inputs are validated; unknown JSON fields are rejected and validation errors never echo uploaded values.

| Route | Behavior |
|---|---|
| `GET /v1/twins/{id}` | Active revision/branches, latest run ID, relative lease expiry and checkpoint status/last durable receipt, or closing/publication receipt state. |
| `POST /v1/twins/{id}/intervene` | Atomic batch of 1–64 interventions; returns committed revision ID. |
| `POST /v1/twins/{id}/simulate` | Executes and commits a bounded run; returns 200 with provenance and work/conservation summaries. |
| `DELETE /v1/twins/{id}/simulation` | Requests cooperative cancellation; no claim that a worker has already stopped. |
| `GET /v1/twins/{id}/result` | Latest committed pressure/flow frames, explicit SI field names and simulation-relative times. |
| `GET /v1/twins/{id}/geometry` | GLB by default; `format=gltf` or `format=vtp`, optional `gzip=true`. Revision header and `X-Hemo-Fields: none`. |
| `POST /v1/twins/{id}/stream-ticket` | Empty-body request for a short-lived, single-use browser stream ticket. |
| `GET /v1/twins/{id}/stream` | Authenticated WebSocket with a nominal 60 Hz cadence, bounded history and explicit provisional/committed provenance; see [streaming](streaming.md). |
| `DELETE /v1/twins/{id}` | Cancels work and finalizes one retained case. 200 after verified publication; 202 while closing/retrying. Repeated deletion returns the same prepared case/receipt. |

Simulation body:

```json
{"solver":"wave1d","duration_seconds":0.01,"sample_interval_seconds":0.002}
```

`neural3d` returns 501. The client chooses duration explicitly; this route does not claim cardiac-cycle convergence. Result pagination accepts `limit` (1–256, default 64), `offset` and `run_id`. Any continuation with offset > 0 requires the run ID. A changed run returns 409, preventing mixed pages from different simulations.

Interventions use `{"interventions":[…]}` with these action forms:

```json
{"kind":"stent","branch_id":0,"start_s":0.3,"end_s":0.7,"target_radius_mm":2,"blend_mm":0.1,"effective_wall":{"young_modulus_pa":900000,"thickness_mm":0.2,"poisson_ratio":0.5}}
{"kind":"angioplasty","branch_id":0,"center_s":0.5,"balloon_length_mm":10,"nominal_radius_mm":2,"blend_mm":0.1,"retained_fraction":0.5}
{"kind":"occlude","branch_id":0,"restriction":{"kind":"resistance_multiplier","multiplier":4}}
{"kind":"occlude","branch_id":0,"restriction":{"kind":"closed"}}
```

Stenting takes explicit effective wall properties because a stiffness multiplier is ambiguous over overlapping material patches. Tree deformation uses the CPU implementation and actual full centerline refresh. A domain validation/computation failure leaves the prior revision unchanged. Persistence can fail after a valid live revision has committed; see `retention_pending` below.

Bypass actions use the shared REST/MCP parameter object:

```json
{"interventions":[{"kind":"bypass_graft","parameters":{"proximal":{"branch_id":0,"normalized_s":0.25},"distal":{"branch_id":0,"normalized_s":0.75},"control_points_mm":[[12,0,10],[12,0,30]],"lumen_radius_mm":0.5,"effective_wall":{"young_modulus_pa":600000,"thickness_mm":0.2,"poisson_ratio":0.5}}}]}
```

This example is for the synthetic 40 mm tube fixture. Controls are the two inner cubic Bézier points, absolute `[x,y,z]` positions in the uploaded mesh frame, **always in millimetres**, independent of upload units. Endpoints come from the selected current branches. Landing sites must be distinct valid interior locations; the final union must form one added loop and preserve the host ports. Graft wall properties are explicit, with no vessel-type inference. Missing/unknown fields return 400; domain-invalid geometry returns 422. Read twin status after success to discover split branch IDs. The existing atomic batch includes geometry, radius validation, material/history transfer, network assembly and retention preflight. A later action failure rolls back the whole candidate batch. Stent/angioplasty after bypass uses topology-guided Voronoi refresh with fixed junction anchors and stable branch IDs; unrecoverable geometry fails without mutation. Resistance/closure actions remain available. See the [bypass contract](bypass-geometry.md) for numerical limits and current-path assumptions.

Resection uses `{"kind":"resection","parameters":{"planes":[{"point_mm":[0,0,25.13],"normal":[0,0,1]}]}}` in the same batch. Supply 1–64 absolute millimetre points and dimensionless normals; the nonpositive halfspace intersection is retained and new cut ends are sealed. Status now includes current terminal addresses, configured conditions and `sealed_by_resection`. See the [resection adapter contract](resection-adapters.md) for units, repeated cuts, disconnected components, limits and examples. [Stent/angioplasty after resection](post-resection-expansion.md) preserves artificial caps and terminal identities; [bypass after resection](post-resection-bypass.md) preserves caps and terminal conditions.

## Capacity, cancellation and errors

Defaults allow two geometry/simulation workers and four control/storage workers. POST admission and read/delete admission each have eight slots. Workers and uploads hold permits until they finish, and response bodies hold admission permits until released by the HTTP consumer; excess work returns 503 rather than building an unbounded queue. Reads and cancellation have separate capacity from slow uploads/simulation. Framework/network buffers and exported copies beyond that body ownership are outside this budget. Per-session intervention locks and blocking storage can still delay operations on that session; this is not a hard real-time guarantee.

CPU work runs with Tokio `spawn_blocking`. Its permit remains owned by the worker if the HTTP caller disconnects, because [started blocking tasks cannot be aborted by dropping/aborting the async waiter](https://docs.rs/tokio/latest/tokio/task/fn.spawn_blocking.html). A disconnected create/intervene/simulate request can therefore have taken effect. Those POST routes do **not** provide idempotency keys: reconcile status/latest run before retrying a known twin operation. A create whose response was lost remains leased until expiry. Simulations use the twin module's cancellation and revision checks, so superseded results cannot replace current state.

Errors are JSON `{"error":{"code":"…","message":"…"}}`: malformed input 400, credentials 401, missing/foreign object 404, conflict/cancellation 409, expired/closed active operation 410, upload size 413, media type 415, invalid numerical input/work limit 422, missing policy acknowledgment 428, unavailable feature 501, and capacity/storage unavailability 503. Panic/join failure returns a generic 500. Framework-level HTTP parsing failures can occur before routing. No complete memory-erasure guarantee applies to HTTP parser buffers, worker snapshots, response copies or OS pages.

HTTP 503 `retention_pending` means checkpoint verification is pending and the live operation may already have taken effect. Before retrying a mutation, read `GET /v1/twins/{id}`: its `checkpoint` contains the independent case ID, `pending`, and nullable `last_durable` sequence/case receipt alongside the current live revision/run. The reaper retries the cached checkpoint without reapplying the mutation. Further scientific operations first attempt that repair and can fail before their own effect. `recovery_required` rejects admission until startup recovery is complete; neither error means rollback. Closed sessions have `checkpoint: null` and use their closing/publication state instead.

## Scientific access and evidence

`GET /v1/dataset/schema`, `/v1/dataset/cases?after={uuid}&limit=100` and `/v1/dataset/cases/{uuid}` are unauthenticated. Listing is UUID ordered, accepts 1–1000 records, and returns `next_after`; a concurrent insertion before a cursor is discovered by a later fresh scan, not guaranteed in the current pagination pass. Downloads are the exact immutable published JSON bytes. Private checkpoints/outbox records, raw geometry and session identifiers are not exposed through dataset routes. License/attribution metadata and external hosting remain pending; the software's Apache license is not asserted as the dataset license.

`cargo test -p hemo-api --locked` covers pre-body authentication/acknowledgment, limits/deadlines, owner isolation, real mesh creation and 1D simulation, export, atomic intervention failure, expiry, uncertain publication effects, deletion retries, capacity through disconnects/response lifetimes, and shutdown. Run the built server through `python3 scripts/validate_api_workflow.py` for a synthetic loopback TCP workflow, on-disk receipt/hash verification and SIGTERM exit. Frozen records belong in `docs/evidence`; generated files stay in ignored `data/`. This does not publish externally or establish patient-based accuracy.

The earlier [frozen API checks](evidence/api-checks.json) record the 145-test workspace pass on both supported toolchains and the 31-test CPU adapter pass. The [frozen HTTP workflow](evidence/api-workflow.json) records 14 requests, the retained 997-byte synthetic case and its exact SHA-256 receipt. This record predates the streaming additions; current streaming evidence is linked from its contract.

The earlier [OpenAPI module checks](evidence/openapi-checks.json) cover 163 workspace tests on both toolchains and 49 CPU adapter tests, including response-contract validation. Its [HTTP workflow](evidence/api-workflow-openapi.json) adds public contract retrieval and exact exported-document agreement to the retained-case workflow (15 calls).

The subsequent [MCP integration checks](evidence/mcp-checks.json) cover 176 default tests on each toolchain plus 60 CPU adapter tests after extracting shared `hemo-service` construction and records. That [HTTP regression](evidence/api-workflow-mcp.json) verifies 15 calls, byte-identical generated OpenAPI, retained-case receipts, empty outbox and graceful shutdown. These earlier records remain historical source snapshots.

The [checkpoint checks](evidence/checkpoint-checks.json) include an HTTP failure-injection regression: a valid live revision survives a checkpoint error, status reports its pending state and previous durable receipt, and repair records the same revision without reapplying it. The [updated HTTP workflow](evidence/api-workflow-checkpoints.json) verifies the current exported contract and checkpoint/outbox cleanup. The [SIGKILL workflow](evidence/checkpoint-workflow.json) verifies byte-identical active-case retention after actual server restart, competing-host rejection, malformed-record rejection and no duplicate publication.

The earlier [bypass adapter workflow](evidence/bypass-adapter-workflow.json) exercised identical explicit graft plans through both release hosts, validates their served contracts, verifies one added mesh handle with unchanged ports, simulates the revised four-branch network and compares retained scientific cases. That historical snapshot also checked invalid-request rollback and rejected post-bypass expansion. The [adapter check record](evidence/bypass-adapter-checks.json) pins sources, command logs and release regressions. These are local synthetic tests, not patient validation or external dataset publication.

The subsequent [post-bypass workflow](evidence/post-bypass-adapter-workflow.json) exercises actual graft stenting through both hosts, followed by revised simulation, export and matching retained scientific cases. [Guided refresh semantics](post-bypass-expansion.md) describe fixed junction positions, branch identity, explicit failures and the separate hybrid GPU path; the API hosts use the CPU deformer.
