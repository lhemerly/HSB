# Exam-to-simulation research workbench

`GET /workbench` serves the same-origin client for private studies, scan/anatomy
inspection, native static-solid models, simulation jobs and retained results.
It reuses the existing scan and deformation viewers. There are no external
JavaScript, stylesheet or font dependencies and no frontend build step.

Build and start the [API host](api.md), then open
`http://127.0.0.1:3000/workbench`. Use localhost or HTTPS: artifact verification
requires the browser's Web Crypto API. The operator provisions a bearer token
and stable owner identity. Native simulations additionally require the trusted
`HEMO_EXAM_NATIVE_CONFIG` described in [native exam jobs](exam-solid-api.md).
[Meshing jobs](exam-meshing-api.md) independently use `HEMO_EXAM_MESH_CONFIG`,
so a host can generate volumes without installing the 3D solver. Without the 3D
runtime, imaging and configured meshing remain available and simulation controls explain
that execution is unavailable.

The client is implemented and checked through DOM fixtures and actual API/native
protocol integration. **Browser rendering, iframe execution and network-listener
acceptance remain unverified in this environment.** The sandbox rejects localhost
socket binding, and the browser tool's URL policy rejects local-file previews.
Those checks have not been replaced with a headless browser or another browser
surface. The current feature is a research client, not a validated medical product.

## Workflow

1. Connect with the operator-provided token. The sidebar lists only studies owned
   by that identity; reopen a study after reconnecting. No study ID needs to be
   copied into a request manually.
2. Read and acknowledge the server's current private retention policy. Upload the
   DICOM files for one study and optionally supply a source/reference. Upload
   filenames are normalized before transmission. ZIP ingestion is unsupported.
3. Choose a CT/MR image group, build its preview and open the scan view. A preview
   is an intensity volume, not an automatically segmented heart.
4. Import an externally prepared aligned scalar NRRD labelmap. Explicitly select
   its coordinate units, label, structure and source limitations. Inspect the
   selected-label preview against the scan and record all three review attestations.
   This records caller review, not independent expert anatomical acceptance.
5. Generate a matching mesh on a configured host, or supply a separately prepared
   tetrahedral VTU preserving the reviewed surface exactly. Select the generated
   mesh directly when preparing a model; no volume-file download/reupload is needed.
   For a simple pressure test, enter material properties, a fixed LPS plane,
   selection tolerance, pressure and assumptions. Positive UI pressure acts inward;
   the client converts it to the native outward-normal sign. Values are not
   estimated from imaging. Multiple supports/components require an imported
   explicit setup file; its original bytes are retained, including any fields that
   backend admission may reject.
   Multi-region imports also offer [Imported region interface](label-interface-pressure.md):
   choose the neighboring numeric label explicitly. The form shows retained
   interface counts, leaves unclassified facets explicit, and leaves other
   unconstrained faces unloaded. All-remaining-surface loading stays available
   as a separate research control.
6. Prepare a model and inspect its status/artifacts. Select a retained model for
   inspection or deletion. Each model keeps the exact surface, anatomy report,
   caller-review metadata, supplied or generated mesh and setup used in preparation.
   Deleting a generated mesh preserves existing model copies. Replacing
   the current anatomy does not rewrite that model.
7. Run a prepared model with an explicit CPU solver and time budget. PETSc options
   require a compatible host build. Status checks continue while the selected
   study has active work. Cancel the exact job when needed; a completed job is not
   retroactively cancelled. Failed trials retain diagnostics and produce no
   successful result view.
8. Select a completed trial, inspect its 3D deformation and download retained
   JSON/VTU inputs, outputs and logs. Artifacts are checked against their recorded
   size and SHA-256 before display/download. The two native frames are static
   pseudo-steps, not heartbeat timing or physiological time curves.

The entire model is static isotropic small-strain elasticity. The workbench does
not provide automatic segmentation, justified patient tissue properties,
active contraction, electrical activation, valves, flow/circulation coupling or
clinical predictive accuracy. A matched public-human MRI unit-load case passes
through generated meshing and native mechanics with independent discrete balance;
earlier preclinical MRI failures remain recorded. These controls do not establish
a physiological patient prediction.

## Session and data behavior

The credential remains in a private client object in page memory. It is absent
from URLs, observable application state, browser storage and viewer messages.
Disconnect clears the client view and credential. It does not cancel server jobs
or delete retained data. Use the explicit cancellation/deletion controls.

Requests target same-origin API paths, omit cookies, reject redirects and use
`no-store`. A revoked credential disconnects the client. Context changes discard
late responses so an old study cannot repopulate a new session. A lost mutation
response is reported as uncertain and is never automatically resubmitted;
refresh the owned study list and status before retrying. Status polling is bounded
to twenty minutes per active period, while server job limits remain authoritative.

Viewers run in sandboxed `srcdoc` frames with scripts/downloads allowed and no
same-origin permission. Page responses use a fresh per-response script nonce.
The frame document receives the matching nonce, a restrictive CSP and a narrowly
scoped download bridge. The parent verifies the current frame window, opaque
origin, channel and allowlisted artifact before an authenticated download. The
frame never receives the credential. These choices follow the
[HTML sandbox model](https://html.spec.whatwg.org/multipage/iframe-embed-object.html#attr-iframe-sandbox)
and account for [CSP inheritance](https://www.w3.org/TR/CSP3/#security-inherit-csp);
browser enforcement still needs direct verification.

The API's private storage and `private-exams-v4` disclosure remain authoritative.
`GET /v1/exams` returns owner-scoped summaries only, bounded by the host exam
capacity (at most 128). Source images/labelmaps/models stay outside the scientific
dataset/outbox. Deletion prompts identify the assets being removed; busy jobs
must terminate first. In-flight responses, browser downloads and operator backups
require separate handling.

## Reproduce the checks

```sh
node scripts/test_workbench_client.mjs
node scripts/test_workbench_dom.mjs
cargo test -p hemo-api --lib --test exams --test openapi --locked --offline
cargo test -p hemo-exams --locked --offline
```

The external-native protocol check uses Node 22 and a fresh private output
directory with the trusted runtime file:

```sh
HEART_EXAM_NATIVE_CONFIG=/private/native-runtime.json \
HEART_EXAM_MESH_CONFIG=/private/meshing-runtime.json \
HEART_WORKBENCH_OUTPUT=/private/new-workbench-check \
  cargo test -p hemo-api --test exams \
  actual_workbench_client_runs_against_owned_router_and_native_solver \
  --locked --offline -- --ignored --nocapture
```

This runs the actual client module through an owned stdio adapter into the actual
Axum router/private store and source-built svMultiPhysics. It is not a browser or
network-listener test. Synthetic DICOM and a single-voxel mask use an explicitly
fixture-only external centroid-fan mesher when meshing is unconfigured. With
`HEART_EXAM_MESH_CONFIG`, the actual client generates the mesh through the API
and external TetGen; only an explicitly arbitrary support/load setup is supplied
by the fixture helper. It verifies mesh artifact hashes, direct model consumption
and model preservation after mesh deletion.
The check covers upload, preview/anatomy artifact hashing, caller review, model
preparation, native results, a cancelled trial, invalid-model failure/deletion,
anatomy replacement, study deletion and reopening after reconnect. Independent
force/energy and report-data checks are recorded separately in the
[feature evidence](evidence/workbench.json).
