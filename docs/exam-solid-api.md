# Native static-solid jobs for owned exams

The exam API connects a caller-reviewed anatomy revision and a supplied matching
tetrahedral mesh to the existing Rust `prepare-anatomy-solid` and native
`solid-3d` commands. Preparation and execution are background jobs. Model inputs,
source/review snapshots, failed trials and results stay in private exam storage.
There is no Python interpreter in the runtime path.

This delivers a bounded research mechanics workflow. The default model is static
isotropic small-strain linear elasticity. Current source also supports explicit
[neo-Hookean/ST91 finite-strain mechanics](native-passive-solid.md) with follower
pressure. Both use zero density and two static pseudo-steps.
It does not model a beating heart, patient tissue calibration, electrical
activation, blood flow or their coupling. `completed_unvalidated` means that the
native runner and its output-integrity checks completed; physical validation is
still `not_evaluated`, and clinical/GPU verification remain false.

The nonlinear corrected-CT control completes on 763,223 tetrahedra with independent
finite-strain force balance, positive deformed Jacobians and exact pressure-interface
checks, plus 67 artifact downloads after restart. Its material, stress-free reference
and supports are asserted numerical-control assumptions. Select
`constitutive_model: "neo_hookean_st91"` and `follower_pressure` in the existing setup
part; routes and run settings are unchanged. The [v25 local archive](linux-preview.md)
includes this extension and passes the packaged CT/API protocol; v24 predates it.

A [public human cine case](sunnybrook-human-anatomy.md) now completes this owned
API workflow with a supplied expert-contour mask, exact mesh and explicit
small-load setup: 33,349 vertices and 117,008 tetrahedra through PETSc ILU.
Independent discrete balance and immutable timing/source snapshots pass, as do
private result hashes and restart recovery. The caller-fixture attestation is
not independent anatomical review; physiological patient setup remains open.

[Owned meshing jobs](exam-meshing-api.md) now generate the same exact volume
through server-configured TetGen. Model upload can send `options.mesh_id` plus
`setup` instead of uploading a `mesh` file. The mesh must be ready, owned by this
exam and tied to the selected anatomy revision. The model copies it into its own
immutable input snapshot; deleting the mesh later preserves that model. Existing
uploaded-mesh requests remain supported. Supplying both sources, or neither,
rejects before preparation.

Current source also supports optional [passive inertial dynamics](native-transient-solid.md)
through the same setup upload and run routes. Saved VTU names follow the requested
step cadence, and `displacement.json` indexes the physical-time sequence. The v25
archive predates this extension.

Current source additionally supports [prescribed active fiber contraction](native-active-solid.md)
with explicit uniform LPS directions or an uploaded VTU cell-vector field. The
same routes serve its scheduled motion frames and retain fiber/source hashes.
Synthetic uniform/spatial controls and the full corrected-CT API/restart control
pass independent force and inertia checks. Activation is a prescribed ramp;
patient fibers, electromechanics and physiological calibration remain open.

The [periodic profile](native-active-cycle.md) additionally supplies repeating
prescribed contraction and relaxation. Eight independently integrated finite-strain
controls, the synthetic API/restart path and the full 100-step MRI numerical/API
control pass. The latter includes independent all-step audits and all 65 model/run
artifact downloads after restart. A separate [external proposed-fiber control](native-fiber-proposals.md)
passes four short ramp steps. These profiles are included in the v26 archive;
the new fiber-audit development scripts are later source additions.
Longer anatomy time budgets are trusted operator configuration, not request inputs.

## Trusted host setup

The updated runner also supports [pressure on supplied region interfaces](label-interface-pressure.md).
The paired-label human case completes through this API with pressure restricted
to the explicit neighboring-region label and original timing/interface snapshots
retained. Unclassified facets and physiological setup limitations remain explicit.

Build `hemo-api` and `hemo-sim`. Install the separately source-built svMultiPhysics,
its matching build record, MPI runtime and VTK libraries described in
[native solid mechanics](native-solid.md). A host JSON file contains only these
trusted paths:

```json
{
  "runner": "/private/bin/hemo-sim",
  "solver": "/private/svmultiphysics/bin/svmultiphysics",
  "build_record": "/private/svmultiphysics/build.json",
  "runtime_prefix": "/private/openmpi",
  "library_directories": ["/private/openmpi/lib", "/private/vtk/lib"]
}
```

Set `HEMO_EXAM_NATIVE_CONFIG` to that file before starting the existing
[API host](api.md). Without it, native creation/execution returns 503 while
imaging, stored model status and artifact retrieval remain available.
`GET /v1/capabilities` advertises `exams.native_static_solid_jobs` for the actual
host configuration. It does not advertise complete patient simulation.

The host canonicalizes paths and pins runner, solver and build-record hashes,
then checks those identities before each launch. The CLI also checks the native
build record and, for PETSc, the recorded library identity. Runtime library
directories and build records remain trusted operator inputs; these checks do
not authenticate upstream artifacts or certify dynamic-library loading.
Executables and configuration paths are never request fields. Linux util-linux
`setpriv` and `prlimit` are required. No privileges or credentials are changed.

## Prepare and inspect a model

First upload the exam, import an aligned labelmap and record caller review for
the exact ready anatomy revision through the [anatomy API](exam-anatomy-api.md).
Caller review records an attestation and acknowledged limitations; it is not
independent anatomical acceptance. Obtain a matching volume from an external
mesher and author the explicit SI setup in [anatomy-linked preparation](anatomy-solid.md).
The API does not infer supports, material parameters or physiological loads.

```sh
curl --fail -H "Authorization: Bearer $HEMO_API_TOKEN" \
  -H 'X-Hemo-Exam-Policy-Ack: private-exams-v5' \
  -F 'options={"anatomy_id":"ANATOMY_UUID"};type=application/json' \
  -F 'mesh=@/private/mesh.vtu;type=application/octet-stream' \
  -F 'setup=@/private/setup.json;type=application/json' \
  http://127.0.0.1:3000/v1/exams/EXAM_UUID/solid-models
```

Exactly these three fields are accepted; upload filenames are ignored. Mesh and
setup limits are 100 MB and 16 MB, with the host's smaller overall body/model
limit taking precedence. Options use the normal host JSON limit. Authentication
and current policy acknowledgment precede body polling. A configured host
returns 202 with `model_id`, `status: preparing` and a status `Location`.

Poll `GET /v1/exams/{id}/solid-models/{model_id}`. A ready model has passed exact
anatomy/surface/volume correspondence and native case admission. A failed model
retains its available inputs and preparation log. It cannot be executed.
`DELETE .../solid-models/{model_id}/preparation` cancels that exact preparation.

The model snapshots the owned anatomy report, surface, caller review and source
hashes. It retains them when the exam's current anatomy is replaced. Changing
the mesh, setup or source anatomy requires a new model UUID. The exam's legacy
`simulation_ready` stays false for the broader patient-heart workflow; this
feature uses the separate exact model status and native capability flag.

Model artifacts are retrieved from `.../solid-models/{model_id}/artifacts/{artifact}`:
`anatomy.json`, `review.json`, `surface.vtp`, `mesh.vtu`, `setup.json`, `case.json`,
`preparation.json` and `preparation.log`. Only files listed in the model's
artifact inventory are available. The source context comes from owned exam
storage; a caller cannot substitute a self-authored anatomy report.

## Run and retrieve results

```sh
curl --fail -H "Authorization: Bearer $HEMO_API_TOKEN" \
  -H 'Content-Type: application/json' \
  --data '{"linear_backend":"fsils","resource_profile":"standard","acknowledge_research_only":true}' \
  http://127.0.0.1:3000/v1/exams/EXAM_UUID/solid-models/MODEL_UUID/runs
```

The 202 response includes a new `run_id` and status `Location`. Every trial has
a distinct identity; failed trials are preserved when another trial starts.
The backend enum is `fsils`, `petsc-gamg` or `petsc-ilu`. PETSc requires a matching
PETSc-enabled host build and library directory. These profiles are CPU paths.

Poll `GET .../solid-models/{model_id}/runs/{run_id}`. Status is `running`,
`cancel_requested`, `cancelled`, `failed` or `completed_unvalidated`. Numerical
or native failures are never converted to successful results. The failure code
and retained `driver.log`, `solver.log` and available `execution.json` explain
the observed execution. `DELETE` at the exact run status URL requests cancellation.
The API lets the CLI kill/reap its solver and write a cancelled receipt, with a
five-second fallback that kills/reaps the runner. Parent-death guards stop native
computation after abrupt host/runner termination. On storage reopen, unfinished
metadata becomes failed/interrupted; jobs are not automatically resumed.

Run artifacts live at `.../runs/{run_id}/artifacts/{artifact}`. Available diagnostics
and inputs are `execution.json`, `driver.log`, `solver.log`, `case.json` and
`source.vtu`. Successful unvalidated runs also expose `index.html`,
`displacement.json`, `native/1-procs/result_001.vtu` and
`native/1-procs/result_002.vtu`. The latter names occupy the remaining URL path.
Failed/cancelled runs do not expose deformation reports or result frames. API
artifact hashes and sizes are verified before serving. Responses require the
owner's bearer credential and use `no-store` and `nosniff`.

The HTML embeds its 3D deformation data and can be downloaded for local viewing.
Its file-download links require the adjacent artifacts locally, or authenticated
requests to the corresponding API URLs. The [workbench](workbench.md) now connects upload, model setup, execution and
results, including authenticated downloads from its isolated viewers. Its actual
client module and DOM checks pass; direct browser/network acceptance remains open.
Clients can consume `displacement.json` and VTU directly; these two static frames
are not a physical-time contraction curve.

## Limits, retention and observed checks

Up to four models per exam and four trials per model are retained. One job per
exam is active at a time and shares the API's bounded work pool; control requests
have separate capacity. The model directory, including all inputs and trials,
is monitored against `ExamStore::Options::artifact_bytes` (default 500 MB).
This is a monitored process limit, not a filesystem quota. Native per-file limits
are 128 MiB and address space is 8 GiB. Standard native CPU/wall budgets are
90/120 seconds; the separately selected anatomy profile is 600/660 seconds.
The outer runner permits validation/cleanup time (120/160 or 630/700 seconds).
Preparation is limited to 120 CPU/150 wall seconds and 8 GiB.

`DELETE .../solid-models/{model_id}` removes the model, snapshots and all trials
after work terminates. Exam deletion removes all exam/model data. Foreign and
missing identifiers both return 404. Delete or wait for a terminal state before
reclaiming capacity. A restart cleans orphan model directories. Current policy
is `private-exams-v5`; previous exam records retain their original policy version.
In-flight responses and operator backups require separate handling. After a lost
POST response, reconcile the exam's model/run list before retrying: there is no
idempotency-key contract.

The [feature receipt](evidence/exam-solid-api.json) records actual router/store
integration with the source-built native solver. A synthetic one-voxel anatomy
uses a fixture-only convex centroid-fan mesh: both native outputs and an
independent force/reaction/energy/strain audit pass. The public preclinical MRI
case exercises real preparation plus failed/cancelled native execution and
retained diagnostics; it supplies no accepted image-derived mechanics result.
Source defects and unvalidated material/support assumptions remain explicit.
Browser appearance, successful reviewed patient-heart mechanics, GPU execution,
full coupled cardiac dynamics and validation for medical uses remain open.

Reproduce the store tests and actual synthetic native API check with a trusted
runtime file (the second command runs a normally ignored external-runtime test):

```sh
cargo test -p hemo-exams --locked --offline
HEART_EXAM_NATIVE_CONFIG=/private/native-runtime.json \
HEART_EXAM_API_OUTPUT=/private/new-native-api-check \
  cargo test -p hemo-api --test exams native_synthetic_exam_model_and_run_api_path \
  --locked --offline -- --ignored --nocapture
```

The public MRI test is `native_public_mri_model_api_retains_failed_and_cancelled_trials`.
It additionally requires `HEART_PRECLINICAL_MRI_PHASE`, `HEART_PRECLINICAL_LABELMAP`,
`HEART_PRECLINICAL_MESH` and `HEART_PRECLINICAL_SOLID_SETUP` pointing to the exact
retained inputs in [the preparation evidence](evidence/anatomy-solid-preparation.json).
Both tests use a fresh output directory and verify the returned artifact hashes.

The broader test run also reached eight existing WebSocket tests that fail while
binding localhost sockets with `Operation not permitted` in this sandbox. The
router/store/native checks above pass directly without a listener; network
listener and browser acceptance are not established here.


The [automatic CT myocardium control](evidence/image-grid-anatomy-meshing.json)
now passes owned meshing and model preparation, including eight model artifact
hashes after restart. Its generated 18.5 MB case uses the 100 MB geometry-case
budget; caller material/selector setup keeps its 16 MB budget. A separate
original-prediction CLI unit-load solve passes independent force/energy checks.
The corrected API model and original CLI model are distinct controls. The
source-area summary audit remains failed at its recorded strict tolerance;
physiological validation and GPU execution remain open.


The newer [automatic corrected CT API control](automatic-ct-simulation-api.md)
uses a fresh assessment with compensated interface-area summaries, generates its
mesh, prepares the model and executes the same model through owned native run
routes. All 67 source/anatomy/mesh/model/run artifact sizes and hashes pass after
restart. Exact source-interface binding and the unchanged independent balance
protocol pass. The API still reports `completed_unvalidated`; these numerical
controls do not establish physiological behavior, spatial convergence, anatomical
accuracy or clinical reliability. Earlier failed area-summary diagnostics remain
immutable historical evidence.
