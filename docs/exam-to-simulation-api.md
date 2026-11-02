# Exam-to-simulation backend

The target product is a backend API through which a user uploads a supported
CT/MRI exam, inspects a reconstructed 3D heart, reviews the model setup, starts
a simulation and retrieves interactive 3D results and numerical measurements.
The [workbench](workbench.md) now implements the client connection for the bounded static-solid research path. The complete medical system
and validation for individual clinical uses remain the long-term objective.

## Current position in the user journey

| User step | Existing evidence | Remaining integration |
| --- | --- | --- |
| Upload an exam | The [private exam API](exam-api.md) accepts CT/MR DICOM uploads, retains source hashes and offers selectable groups. One public MRI passes actual router/store checks. | Broader exam compatibility and browser/network verification of the new client. |
| See a 3D heart | Background API jobs produce owned intensity previews and NRRD volumes. The [anatomy API](exam-anatomy-api.md) imports aligned labelmaps and serves versioned masks, surfaces and 3D label previews with caller review. | Independently review heart segmentation and labels, prepare a simulation mesh and verify the client. An intensity preview alone is not an anatomical heart model. |
| Prepare the simulation | The [native exam API](exam-solid-api.md) prepares an owned static-solid model from exact caller-reviewed anatomy, a supplied matching mesh and explicit setup, retaining immutable source/review snapshots. | External meshing, independent anatomy review and justified patient materials, fibers, measurements and boundaries. The active-LV command still uses pinned idealized geometry. |
| Run it | Owned native static-solid API jobs execute, cancel and retain failures. Actual synthetic anatomy completes; the public MRI model prepares but its native solve fails. The local mixed-LV benchmark retains 1.68%/2.15% trace error and failed 0.5mm gates. | Accepted image-derived heart mechanics, richer native cardiac/circulation API adapters and GPU execution. |
| Inspect results | The native exam API serves private static deformation HTML/JSON and both VTU results. Offline pressure–volume and circulation reports also exist. | Visually/network-verify the implemented workbench; expose physiological time curves and richer cardiac results. |

The existing `hemo-api` service provides authentication, twin/session ownership,
upload limits, job/status/cancellation patterns, result/geometry endpoints,
OpenAPI and streaming infrastructure. The new `/v1/exams` routes reuse these
authentication and resource limits with a separate private file store. Its current
`POST /v1/twins` multipart fields are `options`, `mesh`, `clinical` and optional
`inflow`; it does not implement the medical-exam journey above. Current generic
simulation routes remain separate; the explicit solid-model routes integrate only the bounded native static-solid commands.

## Delivery sequence

- [x] Accept a bounded supported DICOM exam through the existing Rust service;
      retain an owned exam identity, source hashes and series metadata.
- [x] Return asynchronous preview status and a 3D imaging preview with
      explicit geometry/units, alongside any series-selection requirement.
- [x] Import an externally prepared aligned scalar labelmap and record explicit
      caller review against its exact anatomy revision; serve private mask/surface
      artifacts. Public CT and preclinical contour-mask checks pass.
- [ ] Establish independently reviewed heart segmentation and anatomical model
      preparation. Caller attestation and closed surfaces do not establish validity.
- [x] Prepare a local static-solid case from an imported anatomy surface and supplied
      matching tetrahedral mesh, retaining source hashes and explicit assumptions.
      Full MRI native attempts remain failed.
- [x] Prepare an owned API static-solid case using exact uploaded anatomy,
      a supplied matching volume and explicit material/support/load assumptions.
- [x] Run the mature static-solid solver as a bounded owned API job with cancellation,
      retained inputs/logs, separate validation status and private result artifacts.
      A synthetic source anatomy completes; public MRI failure/cancellation are retained.
- [x] Retrieve both static 3D deformation frames, displacement JSON and diagnostics
      through owned API endpoints with verified artifact hashes.
- [x] Implement the same-origin workbench and owner-scoped study list; run its actual
      client module through upload, anatomy, native execution and result retrieval.
- [ ] Verify the workbench in a real browser/network deployment and extend it with
      richer cardiac time curves and a supported reviewed anatomy case.
- [ ] Run one public same-subject exam/model/measurement case through the entire
      journey. Verify the simulated geometry comes from the uploaded exam;
      retain failures and incomplete modeling requirements.

The remaining simulation items are not completed merely by wrapping the idealized benchmark in an
endpoint. The first research workflow needs a supported patient-derived model,
with any manual preparation and unvalidated assumptions explicit. Automatic
segmentation and richer physics can extend that working path in later versions.

## API and model boundaries

Keep raw exams, normalized volumes, reviewed anatomical models, simulation cases
and results as distinct versioned assets. Link their identities so a result can
be traced to the uploaded exam and exact model setup. An exam can require
additional measurements or user-reviewed assumptions for tissue properties,
loads and circulation boundaries.

Long operations return job identities and status. Expose missing-series,
unsupported-format, segmentation-required and model-review requirements as
actionable states. Native process completion, numerical convergence, benchmark
agreement and clinical validation are separate reported properties.

Reuse the existing ownership, retention/deletion and resource-limit contracts;
extend them explicitly to medical image assets. Do not route raw exams into the
scientific publication outbox. Select trusted solver executables/runtime on the
host; callers provide admitted models and bounded settings, not shell commands
or arbitrary native configuration files.

## Data and framework reuse

Use established native cardiovascular frameworks and existing segmentation or
geometry tools where they meet the module's needs. Current numerical backends
are svMultiPhysics, svZeroDSolver and svOneDSolver. A closed-source suite should
be assessed only against a specific missing capability or independent comparison.

Public data should drive integration tests from the start. The
[CoA MRI preflight](evidence/coa-mri-matched-case-preflight.json) identifies
same-subject anatomy and phase-contrast DICOM files, with publisher-declared
anonymization and noncommercial/share-alike terms. Three complete case-01 DICOM
objects have been retrieved with ZIP CRC checks; the bSSFP anatomy passes the
private upload-to-preview/artifact/deletion journey. Phase-to-velocity scaling
and anatomical validity remain unverified. It can exercise image-to-flow components; a complete heart
case also needs appropriate anatomy/model references. Raw source images remain
outside the repository. Intended clinical applications still require independent
measurement/outcome validation beyond a successful research workflow.
