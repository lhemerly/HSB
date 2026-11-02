# Exam-to-simulation backend

The target product is a backend API through which a user uploads a supported
CT/MRI exam, inspects a reconstructed 3D heart, reviews the model setup, starts
a simulation and retrieves interactive 3D results and numerical measurements.
This is the next product integration milestone. The complete medical system
and validation for individual clinical uses remain the long-term objective.

## Current position in the user journey

| User step | Existing evidence | Remaining integration |
| --- | --- | --- |
| Upload an exam | Rust CT/MR DICOM loading and bounded authenticated HTTP multipart infrastructure exist. | The HTTP upload currently accepts mesh/clinical data/inflow, not DICOM exams. Add owned exam assets, series selection and imaging jobs. |
| See a 3D heart | The imaging CLI produces slices and an intensity preview; aligned labelmaps and a separate surface/volume workflow exist. | Connect imaging to the API and prepare reviewed heart segmentation, anatomical labels and simulation-ready geometry. An intensity preview alone is not an anatomical heart model. |
| Prepare the simulation | Units, provenance and bounded parameter contracts exist in individual modules. | Connect the patient's anatomy, measurements, tissue/fibers and boundary conditions to a supported native case. The active-LV command currently uses pinned idealized geometry. |
| Run it | Native 0D/1D and 3D research commands run. The full Rust mixed-LV case has independently checked outputs and 1.68%/2.15% probe trace error, with failed 0.5mm gates retained. | Integrate these native commands into owned asynchronous API jobs and generalize the cardiac case adapter to reviewed patient geometry. GPU execution remains unverified. |
| Inspect results | Offline deformation, pressure–volume, cycle/balance and CSV/JSON reports exist. | Serve owned artifacts and frame/measurement data through the API, connect a client and verify the complete workflow. |

The existing `hemo-api` service provides authentication, twin/session ownership,
upload limits, job/status/cancellation patterns, result/geometry endpoints,
OpenAPI and streaming infrastructure. Reuse those components. Its current
`POST /v1/twins` multipart fields are `options`, `mesh`, `clinical` and optional
`inflow`; it does not implement the medical-exam journey above. Current generic
simulation routes do not establish integration of the new native heart commands.

## Delivery sequence

- [ ] Accept a bounded supported DICOM exam through the existing Rust service;
      retain an owned exam identity, source hashes and series metadata.
- [ ] Return asynchronous ingestion status and a 3D imaging preview with
      explicit geometry/units, alongside any series-selection requirement.
- [ ] Import or produce a reviewed segmentation and anatomical model. Support
      manual review/import where automated preparation is unfinished.
- [ ] Prepare a versioned simulation case using that uploaded anatomy, supported
      physics, measurements and explicit model assumptions.
- [ ] Run the mature native solver as a bounded API job with cancellation,
      retained inputs/logs and separate execution/numerical/validation statuses.
- [ ] Retrieve 3D deformation frames, numerical curves and downloadable artifacts
      through owned API endpoints and verify a client consumes them.
- [ ] Run one public same-subject exam/model/measurement case through the entire
      journey. Verify the simulated geometry comes from the uploaded exam;
      retain failures and incomplete modeling requirements.

These items are not completed merely by wrapping the idealized benchmark in an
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
anonymization and noncommercial/share-alike terms. Only its README/archive index
have been inspected. It can exercise image-to-flow components; a complete heart
case also needs appropriate anatomy/model references. Raw source images remain
outside the repository. Intended clinical applications still require independent
measurement/outcome validation beyond a successful research workflow.
