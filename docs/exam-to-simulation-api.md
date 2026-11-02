# Exam-to-simulation backend

The target product is a backend API through which a user uploads a supported
CT/MRI exam, inspects a reconstructed 3D heart, reviews the model setup, starts
a simulation and retrieves interactive 3D results and numerical measurements.
Visualization and interactive editing belong to a separate client project. The existing [workbench](workbench.md) remains a legacy research demonstration of the bounded static-solid path. The complete medical system
and validation for individual clinical uses remain the long-term objective.

## Current position in the user journey

| User step | Existing evidence | Remaining integration |
| --- | --- | --- |
| Upload an exam | The [private exam API](exam-api.md) accepts CT/MR DICOM uploads, retains source hashes and offers selectable groups. One public MRI passes actual router/store checks. | Broader exam compatibility and browser/network verification of the new client. |
| See a 3D heart | The [reconstruction API](exam-reconstruction-api.md) predicts five CT classes, three short-axis cine MRI ventricular classes, or seven 3D whole-heart MRI classes including atria and proximal great vessels, serves masks/VTP surfaces and accepts immutable externally edited revisions. The anatomy API records caller review. | Independently review heart segmentation and labels, prepare a simulation mesh and verify the client. An intensity preview alone is not an anatomical heart model. |
| Prepare the simulation | The [native exam API](exam-solid-api.md) prepares an owned static-solid model from exact caller-reviewed anatomy, a matching mesh and explicit setup, retaining immutable source/review snapshots. [Owned meshing jobs](exam-meshing-api.md) and the Rust CLI now prepare matching volumes through separately installed TetGen, with direct workbench consumption. | Broader meshing coverage, independent anatomy review and justified patient materials, fibers, measurements and boundaries. The active-LV command still uses pinned idealized geometry. |
| Run it | Owned native static-solid API jobs execute, cancel and retain failures. The [prescribed MRI cycle](native-active-cycle.md) now completes 100 inertial steps and all-step independent numerical checks. A separate [external spatial-fiber proposal](native-fiber-proposals.md) completes a short native/API control; generating and reviewing these fields inside the API remains open. The [automatic corrected CT myocardium control](automatic-ct-simulation-api.md) completes the owned reconstruction-to-native static path, independent interface/force/energy audits and 67 artifact downloads after restart. Synthetic anatomy and a matched public-human MRI unit-load control also complete with independent balance checks; earlier preclinical MRI solves remain failed. The local mixed-LV benchmark retains 1.68%/2.15% trace error and failed 0.5mm gates. | Physiologically justified image-derived heart mechanics, richer native cardiac/circulation API adapters and GPU execution. |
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

## Public-data acceptance case

The [Sunnybrook human cine check](dicom-cine.md) now passes full 180-file upload,
selection among 20 exact-time groups, independent pixels/affine, private results
and deletion for SC-N-02. Matched expert contours are also retrieved. SC-N-03
now passes explicit nominal-cycle association for all 400 images, all 20 phases'
independent pixels/affines, two API phase previews and matched expert-contour
anatomy import. Original timing, source hashes and pending review survive the
anatomy record/report. A matching exact tetrahedral mesh and explicit small-load
setup also complete the owned asynchronous API-to-native path, with caller
research-fixture attestation, immutable timing/source snapshots, private results
and restart recovery. Both native outputs match the standalone run and pass
unchanged independent discrete force/energy checks. Physiological model setup,
independent anatomical review and browser acceptance remain open; this is not
an accepted patient prediction.

As of 2026-11-02, the actual workbench client/API/native protocol passes on a
synthetic 15-vertex, 24-tetrahedron anatomy, including independent discrete force
and energy checks. It does not establish a successful image-derived cardiac case.
The retained public preclinical MRI prepares an 80,594-vertex, 285,611-tetrahedron
model, but its FSILS, PETSc GAMG and PETSc ILU native attempts fail. Its source
segmentation and physiological assumptions also remain unaccepted. The cause of
linear nonconvergence has not been isolated; positive element volumes alone do
not establish solver suitability or anatomical validity.

A separate [CT-derived atrial geometry control](cemrg-atrial-control.md) now
completes locally through the same native backend with unchanged independent
force/energy checks. Its explicit solid face-complex contract preserves 153,052
source tetrahedra, records four singular boundary edges and constrains each
face-connected body. It uses an isolated region and arbitrary linear material,
supports and pressure. It is not an uploaded-exam acceptance case, independently
reviewed patient model or reproduction of the nonlinear whole-heart reference.

Public models are available for testing a better-supported geometry and setup.
The [CEMRG model registry](https://cemrg.co.uk/models/) identifies a
[50-case clinical-CT-derived four-chamber cohort](https://zenodo.org/records/19351401)
with tetrahedral meshes, fibre orientations and benchmark electrophysiology and
passive-inflation parameters. The registry describes the models as CC BY 4.0.
The versioned record lists `CTW6MAJL.zip` at 252.6 MB with publisher MD5
`8e9e937cfd2059ddfd482f7d0c6e64e1`. This is the selected bounded prepared-model
candidate, rather than downloading the entire 22.8 GB cohort. Its full archive
has now been retrieved and matches publisher MD5 and recorded SHA-256; all 61 ZIP
member CRCs pass, and the record API confirms CC BY 4.0. Its full mesh contains
372,657 vertices and 1,881,076 tetrahedra, beyond current local static-solid
limits. Tissue tags and the LA pressure surface drive the explicitly isolated
control above. Whole-heart constitutive/boundary mapping, unit metadata review
and execution remain pending; a retrieved archive is not an accepted full case.

Prepared CT-derived meshes can test mechanics adapters without rebuilding
segmentation. This record does not establish access to the original CT DICOMs,
so it cannot alone satisfy the exam-upload acceptance case. Keep those two tests
separate and retain the existing MRI failures. Reuse compatible published model
preparation and solver inputs where practical; map their constitutive and loading
assumptions explicitly rather than silently translating them into linear tissue.
No identified missing capability currently requires decompiling a closed-source
suite. The product path stays Rust orchestration plus established native solvers;
pretrained CT/MR inference uses a separately installed Python/PyTorch worker, while API ownership, jobs, label validation and geometry preparation remain Rust.

The next release gate is the following bounded research feature:

- [ ] Select one supported public exam with a traceable same-subject anatomical
      segmentation, recording source terms, orientation, units and any manual work.
- [ ] Review that anatomy and its external volume mesh; retain explicit supports,
      material/load assumptions and the source-to-model identities.
- [ ] Complete a useful passive-deformation experiment through the owned native
      API jobs, with independent force/energy checks and retained failure diagnostics.
      This accepts the declared research model, not patient tissue calibration.
- [ ] Demonstrate upload, scan/anatomy inspection, setup, execution and 3D results
      in a real browser/network deployment. A stdio or DOM fixture is insufficient.
- [ ] Publish the supported-case instructions and package the verified feature
      alongside the existing circulation modules; state remaining manual steps.

Automatic segmentation, active patient-heart dynamics, richer circulation/valve/
electrical coupling, GPU execution and application-specific medical validation
remain separate extensions. They do not prevent delivering this useful first
research feature, and its completion will not close the full platform objective.
