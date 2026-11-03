# Implementation status and research evidence

For installation and operation, use the [backend deployment guide](../README.md).
This page records feature checklists, numerical evidence and remaining work.

A Rust workspace developing the cardiovascular simulation platform described in the [system specification](../cardiovascular_digital_twin_system_specification.md), [project vision](../HEART_VISION.md), and [specification adjustments](../HEART_SPEC_ADJUSTMENT.md). This repository delivers the **backend API**; visualization and interactive editing are a separate project. The implementation is **in progress**: components and synthetic research fixtures exist, but the complete patient-specific system and its clinical validation are not finished.

The corrected displacement case has 6.02–8.25% displacement-trace error on the
idealized LV benchmark, a useful baseline for the first research release. The
completed upstream mixed-formulation experiment improves this to 1.68–2.15%,
and is selectable with `contract-lv --formulation mixed`. The complete Rust run
and report checks now pass for all 200 native steps. Delivery now
prioritizes the complete reconstruction API and supported image-derived cardiac cases, with
[GPU execution](gpu-execution.md) pending device access. The
original tighter benchmark gates remain recorded; patient-specific predictive
accuracy and full coupled-heart validation are separate unfinished work.

## Intended user workflow

Upload a supported CT/MRI exam through the backend API, inspect a reconstructed
3D heart, review the model setup, run a simulation and view 3D results and
measurements. The [exam-to-simulation integration plan](exam-to-simulation-api.md)
maps each step to the existing components and the missing work. The new
[private exam API](exam-api.md) accepts DICOM files, discovers selectable
image groups and serves asynchronous 3D intensity previews and NRRD volumes.
Public MRI data passes upload, preview, artifact and deletion checks. The
[classic cine path](dicom-cine.md) also passes these checks on a human study,
with 20 selectable time points and independent voxel/affine agreement. Variable
RR timing is supported through an explicit nominal-cycle grouping option,
tested on a second human study and its matching expert-contour anatomy. The
[anatomy API](exam-anatomy-api.md) also imports aligned labelmaps, serves
versioned masks/surfaces and records caller review. A local
[case-preparation command](anatomy-solid.md) connects a supplied matching
tetrahedral mesh to that anatomy. Independently reviewed heart anatomy,
independent anatomical accuracy and accepted physiological heart simulation remain missing.
One public human cine exam now completes the owned API-to-native path as an
explicit small-load research control, including immutable source/timing snapshots,
result hashes and restart recovery. It does not establish a patient prediction.

| Journey step | Current status |
| --- | --- |
| Upload CT/MRI | The private API supports upload, owned series selection and volume export. Public data passes router/library checks; visualization is supplied by the separate client project. |
| See heart anatomy | The [reconstruction API](exam-reconstruction-api.md) provides automatic CT, short-axis cine MRI and seven-region 3D whole-heart MRI prediction, per-region masks/VTP surfaces, immutable user corrections and selection into pending-review anatomy. Cine MRI covers ventricles and LV myocardium; the separate 3D whole-heart MRI model adds atria and proximal great vessels. Broader independent anatomical accuracy remains open. |
| Prepare a model | [Owned meshing jobs](exam-meshing-api.md) and the Rust CLI run separately installed TetGen and check unchanged source coordinates and verified surface/volume correspondence, including valid boundary subdivisions. The API can consume a generated mesh directly. Explicit material/support/load assumptions and independent anatomical review remain necessary. |
| Simulate the uploaded anatomy | Native API jobs complete static and [passive transient mechanics](native-transient-solid.md) controls on reconstructed CT myocardium. The transient control runs six inertial steps on 763,223 tetrahedra, returns three displacement/velocity/acceleration frames and passes independent force/inertia/interface checks plus 68 downloads after restart. Material, density, timing, supports and the stress-free reference are numerical-control assumptions; patient calibration and full heart dynamics remain open. |
| Prescribe contraction | Current source adds [active fiber-stress ramps](native-active-solid.md) with explicit uniform or uploaded spatial LPS fibers. Seventeen component controls, both synthetic API paths and the full CT API/restart control pass. This supplies prescribed contraction; anatomical fibers, electrical activation and physiological calibration remain open. |
| Prescribe contraction and relaxation cycles | The [periodic profile](native-active-cycle.md) runs a repeating raised-cosine stress cycle through the same API. Eight nonlinear reference/refinement controls and the synthetic API/restart path pass. The [public MRI control](evidence/native-active-cycle-mr-api.json) completes a one-second prescribed stress cycle: 100 steps, 50 motion frames, independent all-step force/inertia checks and all 65 model/run artifact downloads after restart. It uses synthetic uniform fibers and uncalibrated material/support/load assumptions. |
| Inspect simulation results | The API serves owned trial status and report/JSON/VTU downloads. The separate visualizer consumes these outputs. Physiological heart simulation remains pending. |
| Run on GPU | No verified GPU execution; this environment exposes no GPU device nodes. |

The current delivery target is the complete reconstruction API: owned exam
upload, pretrained CT/MRI labels, externally corrected immutable revisions and
surface downloads. The separate visualizer consumes that contract. Patient
physiology, reliable simulation volumes, full heart dynamics and GPU execution
remain subsequent layers; medical validation remains separate.

The [public MRI reconstruction control](evidence/exam-mr-reconstruction-api.json)
completes upload, phase selection, three-region prediction, immutable correction,
pending-review anatomy and all 31 artifact downloads after restart. On ten
expert-annotated slices of this single case, LV blood-pool Dice is 94.7% and LV
myocardium Dice is 80.9%; these are preliminary reference measurements, not
clinical accuracy. Cine MRI uses separately installed nnU-Net ACDC weights with
noncommercial terms. The separate 3D whole-heart MRI profile uses LinFlo-Net and
adds atrial and proximal great-vessel labels; it has no independent anatomical
accuracy estimate yet.

- [x] Optional [local MCP server deployment](../README.md#6-mcp-server-option), with 28 twin/circulation/research tools, explicit stdio launch, offline tool-catalog export and a client configuration example. Exam/reconstruction MCP parity and remote HTTP transport remain open.
- [x] Automatic CT five-region reconstruction API.
- [x] Automatic short-axis cine MR ventricular reconstruction API.
- [x] Full-grid labels, per-region surfaces, immutable correction lineage and restart recovery.
- [x] Remove fixed size caps from reconstruction geometry extraction and surface export; retain alignment and surface validity checks.
- [x] Remove fixed meshing vertex, tetrahedron and added-point count caps; preserve original coordinates and verify boundary subdivisions for interface loads.
- [x] Verify image-grid conditioning and physical restoration in Rust; complete the owned CT myocardium meshing API control.
- [x] Complete corrected CT reconstruction-to-native static simulation through the API, with exact interface binding, independent balance checks and restart downloads.
- [x] Add explicit passive neo-Hookean/ST91 mechanics and follower pressure to the same API; pass 12 analytical controls and the corrected CT nonlinear workflow with independent checks.
- [x] Add experimental [passive transient mechanics](native-transient-solid.md) to the owned API, with explicit density/time/ramp controls, saved motion fields and restart retrieval. Eight modal/refinement controls, the synthetic API and the full CT transient control pass, including independent six-step force/inertia checks and 68 artifact downloads after restart. The v25 archive predates this source extension.
- [x] Add [prescribed active contraction](native-active-solid.md) with uniform or spatial cell fibers, explicit source binding and saved motion frames. Seventeen component controls, two synthetic API paths and corrected CT/native execution pass independent checks and restart retrieval. The v25 archive predates this source extension.
- [x] Add [repeating prescribed contraction and relaxation](native-active-cycle.md), explicit numerical tolerance and operator-configured anatomy time budgets. Eight finite-strain cycle controls, the synthetic API/restart test and the full 100-step public MRI control pass independent numerical checks. The v25 archive predates this source extension.
- [x] Package the current API and reconstruction adapters in v24; verify relocation and the packaged CT native workflow.
- [x] Deliver the v25 local research archive with passive nonlinear mechanics, eight independent audit/support scripts, 12 analytical controls and the packaged nonlinear CT API/restart workflow.
- [x] Deliver the [v26 local research archive](linux-preview.md) with passive inertia, prescribed contraction/relaxation, sixteen audit/support scripts, all 850 checksums and 45 native numerical controls. The relocated cycle API and complete model/run artifact retrieval after restart pass. A separate full MRI cycle control and a short proposed-fiber MRI control now also pass; the latter uses the relocated packaged runner.
- [x] Seven-region 3D whole-heart MRI API, including atria and proximal great vessels.
- [x] Verify an [external rule-based fiber proposal](native-fiber-proposals.md) on the public MRI mesh and run its short spatial-fiber API/native control with independent checks and all 17 model/run artifact downloads after restart. Generation remains an external research step.
- [ ] Integrate automatic fiber proposals and review/correction into the owned API; resolve anatomical landmarks and low-coherence regions.
- [ ] Broader independently reviewed anatomical validation and additional structures such as valve leaflets.
- [ ] Reliable simulation-ready volume meshes for automatic predictions.
- [ ] Patient-specific passive mechanics: justified material, prestress/unloaded reference, fibers, physiological supports and anatomical mesh convergence.
- [ ] Full heart dynamics, electromechanics, valves and circulation coupling on reconstructed anatomy.

The [CT volume-meshing control](evidence/reconstruction-boundary-subdivision.json) now passes from corrected reconstruction through the owned meshing API, including restart and seven artifact downloads. Valid boundary subdivisions preserve all original vertices and interface labels. The [Rust image-grid path](evidence/image-grid-anatomy-meshing.json) now also meshes the corrected CT myocardium into 189,596 vertices and 763,223 tetrahedra, preserving all source coordinates and facets. It passes seven artifact downloads after restart, and large-model preparation passes eight further downloads. The earlier direct-coordinate failure is retained; reliable meshing across more regions and datasets remains open. Host memory, time and storage budgets still apply. The [complete static API control](evidence/automatic-ct-native-api.json) now uses that same corrected CT model through native execution and verifies all 67 source/anatomy/mesh/model/result artifact downloads after restart. Compensated interface-area summaries pass the original audit tolerance; historical failures remain recorded.

The [3D whole-heart MRI control](evidence/exam-whole-mr-reconstruction-api.json)
now passes the owned upload-to-reconstruction workflow with all seven regions,
immutable correction and selection of the 605,508-vertex myocardium into
pending-review anatomy. All 55 artifact downloads pass after restart. This
verifies reconstruction integration and coordinates; whole-heart anatomical
accuracy and patient simulation remain unvalidated.

## What can be used now

CT/MR reconstruction, passive nonlinear/inertial mechanics and prescribed active contraction are available from current source and the [v26 local research archive](linux-preview.md). Configure the external [reconstruction worker](exam-reconstruction-api.md#configure-the-model-worker) and start the packaged backend with `./heart api`. Model environments, weights, TetGen and the native 3D solver remain separate installations. The archive includes [passive transient mechanics](native-transient-solid.md), [active fiber ramps](native-active-solid.md) and [contraction/relaxation cycles](native-active-cycle.md), with physical-time motion frames. All 45 packaged numerical controls and the relocated cycle API/restart path pass. A separate full MRI cycle now passes numerical/API checks; independent anatomical accuracy and physiological heart simulation remain open. The existing in-repo workbench is a legacy research demo; new visualization and editing UI belong to the separate project.

The previous [v25 archive](linux-preview.md) packages the Rust API, imaging and simulation tools, the three reconstruction adapters, native 0D/1D solvers, mixed-LV inputs and passive nonlinear setup/auditors. It passes all 812 packaged-file checksums, relocation, API/OpenAPI agreement, synthetic imaging, native circulation and 12 nonlinear analytical controls. The [packaged nonlinear CT control](evidence/linux-preview-v25-ct-native-api.json) completes on 763,223 tetrahedra through the API library, with independent interface/equilibrium checks and 67 artifact downloads after restart. TetGen, svMultiPhysics and model environments/weights remain external. Network-listener acceptance, verified GPU execution, broader portability and public binary publication remain pending.

The available research modules include the **exam-to-native API/workbench**, imaging tools and a **local circulation workbench**. One Rust command runs bundled synthetic four-chamber and vascular-network examples through native svZeroDSolver and svOneDSolver, compares a resistance change, and collects plots, chamber-cycle and volume-balance reports into one offline results page. The packaged commands need no Python at runtime:

```sh
cargo build --release -p hemo-sim --locked
target/release/hemo-sim demo-suite \
  --solver-0d /path/to/svzerodsolver \
  --solver-1d /path/to/OneDSolver \
  --output /tmp/heart-circulation-demo
```

Open `/tmp/heart-circulation-demo/index.html`. The destination must be new. Native solvers are separate trusted dependencies; this command runs synthetic examples with unverified units. The 0D and 1D cases run separately. See the [workbench instructions](circulation-workbench.md) and [delivery assessment and next milestones](delivery-plan.md).

The [native static 3D solid module](native-solid.md) also accepts supplied tetrahedral meshes, elastic properties and face loads, runs svMultiPhysics and creates an offline deformation report. A separate [passive nonlinear LV example](svmultiphysics-lv.md) runs a bundled idealized ventricle through the same native backend and displays five startup frames. The [inflation experiment command](lv-inflation.md) adds a full one-second ramp with pressure/stiffness controls and twenty frames; its temporal studies fail and remain unaccepted. A [native LV/circulation coupling command](lv-coupling.md) now runs svMultiPhysics and svZeroDSolver together on the pinned three-step startup, with independently checked endocardial flow and circuit balance. The [finite-pressure filling command](lv-filling.md) extends the coupled model to one second, adds pressure/resistance controls and passes scoped all-step interface and volume-balance checks on three time grids. Its overall temporal study remains failed on velocity reduction. Anatomical workflows and general cardiac tissue validation remain open.

The Rust [native activation experiment](activation-slab.md) adds selectable Regazzoni, Nash–Panfilov and Land–Niederer models, 1–20 ms runs, and an offline voltage/calcium/tension/deformation report. It reuses svMultiPhysics and needs no Python at runtime. Its ionic step now defaults to 0.01 ms after an [independent CEPS cell-reference comparison](native-ttp-reference.md) identified large errors in the original 1 ms setting. Original regression mode remains available explicitly; numerical stopping failures remain visible. This is a fixed-slab research feature; accepted general electromechanics remains pending. The [native assessment](native-electromechanics-assessment.md) also independently checks Regazzoni local tension at all 4,305 nodes.

The Rust [active-LV contraction feature](active-lv-benchmark.md) now runs a full one-second published anisotropic ventricle experiment through svMultiPhysics, with loading controls and an offline deformation report. Its independent displacement comparison fails; it is available as a research experiment while accuracy work continues.

Delivery checklist:

- [x] Connect [owned asynchronous anatomy meshing](exam-meshing-api.md)
  to the workbench and native model preparation. Runtime configuration is
  separate from the 3D solver; jobs retain source/review snapshots, artifact
  hashes, cancellation and recovery. The client/native synthetic flow and
  public-human generated-mesh API/native control pass. Deleting a generated
  mesh preserves existing model copies. Browser/network acceptance, segmentation
  and physiological setup remain open.
- [x] Refresh the Linux preview with owned API/workbench meshing. The v23
  archive passes 781 checksums, metadata/contract and native circulation checks,
  plus a client/API-library workflow through the relocated packaged runner and
  external mesher/3D backend. Server/network and browser acceptance remain open.
- [x] Add [one-command anatomy meshing](anatomy-meshing.md) through a
  separately installed TetGen. The public-human MRI produces the same admitted
  33,349-vertex/117,008-tetrahedron mesh and pressure case as the earlier manual
  workflow. Native-success/changed-geometry and other failure controls reject;
  runtime conversion and correspondence checks stay Rust. Workbench/API meshing
  is now connected separately; independent anatomical review remains open.
- [x] Refresh and verify the [Linux research preview](linux-preview.md)
  with anatomy meshing, the exam API/workbench, cine and supplied interfaces.
  The v22 archive passes 780 file checksums, relocated metadata/contract/launcher
  checks, actual native 0D/1D execution and externally backed public-human
  meshing/case preparation. Server/network and browser acceptance remain open.
  Earlier archives and their scoped evidence remain recorded separately.
- [x] Preserve [supplied region interfaces](label-interface-pressure.md)
  through anatomy reports, the workbench and native setup selection. The public
  human case runs a cavity-side 1 Pa unit-load control on 20,640 explicitly tagged
  facets through the owned API, with independent binding and force/energy checks.
  Unclassified facets (14.93% of surface area) stay explicit and unloaded.
  Independent anatomical review and physiological inflation remain pending.
- [x] Add [classic cine time-point selection](dicom-cine.md) to DICOM
  discovery, the private exam API and workbench. A public human MRI's 180 files
  form 20 selectable groups; two phase previews, artifact ownership/deletion
  and independent voxel/affine checks pass.
- [x] Add explicit [variable-RR phase association](dicom-cine.md#explicit-nominal-cycle-phase-association):
  400 original human images form 20 complete volumes; all phase assignments,
  26.2 million independent voxel comparisons and spatial transforms pass.
  Its [matched expert-contour mask](sunnybrook-human-anatomy.md) passes the
  anatomy API with source/timing provenance retained and review pending.
  A matching 33,349-vertex/117,008-tetrahedron volume now completes a native
  PETSc ILU small-load control through the owned API, with independent force/energy
  checks, source/timing snapshots, private results and restart recovery. The
  caller research-fixture attestation does not establish independent anatomical
  review; meaningful physiological setup and browser acceptance remain open.
- [x] Run a [public CT-derived atrial geometry control](cemrg-atrial-control.md)
  through the existing native solid runner: 36,214 vertices, 153,052 preserved
  tetrahedra and unchanged independent force/energy checks pass. An explicit
  solid face-complex contract reports singular boundary edges and checks supports
  per face-connected body. This isolated linear control uses assumed material,
  supports and load; it does not complete the exam workflow or reproduce the
  published nonlinear four-chamber case. Default anatomy admission stays strict.
- [x] Connect the [exam-to-native research API](exam-to-simulation-api.md): public human DICOM upload/phase selection, supplied expert-contour anatomy and exact mesh/setup, caller research-fixture attestation, native control and owned results/recovery. This requires externally prepared segmentation/mesh and explicit assumptions.
- [ ] Deliver the accepted patient-heart journey: independent anatomical review, meaningful physiological model setup, browser-verified results and intended-use validation.
- [x] Add the [backend reconstruction API](exam-reconstruction-api.md): owned CT prediction jobs with an existing pretrained model, masks/VTP surfaces, immutable corrected labelmaps, cancellation/recovery and direct anatomy selection with fresh review. Visualization/editing UI remains a separate project. The v23 archive predates this feature.
- [x] Add short-axis cine and seven-region 3D whole-heart MRI prediction; broader independent anatomical validation remains pending.
- [x] Complete corrected CT myocardium volume meshing and static linear/nonlinear numerical controls. Broader region/data coverage and mesh convergence remain pending.
- [ ] Broaden CT/model coverage and independently validate anatomical accuracy.
- [x] Deliver the [private DICOM upload and preview API](exam-api.md): owned exams, source hashes, series selection, bounded preview jobs, HTML/NRRD retrieval, cancellation and deletion. A public 560 × 560 × 200 MRI passes the actual router/store integration; browser appearance and anatomical validity remain unverified.
- [x] Add [anatomy import and caller review](exam-anatomy-api.md) to the exam API: aligned external labelmaps, source hashes, versioned mask/surface/3D-preview artifacts, cancellation, replacement and deletion. Public CT, preclinical MRI and matched human cine contour-mask integrations pass; independent anatomical validity and predictive image-derived heart mechanics remain open.
- [x] Add [geometry-linked native case preparation](anatomy-solid.md): exact anatomy/volume boundary checks, explicit material/support/load assumptions and per-component constraints. The matched human MRI small-load control completes; the earlier retained preclinical MRI solver attempts remain failed.
- [x] Connect [native static-solid jobs](exam-solid-api.md) to owned exams: immutable anatomy/review snapshots, bounded asynchronous model/run jobs, cancellation, failure diagnostics, result retrieval and restart recovery. Synthetic and public human small-load native controls pass independent discrete balance; physiological MRI mechanics and browser acceptance remain open.
- [x] Implement the [same-origin workbench](workbench.md), private study list, retained model/trial controls, isolated viewer integration and verified downloads. Actual client-module/API/native and DOM checks pass; direct browser/network verification remains pending.

- [x] Assemble and verify the [local Linux preview](linux-preview.md): one launcher, Rust imaging, native circulation, mixed-LV inputs, checksums and dependency notices. The 3D backend stays external while its dependency terms are reviewed.

- [ ] Enable real GPU numerical execution for the established 3D backend and verify CPU/GPU agreement, timing and memory. The PETSc/OpenCL build, seven-field CPU startup and corrected full 200-step CPU cycle pass scoped execution/numerical checks, with the same 1.68–2.15% probe errors and failed maximum-error gates. The current environment exposes no GPU device nodes; [the integration notes](gpu-execution.md) retain failed attempts and that hardware blocker.

- [x] Deliver the Rust [active-LV contraction experiment](active-lv-benchmark.md): bundled published anisotropic tissue/fibers, a complete one-second prescribed-tension/pressure run, loading controls, twenty-frame deformation report and all native results retained. All eight upstream startup gates pass; the full run has no native warnings and all-step numerical/geometry checks pass.
- [ ] Further mechanics refinement: the default 5 ms run fails the eight-solver displacement comparison (8.94–9.75% relative trace error, 4.37–6.88 mm maximum difference). A [loading-table audit](active-lv-benchmark.md#loading-table-correction) confirms an upstream tension error. The corrected 5 ms cycle completes but still fails (6.02–8.25% relative error, 3.21–3.39 mm maximum difference, mainly during relaxation). The corrected 1 ms diagnostic stopped at 0.65 s as planned; errors at 0.60 s remain 2.99/3.22 mm. Full-cycle/refinement acceptance remains open.

- [x] Reuse the existing [mixed displacement-pressure LV case](active-lv-benchmark.md#existing-mixed-formulation-assessment), bundle all original inputs and pass all seven upstream startup fields plus native time and positive-geometry checks. Its corrected full cycle completes with 1.68–2.15% relative displacement error and 0.78–1.09 mm maximum differences; all-step numerical/geometry checks pass. The unchanged 0.5 mm gate fails. The complete Rust/native run finishes in 3,147 s; all 200 native outputs match the development run byte for byte, and its report/volume checks pass.

- [x] Add cavity volume, a pressure–volume plot and JSON/CSV export to the [active-LV report](active-lv-benchmark.md#pressurevolume-output). Analytical geometry controls and independent checks of all twenty native frames/21 export and plotted samples pass. The moving basal-cap assumption is explicit; independent physical volume accuracy remains open.

- [x] Reproduce the upstream active-tension input error and verify corrected published-equation loads against two established integrators and a separate author implementation. Preserve original inputs and expose `--loading-profile published-ode`; the corrected coarse trajectory comparison still fails.

- [x] Run established native 0D and 1D solvers through Rust, retain inputs/logs/receipts, and compare parameter changes.
- [x] Deliver one-command synthetic circulation experiments with an offline result index and 1D endpoint plots.
- [x] Independently check cycle/balance arithmetic, artifact hashes and the numerical values embedded in the 1D plot.
- [ ] Visually verify the new workbench and publish supported-platform binaries. Local execution is verified; a downloadable cross-platform release is not delivered.
- [x] Execute the pinned external 3D FSI pipe through a [native Rust runner](svmultiphysics-native-pipe.md), after correcting runtime relocation and home lookup.
- [x] Reproduce that bounded 3D benchmark with a [source-matched native build](svmultiphysics-source-build.md): geometry, displacement, pressure, velocity and output-time checks pass their original gates. Build/run records are linked. The earlier image-based failure remains recorded.
- [x] Deliver a [native static 3D solid feature](native-solid.md) for supplied tetrahedral meshes, explicit fixed faces and SI surface loads, with an offline deformation view. Five analytical traction controls pass displacement, reconstructed stress, energy and force gates; visual review and cardiac tissue models remain open.
- [x] Add a Rust [pressure-cylinder generator and non-affine refinement check](native-solid-cylinder.md). The original three-mesh study fails stress accuracy; a predeclared finer study passes unchanged displacement, stress, energy and force gates. General nonlinear tissue validation, broader geometry acceptance and visual review remain open.
- [x] Deliver a [native passive LV example](svmultiphysics-lv.md) with bundled public inputs and an offline five-frame deformation view. The source-pinned NeoHookean run passes all eight upstream field gates and output time, with 0 / 21,630 failed components. This item accepts only the startup regression; broader nonlinear refinement, anisotropic/active tissue, anatomy and medical validation remain open.
- [x] Deliver [one-second LV inflation experiments](lv-inflation.md) with Rust pressure/stiffness/time-step controls and twenty-frame reports. Native residual and run-integrity checks pass on four time grids and two parameter examples. **Both temporal studies fail**; velocity differences remain 30.5% on the finer pair. This feature is an unvalidated research experiment runner.
- [x] Add [native LV/circulation coupling](lv-coupling.md) through Rust: the three-step upstream case passes all eight reference fields and independent instantaneous 3D wall-flow / 0D circuit-balance checks. Three initial linear-solver warnings are retained. Full-cycle coupling and refinement remain open.
- [x] Deliver [one-second coupled LV filling](lv-filling.md) with source-pressure/resistance controls, twenty-frame reports and all native steps retained. Three time grids and two controls run without linear warnings; independent interface/volume checks pass. Four of five temporal checks pass; velocity reduction 0.706 exceeds the declared 0.70 limit, so temporal acceptance remains failed.
- [x] Reproduce thirteen fields in three native TTP/active-stress slab startups and independently check the local Regazzoni active-tension model at every node. This is [verification work](native-electromechanics-assessment.md); structural nonlinear stopping remains failed, and no general electromechanics adapter is accepted.
- [x] Measure the native structural stopping behavior with a separately identified observation-only build: three pristine-output parity checks, an observation-switch control and three tighter solves. Preserve failed convergence gates and distinguish iteration exhaustion from physical acceptance.
- [x] Deliver a bounded Rust [activation-experiment interface](activation-slab.md) with native model/duration selection, electrical/active-tissue fields and explicit convergence status. Original failed stopping checks remain visible; this feature does not accept predictive contraction dynamics.
- [x] Compare the native TTP cell equations and 500 ms trajectories with a separate CEPS reference, and expose the existing ionic integration step. The 0.01 ms default passes the scoped cell comparison; tissue propagation and structural convergence remain open.
- [ ] Resolve the retained LV temporal failures and complete spatial/dynamic validation before accepting predictive heart mechanics.
- [ ] Extend 3D acceptance to refinement/conservation checks, anatomical cases, full coupled cardiac cycles and a matched Heart comparison.
- [ ] Establish justified anatomy, tissue properties and physiological loads for image-derived simulation. The human MRI unit-load control passes numerical checks with assumed supports/material; the earlier preclinical mesh remains a failed mechanics case.
- [ ] Complete matched patient imaging/measurement workflows, coupled heart physics and validation for each medical use.

| Module | Current delivery | What is still missing |
| --- | --- | --- |
| Imaging | Private exam/anatomy APIs accept DICOM and aligned scalar labelmaps with versioned artifacts and caller review. A local CT/MR [DICOM viewer](dicom-viewer.md) produces slice views and a sampled 3D preview, exports volumes to NRRD, creates a [seeded research mask](dicom-segmentation.md), and [imports aligned scalar labelmaps](dicom-labelmap.md). | Browser interaction and downstream-tool verification, broader scan compatibility, robust anatomy-specific segmentation and clinical validation. |
| Active tissue | The Rust [active-LV command](active-lv-benchmark.md) executes one-second prescribed-tension/pressure experiments on published anisotropic ventricular tissue. A Rust [native activation experiment](activation-slab.md) selects three established active-stress models, runs 1–20 ms on a fixed TTP/anisotropic slab and reports voltage, calcium, tension, deformation and numerical status. | Accepted slab structural stopping, independent propagation/contraction accuracy, refinement, active LV/electrical/circulation connection and reviewed anatomy. |
| Circulation | Local Rust runners use the established [svZeroDSolver for 0D circuits](svzerod-cli.md) and [svOneDSolver for 1D vascular networks](svoned-cli.md). It compares runs and supplied measurements, performs a [bounded one- or two-parameter grid fit with multiple observation fields and optional separate comparisons](svzerod-fit.md), and can prepare a [simplified vessel resistance from surface sections](surface-vessel-case.md). A synthetic four-chamber example runs for 30 cycles. | Visual verification of plots, a full case editor, verified units and model parameters, patient-specific calibration and independent clinical validation. |
| 1D and 3D physics | A [source-matched native svMultiPhysics build](svmultiphysics-source-build.md) reproduces one five-step 3D FSI regression. The [native solid command](native-solid.md) accepts tetrahedral volumes with separately constrained components, SI elastic properties, fixed boundary faces and normal traction, and reports displacement. A [pinned passive NeoHookean LV command](svmultiphysics-lv.md) reproduces eight upstream fields and presents five deformation frames. [Inflation experiments](lv-inflation.md) run complete prescribed ramps with explicit pressure/stiffness controls, with failed temporal acceptance retained. [Native LV/circulation coupling](lv-coupling.md) reproduces a three-step mechanics–circuit startup with checked interface flow. The [active-LV feature](active-lv-benchmark.md) runs a complete one-second anisotropic prescribed-tension/pressure experiment, with failed independent accuracy retained. Research solvers also include activation-driven previews. | Reviewed anatomical boundary labels and calibrated material/load choices, successful image-derived mechanics, nonlinear refinement, robust full-cycle coupling, complete heart mechanics/electrical interaction and validation for medical applications. |

A [review of an external reduced-order workflow](external-rom-assessment.md) identifies a possible route to branched image-derived networks; it has not yet been run or integrated.

A [published mouse pressure–volume pilot](colebank-mouse-reference.md) runs a simplified LV–aorta model through svZeroDSolver. A subsequent [three-channel fit](colebank-mouse-fit.md) reduces error on previously inspected later cycles from the same animal. Both are animal research comparisons, not independent-patient or clinical validation.

A [human 4D-flow MRI-derived pilot](human-4d-flow-circulation.md) uses published processed valve flow as a boundary for the existing 0D solver and compares its output to ascending-aortic flow from the same acquisition. This is a single, simplified research case; raw MRI, image-to-model generation and independent clinical validation remain unavailable.

A [fixed ten-case follow-up](human-flow-cohort.md) completed six subjects under the pilot's inlet-discontinuity limit. A subsequent sensitivity study ran all ten with either the measured discontinuities or an explicit symmetric endpoint closure; the closure reduced the observed cycle-boundary differences, but is an unvalidated preprocessing assumption. Both comparisons use measurements from the same acquisition and do not establish clinical accuracy.

The same [pilot notes](human-4d-flow-circulation.md#candidate-for-image-to-flow-work) identify a separate research dataset with matched anatomy and phase-contrast images as a candidate for the next integration step. It has not yet been downloaded or tested, and its noncommercial terms limit reuse.

A [limited FDA nozzle inlet comparison](fda-nozzle-inlet-piv.md) exercises the voxel flow model against measured laboratory profiles. A [wall-mask control](fda-nozzle-voxel-wall-diagnostic.md) identifies rasterization sensitivity, but the non-monotonic grid result remains unresolved; this idealized periodic inlet tube is not a full nozzle or clinical validation.

A [published laboratory pressure-and-flow dataset](macsim-reference-assessment.md) is a candidate for a peripheral-vessel benchmark. Its download was blocked in this environment, and no comparison has been run; matching its measurement locations and boundary conditions is still required.

The imaging and circulation modules are research previews. The exam API connects a controlled public-human exam-to-native path using externally prepared anatomy/mesh and assumed loads/materials; a general, physiologically justified patient workflow remains unfinished. These modules must not be used for diagnosis or treatment. Prefer mature solvers where they meet a module's needs; custom numerical components and integrations remain subject to comparison and validation.

## First module: DICOM viewer

The standalone Rust [DICOM viewer](dicom-viewer.md) opens a CT or MR series and creates an offline browser view with slice navigation and a rotatable, thresholded 3D preview. A single file missing spatial geometry opens as a frame sequence with 3D disabled. Build the executable and try it without patient data:

```sh
cargo build --release -p hemo-viewer --locked
./target/release/hemo-viewer --demo --output /tmp/heart-viewer-demo.html
```

Open the generated file in a browser. To use a DICOM series, see the [viewer instructions](dicom-viewer.md#view-a-dicom-series). The viewer is a research preview and is not for clinical use; exported HTML contains image data.

First-module status:

- [x] Load a public 107-slice CT series at 512 × 512 resolution and check its displayed values against a separate decoder.
- [x] Load one [preclinical cardiac MRI phase](dicom-mri-geometry-rounding.md) with bounded slice-origin rounding and report the affine-fit residual. Its public contour-derived mask imports, but coarse volume meshing failed; anatomical and clinical validation remain open.
- [x] Convert that surface through a [separate TetGen research workflow](tetgen-preclinical-probe.md) into a geometrically admitted volume after explicit image-grid conditioning. The mesh exceeds preview-runner limits; source anatomy and mechanics remain unvalidated.
- [x] Generate an offline slice viewer and sampled 3D intensity preview without requiring Python.
- [x] Build a standalone executable with a synthetic demo and command-line help; it does not need Rust at runtime.
- [ ] Provide verified, downloadable binaries for supported platforms.
- [ ] Run and visually check the Windows build on Windows. A local x86-64 cross-build succeeded; Wine could not start in the build sandbox.
- [x] Discover and select CT or MR series from nested DICOM exports using the [command-line workflow](dicom-viewer.md#view-a-dicom-series).
- [x] Export full spatial DICOM volumes to [NRRD](dicom-viewer.md#export-a-volume-for-other-imaging-tools), preserving BIPED patient geometry and decoded values; 3D Slicer interoperability still needs direct verification.
- [x] Carry MONOCHROME1/2 polarity into slice display; windowing remains a simple manual research preview.
- [x] Limit the 3D preview to a user-selected region, with an outline on crossing slices; numeric extraction is tested, but browser interaction remains unverified.
- [x] Derive approximate patient-direction cues for BIPED geometry; visual and clinical verification remain open.
- [ ] Visually verify browser rendering and interaction, including on representative user-provided scans.
- [ ] Broaden DICOM compatibility and validation before considering clinical use.

## Implementation status

A checked item means that the described, bounded implementation and focused evidence exist; it does **not** mean that the full specification, general physical accuracy, or clinical use has been validated. Unchecked items identify work that remains open. The REST and MCP hosts are research interfaces, not a clinically validated or production-ready patient-specific system.

- [x] Core SI quantities, vascular geometry and spatial queries, bounded clinical/mesh/DICOM ingestion, and visualization exports. DICOM exam upload is available through `/v1/exams`; generic twin/MCP creation still uses prepared vascular inputs. See [geometry](geometry.md) and [IO formats](io-formats.md).
- [x] A standalone [DICOM viewer](dicom-viewer.md) provides offline slice navigation and a sampled, thresholded 3D preview, with frame-only fallback when one file lacks spatial geometry. It is separate from the simulation services and is not a diagnostic viewer.
- [x] A bounded [mask-to-tetrahedral-volume converter](mask-to-volume-cli.md) links a synthetic DICOM segmentation to the electrical and solid research runners and supports partial blocks on odd-sized grids. Its coarse path fails on the tested real contour mask; the separate external-mesher path admits a larger volume at the geometry layer. Patient-specific simulation and clinical validation remain open.
- [x] A synthetic [image-to-pressure mechanics workflow](image-pressure-workflow-cli.md) links mask, volume, activation, pressure scenarios and a case identity report. An initial lower-case energy-audit failure was addressed by a [material precision correction](image-pressure-energy-investigation.md); anatomy, real patient data and clinical validation remain open.
- [x] A synthetic [svZeroDSolver-to-image mechanics workflow](image-circulation-workflow-cli.md) reuses a four-chamber 0D output as a one-way load and checks its case identity. The geometry and unit mappings are illustrative; 3D cross-solver agreement and clinical validation remain open.
- [x] A Rust [local simulation runner](svzerod-cli.md) runs a trusted native svZeroDSolver executable, validates time-series output and retains a receipt and offline plot. The included synthetic four-chamber case reproduces a previously recorded external-solver CSV; the plot is not visually verified and this does not validate patient or clinical use.
- [x] Run one [human MRI-derived flow case](human-4d-flow-circulation.md) with the established 0D solver and report its same-acquisition downstream comparison and cycle-boundary error. Patient-image reconstruction, independent data and clinical validation remain open.
- [x] A [0D grid fit](svzerod-fit.md) runs the established solver against supplied observations and retains each candidate and score. A [joint synthetic example](svzerod-joint-fit-plan.md) exposes correlated parameter pairs that one field cannot distinguish, while a [two-field check](svzerod-multifield-fit-plan.md) selects the synthetic generating pair; patient calibration and statistical uncertainty intervals remain open.
- [x] A [synthetic DICOM-to-0D fit](imaging-to-multifield-fit.md) links a seeded or externally supplied aligned labelmap segmentation, prepared vessel case, two observation fields and external solver runs with checked file identities. It uses assumed units and synthetic data; an end-to-end patient workflow and clinical validation remain open. Imported VTP centerlines are now required and their selected path is replayed before fitting; see the [synthetic check](prepared-centerline-fit-plan.md).
- [x] A [one-command image-to-0D fitting workflow](image-fit-workflow-cli.md) composes vessel preparation, optional supplied inlet, bounded svZeroDSolver fitting and optional separately supplied holdout comparisons, with partial-failure records. It remains a synthetic research preview, not a patient or clinical workflow.
- [x] A [0D inlet importer](svzerod-inlet.md) supplies a caller-declared periodic flow waveform and retains its provenance through fitting. Its [synthetic end-to-end check](labelmap-flow-to-fit-plan.md) failed the predeclared first-cycle flow bound because of an observed startup mismatch; patient and clinical use remain open.
- [x] An explicit [endpoint-evaluation control](flow-endpoint-refinement-plan.md) satisfies the synthetic positive-time flow bound and shows decreasing final-cycle pressure error under refinement. Its coarse pressure check and the original default-integrator flow check remain failed; time-zero initialization and general accuracy remain open.
- [x] A [cardiac-cycle report](cardiac-cycle.md) exports explicitly selected 0D chamber pressure, volume and flow and computes sampled cycle summaries. The synthetic four-chamber output has an independent arithmetic check; its units and clinical meaning remain unverified.
- [x] A [cardiac volume-balance report](cardiac-balance.md) compares one selected inflow and outflow with chamber-volume change over a cycle, including local residuals. Its synthetic arithmetic is checked; field completeness, units and medical validity remain caller responsibilities.
- [x] A [1D solver runner](svoned-cli.md) executes supported legacy svOneDSolver cases and exports pressure, flow and area by segment, node and saved column. The bifurcation passes its bounded audit. The unmodified tube reaches expected endpoints but logs Newton failures and is rejected; see the correction in the runner documentation. This is not 3D flow or patient validation.
- [x] A [1D observation comparison](svoned-observations.md) compares one segment/node time series with supplied data using caller-asserted timing and unit transforms. A synthetic same-input waveform checks the arithmetic; independent measurements and clinical validation remain open.
- [x] A [1D inlet preparation command](svoned-inlet.md) applies a caller-supplied periodic flow waveform with explicit unit transforms and provenance. A synthetic run checks the applied waveform; measurement quality, independent validation and clinical use remain open.
- [x] A [1D RCR outlet preparation command](svoned-outlet.md) applies caller-supplied resistance, compliance and distal pressure to a selected branch, isolating shared tables. A synthetic solver comparison checks the branch edit; parameter estimation, uncertainty and clinical validation remain open.
- [x] A [synthetic DICOM-to-1D workflow](dicom-to-svoned.md) converts measured surface sections into either one equivalent straight vessel or a series retaining section areas for svOneDSolver, with explicit unit and boundary-condition assumptions. A steady synthetic section network passes bounded joint and mesh checks; it is not a patient-specific or clinically validated model.
- [x] The runner can [compare one simulation field with supplied observations](svzerod-cli.md#compare-a-run-with-observations), using explicit unit/time transforms, linear interpolation, optional observation standard deviations and retained provenance assertions. A synthetic R–RCR mathematical reference tests the workflow; independent patient measurements and clinical validation remain open.
- [x] A [surface-derived vessel case](surface-vessel-case.md) measures an explicitly selected section or multiple sections along a caller-supplied path, including an explicitly selected VTP centerline, then runs a circular-tube approximation with svZeroDSolver. Synthetic and public-surface checks pass; image-to-surface verification, realistic parameter estimation and patient validation remain open.
- [x] DICOM loading rejects inconsistent classic and enhanced temporal-position markers in the same stack. Absent markers remain allowed, and phase and other acquisition dimensions still require independent verification; see the [guard evidence](dicom-temporal-guard-plan.md).
- [x] A [seeded DICOM segmentation command](dicom-segmentation.md) writes a reviewable mask and surface; a synthetic demo continues through three measured sections to native svZeroDSolver. A [synthetic tilted CT phantom](ct-to-1d-phantom-plan.md) also exercises DICOM → seeded segmentation → section area → native 1D flow. Its predefined refinement gate fails for one threshold and remains open; a [grid-alignment follow-up](ct-phantom-grid-offset-plan.md) shows lower aggregate fine-grid error over nine selected offsets. Neither is patient validation.
- [x] An [external scalar-labelmap import](dicom-labelmap.md) compares its geometry with the DICOM grid and produces a surface for the solver path. Synthetic and public-image format checks pass; direct Slicer application testing and independently annotated anatomy remain open.
- [x] An explicit [polygonal lumen-section measurement](cross-section-area-plan.md) can supply noncircular areas to native 1D assembly with an in-memory source and plane record. Synthetic checks and a five-plane public-surface arithmetic comparison pass; durable provenance, segmentation uncertainty and patient validation remain open.
- [x] Native research callers can serialize and replay a [measured-area record](reference-area-manifest-plan.md) with asserted image-source context and an exact centerline digest. Replay also passes on six synthetic DICOM/segmentation scenarios. This is a partial provenance record, not an authenticated complete case or run manifest; clinical validation and quantified uncertainty remain open.
- [x] Bounded intervention revisions, including expansion, bypass and resection, with REST and MCP integration. Robustness and patient-specific validation remain open. See [interventions](interventions.md), [bypass](bypass-geometry.md), and [resection](resection-adapters.md).
- [x] 0D circuits, 1D vascular networks, and closed 0D/1D circulation connected to twin sessions and both API adapters. Evidence is scoped to the documented fixtures; see [coupling](coupling.md), [networks](networks.md), and [cardiac integration](cardiac-integration.md).
- [x] Native callers can examine [input-range sensitivity of cuff-based outlet estimates](rcr-input-ranges-plan.md). The ranges apply only to the current heuristic and caller-selected inputs; they are not clinical confidence intervals and are not yet connected to patient cases or service interfaces.
- [x] Session lifecycle, authenticated REST server, local stdio MCP server, streaming, and local storage of individual de-identified scientific cases. External dataset hosting and production identity/TLS provisioning remain open. See [API](api.md), [MCP](mcp.md), [lifecycle](lifecycle.md), and [data policy](data-policy.md).
- [x] Experimental 3D flow, field analysis and fluid–structure interaction (FSI) components, including CPU and optional Vulkan paths with bounded synthetic tests. These are research implementations with the limits below; see [direct flow](direct-flow-benchmark.md) and [volume fields](volume-fields.md).
- [x] Experimental [finite-strain solid](hyperelastic.md) with neo-Hookean/Miehe material, bounded static and dynamic solves, a [selected source-equation comparison](svmultiphysics-material-parity.md), and a [matching-interface FSI path](hyperelastic-matching-fsi.md) checked on synthetic cases, with an opt-in [extended iteration allowance](hyperelastic-fsi-extended-iterations.md), a [five-step Stokes sequence](hyperelastic-fsi-sequence.md), a [nonlinear-fluid sequence](hyperelastic-nonlinear-fsi-sequence.md), and a [circulation link with bounded matching-interface runs](hyperelastic-circulation.md). Owned retries reserve worst-case work on failure. [Structural](hyperelastic-dynamics-checkpoint.md) and [matching-interface circulation checkpoints](hyperelastic-circulation-checkpoint.md) support finite-strain restart. [Fixed-reference mortar runs](hyperelastic-mortar-circulation.md) connect nonmatching meshes with bounded work, retries and [checkpoints](hyperelastic-circulation-checkpoint.md). [Objective-transfer circulation runs](hyperelastic-objective-run.md) retain interface history across steps and support bounded continuation, retries and [checkpoints](hyperelastic-circulation-checkpoint.md). Separate [finite-strain objective midpoint runs](hyperelastic-objective-midpoint.md) support pressure-matched circulation, bounded continuation, retries and [checkpoints](hyperelastic-circulation-checkpoint.md).
- [x] Experimental [multisecant coupling update](multisecant-fsi.md), including an opt-in [filtered-history variant](filtered-multisecant.md) and bounded [cross-step history reuse](filtered-history-reuse.md), checked on stiff linear and bounded coupled fixtures. An earlier [full-pipe filtered trial](svmultiphysics-pipe-fsi-filtered-plan.md#observed-result) did not converge; both arms of the [cross-step pipe comparison](filtered-history-pipe-plan.md#interrupted-partial-results) were interrupted after one step each, which passed independent solid, flux, continuity and momentum checks. General FSI accuracy remains open.
- [x] Synthetic [finite-strain hydrostatic initialization](hyperelastic-hydrostatic.md) for matching, fixed-mortar and objective interfaces, with independent solid-equilibrium reassembly. A separate [32-step accelerated 0D activation run](hyperelastic-active-cycle-plan.md#observed-result) with a passive 3D wall passed its discrete solid, flow and circulation audits; it does not establish physiological or external-solver accuracy.
- [x] A [finite-strain time-step comparison](hyperelastic-cycle-refinement-plan.md#observed-result) passed its shared-time reduction checks on the synthetic passive-wall fixture; solid and wall velocity remained sensitive to time step.
- [x] Experimental [prescribed fiber stress in static finite-strain mechanics](active-fiber-stress.md), with a consistent tangent and synthetic contraction checks.
- [x] Experimental [prescribed time-varying fiber stress in finite-strain dynamics](active-fiber-dynamics.md), with separate approximate active-work accounting and single-element checks.
- [x] Experimental [tetrahedral electrical activation](electrophysiology.md) with reduced reaction–diffusion kinetics, synthetic propagation, repeat-crossing detection and a prescribed activation-to-tension bridge. Human ionic models, physiological repolarization, external cardiac solver agreement and clinical validation remain open.
- [x] A [bounded electrical mesh runner](electrical-cli.md) runs the experimental BR77 tissue model on a caller-supplied tetrahedral VTU, lets callers select CellML or CEPS-rounded gate rates, and exports activation and probe traces. A synthetic slab matches the previous Heart fixture; no independent tissue-solver or clinical validation has been completed.
- [x] An experimental [electrical-to-static-mechanics runner](electrical-mechanics-cli.md) calculates a single activation-driven solid equilibrium from a completed electrical run. Its synthetic tests do not establish realistic electromechanics; two-way coupling remains open.
- [x] A [dynamic activation-driven solid runner](electrical-dynamics-cli.md) exports time-varying displacement and diagnostics. Its synthetic slab study includes an [independent energy and work reassembly](electrical-dynamics-energy-plan.md) and assumes no reactivation beyond the electrical run; physiology, general convergence and clinical use remain unvalidated.
- [x] The dynamic solid runner accepts [prescribed reference-surface traction](electrical-dynamics-cli.md#optional-reference-surface-traction), with an independent synthetic force/work audit. Its initial loaded time-step sensitivity gate failed; an informed [finer full-interval comparison](electrical-dynamics-traction-full-refinement.md) passes its declared saved-field checks. This is not follower pressure or circulation coupling.
- [x] A [one-way 0D pressure replay](circulation-electrical-mechanics-cli.md) drives the experimental active solid from a recorded svZeroDSolver run with explicit unit and phase assertions. Synthetic source-to-force and energy checks pass; physiological units, heart anatomy and two-way feedback remain open.
- [x] A [pressure time-series input](measured-pressure-mechanics-cli.md) drives the same experimental solid with explicit unit, phase and provenance assertions. Source standard deviations are recorded, and optional [coherent-shift scenarios](measured-pressure-sensitivity-cli.md) compare their selected effects; they are not confidence intervals or a clinically validated patient-data workflow.
- [x] The [FDA 3D monodomain exact-solution case](fda-monodomain-3d-plan.md#observed-result) passed declared combined-refinement checks using a test-harness cell model and general diffusion tensors. A [separated study](fda-monodomain-refinement-plan.md#observed-results) also passed its voltage-rate and temporal-difference gates. Limiting asymptotic order, human cardiac ionic models, external solver agreement and clinical validation remain open.
- [x] An experimental [Beeler–Reuter mammalian ventricular cell](beeler-reuter-plan.md#follow-up-result-and-reproduction) agrees with a generated CellML reference for one refined pacing protocol. Its original coarser Euler step failed the voltage gate. A [tetrahedral tissue path](beeler-reuter-tissue-plan.md#observed-results) passes uniform-cell and synthetic wave tests; human calibration, external tissue-solver agreement and clinical validation remain open.
- [x] A reusable one-way [electrical-to-FSI/circulation trial](electrophysiology.md#reusable-one-way-coupled-trial) has passed a synthetic two-step continuation and rollback checks. Automated multi-cycle runs, checkpoints, two-way electromechanics and physiological validation remain open.
- [x] A synthetic [active-fiber FSI step and continuation](active-fiber-fsi.md) with a matching interface, active-work accounting and an independent solid audit.
- [x] A synthetic two-step [active-fiber FSI and 0D/1D circulation trial](active-fiber-circulation.md), with an inactive-wall control and scoped independent checks.
- [x] A bounded active FSI/circulation multi-step runner, checked against the manual two-step sequence.
- [x] One [16-step synthetic active-wall period](active-matching-cycle-grid2-plan.md#observed-result) completed with scoped independent physics, solid and discrete network audits. Earlier one-cell attempts failed; an [instrumented replay](active-cycle-matrix-diagnostic.md) found a pressure null mode and incompatible right-hand side in that system.
- [ ] Establish spatial and temporal accuracy, periodic convergence, objective interfaces, restart, external-solver agreement, anatomical models and physiological behavior for the active-wall path.
- [x] Experimental [P2 fluid warm start](p2-warm-start.md) for backward-Euler Stokes and finite-strain matching-interface coupling, checked on bounded synthetic cases. General speedup is not established.
- [x] Experimental [ALE backflow stabilization](p2-backflow-plan.md) for selected P2 traction faces, with bounded fixed, translating-mesh, midpoint, FSI and fluid-checkpoint tests. A [backflow-enabled pipe sequence](svmultiphysics-pipe-backflow-plan.md) was interrupted after one solver-accepted step; its independent continuity audit failed although solid, flux and momentum checks passed.
- [ ] Run and independently audit the [continuity-gated nonlinear backflow pipe protocol](backflow-continuity-plan.md). Its full-mesh preflight passed, but the 7,200-second coupled run timed out during iteration 29 of the first step; no step was accepted or available for audit.
- [x] Optional [row-wise weak-continuity acceptance](p2-weak-continuity.md) for P2 fluid solves, with transactional rejection and checkpoint configuration binding. The earlier FSI runs do not enable it; [tighter fixed-wall controls](pipe-continuity-control-plan.md) passed continuity, flux and momentum checks and produced identical fields.
- [x] A [moving-wall continuity-gated FSI configuration](pipe-fsi-continuity-plan.md#observed-third-step) combines the tighter fluid solve with the strict coupling limit. Its first three steps passed independent displacement, solid, interface, flux, continuity and momentum checks; the sequence was interrupted during step four.
- [x] Reproduced a published [svZeroDSolver R–RCR case](svzerod-rcr-comparison.md) and compared Heart and the external solver with an exact solution over four time resolutions. This covers one synthetic 0D model, not 3D or clinical validation.
- [x] An experimental local [svZeroDSolver research backend](svzerod-research-backend.md) runs caller-supplied circuits with bounded subprocess resources and recorded input provenance. Synthetic R–RCR and four-chamber regression checks pass; patient-data handling and integration with Heart's services and coupled solvers remain open.
- [x] Built the upstream [native coupling interface](svzerod-native-interface-plan.md) and tested state-and-derivative restoration across two synthetic RCR windows against an analytic reference. A separate experimental [single-port 1D exchange](svzerod-rcr-transaction-plan.md) passed bounded synthetic windows, rollback checks and a short fixed-mesh temporal comparison; spatial convergence, general rollback, 3D coupling and clinical validation remain open.
- [x] A [prescribed-inlet 1D pulse coupled to the external RCR](svzerod-multiport-pulse-plan.md) completed 800 synthetic windows with independently checked port and volume balances after two earlier configurations failed. This single fixed-mesh cycle is not a convergence, periodicity or clinical validation.
- [x] A [full-pulse refinement study](svzerod-multiport-refinement-plan.md) passed common-time flow, capacitor-pressure and vessel-volume difference gates for three time steps and a combined mesh/1D-time refinement. Isolated spatial accuracy, periodicity, interior-field convergence and clinical validation remain open.
- [x] A [documented svOneDSolver tube–RCR case](svoned-rcr-steady-comparison-plan.md) passed full-profile quasi-steady pressure and flow comparison after correcting an initial wall-stiffness mapping error. Pulsatile agreement, the differing wall laws, anatomical cases and clinical validation remain open.
- [x] An initially resting [synthetic tube pulse comparison](svoned-pulse-comparison-plan.md) passed pressure and flow gates at 200 cells and 1600 upstream steps. Coarser controls failed pressure; finer stabilized upstream steps produced NaNs, while one [non-stabilized, tighter-tolerance control](svoned-small-step-diagnostic-plan.md) passed selected time-grid, profile and endpoint-balance checks. General transient stability and accuracy remain open.
- [x] A [linearized distributed-wave reference](svoned-pulse-linear-reference-plan.md) passed declared inversion checks and a 60-point comparison with Heart and svOneDSolver for the synthetic pulse. It does not resolve the full-profile mesh failures or establish clinical validity.
- [x] A [full-profile linearized cell-average reference](svoned-pulse-linear-full-profile-plan.md) meets its refined inversion and independent integration checks; sampled Heart and svOneDSolver profile errors meet the declared 0.5 Pa bound. The original stricter Heart mesh-sensitivity gates still fail.
- [ ] Resolve the synthetic tube pulse's [default Heart pressure refinement failures](svoned-pulse-space-refinement-plan.md). The 100→200 and 200→400 default comparisons exceed the declared pressure bound, as do [reduced-CFL controls](svoned-pulse-heart-cfl-plan.md); two [opt-in schemes](svoned-pulse-heart-scheme-plan.md) also fail at least one bound. The informed [400→800 study](svoned-pulse-800-refinement-plan.md#observed-results) also fails: 0.10519 Pa against 0.1 Pa. [Experimental flow-boundary extrapolation](svoned-pulse-flow-boundary-plan.md#observed-results) reduces the smooth-pulse mesh difference but leaves all three triangular-pulse pressure checks failed.
- [x] An experimental [WENO-Z finite-volume reconstruction](svoned-pulse-wenoz-plan.md#observed-results), with extrapolated flow boundaries, passes the declared mesh, time-step, balance and sampled reference checks for both synthetic pulses. Smooth-pulse mesh differences are larger than with the earlier MacCormack boundary experiment; the default and earlier failures remain unchanged. General network, patient and clinical validation remain open.
- [x] An [upstream svOneDSolver aortic-bifurcation RCR case](svoned-bifurcation-rcr-plan.md#observed-results) reproduces all 13 upstream assertions; Heart passes the declared network, grid/time sensitivity, balance and final-cycle profile comparisons on the same published-model-inspired inputs. The remaining pressure difference and distinct wall laws are documented; exact reproduction of the paper's full setup, general networks and clinical use remain unvalidated.
- [x] An experimental [Olufsen tube-law intervention](svoned-bifurcation-olufsen-plan.md#observed-results) reduces the finest-grid maximum final-cycle pressure difference in that bifurcation from 401 Pa to 188 Pa while passing its declared checks. The remaining offset does not diminish monotonically across the tested grids; solver equations, patient accuracy and clinical use remain open.
- [x] An informed [native refinement and Heart sensitivity study](svoned-bifurcation-advection-plan.md#observed-results) finds a 14.99 Pa maximum final-cycle pressure difference between Heart at 160 cells per vessel and a qualified non-stabilized native control; the last native time-step change is 11.08 Pa. Three stabilized refinements fail with negative areas and the advective-correction hypothesis fails. General solver robustness and clinical validation remain open.
- [ ] Resolve the [svOneDSolver native rollback failure](svoned-native-rollback-plan.md): resetting its public solution vector did not reproduce a two-substep RCR baseline, and a one-substep control returned success despite logged Newton nonconvergence. A resistance control passed; coupled production integration remains blocked on full-state recovery and reliable convergence reporting.
- [x] An experimental [fresh-process replay workaround](svoned-fresh-replay-plan.md) passed reject/retry and committed-history checks for that one synthetic RCR fixture. It is bounded, requires an exact fixture, and is not a general coupled or medical backend.
- [x] A separate [local native RCR checkpoint patch](svoned-rcr-checkpoint-plan.md) reproduced four fresh-run windows after repeated rejected trials and returned an error for the known nonconvergent case. It covers only one conservative RCR configuration and is not a general checkpoint or medical backend.
- [x] An experimental [transactional worker](svoned-rcr-transactional-plan.md) uses that patch for three exact synthetic fixtures, preserving committed state across rejected and failed trials. General models, durable recovery, broader convergence reporting and medical use remain open.
- [x] A [synthetic compliant reservoir coupled to external svOneDSolver](svoned-reservoir-coupling-plan.md) completed one 100-window pulse and passed endpoint-based balance checks; its first 32 states matched an independent unpatched solver replay. This is not a full heart or medical validation.
- [x] A [fixed-mesh temporal comparison](svoned-reservoir-temporal-refinement-plan.md) passed its selected three-grid differences and endpoint-balance gates, with independent replay of 32 states per grid. This does not establish spatial convergence or clinical accuracy.
- [ ] Resolve the [tight valve-tolerance failure](svoned-reservoir-temporal-refinement-plan.md#observed-results): the finer-grid control stopped in its second window, so full-cycle sensitivity to the original interface tolerance remains unknown.
- [x] A separate [tighter native-and-interface tolerance control](svoned-reservoir-native-tolerance-plan.md) completed 400 synthetic windows, passed the declared full-cycle comparison and matched 32 unpatched replay states. Both tolerances changed; the original failed control and broader convergence questions remain open.
- [ ] Resolve the [quasi-rigid coupled startup failure](svoned-reservoir-coupling-plan.md#initial-failure-and-prospective-residual-diagnostic). Native Newton convergence failed in the first window, including with a more accurate standalone pressure expression; the separate compliant-wall result does not reverse those failures.
- [x] Compared the published [svZeroDSolver four-chamber final cycle](svzerod-four-chamber-periodic-plan.md) with warm-started Heart runs. The original grid differed by up to 2.10% of the affected field's peak; the refined external grid passed the declared 2% bound at 0.775%. This does not reproduce the original 30-cycle startup or establish clinical accuracy. A separate [matched-initialization control](svzerod-four-chamber-matched-plan.md) also passed.
- [ ] Resolve the published-grid [30-cycle comparison failure](svzerod-four-chamber-30-cycle-plan.md): after matching derived dynamic initial states, the final mitral-flow difference was 2.1001% against a 2% limit, and the solvers' initial algebraic fields were not equal. [Stage comparisons](svzerod-four-chamber-startup-stage-plan.md) and an [initializer replay](svzerod-four-chamber-initializer-replay-plan.md) explain aspects of these differences, but do not change the failed endpoint gate or make the initial states equal.
- [x] Compared an [asymmetric two-chamber control](asymmetric-chamber-plan.md) with svZeroDSolver and a separately refined reference. This synthetic check does not establish whole-heart or clinical accuracy.
- [x] Checked a [0D inertial-flow circuit](inertial-circuit-plan.md) and [resistive branch junction](inertial-junction-plan.md) against analytic and synthetic svZeroDSolver controls. Full compliant vessels, the published topology, multiscale coupling and clinical validation remain open.
- [ ] Resolve the [synthetic chamber–valve cross-solver disagreement](svzerod-chamber-valve-plan.md#observed-comparison): Heart and a refined reduced reference agreed, but svZeroDSolver's default output failed the predeclared flow-error limit. A [stage diagnostic](svzerod-valve-stage-plan.md#observed-result) explains an endpoint constraint difference for this case; a finer endpoint-stage control passed a separate declared refinement check without changing the original failure.
- [x] Reproduce the unchanged pinned svMultiPhysics pipe with a [source-matched native build and Rust runner](svmultiphysics-source-build.md), retaining exact inputs, source/build/run records, logs and output. All three field gates and output time pass for this five-step regression. The previous image-based attempt remains failed; the separate Docker path, general physical accuracy and matched Heart comparisons remain open.
- [ ] Complete a matched external cardiac-suite comparison and assess monolithic coupling on the same acceptance gates. The [external review](external-fsi-comparison.md#additional-cardiac-suite-reference-ambit) identifies Ambit FSI–0D and chamber tests and records model differences; neither has been reproduced here. A [retrospective pipe-field diagnostic](svmultiphysics-pipe-exploratory-comparison-plan.md) compares the independently failed Heart trace with stored upstream fields; setup mismatches and missing reference time metadata prevent interpreting it as validation.
- [x] One [converted-pipe finite-strain FSI step](svmultiphysics-pipe-fsi-warm-80-plan.md#observed-result) accepted after 51 iterations and independently checked for solid and interface consistency. Source units, refinement, external solver agreement, and clinical validation remain open.
- [x] A separate [strict-tolerance pipe configuration](svmultiphysics-pipe-strict-plan.md#observed-first-step) aligns the solver's displacement stopping limit with the independent audit. Its first three steps passed displacement, solid, interface, flux and momentum checks, but each failed the independent row-wise continuity check; the solver later accepted step four, which also failed continuity; the sequence was interrupted.
- [x] Experimental small-strain objective midpoint FSI coupled to circulation, with bounded multi-step runs, retry, checkpoint/restart, and an optional pressure-iterate convergence check. The checkpoint checksum detects accidental corruption; storage authentication, rollback protection and solver-build binding remain the caller's responsibility. See [midpoint stage and checkpoint](objective-midpoint-stage.md).
- [ ] Accept general unsteady 3D flow and coupled FSI physics across geometry, spatial and temporal refinements. The midpoint baseline failed its fluid velocity and pressure refinement gates; tighter coupling passed the velocity gate but failed pressure refinement and pressure sensitivity. Tightening the fluid linear-solver target did not resolve that pressure failure. A subsequent tighter-coupling study passed pressure refinement but failed pressure sensitivity. The [pressure-iterate study](objective-midpoint-pressure-iteration.md) also failed overall. A follow-up [pressure-tail diagnostic](objective-midpoint-pressure-tail.md) passed its selected refinement and sensitivity checks at tighter limits on the same synthetic fixture, but does not reverse the earlier failures or establish a root cause. An [optional two-stage pressure estimate](objective-midpoint-pressure-estimate.md) has lower stopping-threshold sensitivity but larger adjacent timestep differences on an archived fixture; it does not replace accepted solver state or establish accuracy. A [manufactured pressure comparison](midpoint-pressure-manufactured.md) found the recursive endpoint more accurate in every tested static-mesh case. A [coupled cubic-ramp comparison](objective-midpoint-cubic-pressure.md) passed its scoped indicators, but stage-based estimates had much larger absolute timestep differences. A [moving-mesh manufactured reference](midpoint-moving-pressure.md) passed its consistency checks and found a geometry-related pressure offset in that fixture; it does not resolve the FSI gates. See also the [baseline](objective-midpoint-temporal.md), [coupling-tolerance study](objective-midpoint-tolerance.md), [linear-solver control](objective-midpoint-algebraic.md), and [tighter-coupling study](objective-midpoint-tight-coupling.md). The separate [direct-flow benchmark](direct-flow-benchmark.md) also has a failed pressure-refinement gate.
- [x] Stateless synthetic 0D circuit comparison via REST and MCP, with bounded numerical results. This does not create a twin or retained case; see the [REST contract](circuit-http.md) and [MCP contract](circuit-mcp.md).
- [x] Experimental native [0D/1D repair comparison](repair-comparisons.md) with isolated baseline and candidate scenarios and matched external terminals. An optional owner-scoped native session path retains two de-identified cases with a separate acknowledgment and permits repeatable result retrieval until explicit release, session closure or process restart; hosts can opt into [private pair recovery](comparison-journal.md#optional-host-startup).
- [x] Expose the managed repair comparison through REST with a separate disclosure, owner-scoped result access and retention retry. The existing synthetic circuit comparison is a separate, stateless workflow; see the [REST contract](api.md#managed-repair-comparisons).
- [x] Expose the managed repair comparison through MCP with separate disclosure, owner-scoped status, cancellation, result pages and retention retry. See the [MCP contract](mcp.md#managed-repair-comparisons).
- [x] Expose saved 0D/1D comparison scenario frames through REST and MCP, paginated by branch and circuit compartment. These are research traces, not 3D fields or clinical validation.
- [ ] Extend repair comparisons with uncertainty analysis, broader boundary assumptions, 3D/FSI scenarios and independent validation. Native, REST and MCP callers can run a bounded [owner-scoped study](managed-study.md) with a separate disclosure and recover its private journal; REST and MCP support prescribed-boundary and closed-circuit variations, configuration export and reapplication, and an optional exact-anatomy check. Native, REST and MCP callers can analyze [explicit discrete scenario probabilities](discrete-study-uncertainty.md); broader uncertainty, server-persisted assumptions and independent validation remain open. See [matched assumption scenarios](repair-comparisons.md#matched-assumption-scenarios).
- [x] Compare an isolated ventricular cell with a [CEPS-distributed reference trace](ceps-br77-cell-reference.md), and provide an opt-in matching three rounded gate-rate terms. The external CEPS tissue solver has not been run; clinical validation remains open.
- [ ] Resolve the [Beeler–Reuter slab spatial-refinement failure](beeler-reuter-spatial-plan.md#initial-result-and-predeclared-projection-follow-up) and complete an [independent CEPS tissue comparison](ceps-br77-comparison.md). Both coarser nodal and volume-preserving stimulus studies failed their far-face point gates; a separate finer projected-source study passed. The [Heart trace fixture](br77-slab-traces-plan.md#observed-temporal-refinement-results) passed a two-time-step check on two meshes. A [source-informed stimulus mapping](ceps-stimulus-mapping-plan.md) and [candidate run package](ceps-br77-run-package-plan.md) are prepared, but no external tissue solver has been run.
- [ ] Establish whole-system accuracy and stability over anatomical geometries and full cardiac cycles, including the complete 3D/0D/1D and structural coupling, valves, tissue and electrophysiology required by the vision.
- [ ] Accept a trained 3D surrogate for pressure, velocity and wall shear on independent data. The documented coronary model fails transfer validation; see [coronary validation](coronary-velocity-gate.md) and the [surrogate contract](surrogate-3d.md).
- [ ] Validate patient-specific predictions against suitable physiological and clinical reference data, and complete the remaining production deployment, data hosting, licensing and governance work.

The detailed [implementation tracker](implementation-status.md) maps specification areas to their evidence, and the [current checkpoint](checkpoint-current.md) records research progress and remaining work. An [external FSI review](external-fsi-comparison.md) identifies a verified upstream reference and a [domain-aware node map](svmultiphysics-reference-node-map.md). Its [converted tetrahedral geometry](svmultiphysics-pipe-conversion.md) supports a fixed-wall fluid step and the independently checked coupled step above. A separate [fluid momentum audit](svmultiphysics-pipe-momentum-audit-plan.md) passed on the fixed-wall field. Earlier fixed, Aitken, and shorter multisecant trials failed their declared checks; their plans retain those outcomes. A [five-step pipe sequence](svmultiphysics-pipe-fsi-sequence-plan.md) passed solid, interface, flux and momentum checks for its first step, but a subsequently declared [weak continuity check](svmultiphysics-pipe-continuity-plan.md#observed-results) rejected all five saved steps. The solver completed all five, but the independent coupled audit rejected the displacement residuals for steps two through five against the stricter predeclared limit; the completed sequence fails independent acceptance. A [nonlinear-fluid pipe sequence](svmultiphysics-pipe-nonlinear-plan.md) was interrupted after one solver-accepted step; its independent continuity audit failed although solid, flux and momentum checks passed. [Comparison tooling](svmultiphysics-pipe-comparison.md) has synthetic guard tests, but matched physics and an actual cross-solver comparison remain open. [Numerical notes](numerics.md) describe equations, conventions, and test scope. A passing software test or fixture is not a claim of clinical predictive accuracy.

## Build and check

The workspace uses Rust 2024, requires Rust 1.88 or newer, and pins dependencies in `Cargo.lock`.

```sh
cargo test --workspace --locked
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo fmt --all -- --check
```

The default tests do not require an external service, model download or GPU; hardware GPU tests are ignored unless explicitly selected. WebSocket integration tests bind a loopback socket and require an environment that permits it. Optional features and hardware experiments are described in the relevant component documentation. The existing [GitHub Actions](https://github.com/lhemerly/heart/actions) workflow was disabled when checked on October 31, 2026; local results do not imply a hosted run has completed.

## Workspace modules

| Crate | Responsibility |
| --- | --- |
| `hemo-core` | SI quantities, physical models, boundary parameters and error types |
| `hemo-geom` | Surfaces, spatial queries, segmentation, geometry operations and centerlines |
| `hemo-io` | Bounded geometry and clinical input, field selection and visualization export |
| `hemo-viewer` | Standalone local DICOM slice and 3D preview |
| `hemo-exams` | Private owned exam storage and bounded volume-preview jobs |
| `hemo-sim` | Local research runner for trusted native svZeroDSolver 0D cases |
| `hemo-intervene` | Anatomy revisions and intervention operations |
| `hemo-solver-0d`, `hemo-solver-1d` | Lumped circuits and vascular wave networks |
| `hemo-solver-3d`, `hemo-mechanics` | Experimental 3D flow and structural mechanics |
| `hemo-electrophysiology` | Experimental reduced electrical activation and prescribed tension bridge |
| `hemo-fields`, `hemo-surrogate-3d` | Field and boundary metrics; experimental learned 3D models |
| `hemo-coupling` | Circulation, multiscale exchange and experimental fluid–structure coupling |
| `hemo-twin-state`, `hemo-lifecycle` | Twin state, sessions, checkpoints and recovery |
| `hemo-dataset` | De-identification and individual scientific case storage |
| `hemo-service`, `hemo-api`, `hemo-mcp` | Shared service and REST/MCP transports |
| `hemo-research` | Research tooling and experiments |

Public physical interfaces use SI quantities; research input formats may preserve source units until an explicit conversion. For route and protocol details, see the [REST contract](api.md), [OpenAPI contract](openapi.md), [streaming contract](streaming.md), and [MCP contract](mcp.md).
