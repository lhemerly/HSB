# Delivery assessment

Assessment as of November 2, 2026. The full medical heart-simulation suite is unfinished. Useful research modules can be delivered without waiting for every numerical experiment to succeed. The [circulation workbench](circulation-workbench.md), [active-LV contraction experiment](active-lv-benchmark.md) and [private exam API](exam-api.md) with the standalone [DICOM module](dicom-viewer.md) are usable research components. Feature delivery targets useful, reproducible workflows using established methods; exceeding the state of the art is not a release requirement. Accuracy claims still require their own evidence.

Current source also delivers corrected CT reconstruction-to-mesh-to-native API
controls with static linear/nonlinear mechanics, passive inertia and prescribed
active fiber stress. These pass independent balance/interface checks and owned
restart retrieval. The [periodic active profile](native-active-cycle.md) now adds
prescribed contraction and relaxation, eight nonlinear reference/refinement controls,
the synthetic API path and operator-configured time budgets. The complete MRI
control now passes 100 steps, 50 frames, independent numerical checks and all 65
model/run artifact downloads after restart. The
[external fiber proposal](native-fiber-proposals.md) also passes a separate short
MRI native/API control; automatic generation and anatomical fiber review remain open. The [v26 archive](linux-preview.md) now packages these
features with 45 native numerical controls and an owned cycle API/restart check;
patient physiology, electromechanical/valve/flow coupling and medical validation
remain unfinished.

| Area | Can be delivered now | Remaining acceptance work |
| --- | --- | --- |
| Circulation | Native svZeroDSolver 0D and svOneDSolver 1D runners; one-command synthetic experiments; parameter comparisons; bounded fitting; cycle/balance reports; offline plots; retained provenance. | Visual verification, supported binaries, verified units/model parameters, broader solver convergence and independent measurement comparisons. The 0D and 1D examples are separate. |
| Imaging | Rust DICOM loader, slice/3D intensity preview, NRRD export and aligned labelmap import. Real CT decoding, supplied expert human cine segmentation and native research controls have focused checks. The backend reconstruction API adds pretrained CT, short-axis cine MR and 3D whole-heart MR labels, region surfaces and immutable externally corrected revisions. | Broader scan compatibility, direct imaging-tool/browser interoperability and expert anatomical review; no complete patient workflow. |
| Volume preparation | Owned Rust API/workbench meshing through separately installed TetGen. The supplied human SC-N-03 segmentation produces a 33,349-vertex/117,008-tetrahedron mesh and completes a limited native static control. | Broader automatic-segmentation validation, independent anatomical review, justified materials/support/loads and predictive validation. The earlier larger SC-N-02 MRI mechanics failures remain retained. |
| 3D blood flow and mechanics | A [source-matched native svMultiPhysics build and Rust runner](svmultiphysics-source-build.md) passes the five-step FSI pipe regression. The [native static solid feature](native-solid.md) accepts explicit tetrahedral meshes, SI elastic properties, fixed faces and normal loads, with an offline deformation view. Five affine traction controls and a finer pressure-cylinder study pass scoped checks. A [fixed passive NeoHookean LV startup](svmultiphysics-lv.md) passes all eight upstream field/time gates and has an offline five-frame view. [One-second inflation experiments](lv-inflation.md) add pressure/stiffness controls and twenty-frame reports, while both temporal studies remain failed. A [native coupled LV startup](lv-coupling.md) also exchanges flow/pressure with svZeroDSolver. [Finite-pressure filling](lv-filling.md) runs one-second experiments and passes scoped interface/volume checks; velocity temporal reduction remains unaccepted. The [active-LV command](active-lv-benchmark.md) runs a full one-second prescribed-tension/pressure case with anisotropic tissue, fibers and Robin support; its independent displacement comparison fails. | Visual review, accepted temporal/spatial refinement and anisotropic/active tissue, anatomical boundary preparation, full cardiac cycles and a matched Heart comparison. Earlier image-based and custom FSI failures remain failed. |
| Electrical activation | A Rust [native activation experiment](activation-slab.md) with three mature active-stress models, 1–20 ms duration controls and voltage/calcium/tension/deformation reports with explicit failed stopping status. A [native assessment](native-electromechanics-assessment.md) reproduces thirteen startup fields and independently checks Regazzoni local tension. Synthetic Rust experiments, an isolated-cell comparison and a prepared CEPS package also exist. | Accepted native structural stopping and contraction transients; actual external CEPS tissue execution, spatial/temporal comparison, anatomical conductivities/fibers and electromechanical feedback. |
| Medical applications | Contracts, bounded research data ingestion and provenance mechanisms. | Matched imaging and physiology, independently justified patient parameters, prediction uncertainty, independent outcomes and validation for each intended use. No clinical application is accepted. |

## Current release priorities

The target user journey is an [exam-to-simulation backend](exam-to-simulation-api.md):
upload CT/MRI, inspect a 3D heart, review its modeling assumptions, run a native
simulation and inspect results. The private API/workbench now connects supplied
segmentation, owned meshing, explicit model setup and native static trials. The
SC-N-03 public human cine control completes this API-library workflow and passes
independent static balance checks, using supplied expert contours and arbitrary
numerical-test material/support/load assumptions. Its success does not erase the
earlier SC-N-02 failures. The verified [v25 archive](linux-preview.md) includes the three reconstruction
profiles and [passive finite-strain mechanics](native-passive-solid.md), with twelve
packaged analytical controls and a fresh nonlinear CT API trial on 763,223 tetrahedra.
Independent pressure/equilibrium checks and 67 restart downloads pass. Native
model environments, TetGen and the 3D solver remain external. Browser and network
acceptance remain open.

The delivery priority is the [complete reconstruction API](exam-reconstruction-api.md).
This repository supplies backend jobs and data contracts; visualization and label
editing are a separate project. Prediction, corrected immutable revisions and
pending-review anatomy selection are implemented. Verification covers the
synthetic lifecycle, published-model CT/cine MR/whole-heart MR controls and
corrected CT myocardium meshing through native static execution. Broader scan and
region coverage, independent anatomical accuracy, and reliable simulation meshes
across datasets remain open. Patient physiology, full beating-heart
interaction, GPU acceptance and intended-use medical validation remain
requirements of the full project.

The user accepts the current approximately 6–8% synthetic-LV displacement
agreement as useful for the first research release and requests GPU execution.
Preserve the original failed 5%/0.5 mm benchmark results. Further precision
refinement is optional follow-up for this preview; current work prioritizes the
exam-to-simulation API and a runnable modular package, with GPU execution pending
device access. Full coupled-heart, patient and
medical validation remain separate requirements of the full project.

The first GPU target is the established 3D mechanics backend. Reuse its PETSc
interface and an AMD-capable GPU backend, then compare the same CPU/GPU case.
Current GPU execution is blocked by device visibility: PCI sees the RX 6600 XT,
while this environment has neither `/dev/dri` nor `/dev/kfd`; Vulkan enumeration
fails and OpenCL lists no GPU. See the [preflight and integration status](gpu-execution.md).
The isolated PETSc/OpenCL native build and seven-field CPU startup check pass. The first PETSc CPU cycle was stopped after an iteration-cap mismatch produced linear warnings. The corrected 200-step CPU cycle now completes with all-step stopping/geometry checks and 1.68–2.15% probe errors; the original maximum-error gates still fail. Hardware execution remains unverified; no GPU simulation or speedup is claimed.

## Delivery order

- [x] Complete the public MRI one-second prescribed stress cycle through the owned API, including all-step force/inertia checks and full model/run restart retrieval. This uses synthetic uniform fibers and numerical assumptions.
- [x] Verify an external lifeX spatial fiber proposal on the unchanged MRI mesh and execute a short prescribed ramp through the relocated v26 runner.
- [ ] Integrate owned automatic fiber generation, explicit anatomical landmark review and field corrections; address vector-cancellation regions before anatomical use.

- [x] Add [image-derived passive transient mechanics](native-transient-solid.md) with explicit density/time/ramp inputs, scheduled D/V/A frames and owned restart retrieval. Eight modal controls and the corrected CT six-step force/inertia/kinematic/interface/API control pass. This is current source; v25 predates it. Physiological calibration and anatomical refinement remain open.

- [x] Extend the owned image-derived static API with explicit [neo-Hookean/ST91 mechanics](native-passive-solid.md) and follower pressure. Twelve analytical controls and corrected CT nonlinear equilibrium/interface/restart checks pass; patient calibration and anatomical mesh convergence remain open.

- [x] Deliver [owned native static-solid API jobs](exam-solid-api.md), immutable anatomy/review snapshots, versioned retained trials, cancellation, restart handling and private report/JSON/VTU retrieval. Synthetic native execution and independent balance pass; the supplied human SC-N-03 control also completes, while earlier MRI failures/cancellation remain explicit.
- [x] Implement the [exam-to-model-to-results workbench](workbench.md), owned study list, manual model forms, isolated 3D views and verified downloads; actual client-module/API/native and DOM checks pass.
- [ ] Verify the workbench in a real browser/network deployment and complete a supported public cardiac anatomy/measurement workflow.

- [x] Deliver [anatomy-linked native solid case preparation](anatomy-solid.md), with exact surface/volume correspondence, explicit loads/materials, per-component supports and cancellation/parent-lifetime controls. The full retained MRI mesh prepares; its native mechanics remains failed. The native exam API now exposes preparation, execution and failure artifacts.

- [x] Connect [anatomy import and caller review](exam-anatomy-api.md) to uploaded exams, with versioned private artifacts and public CT/preclinical MRI integration checks. Independent anatomical review and successful image-derived heart mechanics remain open.

- [x] Deliver the [private exam API](exam-api.md): authenticated DICOM upload, source/group metadata, background preview, owned HTML/NRRD retrieval, cancellation and deletion. A public 560 × 560 × 200 MRI passes the actual router/store journey; reviewed heart anatomy and patient-derived native simulation remain open.

- [x] Assemble a [local Linux preview](linux-preview.md) with current Rust tools, native 0D/1D solvers, launcher and mixed-LV inputs. Relocation, all 451 file identities, native six-stage circulation, independent cycle/balance and all 3,618 plotted 1D values pass. Public distribution and browser/platform review remain pending; native 3D stays external pending its dependency review.

- [x] Deliver the Rust [anisotropic active-LV contraction experiment](active-lv-benchmark.md): bundled original inputs, all eight startup gates reproduced, complete one-second default run, loading controls and twenty-frame report. All 200 native outputs match the separate development run; report values and all-step numerical/geometry checks pass.
- [ ] Resolve independent active-LV displacement accuracy: default 5 ms trace errors 8.94–9.75%, maximum differences 4.37–6.88 mm; both probes fail their unchanged comparison limits. The original finer run was stopped at 299 steps after confirming a loading-table error; its partial results remain retained. The research runner ships with this limitation.
- [x] Reuse the original upstream mixed displacement-pressure active LV, preserving its stabilization and material/loading parameters. All seven startup reference fields, native time and positive geometry pass. The corrected full cycle has 1.68–2.15% relative displacement error and 0.78–1.09 mm maximum differences, with all-step numerical/geometry checks passing. The unchanged maximum-error gate fails. The complete Rust/native run finishes in 3,147 s; all 200 native outputs match the development run byte for byte, and report/volume checks pass.
- [x] Add pressure–volume output and JSON/CSV export to the active-LV feature. A moving centroid-fan cap defines the basal closure; analytical geometry controls and independent native/report/plot checks pass. Physical volume and circulation-driven pumping remain unaccepted. A moving-cap flux diagnostic exposes substantial basal storage; active coupling needs an explicit relative-flow/storage contract.
- [x] Identify and reproduce the original active-tension table error. Add an explicit Rust profile using corrected published-equation loads, independently checked by DOP853, Radau and the separate author implementation. The corrected 5 ms full cycle completes with all-step numerical checks but still fails independent displacement limits (6.02–8.25%, 3.21–3.39 mm). The corrected 1 ms diagnostic stopped at 0.65 s as planned; errors at 0.60 s remain 2.99/3.22 mm. Time refinement alone does not resolve that observed relaxation discrepancy; original comparison limits remain unchanged. The completed upstream mixed displacement-pressure case improves trace agreement to 1.68–2.15%; maximum errors still fail the original 0.5 mm gate.
- [x] Consolidate the proven circulation commands into a single runnable feature with one result index, numerical reports and diagnostics.
- [x] Add 1D endpoint plots and independently compare their complete embedded values with solver output.
- [ ] Verify browser interaction and publish supported binaries with reproducible builds and complete distribution notices. Source functionality and local native execution are delivered; public binary distribution is pending.
- [x] Execute the unchanged pinned [svMultiPhysics pipe bundle](svmultiphysics-offline-bundle.md) locally through a native Rust runner after fixing runtime relocation. Preserve the failed reference comparison.
- [x] Build the pinned solver and VTK SDK sources, link the binary/build/run identities and pass the unchanged field/time gates for this five-step regression. Earlier failed results remain intact.
- [ ] Extend this bounded result through spatial/temporal refinement and conservation checks before claiming general 3D physical acceptance.
- [x] Add a native svMultiPhysics static-solid adapter with explicit boundaries, SI material/load units, retained outputs and an offline result view. Five affine analytical controls pass their fixed physical gates. This is a general input workflow with narrow observed numerical acceptance.
- [x] Run a [non-affine pressure-cylinder refinement](native-solid-cylinder.md) with the native adapter. Preserve the original n=2/4/8 stress failure; the predeclared n=4/8/16 follow-up passes unchanged limits. The generator is a Rust feature with a separate development audit.
- [x] Reproduce the pinned [passive NeoHookean LV startup](svmultiphysics-lv.md) through the shared Rust/native runner. All eight upstream field/time gates pass; bundled inputs and a five-frame offline deformation view are delivered. This is one fixed idealized case, not a general nonlinear patient workflow.
- [x] Deliver [full prescribed LV inflation experiments](lv-inflation.md) with bounded pressure/stiffness controls, four time grids and twenty-frame reports. Original/effective inputs and every native step residual are retained and checked. Two parameter examples execute.
- [x] Deliver a [native LV/circulation coupling runner](lv-coupling.md) using the existing svZeroDSolver shared interface. The three-step startup passes all eight upstream field gates; independent deformed-wall flux and resistor checks pass within native print precision. Initial linear warnings remain explicit.
- [x] Deliver [one-second finite-pressure filling](lv-filling.md) with source-pressure/resistance controls. Three time grids and two controls complete without linear warnings, with all-step interface and volume-balance checks.
- [ ] Resolve the filling velocity temporal reduction failure (0.706 against 0.70), establish spatial/independent mechanical acceptance, resolve the original stiff-circuit warnings and prepare filling/ejection cycles with justified circuit parameters.
- [ ] Resolve the **failed original and finer LV temporal studies**. All three trace-reduction gates fail, and velocity still differs by 30.5% between the finer pair. Successful runs are not accepted temporal accuracy.
- [ ] Verify the solid/LV views visually and extend nonlinear tissue acceptance through full-loading validation, refinement and anisotropy. Neither the affine controls nor one cylinder refinement accepts dynamics or general anatomical mechanics.
- [ ] Establish independently reviewed MRI anatomy and justified boundary/material/load choices. The supplied human SC-N-03 static control now executes with arbitrary research assumptions; the earlier SC-N-02 native attempts remain failed. Neither establishes patient-specific predictive accuracy.
- [x] Execute the [native three-model electromechanics startup](native-electromechanics-assessment.md), reproduce thirteen reference fields and compare all 4,305 Regazzoni nodal tensions against the authors' separate C++ implementation.
- [x] Diagnose default zero linear corrections and tighter-control force stagnation with seven observation-only controls, retaining pristine output parity and every original failed nonlinear gate.
- [x] Deliver a bounded Rust [activation-experiment interface](activation-slab.md) with native model/duration selection, field reports and explicit failed/converged/iteration-limit status. This research feature ships while predictive contraction acceptance remains open.
- [x] Reuse CEPS's independent TTP equations/voltage reference to check the native ionic model, then configure the existing native ionic substep at 0.01 ms by default. Preserve the original coarse discrepancy and explicit original-step regression mode. This accepts a bounded cell comparison, not tissue propagation or full electromechanics.
- [ ] Resolve the failed native structural stopping criterion: all three one-step cases and every step of a twenty-step Regazzoni diagnostic miss the original nonlinear tolerance. A general electromechanics adapter and full contraction validation remain open.
- [ ] Execute the pinned [CEPS tissue comparison](ceps-br77-run-package-plan.md), resolve numerical differences and expose an adapter only after the run is observed and independently checked.
- [ ] Connect one matched imaging/measurement case to a verified solver path, documenting selection, units, boundaries and uncertainty. Current image-to-fit workflows use synthetic anatomy and observations; processed human flow studies do not include raw same-subject image reconstruction.
- [ ] Add coupled heart mechanics, electrical activation, valves and circulation one validated layer at a time; assess each medical application separately.

## Reuse decision

The [public CT-derived atrial control](cemrg-atrial-control.md) now exercises
the existing native static-solid path on a preserved anatomical component, with
independent force/energy checks. Its explicit face-complex contract handles
singular boundary edges under per-face-connected-body constraints; default
exam/anatomy admission stays strict. This is progress on real geometry, while
same-subject exam acceptance and published whole-heart reproduction stay open.

Keep user-facing orchestration, input admission, case identity and reports in Rust. Use established native solvers as separate processes where they meet a module's needs. Python audit scripts and upstream build tools can remain development tools; the delivered circulation command needs no Python interpreter. A broad rewrite of existing audit code is not on the critical path.

Use source-pinned svMultiPhysics for the next 3D solid and FSI feature, based on
the reproduced pipe regression. Keep the custom numerical solvers available for
research comparisons and preserve their failed gates. They are no longer the
default route for delivering new 3D features. Each added native case still needs
its own boundary/material contract, refinement and conservation evidence.

svZeroDSolver and svOneDSolver already execute here. For the next layer, [svMultiPhysics](https://github.com/SimVascular/svMultiPhysics) documents solid, fluid and electrophysiology models, fluid–structure interaction, and a [svZeroDSolver interface](https://simvascular.github.io/documentation/multi_physics.html). That existing interface now executes through the [coupled LV runner](lv-coupling.md): eight upstream fields and instantaneous wall-flow/circuit checks pass on a three-step startup. This supports continuing integration of established solvers; broader coupled accuracy and full cycles remain unaccepted. [CEPS](https://carmen.gitlabpages.inria.fr/ceps/) provides monodomain/bidomain tissue solvers and convergence tooling. The prepared Heart experiment is pinned to CEPS 25.07.04; current upstream documentation describes 26.09.00, so it must not silently replace the pinned configuration.

Stop expanding custom general FSI and numerical variants as the default delivery route. Preserve their experiments and failed gates for diagnosis and comparison. Prioritize a runnable upstream benchmark, a small Rust adapter, a reproducible example and a concrete feature acceptance check. Broader research continues after that delivered slice; the complete medical objective remains open.

No product decision is needed to continue. Native source-matched FSI reproduction and a bounded static-solid feature now run here. The native mechanics–circuit startup also runs with scoped field and interface checks. The immediate delivery target is one supported public image-derived cardiac case completing the workbench journey, with manual preparation and modeling assumptions explicit, followed by browser/network acceptance. See the [public-data acceptance case](exam-to-simulation-api.md#public-data-acceptance-case). GPU execution remains requested but requires device visibility; further active-LV precision work is separate. Independent physiological measurements, reviewed modeling protocols and validation for each intended medical use remain necessary for predictive patient claims. Public research cases and existing frameworks can advance the first release without waiting for those later claims.

- [x] Extend the reconstruction API with a separate cine MR model profile, explicit
  acquisition attestation, LV myocardial semantics and unsupported-region status.
  The public SC-N-03 router control passes prediction/correction/anatomy, restart
  and all 31 artifact downloads. MRI atria and clinical validation remain open.

- [x] Add the 3D whole-heart MRI profile with atrial and proximal great-vessel
  labels from a published LinFlo-Net checkpoint. Fix oblique export by directly
  rasterizing model surfaces on the original grid. The CoA case-01 API control
  passes all seven regions, correction, large-myocardium anatomy selection,
  restart and 55 artifact downloads. Independent anatomical accuracy remains open.
- [x] Remove fixed reconstruction geometry size caps at the user's request;
  retain arithmetic/index, alignment and geometric-validity checks.
