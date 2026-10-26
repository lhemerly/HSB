# Current engineering checkpoint

This checkpoint records a substantial but incomplete implementation of the cardiovascular digital twin specification. It is not clinical or production acceptance. The original [October 25 snapshot](../CHECKPOINT.md) and all preceding evidence remain frozen; this page includes native preprocessing, physical field and boundary modules, public CFD preparation, the normalized MeshGraphNet core, the October 26 training experiments, native tetrahedral CFD import, conservative face-flow projection, the boundary-conditioned coronary research checkpoint, rigid multiport coupling and compact native neural reductions.

The user's decisions remain in force: retain **individual de-identified scientific cases**, disclose that policy through the API, and accept **approximately 85 ms for the ordinary geometric bypass operation for now**. That timing acceptance does not extend to stenting or the complete pipeline. Continue with public model and CFD assets; released weights, usable physical units and dataset provenance still need to be established for a pressure-capable unsteady model.

The latest [healthy-coronary reference](coronary-healthy-reference.md) completes
preparation of all 201 pressure/velocity snapshots on a 701,795-vertex,
3,831,813-tetrahedron volume and its complete wall/26-port partition. Exact solver
boundary identity anchors the label surfaces. All six full-volume witness fields
match native decoding, and both toolchains pass 156 port comparisons across three
snapshots. The 369-source record passes 83 codec and 18 identity checks. Geometry
features, model fitting and physical unit/time verification remain pending.

The latest model's [training-gated validation](coronary-velocity-gate.md) completes
another fixed 5,000-call exact resume and passes every training gate: worst
regional velocity error reaches 19.502%. The frozen endpoint then fails
validation, with 94.957% global and 155.405% regional velocity error and pressure
errors above their limits. Independent trajectory/state and all-baseline metric
audits pass over 359 pinned sources; all preceding 358 sources remain unchanged.
The model is rejected and reserved evaluation remains unopened.

The preceding [exact optimizer resume](coronary-velocity-resume.md)
completes 5,000 additional calls from the prior saved L-BFGS state. Worst
regional training velocity error falls from 24.190% to 20.107%; one region
still fails the unchanged 20% gate. Pressure stays exact. Six commands pass
with 358 pinned sources and all preceding 356 unchanged. Independent audits
cover 33 case trajectories and reproduce a 500-step cross-run continuation
with exact model and optimizer state. Validation and reserved evaluation stay
closed for this run; the 3D model remains unaccepted.

The preceding [fixed-budget velocity continuation](coronary-velocity-continuation.md)
adds exact, model-bound L-BFGS checkpoints and completes 5,000 further calls.
Worst regional training velocity error falls from 31.088% to 24.190%, but four
regions still fail the 20% gate and average error worsens. Pressure stays exact.
The 356-source check keeps all preceding 353 sources unchanged, audits all 33
reported case trajectories, and reproduces a real 500-step continuation from
saved state exactly. Validation and reserved evaluation remain closed.

The preceding [nonlinear velocity refinement](coronary-velocity-refinement.md)
adds an isolated velocity-response module with an immutable pressure response.
Its fixed 1,000-call fit reduces worst regional training velocity error from
34.127% to 31.088%, but increases average error and still fails acceptance.
Pressure stays exact. All 353 sources are pinned, with the preceding 350
unchanged; 42 checks, 24 numerical derivatives and independent audits of all
33 reported case trajectories pass. Validation and reserved evaluation remain
closed. A separately checked affine diagnostic lowers the limiting region's
numerical fit floor from 30.481% to 28.731%, still above the 20% gate.

The preceding [regional velocity feasibility diagnostic](coronary-velocity-feasibility.md)
fits each failing training region separately with frozen Fourier features and
unchanged pressure. Even fitting 0140/lad1 alone leaves 30.481% velocity error,
with all 1,110 nonzero columns retained, above the 20% gate. Independent solves
and all 45 exported case trajectories pass their audits; all fifteen exports
fail complete accuracy acceptance, and six also fail numerical realization.
The 350-source check preserves all preceding 348 sources. No model is selected
and no validation/evaluation fields are opened. The next fit must change the
nonlinear spatial features or representation, rather than only final weights.

The preceding [frozen-feature residual-head solve](coronary-spatial-heads.md)
fits both spatial decoders by QR/SVD while preserving the entire base and all
nonlinear features. The selected Fourier fit retains all 1,161 affine columns,
but worst regional velocity error remains 34.127%; all candidates fail the
unchanged accuracy gate. Four commands pass over 348 sources, with all preceding
345 unchanged, including independent reversed-order solves and exact replay of
36 candidate case trajectories. Validation and reserved evaluation remain
closed. Average-error optimality does not establish regional feasibility.

The preceding [full-batch spatial refinement](coronary-spatial-refinement.md)
completes 500 L-BFGS calls per arm, with the original base model frozen. Training
objectives improve by 1.62–1.75%, but Fourier worst regional velocity error is
still 34.143% and the plain arm remains at 37.001%. Both fail the unchanged 20%
gate. The record pins 345 sources, all preceding 343 unchanged; 12 optimizer
checks, 59 spatial checks, 18 operator checks and independent audits of 66 case
trajectories pass. Validation and reserved evaluation remain closed. A separate
input-conditioning audit finds only moderate shared-lag condition numbers and
makes no model-accuracy claim.

The preceding [matched spatial-response comparison](coronary-spatial-fit.md) completes
3,000 updates per arm under the frozen preflight protocol. Fourier geometry
features improve the ordinary objective by 21.51% versus the matched plain
control. Global training velocity errors reach 8.877–12.668%, but worst regional
error is still 34.375%, failing the unchanged 20% gate. All 343 sources remain
unchanged; four commands, 59 spatial checks, 18 operator checks and independent
audits of 78 case trajectories pass. Validation and reserved evaluation remain
closed. No scientifically accepted solver or native integration is claimed.

The preceding [direct affine-head fit](coronary-linear-heads.md) and
[full-batch nonlinear refinement](coronary-feature-refinement.md) improve the
ordinary training objective, but both remain rejected. The final model has
11.242–16.203% global and 40.740% worst regional velocity error. Independent
factorization, metric and model audits pass. No new validation/evaluation
fields are opened, and the full system remains incomplete.

The preceding [bounded temporal-objective experiment](coronary-temporal-objective.md)
is complete and rejected: worst regional training velocity error is 57.187%,
versus the frozen control's 41.654%. The transformed loss improves but ordinary
field accuracy degrades. Independent checks pass and the default objective is
unchanged. No new validation or evaluation fields were opened.

The preceding [matched regional-weight experiment](coronary-regional-weighting.md)
is complete and remains rejected: control reaches 11.785–16.503% global
training velocity error but 41.654% worst regional error; lowering the floor
raises that maximum to 44.259%. Independent audits pass, with no new validation
or evaluation fields opened. The full system remains incomplete.

## Implemented

| Area | Current capability |
| --- | --- |
| Architecture | Fifteen isolated Rust crates, typed physical interfaces, pinned dependencies and a Rust 1.88 minimum. Numerical modules do not depend on transport or storage. |
| Inputs and geometry | Bounded clinical, supported DICOM and surface-mesh ingestion; separate tetrahedral VTU decoding with explicit field selection and unit conversion; seeded segmentation and surface extraction; spatial queries, centerlines, clipping/capping and visualization exports. |
| Interventions | Atomic immutable stent, angioplasty, occlusion, bypass and resection revisions; geometry/material/boundary correspondence, rollback and stale-worker rejection; composed revision workflows exposed through REST and MCP. |
| Circulation | Native 0D chambers, valves and circuits; 1D arterial networks, junctions and RCR outlets; conservative closed 0D/1D coupling integrated into twin sessions and both adapters. |
| Services and retention | Authenticated REST, six native MCP tools, generated contracts, bounded ingestion, live pressure/flow streams, cancellation, expiry, durable scientific checkpoints, crash recovery and immutable individual-case list/download APIs. |
| Experimental 3D model | Released SEGNN steady-velocity inference on native CPU/Vulkan GPU, with bounded native graph construction from a supplied labelled tetrahedral volume, provenance and reference parity. Its source-unit contract remains unresolved. |
| General neural operator | Separate normalized MeshGraphNet core with configurable channel widths, multiple edge types, adaptive degree-grouped reductions, bounded CPU/Vulkan inference and independent stage parity. The validation weights are authored and untrained. No physical output interpretation is attached. |
| Pulsatile research workflow | Reproducible pressure/velocity training, coefficient export, native autoregressive rollout and direct geometry/index prediction without true CFD initialization. The forecast fails against persistence; the direct model fails the pressure-transfer baseline. No usable trained pulsatile solver is exposed. |
| 3D boundary interfaces | Explicit port observations of signed flow, mean pressure and pressure power; signed-flow prescriptions with profile, wall and symmetry constraints; bounded least-change face-flow projection with local cell conservation and exact prescribed boundary flows. Actual 0D/1D observations drive the kinematic example. Joint static-pressure/flow matching now accepts caller-supplied rigid zero-storage maps at both 0D/1D stages. An accepted 3D map, domain history/storage and twin/API wiring remain absent. |
| Public pulsatile reference | Four pinned synthetic AneuG-Flow blood-field cases; full-array inspection of the original case and deterministic 2,048-node samples across all 80 frames of the new cases. Timestamps, tensor unit metadata and volume connectivity remain unresolved. |
| Further reference preparation | A fifth AneuG blood-field asset remains byte-verified and unopened. The public coronary volume, wall/eight-port partition and 61 selected arrays are independently decoded and matched exactly; native physical/port calculations cover 20 snapshots. Case-file physical units and timestamp provenance remain unverified. |
| Healthy coronary reference | Exact project/result volume identity, complete solver-boundary witness and wall/26-port partition; all 201 pressure/velocity snapshots prepared. Six full-volume fields and three port/sample snapshots pass independent native checks. Geometry features, regional selections, model fitting and physical units/time remain pending. |
| Boundary-conditioned coronary research | Four admitted public volumes, mesh-geodesic graphs and per-port geometry descriptors; native geometry and sampled field/port comparisons pass. Five admitted-cohort fits fail accuracy acceptance. Corrected pressure symmetry, regional training/validation and optional bounded geometry-return messages are implemented; the latest selection passes sampled normalized CPU/Vulkan parity but still has large field errors. Two invalid source meshes stay excluded. |
| Physical field calculations | Separate SI tetrahedral field module for gradients, viscosity, boundary flow, fluid-on-wall traction, TAWSS and OSI from supplied fields and explicit wall selections. A native VTU research example now drives full-volume calculations and port observations from supplied public CFD snapshots under declared scales. Pressure is supplied, not inferred. |

Module contracts and entry points are indexed in [README](../README.md). The [implementation tracker](implementation-status.md) contains requirement-level details and historical evidence.

## Verified behavior

Local evidence is recorded below. The preceding spatial-refinement checkpoint's
[hosted CI run](https://github.com/lhemerly/heart/actions/runs/40369738493)
did not execute any job steps: GitHub reported failed account payments or a
spending limit. This is an operational CI blocker, and no hosted pass is claimed.

The latest [compact neural reduction record](evidence/mgn-reduction-checks.json) pins **324 sources and 37 successful commands**. **29 surrogate tests pass on each of Rust 1.99 and 1.88**, with workspace/GPU crate Clippy and formatting. All **208 native CPU/Vulkan stages are bit-for-bit identical to the prior executable**, all independent PyTorch comparisons pass, and repeats are exact. On the sampled return-edge coronary graph, reduction indices fall from 526,336 to 62,016 and median GPU inference from **130.7 to 46.4 ms**. The [report](mgn-reduction.md) includes all graphs and timing regressions. Frozen weights/graphs and failed model-quality decisions remain unchanged. This isolated module change has no new full-workspace, full-volume or scientific acceptance claim.

The preceding [rigid multiport coupling record](evidence/multiport-coupling-checks.json) pins **321 sources and 12 successful commands**. **369 workspace tests pass on each of Rust 1.99 and 1.88**, with workspace Clippy warnings denied and formatting on both. Ten new multiport tests and one malformed-stage test cover matching, conservation, closure, composition and rollback. The [synthetic workflow](multiport-coupling.md) passes **2,422 independent arithmetic checks**, exact repeats and exact replay of the original cardiac workflow. Total-volume drift is below `1.5e-17 m³`; pressure residuals are below `9.4e-7 Pa`. This implements shared-stage matching for supplied rigid maps; it does not establish an accepted 3D solver, stateful domain integration, clinical accuracy or latency. No new hardware/model inference run is claimed.

The preceding compatibility checkpoint has **318 workspace tests passing on Rust 1.99 and 318 on Rust 1.88**, Clippy with warnings denied, formatting, and **four hardware regressions** on an AMD Radeon RX 6600 XT. The preceding [physical-field snapshot](evidence/volume-fields-checks.json) separately records Rust 1.95/1.88 acceptance. See [compatibility notes](rust199-compatibility.md) for the compiler update and [GitHub Actions](https://github.com/lhemerly/heart/actions) for the hosted status of each commit.

The [compatibility acceptance record](evidence/rust199-checks.json) pins 251 source files and 23 successful commands. The physical outputs and both preprocessing graphs match their frozen versions exactly; three full-size CPU/GPU inference comparisons pass every stage with exact repeated predictions. This is regression and numerical evidence, not full-system scientific acceptance.

The [native preprocessing record](surrogate-preprocessing.md) shows exact agreement with all eleven Python graph arrays on two supplied synthetic volumes and byte-identical repeated graphs. Preprocessing took about 3.0–3.8 seconds; GPU velocity inference took about 0.59–0.69 seconds for 139,063–160,363 vertices. The explicit-start profile's descriptive CFD errors were 5.44% and 8.99%. These are reused synthetic cases with unverified training membership, not independent patient accuracy evidence.

The [physical field record](volume-fields.md) includes 48 independent NumPy checks and analytic convergence tests. A synthetic mesh with 117,649 vertices and 663,552 tetrahedra took 269 ms for geometry construction and 36.9 ms for field postprocessing in one release observation. These timings cover separate operations, not the complete scan-to-result pipeline.

The [flow-boundary acceptance record](evidence/volume-flow-checks.json) pins 260 source files and thirteen commands: **26 focused field tests pass on both toolchains**, along with workspace Clippy/formatting and **188 independent numerical comparisons**. Previous port and physical-field outputs remain exact, excluding only two recorded wall times. The new module has no full-workspace, hardware or trained-model rerun claim. Hosted CI for the preceding compatibility commit [passed](https://github.com/lhemerly/heart/actions/runs/40252362473); newer commits have their own linked Actions status.

The [public pulsatile reference](public-pulsatile-reference.md) adds 441,558 volume sample points and 32,858 wall points per snapshot, with finite values, stable coordinate identity and retained numerical diagnostics. This preparation step changes no preceding Rust or validation source and makes no new model-inference or clinical-accuracy claim.

The [MeshGraphNet acceptance record](evidence/meshgraphnet-checks.json) pins 273 source files and 17 commands. Twenty-five surrogate tests pass on both Rust 1.99 and 1.88, with workspace formatting/lint and GPU crate lint checks. Four CPU/Vulkan comparisons cover all 22 stages on procedural 28-node and 68,922-node graphs; repeats are exact. The larger authored model takes about 219–220 ms on the RX 6600 XT. These are numerical operator checks, not trained-model accuracy or full-pipeline latency. See the [module contract](meshgraphnet.md).

The [pulsatile workflow record](evidence/pulsatile-training-checks.json) adds 26 successful commands over 276 pinned source files, with the preceding 273 sources unchanged. Both exported selections match all 15 normalized stages and complete 15-frame source-unit rollouts on CPU/Vulkan, with exact native repeats. Rust 1.99/1.88 lint/format and invalid-input checks pass. **Model-quality acceptance fails:** the first learned checkpoint loses to persistence, and the refined selector chooses its untrained linear-extrapolation baseline. The [experiment report](pulsatile-training.md) preserves these failures, the sampled-geometry scope and the reused development evaluation.

The subsequent [geometry-separated experiment](pulsatile-multicase.md) trains on two complete source snapshot ranges, selects on a third geometry and evaluates on a fourth only after freezing the selection. It selects trained update 3,000 of 6,000. On 2,048 sampled held-out nodes, one-step velocity relative L2 is **2.076%**, beating persistence (4.582%) and linear extrapolation (2.414%); pressure also improves. The **78-step forecast still fails**, with velocity error 73.487% versus persistence's 40.859%, and worse pressure error. The [check record](evidence/pulsatile-multicase-checks.json) pins 280 files and 21 successful commands; the preceding 276 sources are unchanged. Both geometries pass all 15 normalized stages and full 78-step CPU/Vulkan parity, exact repeats, independent data/metric audits and seven freeze/overwrite guards. No new Cargo or full-workspace test run is claimed. This is synthetic research evidence, not patient or physiological acceptance.

The [direct geometry/index operator](direct-phase-operator.md) now predicts all 80 source snapshots without true CFD field inputs. Its 6,000-update fit selects update 1,500, but validation pressure RMSE remains worse than training-only spatial transfer: **118.535 versus 59.551** source units. The fresh `stable_5` case is therefore kept unopened. A metric-denominator precision correction reproduces exactly the same selected weights and loss. The [check record](evidence/phase-operator-checks.json) pins 285 files and 18 successful commands, with all preceding 280 sources unchanged. Rust 1.99/1.88 lint/format, all 19 normalized stages, all 80 native CPU/Vulkan field predictions, exact repeats and 17 input/freeze/query-order checks pass. The 28.9 ms median Vulkan time applies only to a 2,048-node sample. No full-volume latency or physiological model acceptance is established.

The [tetrahedral VTU and public coronary workflow](vtu-reference.md) decodes all 61 selected arrays and preserves exact identity across the project/result volume and named surfaces: **106,315 points, 583,400 tetrahedra and 41,974 exterior faces**. Native field/port calculations cover all 20 snapshots under a declared CGS conversion. The [check record](evidence/vtu-reference-checks.json) pins **292 sources and 18 successful commands**, including **351 workspace tests on each of Rust 1.99 and 1.88**, workspace/GPU crate lint and formatting. All 762 independent numerical comparisons, 14 input/overwrite guards and 65 binary repeat checks pass. A collector filename collision is preserved and recovered by revalidating completed source/command/log hashes before resuming. The case-file physical unit/time provenance remains unverified, and no trained-model, closed 3D coupling or patient-accuracy acceptance is claimed. The preceding source checkpoint [passed hosted CI](https://github.com/lhemerly/heart/actions/runs/40275118331).

The [conservative face-flow module](conservative-flux.md) adds a separate bounded local mass-balance projection. Its [check record](evidence/conservative-flux-checks.json) pins 296 sources and 14 successful commands: **33 field tests on each toolchain**, workspace formatting/lint, **42 independent comparisons**, six rejection guards and 48 repeated files (numerical reports exclude wall times). The initial Jacobi solver exhausted its work budget; the final incomplete-Cholesky solver converges on the full coronary volume in 1,132 iterations. The correction is about 1.082% in face-flow L2, and its CPU cost remains far above a real-time phase budget. These results do not establish momentum, WSS, trained-model or closed 3D coupling acceptance. The preceding VTU commit [passed hosted CI](https://github.com/lhemerly/heart/actions/runs/40280556126).

Earlier records preserve API/MCP workflows, exact retained-case recovery, intervention rollback, numerical conservation, and bounded Boolean recovery of ten of eleven preserved synthetic failures. Each record applies to its pinned source snapshot; older results are not silently reassigned to later changes.

The preceding [coronary preparation checkpoint](coronary-boundary-research.md) pins **307 sources and nine successful commands**. **70 field/IO tests pass on each of Rust 1.99 and 1.88**, with workspace Clippy/formatting, **2,116 native/Python comparisons** and **97 audit checks**. Four admitted volumes contain 1,137,613 points and 6,373,988 tetrahedra in total. Two earlier meshes were excluded after native rejection and exact rational confirmation of six/twelve invalid shared faces. The first fit's validation velocity error is **70.942%**, failing the 20% gate; pressure-difference error also fails. All failures are retained.

The preceding [model/conditioning record](evidence/coronary-model-checks.json) pins **310 sources**. Two further 4,000-update fits on admitted meshes fail the unchanged quality gates: selected validation velocity errors are **66.977% and 66.447%**. Their independent audits verify training-only normalization, exact reloaded predictions, query-order independence and tested rigid-motion behavior. A physical symmetry diagnostic found that the earlier absolute-pressure history channels let a uniform time-dependent pressure offset alter velocity. New fits exclude those channels. **216 pressure-offset frame comparisons**, exact replay of both historical selections, and a corrected one-update training/export/audit run pass. The smoke run is not an accuracy result. No new Rust/GPU run is claimed. The reserved evaluation remains unacquired; the subsequent full corrected fit is described below. The preceding source checkpoint [passed hosted CI](https://github.com/lhemerly/heart/actions/runs/40292980577).

The preceding [regional check record](evidence/coronary-regions-checks.json) pins **313 sources**, with all preceding 310 unchanged. The full corrected fit selects update 2,000 of 4,000, but fails quality gates: global velocity relative L2 **71.089%** and pressure-difference relative L2 **65.539%**. Independent replay, normalization, selection and pressure-offset checks pass. Twelve source-selected regions match admitted parent IDs/connectivity; **36 native complete-array comparisons**, **23 analytic/rejection checks** and independent regional volume weights pass. The validation right-coronary region has **121.753% velocity error**, while occupying just **0.883% of parent volume**. The [regional report](coronary-regional-research.md) identifies the loss imbalance and remaining sampling/anatomical limitations. No accepted trained solver, new Cargo/GPU run or clinical validation is claimed.

The preceding [region-aware objective](coronary-region-objective.md) adds an isolated loss/selection module: half global and half equally weighted regional training errors, training-only RMS denominators with fixed floors, and mandatory global plus regional validation gates. Its full 4,000-update fit selects update 4,000 but fails acceptance: **72.194% global / 99.617% regional velocity error**, with **63.359% global / 92.352% regional pressure-difference error**. The [check record](evidence/coronary-objective-checks.json) pins **315 sources**, three completed training/audit commands, 16 analytic/guard checks and 54 exact historical frame replays. The separate [native record](evidence/coronary-objective-native.json) passes all 19 normalized stages on CPU/Vulkan with exact repeats, using the existing verified binary. Median GPU inference is 69.3 ms for one 2,056-node sampled graph; no full-volume, all-frame, physical-field or coupled-phase timing/accuracy claim follows. The prior conditioning commit [passed hosted CI](https://github.com/lhemerly/heart/actions/runs/40301582262).

The latest [bounded geometry-context graph](coronary-context.md) adds up to 256 interior return messages per port in this experiment, preserving the original send-only default. Its controlled 4,000-update fit selects update 2,500 but remains rejected: **72.630% global / 93.624% regional velocity error**, **66.109% global / 91.134% regional pressure-difference error**, and a worse balanced score than the preceding selection. The [check record](evidence/coronary-context-checks.json) pins **317 sources**, 23 topology/information-flow/guard checks, 16 objective checks, 72 exact historical frame replays and passing independent audits. All 19 normalized CPU/Vulkan stages and repeated predictions pass in the [native record](evidence/coronary-context-native.json). Median GPU inference is **129.9 ms** for one 2,056-node sampled graph; the larger incoming degree increases native reduction work. There is no new Rust/full-workspace, accepted-model or full-volume claim. The preceding objective narrative is also corrected: its frozen global baseline gate was false, despite the earlier prose saying otherwise.

The latest [representation diagnostics](coronary-representation.md) isolate temporal response and per-anatomy fitting using training cases only. Fixed 600-update specializations reduce training velocity errors from **30.407/36.797/23.871% to 25.258/29.597/19.014%**, while the worst regional error remains **54.991%**. Flexible case-specific linear fits also degrade sharply on withheld temporal blocks. The [check record](evidence/coronary-representation-checks.json) pins **326 sources**, with all preceding 324 unchanged, four successful commands, 63 analytic checks, 18 independently reproduced linear prediction arrays and exact initial/final neural replay. These are diagnostics, not new accepted candidates. The next model experiment needs to address spatial fitting/optimization before further validation-driven tuning; the reserved evaluation remains sealed.

The latest [geometry-conditioned response prototype](coronary-response-operator.md) computes static spatial kernels once and contracts them with boundary history. Its shared 3,000-update fit reaches **18.871/16.693/13.334% global training velocity error**, but worst regional errors remain **31.547/43.014/51.828%**. Validation stays unopened because the stronger training prerequisite fails. The [final record](evidence/coronary-response-checks.json) pins **329 sources**, with all preceding 326 unchanged, four successful commands and a preserved/corrected auditor memory-layout failure. Exact kernel equality, all 54 selected-frame replays, independent metrics and separate float64 contraction pass. This is a Python research prototype without native response/service integration or scientific acceptance.

The [regional-weight check record](evidence/coronary-weighting-checks.json)
pins **332 sources**, with all preceding 329 unchanged, and four successful
commands. **24 weight/gate checks**, **18 operator checks**, all **126 reported
case trajectories**, exact endpoint/kernel replay and independent contraction
pass. The paired 2,000-update fits take 807.75 seconds. The default training
floor and acceptance gates remain unchanged. A separately audited label-fitted
basis diagnostic is preserved as training-only representability evidence;
it is not a transferable model. No new Rust/GPU/full-workspace run is claimed.

The [temporal-objective record](evidence/coronary-temporal-checks.json) pins
**335 sources**, with all preceding 332 unchanged, and four successful commands.
It passes **42 temporal algebra/guard checks**, **18 operator checks**, exact
identity-control replay, independent metrics for **63 case trajectories**, and
exact serialized endpoint/kernel replay. The fixed 2,000-update fit takes
405.13 seconds and remains rejected. The subsequent affine-head solve and nonlinear refinement below retain the
ordinary field objective; both remain rejected by the accuracy gates.

The [affine-head record](evidence/coronary-heads-checks.json) pins **338 sources**,
with all preceding 335 unchanged, and four successful commands. It passes
**75 linear checks**, **18 operator checks**, independent reversed-order QR/SVD
fitting, all **18 candidate case trajectories / 324 frames**, and exact
coefficient/kernel replay. The three finest cutoffs export the same model;
finer cutoffs within the tested range produce no additional represented solution.
The selected fit still has 41.246% worst regional velocity error.

The [nonlinear-refinement record](evidence/coronary-feature-checks.json) pins
**340 sources**, with all preceding 338 unchanged, and four successful commands.
Its fixed 300-call full-batch L-BFGS run uses 622 closure evaluations and takes
371.51 seconds. Independent audits cover **39 case trajectories**, changed
geometry/decoder parameters, exact endpoint/kernel replay and separate
contraction arithmetic. Worst regional velocity error remains **40.740%**.
Both stages preserve the architecture and scientific gates; no new native or
full-workspace run is claimed.

## Still missing

1. **Complete 3D physics and integration:** establish physical units and supported input domains; construct volume meshes and anatomical boundary labels from new anatomy; produce validated pressure and unsteady boundary-conditioned fields; connect those outputs to the physical field module, 0D/1D circulation, twins and APIs. The released trained adapter predicts steady velocity only, and the experimental pulsatile model fails autonomous forecast acceptance. Observation, kinematic boundary and rigid multiport matching interfaces now exist. A validated 3D domain map, conservative stateful 3D integration and its twin/API pressure feedback remain missing.
2. **Independent scientific and patient validation:** real-anatomy segmentation/centerline accuracy, patient cardiac calibration, automatic anatomical targeting, hyperemic FFR, clinically valid wall-shear outputs and the complete preoperative/intervention/postoperative workflow.
3. **Remaining geometry and numerical coverage:** general Boolean/contact robustness, pressure/plasticity calibration, independent cross-sectional area measurements, broader DICOM/irregular-volume support, continuously varying 1D coefficients and broader waveform/anatomy acceptance.
4. **Performance and operational acceptance:** remaining stent/full-pipeline targets, local refresh optimization, broader hardware coverage, production TLS/connection/resource controls, non-pageable raw buffers and complete raw/GPU/allocator cleanup guarantees.
5. **Public scientific dataset deployment:** licensing and dataset-card metadata, public hosting and operational publication governance. Local individual-case retention is implemented; the private GitHub backup is not the public dataset.

## Private repository and reproducible backups

The repository is [lhemerly/heart](https://github.com/lhemerly/heart). Source, the specification, lockfile, CI, tests, validation scripts, documentation and evidence reports are committed. Private release assets preserve the larger validation inputs, intermediate arrays, successful and failed logs, reference snapshots and collector scripts:

| Release | Contents |
| --- | --- |
| [Original checkpoint](https://github.com/lhemerly/heart/releases/tag/checkpoint-2026-10-25) | 2,246 validation files; a three-part archive, manifest and checksums. |
| [Native preprocessing](https://github.com/lhemerly/heart/releases/tag/native-preprocessing-2026-10-25) | 177 additional reference/preprocessing validation files, manifest and checksums. |
| [Physical fields](https://github.com/lhemerly/heart/releases/tag/physical-volume-fields-2026-10-25) | 34 additional physical-field validation files, manifest and checksums. |
| [Compatibility checkpoint update](https://github.com/lhemerly/heart/releases/tag/checkpoint-update-2026-10-25) | 70 additional Rust 1.99 compatibility files, including full-size inference arrays, command logs, verifiers, manifest and checksums. |
| [Boundary observations](https://github.com/lhemerly/heart/releases/tag/volume-boundary-exchange-2026-10-25) | 23 additional port-validation files, independent arithmetic, research inventories, manifest and checksums. |
| [Flow conditions](https://github.com/lhemerly/heart/releases/tag/volume-flow-conditions-2026-10-25) | Latest flow-boundary validation logs, collectors, frozen comparisons, hosted status snapshots, manifest and checksums. |
| [Public pulsatile reference](https://github.com/lhemerly/heart/releases/tag/public-pulsatile-reference-2026-10-25) | Pinned raw pressure/velocity reference assets, provenance, preparation checks and numerical inspection logs. |
| [Normalized MeshGraphNet core](https://github.com/lhemerly/heart/releases/tag/meshgraphnet-core-2026-10-26) | Authored reference weights, procedural 3D graphs, all CPU/PyTorch/Vulkan stage arrays, validation logs, source provenance, manifest and checksums. |
| [Pulsatile training experiments](https://github.com/lhemerly/heart/releases/tag/pulsatile-training-2026-10-26) | Both failed research fits, exact training scripts, normalization/split audits, native trajectories, numerical comparisons, public-source discovery and command logs. |
| [Geometry-separated pulsatile experiment](https://github.com/lhemerly/heart/releases/tag/pulsatile-multicase-2026-10-26) | Three additional complete public blood-field assets, frozen selection, held-out results, all CPU/Vulkan arrays, independent audits and successful/failed command logs. |
| [Direct phase operator and coronary preflight](https://github.com/lhemerly/heart/releases/tag/phase-operator-2026-10-26) | Both metric-reporting runs, exactly reproduced selected weights, full native fields, audits, unopened evaluation asset, and public coronary archives/catalogs/licenses with header inspection. |
| [VTU import and public coronary fields](https://github.com/lhemerly/heart/releases/tag/vtu-coronary-reference-2026-10-26) | Decoded full-volume arrays, exact boundary correspondence, native physical/port outputs, independent audits, unit/time interpretation sources and both successful/resumed collector logs. |
| [Conservative face flows](https://github.com/lhemerly/heart/releases/tag/conservative-volume-flux-2026-10-26) | Synthetic/direct-solve and full coronary face-flow arrays, constrained-minimum checks, exact repeats, source/command hashes and the failed initial solver experiment. |
| [Coronary boundary checkpoint](https://github.com/lhemerly/heart/releases/tag/coronary-boundary-checkpoint-2026-10-26) | All three public coronary cohorts, raw archives and licenses, failed and successful preparations, rejected pilot weights, exact mesh-rejection audits, admitted native field/port comparisons, geometry features and final checkpoint checks. |
| [Coronary conditioning and model diagnostics](https://github.com/lhemerly/heart/releases/tag/coronary-conditioning-2026-10-26) | Both rejected admitted-cohort selections, all-port geometry descriptors, independent audits, single-frame fitting and pressure-symmetry diagnostics, corrected conditioning regressions, exact script snapshots and the one-update pipeline smoke run. |
| [Coronary regional diagnostics and corrected fit](https://github.com/lhemerly/heart/releases/tag/coronary-regions-2026-10-26) | Rejected full pressure-offset-invariant selection, independent audit, twelve source ROI meshes with exact native decoding, parent-cell selections, regional weights and errors, analytic/rejection checks and provenance. |
| [Region-aware coronary objective](https://github.com/lhemerly/heart/releases/tag/coronary-objective-2026-10-26) | Training-only regional scales/weights, analytic/gradient and gate checks, exact historical replay, rejected full fit, independent global/regional audit, native CPU/Vulkan stages and repeats, and metadata-only public-source discovery. |
| [Bounded coronary geometry context](https://github.com/lhemerly/heart/releases/tag/coronary-context-2026-10-26) | Topology and information-flow checks, controlled experiment contract, exact historical replay, rejected full fit, independent audits and selected native CPU/Vulkan arrays, repeats and provenance. |
| [Rigid multiport coupling](https://github.com/lhemerly/heart/releases/tag/multiport-coupling-2026-10-26) | Shared-stage pressure/flow matching tests, synthetic native load-feedback outputs, exact repeats and cardiac replay, independent arithmetic, source hashes, successful and failed check logs. |
| [Compact native neural reductions](https://github.com/lhemerly/heart/releases/tag/mgn-reduction-2026-10-26) | Original and optimized executables, unchanged model/graph bindings, all CPU/Vulkan stage arrays and repeats, high-degree reference, layout/budget tests, independent comparison and source/command provenance. |
| [Coronary representation diagnostics](https://github.com/lhemerly/heart/releases/tag/coronary-representation-2026-10-26) | Training-only temporal regression arrays/coefficient records, withheld-block audits, three fixed-duration anatomy-specific fits, all intermediate predictions, source snapshots, contracts and successful preflight/smoke/full logs. |
| [Geometry-conditioned response operator](https://github.com/lhemerly/heart/releases/tag/coronary-response-2026-10-26) | Shared response model, full-trajectory training records, every reported prediction, static kernels, independent audits, the original and corrected auditor evidence, source snapshots and regional floor diagnostics. |
| [Matched regional-weight continuations](https://github.com/lhemerly/heart/releases/tag/coronary-weighting-2026-10-26) | Both rejected fixed endpoints, all reported predictions, loss weights, shared schedule, independent audits, exact source snapshots, smoke/full logs and the separately audited training-only basis diagnostic. |
| [Bounded temporal objective](https://github.com/lhemerly/heart/releases/tag/coronary-temporal-2026-10-26) | Input-only temporal transforms, rejected fixed endpoint, all prediction arrays, exact identity-control replay, non-identity smoke run, contracts, source snapshots and independent algebra/metric/model audits. |
| [Affine heads and nonlinear feature refinement](https://github.com/lhemerly/heart/releases/tag/coronary-feature-fit-2026-10-26) | Frozen decoder features, independent QR/SVD factor records, every candidate model and prediction, rejected full-batch refinement, all intermediate reports, exact source snapshots, smoke/full logs and independent audits. |
| [Spatial decoder preflight](https://github.com/lhemerly/heart/releases/tag/coronary-spatial-2026-10-26) | Both three-update paired smoke runs, exact initial/final models, geometry caches, predictions, source snapshots, logs and independent audits. Full training is pending at that checkpoint. |
| [Matched spatial decoder comparison](https://github.com/lhemerly/heart/releases/tag/coronary-spatial-fit-2026-10-26) | Both fixed 3,000-update endpoints, all reported predictions, initial coefficients, frozen geometry caches, exact source snapshots, training logs and independent audits. Both remain rejected by regional velocity gates. |
| [Full-batch spatial refinement](https://github.com/lhemerly/heart/releases/tag/coronary-spatial-refinement-2026-10-26) | Both rejected fixed 500-call endpoints, smoke/full predictions, exact source snapshots, optimizer counters, independent audits and an independently checked input-conditioning diagnostic. |
| [Frozen spatial residual heads](https://github.com/lhemerly/heart/releases/tag/coronary-spatial-heads-2026-10-26) | Frozen features/base kernels, both QR factors, all twelve candidates, requested/exported coefficients, exact source snapshots, logs and independent reversed-order solves and field audits. All candidates remain rejected. |
| [Regional velocity feasibility](https://github.com/lhemerly/heart/releases/tag/coronary-velocity-feasibility-2026-10-26) | Separate fits of five failing regions, all fifteen rejected exports, QR factors and singular values, exact source snapshots, logs, independent solves and all-case field audits. |
| [Nonlinear velocity refinement](https://github.com/lhemerly/heart/releases/tag/coronary-velocity-refinement-2026-10-26) | Immutable-pressure velocity module, smoke/full-fit models and predictions, geometry contexts, exact source snapshots, logs, independent audits and the regional feature-capacity comparison. |
| [Velocity continuation and optimizer checkpoints](https://github.com/lhemerly/heart/releases/tag/coronary-velocity-continuation-2026-10-26) | Fixed 5,000-call continuation, all models/predictions, ten complete optimizer checkpoints, source snapshots, logs, field audits and an exact 500-step resume replay. |
| [Exact optimizer resume](https://github.com/lhemerly/heart/releases/tag/coronary-velocity-resume-2026-10-26) | Nested-resume preflight, fixed 5,000-call fit, every model/prediction and optimizer state, source snapshots, logs, independent field audit and exact cross-run replay. |
| [Training-gated validation](https://github.com/lhemerly/heart/releases/tag/coronary-velocity-gate-2026-10-26) | Training-passing but validation-rejected fixed endpoint, all models/predictions and optimizer states, independent trajectory/state and complete validation-metric audits, source snapshots, logs and public-asset metadata preflight. |
| [Healthy coronary import checkpoint](https://github.com/lhemerly/heart/releases/tag/coronary-healthy-preflight-2026-10-26) | Complete public project/result archives, project mesh admission, bounded codec checks, native binaries and fixture parity, exact source snapshots, both failed preparations and checkpoint logs. Full field import remains unfinished. |
| [Healthy coronary reference](https://github.com/lhemerly/heart/releases/tag/coronary-healthy-reference-2026-10-26) | Complete 201-snapshot preparation, exact solver-boundary identity, six full-volume field witnesses, native port/sample comparisons, independent audit, sources, binaries and all failed attempts. |

The original [backup coverage record](evidence/checkpoint-backup-coverage.json) verifies the 2,527 files present at the compatibility checkpoint. The [latest coverage record](evidence/coronary-healthy-reference-backup-coverage.json) reconciles **8,012 validation files (43,434,095,070 bytes)** against all thirty-six release manifests. Archive members and uploaded asset sizes/digests are verified. Rebuildable `target/` outputs, Python environments and caches are excluded; dependency/version records are retained. External research assets remain private backups with their respective terms tracked in each source record, including AneuG-Flow's CC BY-SA 4.0 attribution and VMR's research-and-development copyright notice. No patient dataset has been published.

Restore the original release using the commands in [the frozen checkpoint](../CHECKPOINT.md), then download each supplemental release, verify its `SHA256SUMS` in a separate directory and extract its archive at the repository root. For split archives, concatenate the numbered parts in order and verify the combined archive SHA-256 against the manifest before extraction. Use the module contracts for optional model/reference and hardware checks. Wall times and rebuilt executable hashes need not reproduce across environments.
