# Current engineering checkpoint

The cardiovascular digital twin is substantially implemented but incomplete. No
clinical, production or full-system acceptance is claimed. The source and research
artifacts are backed up in the private [lhemerly/heart](https://github.com/lhemerly/heart)
repository. The [specification tracker](implementation-status.md) retains the
requirement-level evidence and experiment history; the original
[October 25 checkpoint](../CHECKPOINT.md) remains frozen.

The user's decisions are recorded: retain **individual de-identified scientific
cases**, disclose retention through the API, continue with **public model/CFD
assets**, and accept **approximately 85 ms for ordinary geometric bypass for now**.
The timing decision does not relax stent or complete-pipeline targets.

## Implemented

| Area | Current capability |
| --- | --- |
| Architecture | Sixteen isolated Rust crates, typed physical interfaces, pinned dependencies and Rust 1.88 compatibility. Numerical modules are separate from transport and storage. |
| Inputs and geometry | Bounded clinical, supported DICOM and surface/volume-mesh ingestion; seeded segmentation, surface extraction, spatial queries, centerlines, clipping/capping and visualization exports. General anatomical labeling and robust automatic volume generation remain incomplete. |
| Interventions | Immutable stent, angioplasty, occlusion, bypass and resection revisions with rollback, geometry/material/boundary correspondence and stale-worker rejection. Composed workflows are exposed through REST and MCP. |
| Circulation | Native 0D chambers/valves/circuits, 1D arterial networks/junctions/RCR outlets and conservative closed 0D/1D coupling in twin sessions and both adapters. |
| Physical fields and ports | SI tetrahedral gradients, viscosity, signed flow, mean pressure, pressure power, wall traction, TAWSS and OSI from supplied fields. Flow prescription, conservative face-flow projection and caller-supplied rigid multiport matching are implemented. |
| Neural computation | Released steady-velocity SEGNN inference and a separate configurable MeshGraphNet core on CPU/Vulkan, with reference and stage parity. These numerical implementations do not establish accepted pressure-capable unsteady physics. |
| Native geometry descriptors | Bounded tetrahedral-edge graph distances, deterministic multi-source ownership, mesh-Voronoi coarsening and local distance gradients. The reusable interface accepts admitted geometry only. See [native geodesics](native-geodesic.md). |
| Services and retention | Authenticated REST, six native MCP tools, generated contracts, bounded uploads, live pressure/flow streams, cancellation, expiry, durable individual-case checkpoints, crash recovery and immutable case list/download APIs. |
| Public CFD preparation | Four admitted coronary development volumes and a healthy 701,795-vertex / 3,831,813-tetrahedron volume with complete wall/26-port partition and 201 pressure/velocity snapshots. Exact boundary identity and native field/port witnesses are preserved. Source physical units and timestamps remain unverified. |

## Direct numerical flow research

An isolated D3Q19 lattice-Boltzmann research module now provides CPU and optional hardware Vulkan execution with explicit trial/commit state and cancellation. Fixed synthetic channel and three-dimensional shear benchmarks pass their declared gates on both backends. A separate nonlinear three-component Beltrami case **fails its pressure-refinement gate** on both backends: the middle grid is less accurate than the coarse grid. An independent audit reproduces the failure; a post-hoc pressure trace is suggestive of an acoustic transient but does not establish its cause. This is not acceptance of general 3D flow, clinical accuracy, or 3D/0D/1D coupling. See [direct-flow results](direct-flow-benchmark.md).

## Latest evidence and model status

The [healthy-case adapter](healthy-coronary-case.md) now supplies a separate
stratified sample, native geometry features, targets and geometric regional
weights. Its pinned cohort loader prepares four training cases with **253 usable
frames and 36 regional selections**. The [380-source check record](evidence/healthy-coronary-case-checks.json)
preserves all 373 preceding sources and passes authored, independent case and
cohort checks. The original samples/manifests and reserved evaluation remain
unchanged. No new model fit or scientific acceptance is claimed.

The preceding [native check record](evidence/native-geodesic-checks.json) pins **373 source
files** and passes eleven commands. **378 workspace tests pass on each of Rust
1.99 and 1.88**, with formatting and Clippy warnings denied; three explicit
hardware tests are ignored. The [independent geometry audit](evidence/native-geodesic-audit.json)
checks all 27 healthy-volume source queries, every predecessor, local gradients
and quotient topology. All 114 numerical files match exactly across toolchains
and reversed seed ordering. These are numerical/software checks, not clinical
or learned-model accuracy acceptance.

The [healthy reference preparation](coronary-healthy-reference.md) verifies exact
project/result volume correspondence and anchors label surfaces to the exact
solver boundary. Six full-volume field arrays match native decoding. Three
snapshots pass 156 native port comparisons across Rust 1.99 and 1.88. All 201
prepared samples and traces are finite and source-bound; native port witnessing
covers those three snapshots, not every full-volume frame.

The new [geometry-only module and audit](native-geodesic.md) add native port-distance
and gradient witnesses plus a mesh-Voronoi quotient on that volume. The new adapter completes sampled training features and supplies explicit
geometric strata. Anatomical regional validation, sampling convergence and an
accepted model remain unfinished. The existing preparation and training manifests
are preserved.

The latest trained model is **rejected**. It passes all training gates, including
19.502% worst regional velocity error, then fails the frozen development-validation
check: **94.957% global and 155.405% regional velocity error**. Pressure-difference
errors also exceed their limits. See the [training-gated validation](coronary-velocity-gate.md).
Earlier candidate fits, failed preparations and diagnostics remain available;
none is promoted to an accepted solver. Reserved coronary case 0143 and the
sealed AneuG evaluation asset remain unopened.

Earlier GPU evidence includes 208 native CPU/Vulkan stages matching the prior
executable exactly, independent PyTorch parity, and a sampled return-edge graph
median of 46.4 ms after reduction optimization. That is a sampled neural-kernel
measurement; it does not establish full-volume or full-pipeline latency. See
[compact neural reductions](mgn-reduction.md). No new GPU benchmark is claimed
for the geometry-only addition.

## Still missing

1. **Accepted unsteady 3D physics:** resolve and revalidate the direct solver pressure-refinement failure, extend boundary and geometry coverage, verify units and supported domains, extend
   anatomy coverage and obtain a model that passes independent pressure and
   velocity accuracy gates, and validate behavior on changed anatomy.
2. **Complete circulation integration:** connect an accepted stateful 3D model
   conservatively to 0D/1D circulation, field/shear calculations, twin state and
   API feedback. Current rigid maps and supplied-field calculations cover only
   parts of this workflow.
3. **Patient and clinical validation:** anatomical labeling/targeting, cardiac
   calibration, hyperemic FFR, real-anatomy accuracy and the complete
   preoperative/intervention/postoperative workflow.
4. **Remaining geometry, input and numerical coverage:** general Boolean/contact
   robustness, calibrated pressure/plasticity, independent cross-sectional area
   measurements, broader DICOM/irregular-volume support and broader 1D waveform
   and anatomy acceptance.
5. **Performance and deployment:** remaining stent/full-pipeline targets, local
   refresh and hardware coverage, production TLS/connection/resource controls,
   non-pageable raw buffers and complete raw/GPU/allocator cleanup guarantees.
6. **Public dataset operation:** dataset-card metadata, licensing, public hosting
   and operational publication governance. Individual-case storage exists; no
   public scientific dataset is deployed.

## Private backup

Git preserves source, specification, lockfiles, CI configuration, tests, validation
scripts, documentation and evidence summaries. Private release assets preserve
large reference inputs, trained/rejected weights, intermediate arrays, source
snapshots, exact validation executables, logs and failed attempts. Rebuildable
`target/`, Python environments and caches are excluded; version/dependency records
are retained. External research assets remain private backups under their source
terms. No public redistribution or patient validation is asserted.

The latest [healthy-case release](https://github.com/lhemerly/heart/releases/tag/healthy-coronary-case-2026-10-26)
adds the stratified case, training cohort, native witnesses and independent checks.
The [backup coverage record](evidence/healthy-coronary-case-backup-coverage.json)
reconciles **9,625 validation files (44,820,859,744 bytes)** against **38 private
release manifests**. Local archive-member verification and remote uploaded asset
size/digest verification are separate checks.


The new [direct-flow private release](https://github.com/lhemerly/heart/releases/tag/direct-flow-checkpoint-2026-10-26) preserves the complete synthetic direct-flow validation directory, including failures, source snapshots and exact executables. The earlier 38-release coverage record is historical and does not include these new files. Rebuildable `target/`, environments and caches are not backed up. Restore the new files with `gh release download direct-flow-checkpoint-2026-10-26 --repo lhemerly/heart`, verify `SHA256SUMS`, and extract the `.tar.zst` archive from the repository root.
