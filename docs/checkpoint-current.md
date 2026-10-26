# Current engineering checkpoint

This checkpoint records a substantial but incomplete implementation of the cardiovascular digital twin specification. It is not clinical or production acceptance. The original [October 25 snapshot](../CHECKPOINT.md) and all preceding evidence remain frozen; this page includes the subsequent native preprocessing, physical field, port observation and flow prescription modules, public CFD reference preparation, normalized MeshGraphNet core, and the October 26 same-geometry and geometry-separated pulsatile experiments.

The user's decisions remain in force: retain **individual de-identified scientific cases**, disclose that policy through the API, and accept **approximately 85 ms for the ordinary geometric bypass operation for now**. That timing acceptance does not extend to stenting or the complete pipeline. Continue with public model and CFD assets; released weights, usable physical units and dataset provenance still need to be established for a pressure-capable unsteady model.

## Implemented

| Area | Current capability |
| --- | --- |
| Architecture | Fifteen isolated Rust crates, typed physical interfaces, pinned dependencies and a Rust 1.88 minimum. Numerical modules do not depend on transport or storage. |
| Inputs and geometry | Bounded clinical, supported DICOM and surface-mesh ingestion; seeded segmentation and surface extraction; spatial queries, centerlines, clipping/capping and visualization exports. |
| Interventions | Atomic immutable stent, angioplasty, occlusion, bypass and resection revisions; geometry/material/boundary correspondence, rollback and stale-worker rejection; composed revision workflows exposed through REST and MCP. |
| Circulation | Native 0D chambers, valves and circuits; 1D arterial networks, junctions and RCR outlets; conservative closed 0D/1D coupling integrated into twin sessions and both adapters. |
| Services and retention | Authenticated REST, six native MCP tools, generated contracts, bounded ingestion, live pressure/flow streams, cancellation, expiry, durable scientific checkpoints, crash recovery and immutable individual-case list/download APIs. |
| Experimental 3D model | Released SEGNN steady-velocity inference on native CPU/Vulkan GPU, with bounded native graph construction from a supplied labelled tetrahedral volume, provenance and reference parity. Its source-unit contract remains unresolved. |
| General neural operator | Separate normalized MeshGraphNet core with configurable channel widths, multiple edge types, bounded CPU/Vulkan inference and independent stage parity. The validation weights are authored and untrained. No physical output interpretation is attached. |
| Pulsatile research workflow | Reproducible pressure/velocity training, coefficient export and native source-unit autoregressive rollout. The geometry-separated fit improves held-out one-step prediction but loses to persistence over 78 steps. No usable trained pulsatile solver is exposed. |
| 3D boundary interfaces | Explicit port observations of signed flow, mean pressure and pressure power; signed-flow prescriptions with profile, wall and symmetry constraints. Actual 0D/1D observations drive the synthetic example, without a 3D solve or feedback. |
| Public pulsatile reference | Four pinned synthetic AneuG-Flow blood-field cases; full-array inspection of the original case and deterministic 2,048-node samples across all 80 frames of the new cases. Timestamps, tensor unit metadata and volume connectivity remain unresolved. |
| Physical field calculations | Separate SI tetrahedral field module for gradients, viscosity, boundary flow, fluid-on-wall traction, TAWSS and OSI from supplied fields and explicit wall selections. Pressure may be supplied; it is not inferred. |

Module contracts and entry points are indexed in [README](../README.md). The [implementation tracker](implementation-status.md) contains requirement-level details and historical evidence.

## Verified behavior

The preceding compatibility checkpoint has **318 workspace tests passing on Rust 1.99 and 318 on Rust 1.88**, Clippy with warnings denied, formatting, and **four hardware regressions** on an AMD Radeon RX 6600 XT. The preceding [physical-field snapshot](evidence/volume-fields-checks.json) separately records Rust 1.95/1.88 acceptance. See [compatibility notes](rust199-compatibility.md) for the compiler update and [GitHub Actions](https://github.com/lhemerly/heart/actions) for the hosted status of each commit.

The [compatibility acceptance record](evidence/rust199-checks.json) pins 251 source files and 23 successful commands. The physical outputs and both preprocessing graphs match their frozen versions exactly; three full-size CPU/GPU inference comparisons pass every stage with exact repeated predictions. This is regression and numerical evidence, not full-system scientific acceptance.

The [native preprocessing record](surrogate-preprocessing.md) shows exact agreement with all eleven Python graph arrays on two supplied synthetic volumes and byte-identical repeated graphs. Preprocessing took about 3.0–3.8 seconds; GPU velocity inference took about 0.59–0.69 seconds for 139,063–160,363 vertices. The explicit-start profile's descriptive CFD errors were 5.44% and 8.99%. These are reused synthetic cases with unverified training membership, not independent patient accuracy evidence.

The [physical field record](volume-fields.md) includes 48 independent NumPy checks and analytic convergence tests. A synthetic mesh with 117,649 vertices and 663,552 tetrahedra took 269 ms for geometry construction and 36.9 ms for field postprocessing in one release observation. These timings cover separate operations, not the complete scan-to-result pipeline.

The [flow-boundary acceptance record](evidence/volume-flow-checks.json) pins 260 source files and thirteen commands: **26 focused field tests pass on both toolchains**, along with workspace Clippy/formatting and **188 independent numerical comparisons**. Previous port and physical-field outputs remain exact, excluding only two recorded wall times. The new module has no full-workspace, hardware or trained-model rerun claim. Hosted CI for the preceding compatibility commit [passed](https://github.com/lhemerly/heart/actions/runs/40252362473); newer commits have their own linked Actions status.

The [public pulsatile reference](public-pulsatile-reference.md) adds 441,558 volume sample points and 32,858 wall points per snapshot, with finite values, stable coordinate identity and retained numerical diagnostics. This preparation step changes no preceding Rust or validation source and makes no new model-inference or clinical-accuracy claim.

The [MeshGraphNet acceptance record](evidence/meshgraphnet-checks.json) pins 273 source files and 17 commands. Twenty-five surrogate tests pass on both Rust 1.99 and 1.88, with workspace formatting/lint and GPU crate lint checks. Four CPU/Vulkan comparisons cover all 22 stages on procedural 28-node and 68,922-node graphs; repeats are exact. The larger authored model takes about 219–220 ms on the RX 6600 XT. These are numerical operator checks, not trained-model accuracy or full-pipeline latency. See the [module contract](meshgraphnet.md).

The [pulsatile workflow record](evidence/pulsatile-training-checks.json) adds 26 successful commands over 276 pinned source files, with the preceding 273 sources unchanged. Both exported selections match all 15 normalized stages and complete 15-frame source-unit rollouts on CPU/Vulkan, with exact native repeats. Rust 1.99/1.88 lint/format and invalid-input checks pass. **Model-quality acceptance fails:** the first learned checkpoint loses to persistence, and the refined selector chooses its untrained linear-extrapolation baseline. The [experiment report](pulsatile-training.md) preserves these failures, the sampled-geometry scope and the reused development evaluation.

The subsequent [geometry-separated experiment](pulsatile-multicase.md) trains on two complete source snapshot ranges, selects on a third geometry and evaluates on a fourth only after freezing the selection. It selects trained update 3,000 of 6,000. On 2,048 sampled held-out nodes, one-step velocity relative L2 is **2.076%**, beating persistence (4.582%) and linear extrapolation (2.414%); pressure also improves. The **78-step forecast still fails**, with velocity error 73.487% versus persistence's 40.859%, and worse pressure error. The [check record](evidence/pulsatile-multicase-checks.json) pins 280 files and 21 successful commands; the preceding 276 sources are unchanged. Both geometries pass all 15 normalized stages and full 78-step CPU/Vulkan parity, exact repeats, independent data/metric audits and seven freeze/overwrite guards. No new Cargo or full-workspace test run is claimed. This is synthetic research evidence, not patient or physiological acceptance.

Earlier records preserve API/MCP workflows, exact retained-case recovery, intervention rollback, numerical conservation, and bounded Boolean recovery of ten of eleven preserved synthetic failures. Each record applies to its pinned source snapshot; older results are not silently reassigned to later changes.

## Still missing

1. **Complete 3D physics and integration:** establish physical units and supported input domains; construct volume meshes and anatomical boundary labels; produce validated pressure and unsteady boundary-conditioned fields; connect those outputs to the physical field module, 0D/1D circulation, twins and APIs. The released trained adapter predicts steady velocity only, and the experimental pulsatile model fails autonomous forecast acceptance. Observation and kinematic boundary interfaces now exist; a conservative 3D time integrator and pressure feedback do not.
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

The original [backup coverage record](evidence/checkpoint-backup-coverage.json) verifies the 2,527 files present at the compatibility checkpoint. The [latest coverage record](evidence/pulsatile-multicase-backup-coverage.json) reconciles current validation files against all ten release manifests. Archive members and uploaded asset sizes/digests are verified. Rebuildable `target/` outputs, Python environments and caches are excluded; dependency/version records are retained. External research assets remain private backups with their respective terms tracked in each source record, including AneuG-Flow's CC BY-SA 4.0 dataset attribution. No patient dataset has been published.

Restore the original release using the commands in [the frozen checkpoint](../CHECKPOINT.md), then download each supplemental release, verify its `SHA256SUMS` in a separate directory and extract its archive at the repository root. Use the module contracts for optional model/reference and hardware checks. Wall times and rebuilt executable hashes need not reproduce across environments.
