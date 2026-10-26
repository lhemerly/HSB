# Current engineering checkpoint

This checkpoint records a substantial but incomplete implementation of the cardiovascular digital twin specification. It is not clinical or production acceptance. The original [October 25 snapshot](../CHECKPOINT.md) and all preceding evidence remain frozen; this page includes the subsequent native preprocessing and physical field modules.

The user's decisions remain in force: retain **individual de-identified scientific cases**, disclose that policy through the API, and accept **approximately 85 ms for the ordinary geometric bypass operation for now**. That timing acceptance does not extend to stenting or the complete pipeline.

## Implemented

| Area | Current capability |
| --- | --- |
| Architecture | Fifteen isolated Rust crates, typed physical interfaces, pinned dependencies and a Rust 1.88 minimum. Numerical modules do not depend on transport or storage. |
| Inputs and geometry | Bounded clinical, supported DICOM and surface-mesh ingestion; seeded segmentation and surface extraction; spatial queries, centerlines, clipping/capping and visualization exports. |
| Interventions | Atomic immutable stent, angioplasty, occlusion, bypass and resection revisions; geometry/material/boundary correspondence, rollback and stale-worker rejection; composed revision workflows exposed through REST and MCP. |
| Circulation | Native 0D chambers, valves and circuits; 1D arterial networks, junctions and RCR outlets; conservative closed 0D/1D coupling integrated into twin sessions and both adapters. |
| Services and retention | Authenticated REST, six native MCP tools, generated contracts, bounded ingestion, live pressure/flow streams, cancellation, expiry, durable scientific checkpoints, crash recovery and immutable individual-case list/download APIs. |
| Experimental 3D model | Released SEGNN steady-velocity inference on native CPU/Vulkan GPU, with bounded native graph construction from a supplied labelled tetrahedral volume, provenance and reference parity. Its source-unit contract remains unresolved. |
| Physical field calculations | Separate SI tetrahedral field module for gradients, viscosity, boundary flow, fluid-on-wall traction, TAWSS and OSI from supplied fields and explicit wall selections. Pressure may be supplied; it is not inferred. |

Module contracts and entry points are indexed in [README](../README.md). The [implementation tracker](implementation-status.md) contains requirement-level details and historical evidence.

## Verified behavior

The current compatibility pass has **318 workspace tests passing on Rust 1.99 and 318 on Rust 1.88**, Clippy with warnings denied, formatting, and **four hardware regressions** on an AMD Radeon RX 6600 XT. The preceding [physical-field snapshot](evidence/volume-fields-checks.json) separately records Rust 1.95/1.88 acceptance. See [compatibility notes](rust199-compatibility.md) for the compiler update and [GitHub Actions](https://github.com/lhemerly/heart/actions) for the hosted status of each commit.

The [current acceptance record](evidence/rust199-checks.json) pins 251 source files and 23 successful commands. The physical outputs and both preprocessing graphs match their frozen versions exactly; three full-size CPU/GPU inference comparisons pass every stage with exact repeated predictions. This is regression and numerical evidence, not full-system scientific acceptance.

The [native preprocessing record](surrogate-preprocessing.md) shows exact agreement with all eleven Python graph arrays on two supplied synthetic volumes and byte-identical repeated graphs. Preprocessing took about 3.0–3.8 seconds; GPU velocity inference took about 0.59–0.69 seconds for 139,063–160,363 vertices. The explicit-start profile's descriptive CFD errors were 5.44% and 8.99%. These are reused synthetic cases with unverified training membership, not independent patient accuracy evidence.

The [physical field record](volume-fields.md) includes 48 independent NumPy checks and analytic convergence tests. A synthetic mesh with 117,649 vertices and 663,552 tetrahedra took 269 ms for geometry construction and 36.9 ms for field postprocessing in one release observation. These timings cover separate operations, not the complete scan-to-result pipeline.

Earlier records preserve API/MCP workflows, exact retained-case recovery, intervention rollback, numerical conservation, and bounded Boolean recovery of ten of eleven preserved synthetic failures. Each record applies to its pinned source snapshot; older results are not silently reassigned to later changes.

## Still missing

1. **Complete 3D physics and integration:** establish the trained model's physical units and supported input domain; construct volume meshes and anatomical boundary labels; produce pressure and unsteady boundary-conditioned fields; connect validated outputs to the physical field module, 0D/1D circulation, twins and APIs. The current model predicts steady velocity only.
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
| [Current checkpoint update](https://github.com/lhemerly/heart/releases/tag/checkpoint-update-2026-10-25) | 70 additional Rust 1.99 compatibility files, including full-size inference arrays, command logs, verifiers, manifest and checksums. |

The [backup coverage record](evidence/checkpoint-backup-coverage.json) verifies all 2,527 current validation files against these four manifests. Archive members and uploaded asset sizes/digests are verified. Rebuildable `target/` outputs, Python environments and caches are excluded; dependency/version records are retained. External research weights and datasets remain private research backups whose public redistribution rights have not been established. No patient dataset has been published.

Restore the original release using the commands in [the frozen checkpoint](../CHECKPOINT.md), then download each supplemental release, verify its `SHA256SUMS` in a separate directory and extract its archive at the repository root. Use the module contracts for optional model/reference and hardware checks. Wall times and rebuilt executable hashes need not reproduce across environments.
