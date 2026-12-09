# Heart implementation checkpoint — 2026-10-25

The system is **partially implemented**, with substantial native functionality and reproducible validation. This checkpoint preserves the current work; it is not a certificate of clinical accuracy, complete specification coverage or production readiness.

The user's two decisions remain in force: retain **individual de-identified scientific cases**, with API disclosure, and accept approximately **85 ms for the ordinary geometric bypass operation for now**. That latency acceptance does not apply to other operations or the complete pipeline.

## What is implemented

| Area | Current behavior |
| --- | --- |
| Modular foundation | Fourteen Rust crates with explicit interfaces and dependency boundaries; physical units, blood rheology, mesh/graph primitives, shear metrics and numerical input checks. Rust 1.88 is the minimum supported version. |
| Input and geometry | Bounded clinical and mesh ingestion; supported native DICOM encodings; seeded volume segmentation and surface extraction; BVH/k-d queries; Delaunay/Voronoi centerlines; clipping/capping and visualization export. Coverage and accuracy limits are documented. |
| Interventions | Immutable revisions for stents, angioplasty, occlusion, bypass and resection; topology/material/boundary correspondence; rollback and stale-worker rejection; composed bypass/resection/expansion workflows through native, REST and MCP interfaces. Bounded Boolean recovery resolves 10 of 11 preserved synthetic failures, with the remaining case rejected safely. |
| Hemodynamics | Native 0D circuits, chamber elastance and valves; 1D arterial networks, junctions, cycles and RCR outlets; conservative 0D/1D coupling; explicit cardiac circuit configuration integrated into twin sessions and both API adapters. |
| Service and retention | Authenticated REST, native stdio MCP with six declared tools, generated contracts, bounded multipart ingestion, live WebSocket flow/pressure streams, session expiry and cancellation, durable de-identified checkpoints, crash recovery and immutable individual-case storage/downloads. Unsupported scientific operations return explicit errors. |
| Experimental trained 3D inference | A pinned released SEGNN velocity model ported to native Burn CPU and optional Vulkan GPU inference. Versioned tensor records, bounded execution, per-case normalization, provenance checks, all-stage reference parity, repeatability and rigid-motion checks are implemented. The adapter remains separate from the clinical API and twin pipeline. |

The complete requirement-by-requirement matrix is in [the implementation tracker](docs/implementation-status.md). Module documentation and runnable entry points are indexed in [README](README.md).

## Verified at this checkpoint

* **296 workspace tests pass** on Rust 1.95 with default features and separately on Rust 1.88 with CPU-only features. Clippy passes with warnings denied on both; formatting passes; the optional 3D GPU code compiles on Rust 1.88.
* **Four hardware tests pass** on an AMD Radeon RX 6600 XT using Vulkan/RADV: three intervention regressions and a new large-reduction regression. Default tests do not require a GPU or external checkpoint downloads.
* The final 3D acceptance record pins **231 source files, 22 successful commands and six CPU/GPU parity reports**. All 11 stages match the reference within the fixed f32 thresholds, and two ordinary repeats match the traced result exactly.
* For the two released synthetic volumetric cases, GPU inference takes **0.59–0.69 seconds** for 139,063–160,363 vertices, including graph transfer and output readback. GPU final-output relative L2 differences from the Python reference are about **1.63e-6 and 1.80e-6**.
* Relative L2 velocity errors against the supplied CFD fields are **5.86% and 9.38%**. These are two reused public synthetic cases with unverified training/test membership, not independent patient accuracy evidence.
* Rotation/translation checks pass at all 11 stages on a procedural graph with a fixed hierarchy. This validates the operator transformation behavior, not native preprocessing or clinical accuracy.
* Full-case GPU testing exposed a CubeCL reduction dispatch-tail defect. A regression reproduced unwritten outputs; direct component arithmetic and bounded reductions fix the affected path. The failed runs remain preserved alongside the successful evidence.

Evidence: [3D contract and results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/surrogate-3d.md), [final check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/surrogate3d-checks.json), [rigid-motion check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/surrogate3d-equivariance.json), [delivery verification](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/surrogate3d-delivery-verification.json), and [preceding Boolean-recovery acceptance](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/boolean-recovery-checks.json). Historical records describe their own frozen source snapshots; their results are not silently reassigned to later code.

## What is still missing

1. **Complete 3D hemodynamics and coupling.** Resolve the physical units and input-domain contract; implement native volumetric preprocessing, pressure/WSS and cardiac-phase/boundary conditioning; connect valid 3D fields to the 0D/1D loop, twins and API. The current released model predicts steady velocity only. The requested millisecond-per-phase complete solver is not accepted.
2. **Patient and end-to-end scientific validation.** Real-anatomy segmentation/centerline accuracy, automatic anatomical labels and LAD targeting, patient-specific cardiac calibration, hyperemic FFR, clinical WSS/OSI extraction and the complete scan → intervention → postoperative metric workflow remain unvalidated or incomplete.
3. **Remaining geometry and performance work.** General Boolean/contact robustness, unrestricted anatomical coverage, pressure/plasticity calibration, independent cross-sectional area validation and local refresh optimization remain. The accepted ordinary bypass observation does not establish the stent or full-system latency targets.
4. **Open scientific dataset deployment.** Local individual-case retention, schema/list/download APIs and recovery exist. Dataset licensing/card metadata, public hosting and operational publication governance remain unfinished. This private engineering backup is not the public scientific dataset.
5. **Memory and deployment guarantees.** Non-pageable raw buffers, complete raw/GPU/allocator cleanup, production connection/TLS/resource controls, broader hardware coverage and operational acceptance remain pending. No complete memory-erasure or power-loss guarantee is claimed.
6. **Input and numerical coverage.** Additional DICOM codec/irregular-volume support, broader waveform/anatomy validation, continuously varying 1D coefficients and remaining cardiac waveform acceptance are tracked in the detailed coverage matrix.

The next substantive integration work should begin with the 3D physical/input contract and native volume preprocessing. Scientific model adequacy must be established before exposing these experimental arrays as physiological API outputs.

## Repository and private backup contents

The private repository contains the complete current project source, specification, dependency lockfile, CI configuration, tests, scripts, documentation and committed evidence reports. The checkpoint tag is `checkpoint-2026-10-25`.

The matching private GitHub release carries `heart-validation-2026-10-25.tar.zst.part-000` through `.part-002`, a file-by-file SHA-256 manifest and checksums. The three parts reconstruct one archive containing 2,246 files (3.20 GB before compression). It preserves the project-local validation inputs, downloaded research checkpoint/data, upstream source snapshots, frozen intermediate arrays, successful and failed runs, collector scripts and logs. External research assets are a private backup; their inclusion does not establish public redistribution rights or permit adding them to the open patient dataset.

Rebuildable `target/` artifacts, local Python virtual environments/managed interpreter and bytecode caches are excluded. The requirements, package-version records and source hashes needed to reconstruct the validation environments are retained. No project credential files are intended for the repository or release.

To restore the validation files into a fresh clone, download the checkpoint release assets, verify the checksums, then extract the archive at the repository root:

```sh
gh release download checkpoint-2026-10-25 --repo lhemerly/heart --dir checkpoint-assets
(cd checkpoint-assets && sha256sum -c SHA256SUMS)
cat checkpoint-assets/heart-validation-2026-10-25.tar.zst.part-* | tar --zstd -xf -
cargo test --release --workspace --locked
```

Use the module documentation for optional hardware and external-reference checks. Source validation records pin hashes; rebuilding an executable on another environment need not reproduce its binary hash or wall time.
