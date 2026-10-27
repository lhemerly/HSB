# Research checkpoint update — 2026-10-27

This is a research platform under development, not a clinically validated
cardiac digital twin. The [detailed checkpoint](checkpoint-current.md) and
[implementation tracker](implementation-status.md) contain the broader
history, evidence and limitations.

## Current capabilities

- The workspace includes 18 Rust crates for clinical and mesh ingestion,
  geometry, intervention revisions, 0D/1D circulation, interfaces and
  retained cases. Synthetic circulation and scenario studies have passed
  their stated checks; this is not clinical intervention validation.
- A research D3Q19 flow solver runs on CPU and Vulkan. Several synthetic
  benchmarks pass, while general pressure-boundary and refinement acceptance
  remains open. Neural velocity implementations and supplied-field analysis
  do not establish an accepted unsteady pressure-capable model.
- Public coronary geometry and fields have been prepared with documented
  provenance. Native P1 section integration and bounded disk selection
  reproduce independent results under unverified unit assumptions.
- A face-connectivity audit of the public mesh found three expected port
  groups after excluding 3,580 plane-crossing cells. These are separated by
  removed-cell gaps, not validated anatomical subdomains or conforming cuts.
- The new tetrahedron plane-splitting primitive passes three analytic tests.
  Its real-mesh audit and conforming mesh assembly remain to be done.

## Key results and remaining work

1. The fixed oblique 3D pressure-boundary tests have not yielded an accepted
   general boundary. Several candidate corrections and their failed gates are
   retained. The original Beltrami pressure-refinement failure also remains.
2. The coronary case's physical units and absolute timestamps are unverified.
   Full-volume endpoint velocity and mean-free pressure mismatches are 45.954%
   and 1.830%, exceeding the fixed 1% periodicity limits. Both candidate
   coronary cut sections also fail their endpoint field limits, although
   selected cut/outlet flow comparisons pass. This case is not admitted as a
   periodic reference.
3. The latest coronary velocity model failed validation. Accepted 3D/0D/1D
   coupling, anatomy-aware conforming domains, end-to-end scan-to-intervention
   prediction and independent patient-level validation are still missing.
4. Mechanics, fluid-structure coupling, detailed valves and myocardium,
   robust broad anatomical labeling, uncertainty and repair-search evidence
   remain future work. Existing components do not establish a full system.
5. Individual de-identified cases are the chosen scientific dataset format;
   public model/CFD assets are the chosen inputs. Licensing, consent, privacy
   review, publication governance and public hosting are unfinished. Removing
   metadata alone does not establish anatomical anonymity.
6. The approximately 85 ms ordinary geometric bypass timing is accepted for
   now; it does not cover stent timing or complete-pipeline performance.

## Verification and backup

The geometry package passed 100 tests on each of Rust 1.95 and Rust 1.88,
including the three split tests. The test logs are retained in
[evidence](evidence/checkpoint-update-hemo-geom-rust195.log) and
[Rust 1.88 evidence](evidence/checkpoint-update-hemo-geom-rust188.log).
Formatting and `git diff --check` passed. Earlier reported tests and hardware
runs apply to the particular frozen source and cases in their linked reports;
they are not a fresh full-workspace validation.

Source, tests, reports and compact evidence are in the private
[repository](https://github.com/lhemerly/heart). The incremental
[research checkpoint release](https://github.com/lhemerly/heart/releases/tag/research-checkpoint-update-2026-10-27)
contains data added or changed since the prior private release manifests.
The comparison covered 40,792 non-excluded data files and found 13 new files;
all 13 archive members were verified against their sizes and SHA-256 hashes.
Earlier remote archives were not downloaded again for this comparison.
Restore the earlier releases in chronological order as described in the
[backup index](checkpoint-current.md), then run from the repository root:

```sh
gh release download research-checkpoint-update-2026-10-27 --repo lhemerly/heart --dir checkpoint-update
(cd checkpoint-update && sha256sum -c SHA256SUMS)
tar -I zstd -xf checkpoint-update/heart-latest-checkpoint-supplement.tar.zst
```

The backup excludes rebuildable environments, caches, nested Git metadata and
symlinks. External research assets remain subject to their source terms. The
private backup is not a public dataset release.
