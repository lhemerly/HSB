# Human cine MRI with matched expert contours

SC-N-03 from the original Sunnybrook training release now passes
[explicit nominal-cycle association](dicom-cine.md#explicit-nominal-cycle-phase-association)
and same-phase external-labelmap import through the actual exam/anatomy API.
The [aggregate receipt](evidence/sunnybrook-variable-rr.json) links source,
independent image/raster and owned API checks. Source images, coordinates and
derived masks/meshes stay private. This is a research preparation feature;
independent anatomical review and physiological patient simulation remain open.

## Preparation assumptions

The publisher's `evaluation_code/compare_contours.m` uses `getPhase` to map
image numbers to cardiac phases and supplies contour coordinates directly to
MATLAB `poly2mask`. Its one-based intrinsic pixel coordinates follow the
[MATLAB coordinate convention](https://www.mathworks.com/help/images/image-coordinate-systems.html).
The source index is an independent test reference, never the runtime grouping rule.

The development helper `scripts/prepare_sunnybrook_contour_mask.py` accepts
`--contour-kind manual --pixel-origin one-based --keep-all-slices` and an explicit
instance list in physical NRRD slice order. For SC-N-03 phase 20 that order is
400, 380, ..., 20. Twenty matching inner/outer expert contour files cover ten
of the twenty acquired planes. The other planes have neither annotation;
`--unannotated-background` explicitly interprets those planes as background.
A half-pair rejects. No acquired plane or matching annotation is discarded,
and no inner/outer crossings are allowed in this case.

The first retained mask audit failed at 638 boundary pixels because the old
Matplotlib point-on-edge behavior was undefined. Manual mode now declares an
explicit convention: include points inside each polygon and within `1e-9` pixel
of its edges, then subtract the inner fill from the outer. Both contour edges
are included before subtraction. This changes 176 voxels (95 added, 81 removed) relative
to the first mask; the failed mask and audit remain retained privately.
An independent ray-crossing fill with a point-to-segment boundary calculation
checks all 1,310,720 mask voxels with zero differences. This verifies the stated
raster rule; it does **not** claim bit-for-bit MATLAB `poly2mask` equivalence,
registration accuracy or medical segmentation validity.

The resulting mask has 4,451 selected voxels. Rust checks its complete affine
against the selected DICOM phase and produces a closed 27,946-vertex,
56,100-triangle surface under the existing anatomy contract. The cropped mask
is 57 × 55 × 12, with background margins inside the original acquisition.
The API test verifies every selected source hash, original timing ranges,
artifact bytes/hashes and foreign-owner rejection. Anatomy review stays
`pending` and `simulation_ready` stays false.

The helper and independent audits are development tools. The upload, grouping,
image conversion, anatomy preparation and API runtime remain Rust.

## Mesh and mechanics status

A separate trusted TetGen run meshes the exact API surface without changing any
of its 27,946 boundary vertices or 56,100 triangles. The result has 33,349 vertices
and 117,008 tetrahedra, one face-connected body, positive volumes and no cells
below the existing relative-determinant gate. Independent total-volume agreement
is `2.1e-16` relative, and Rust reimports the VTU under the existing geometry
contract. The audit's overall exit is nonzero because this mesh exceeds the
older small preview runner's size limit; that is separate from native anatomy
admission. No mesh simplification, surface repair or coordinate conditioning
was used. TetGen remains a separately installed external dependency.

The existing native anatomy preparer also verifies every surface vertex and
facet against this volume. A local small-load control uses arbitrary `E=100 kPa`,
`nu=0.3`, a fixed acquisition-plane end cap, and uniform outward `1 Pa` on every
remaining surface. This load includes both sides of the wall and is explicitly
**not physiological cavity pressure**. It tests the data/model connection;
meaningful patient boundary/material setup remains pending.

The FSILS trial returns native exit zero after 75.4 seconds but reports linear
solver warnings and is rejected. The same prepared case with PETSc GAMG is killed
with signal 9 after 90.3 seconds under the standard 90 CPU/120 wall-second budget.
Both failed trials and their inputs/logs remain retained.

The same prepared case completes with PETSc ILU in 78.2 seconds on one CPU,
under the existing bounded anatomy profile. Both native pseudo-steps pass the
unchanged independent force, reaction, energy/work, fixed-displacement,
small-strain and positive-deformation checks. This accepts discrete balance
for the declared small-load control; it does not validate physiological mechanics.
No solver or physical-audit gate was relaxed.

The actual asynchronous exam API also completes the same case. The test checks
the original image/mask/mesh/setup hashes, refuses preparation before review,
then records an explicit caller research-fixture attestation. It verifies timing
in immutable anatomy/review/preparation snapshots, native results, every retained
artifact's owner/hash checks, and restart recovery. The native API run takes
78.9 seconds; its two result files are byte-identical to the standalone run and
pass the same independent balance audit. Report data/drawing/interaction checks
pass without a browser. Independent anatomical review, physiological model setup,
browser/network acceptance and GPU execution remain open.

## Reproduce the public checks

After retrieving the pinned original SC-N-03 images and expert contours:

```sh
HEART_SUNNYBROOK_CASE=/private/SC-N-03/cine \
HEART_SUNNYBROOK_PIXEL_EVIDENCE=/private/new-pixels.json \
HEART_SUNNYBROOK_PHASE_NRRD=/private/new-phase20.nrrd \
  cargo test -p hemo-viewer --test discovery \
  public_variable_rr_cine_matches_publisher_phases_and_independent_pixels --locked -- --ignored

python3 scripts/prepare_sunnybrook_contour_mask.py \
  --image-nrrd /private/new-phase20.nrrd --contours /private/SC-N-03/contours \
  --slice-instances 400,380,360,340,320,300,280,260,240,220,200,180,160,140,120,100,80,60,40,20 \
  --keep-all-slices --contour-kind manual --pixel-origin one-based \
  --unannotated-background --output /private/new-mask

python3 scripts/audit_sunnybrook_contour_mask.py \
  --prepared /private/new-mask --image-nrrd /private/new-phase20.nrrd \
  --contours /private/SC-N-03/contours

HEART_SUNNYBROOK_CASE=/private/SC-N-03/cine \
HEART_SUNNYBROOK_LABELMAP=/private/new-mask/mask.nrrd \
HEART_SUNNYBROOK_ANATOMY_OUTPUT=/private/new-api-anatomy \
  cargo test -p hemo-api --test exams \
  public_variable_rr_expert_anatomy_import_preserves_timing --locked -- --ignored
```

Use new private output destinations. The tests pin the image set and mask hashes;
these are dataset-specific acceptance checks, not universal image validation.

The native API check additionally requires the pinned exact external mesh/setup
and a separately configured trusted PETSc runtime:

```sh
HEART_EXAM_NATIVE_CONFIG=/private/petsc-native-runtime.json \
HEART_EXAM_API_OUTPUT=/private/new-native-api-store \
HEART_SUNNYBROOK_CASE=/private/SC-N-03/cine \
HEART_SUNNYBROOK_LABELMAP=/private/new-mask/mask.nrrd \
HEART_SUNNYBROOK_MESH=/private/exact-mesh.vtu \
HEART_SUNNYBROOK_SETUP=/private/small-load-control-setup.json \
  cargo test -p hemo-api --test exams native_public_human_cine_small_load_api \
  --locked -- --ignored
```

The [native API configuration](exam-solid-api.md) identifies the Rust runner,
unmodified svMultiPhysics build and its runtime libraries. This dataset-specific
test pins both the mesh and the explicit arbitrary setup; it does not infer them
from an arbitrary upload. Full native outputs and failed attempts stay private.
