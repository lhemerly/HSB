# External tetrahedral mesher probe

## Plan

Evaluate [TetGen 1.6.0](https://github.com/libigl/tetgen/tree/e05aca7df74e3f531bc35733ed87d36d437266c5) as a **separate local research executable**, without linking, bundling or copying its implementation into Heart. Its source is AGPL-3.0; future distribution or commercial integration needs an appropriate licensing review. The test uses the already generated [preclinical MRI contour-mask surface](dicom-mri-geometry-rounding.md), not an independently verified anatomical reference. The input had 37 rasterized contour crossings, unverified pixel-coordinate convention and discarded first/last contour planes. Its mesh is explicitly not a clinical or anatomical claim.

Convert the existing closed triangulated VTP surface in LPS metres to TetGen `.smesh` without changing vertices or facets; preserve hash identity and do not specify fabricated regions or hole points. Run a surface-preserving PLC tetrahedralization (`-pY`) under a local wall-time limit. Record failures and do not repair or silently remove problematic facets. If it completes, check every tetrahedron's finite coordinates and signed volume, compare the total with the input surface's signed volume, and compare output boundary faces to the input triangles. Also report the node/cell counts against Heart's current 5,000-node and 25,000-cell preview limits. Matching these purely geometric checks is not a convergence, tissue, mechanical or clinical validation, and a two-dimensional contour-derived surface may be nonphysical even when topologically valid.

## Initial result and declared quality follow-up

The initial external run completed, but warned of 14 unrecovered segments. Its output preserves all 66,760 original vertices and replaces 38 original boundary triangles by 76 triangles. An additional geometric audit found that the children partition the same planar parent facets: all child vertices are contained, child interiors do not overlap, and areas agree within the declared floating-point tolerances. This is a boundary subdivision observation, not a claim that the warning can be ignored universally. The total tetrahedral volume agrees with the input surface to approximately `4.9e-16` relative error. However, the result contains 67,462 nodes and 197,541 tetrahedra, including 11 cells with determinant divided by maximum edge length cubed below `1e-8`. It exceeds the preview limits and contains extremely thin cells; no mechanics simulation is justified by this run.

As a separate bounded quality trial, run `-pYq1.4/5S100000C` against the identical source in a separate directory, requesting radius-edge refinement, a five-degree minimum dihedral target, at most 100,000 added points and TetGen's consistency check, with a 90-second wall-time limit. Targets are requests, not guarantees. Retain the baseline and repeat the same independent geometric, size and thin-cell diagnostics; do not accept the mesh merely because the program completes. The source remains the same uncertain contour-derived geometry.

## Declared image-grid conditioning trial

The quality trial still contains one tetrahedron below Heart's default `1e-12` relative-determinant admission limit. All source surface vertices lie on the mask's half-voxel lattice to within approximately `3.6e-14` voxel coordinates; reconstruction through the image affine changes world-coordinate components by at most approximately `3e-17` metres. As a separate numerical-conditioning trial, represent those source vertices in exact integer half-voxel coordinates, retain the same facets, and mesh there with `-pYq1.4/5S100000C` under the same wall-time bound. Record the full affine and source hashes. Reject non-lattice inputs or duplicate normalized coordinates. Map all output points back through the affine, verify source-node correspondence, and restore the original source vertex bytes numerically for those nodes. Independently repeat the geometric audit in world coordinates. The anisotropic image-grid metric changes the Delaunay/refinement problem, so final shape and size checks must use physical coordinates; this trial does not establish optimal meshing, image accuracy, or clinical suitability.

## Observed conditioned result

The conditioned trial completed in approximately 10 seconds locally. After restoration, it preserves all 66,760 source vertex coordinates and all 133,496 boundary triangles exactly in the TetGen-input indexing. It contains 80,594 nodes and 285,611 tetrahedra. All tetrahedra have positive finite volume; the minimum determinant divided by longest-edge cubed is approximately `3.58e-4`, above the existing `1e-12` geometry threshold. Its enclosed volume agrees with the source surface to approximately `6.1e-16` relative error. The conditioning reconstruction changes source-coordinate components by less than `3e-17` m before their original values are restored. This result supports image-grid conditioning for this particular mask-generated surface; it is not evidence that arbitrary or non-lattice anatomical meshes should be snapped to a grid.

| Trial | Nodes | Tetrahedra | Cells failing Heart's default relative-determinant limit |
| --- | ---: | ---: | ---: |
| Original physical coordinates, `-pY` | 67,462 | 197,541 | 11 |
| Physical-coordinate quality trial | 94,631 | 383,084 | 1 |
| Conditioned coordinates, restored to metres | 80,594 | 285,611 | 0 |

The Rust `tetgen_to_vtu` example admitted the conditioned physical mesh through `TetrahedralMesh` using the unchanged library limits, and wrote a standard VTU plus an input/output hash receipt. The existing independent VTU-import path admitted that saved output again. All 80,594 coordinates and 285,611 connectivity records matched the external mesh exactly after this round trip. A generated single-tetrahedron control exercises unit conversion, external meshing, both Rust conversions, geometric audit, malformed connectivity and no-overwrite checks without research subject data.

The [aggregate evidence](evidence/tetgen-preclinical-aggregate.json) records the three trials, implementation hashes and geometry-admission result without source images or mesh coordinates.

**The current preview simulation runners still cannot use this mesh:** their 5,000-node/25,000-cell admission limits are separate from the larger geometry-library limits. The audit deliberately returns nonzero because that preview-size check fails, even though its geometric checks pass. No mechanics or electrophysiology simulation was performed, and the contour crossings, boundary-plane truncation and unverified anatomy remain. Next work needs a justified surface reduction or a scalable solver path, plus measured material, fiber, activation and loading data appropriate to the intended use.

The local TetGen executable SHA-256 was `88e25e25ebd0e031295588c835173d31e60123709050b59152e1fca0ecfb9942`. Its source files were checked against the pinned GitHub blob objects before building with `g++`: predicates at `-O0`, the main source at `-O2`. The executable and upstream source are not distributed in this repository.

## Reproduce with a separately installed trusted TetGen

Build the Rust research converters and start with the private imported segmentation directory from the [MRI probe](dicom-mri-geometry-rounding.md). These examples accept explicit coordinate scales; they do not infer source units. The surface parser can reorder source indices while preserving geometry, so later identity checks refer to the generated SMESH indexing.

```sh
cargo build --release -p hemo-io --example surface_to_smesh --example tetgen_to_vtu --locked
./target/release/examples/surface_to_smesh /private/path/import/surface.vtp 1 /private/path/source.smesh
python3 scripts/condition_image_smesh.py prepare --source /private/path/source.smesh \
  --segmentation /private/path/import --output /private/path/conditioned
timeout 90 /path/to/tetgen -pYq1.4/5S100000C /private/path/conditioned/source.smesh
python3 scripts/condition_image_smesh.py restore --source /private/path/source.smesh \
  --preparation /private/path/conditioned --mesh-prefix /private/path/conditioned/source.1 \
  --output /private/path/restored
python3 scripts/audit_tetgen_surface.py /private/path/source.smesh /private/path/restored/mesh
./target/release/examples/tetgen_to_vtu /private/path/restored/mesh.node \
  /private/path/restored/mesh.ele 1 /private/path/converted
```

Choose new output paths and protect the parent directory. The audit's nonzero status for this large case is intentional; inspect every named check before deciding how to use any output. The standalone converters preserve linear tetrahedral connectivity, reject unsupported point/region attributes, and ignore numerical node markers; they do not assign anatomical boundary labels. Python conditioning/audits require NumPy. The `.smesh`, TetGen outputs, VTU and receipts contain research geometry and potentially identifying hashes and must remain private.

The synthetic external-tool control is optional and requires the same trusted executable:

```sh
python3 scripts/test_tetgen_pipeline.py --tetgen /path/to/tetgen \
  --surface-to-smesh target/release/examples/surface_to_smesh \
  --tetgen-to-vtu target/release/examples/tetgen_to_vtu
python3 scripts/test_tetgen_surface_audit.py
python3 scripts/test_condition_image_smesh.py
```
