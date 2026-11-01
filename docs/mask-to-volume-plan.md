# Synthetic image mask to tetrahedral volume

Convert the synthetic DICOM-derived seeded mask produced by `hemo-viewer segment --demo` into a bounded tetrahedral volume. This is an explicitly selected **voxel-block approximation**: each retained block is a rectangular voxel cell subdivided into six tetrahedra, not a general smooth surface mesher. For this 30 × 28 × 22 mask, choose block stride 2 with ties assigned to foreground. It changes the image-derived boundary and can erase or merge structures. Geometry remains in the mask's LPS metre frame, with voxel centers interpreted from the NRRD affine and voxel corners offset by half an original voxel. The source mask and segmentation receipt must match hashes and recorded geometry; reject inconsistent or nonmanifold results.

Before inspecting results, independently decode the NRRD and reproduce the majority-block selection, affine corner positions and six-tetrahedra-per-block volume. Require every generated tetrahedron to have positive orientation, all neighbor faces to conform, every saved block label to match its source block, total tetrahedral volume to agree with the number of retained blocks times the physical block volume within `1e-12` relative, and the exported VTU to be accepted by the existing tetrahedral reader. Retain the original and approximated foreground volumes and their difference. Then run the existing experimental electrical solver on the output with an explicitly synthetic all-volume stimulus and settings chosen from the recorded mesh bounds, and check that the completed run refers to the exact mesh hash and produces finite outputs. This is a synthetic software integration, not anatomical, electrical-solver, patient or clinical validation. Use no identifiable data.

## Observed geometry and electrical result

The synthetic DICOM mask contains 4,184 selected 1 mm³ voxels. Stride-2 majority selection retained 546 blocks and produced 820 vertices and 3,276 positively oriented tetrahedra. Independent reconstruction passed the block correspondence, affine, topology and volume checks. The voxel-block volume was `4.368e-6 m³`, compared with `4.184e-6 m³` for the source foreground, an increase of `4.398%`; no claim is made that either is anatomical ground truth. The existing electrical runner admitted the exact VTU and completed with all 820 nodes crossing its threshold under the deliberately all-volume synthetic stimulus. Independent checks matched source identities, nodal lumped volumes, stimulus, activation and probe output. These are synthetic software checks, not clinical accuracy or independently validated electrophysiology. The subsequent [mechanics check](mask-to-volume-mechanics-plan.md) reached the solver but its first independent energy gate failed.

To reproduce the synthetic segmentation, conversion and electrical run, follow [the CLI instructions](mask-to-volume-cli.md), then run:

```sh
python3 scripts/audit_mask_to_volume.py /private/path/demo-segmentation /private/path/demo-volume
python3 scripts/audit_mask_electrical.py /private/path/demo-volume /private/path/demo-electrical
```

Both audits require Python and NumPy; neither Rust runner does. The [evidence record](evidence/mask-to-volume.json) pins the synthetic inputs and outputs. The VTU was checked numerically and by the existing reader, but it has not been visually inspected.
