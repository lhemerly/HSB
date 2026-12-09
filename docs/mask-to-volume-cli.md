# Convert a segmentation mask to a research volume mesh

`hemo-viewer mesh-mask` turns a binary mask produced by `segment` or `import-labelmap` into a bounded tetrahedral VTU. This creates a **voxel-block approximation**, not a general-purpose anatomical mesher: the surface is stair-stepped, and block coarsening can remove, merge or enlarge structures. It does not identify myocardium, assign fibers or materials, check a segmentation's anatomy, or create a clinically validated model.

## Synthetic end-to-end example

The following uses the viewer's fabricated DICOM demo and a uniform synthetic stimulus. Choose new output directories:

```sh
cargo build --release -p hemo-viewer -p hemo-sim --locked
./target/release/hemo-viewer segment --demo --config examples/segmentation-demo.json \
  --output /private/path/demo-segmentation
./target/release/hemo-viewer mesh-mask --segmentation /private/path/demo-segmentation \
  --stride 2 --output /private/path/demo-volume
./target/release/hemo-sim electrical --mesh /private/path/demo-volume/mesh.vtu \
  --config examples/electrical/br77-mask-demo.json --output /private/path/demo-electrical
./target/release/hemo-sim electrical-dynamics --mesh /private/path/demo-volume/mesh.vtu \
  --electrical-run /private/path/demo-electrical --config examples/electrical/br77-mask-dynamics.json \
  --output /private/path/demo-dynamics
```

The output is a synthetic ellipsoid, not a heart. All cells receive an illustrative electrical stimulus. The solid has an illustrative fixed face, uniform fiber and material, with no pressure or blood flow. The electrical run ends at 0.02 s; later mechanics explicitly assumes no further activation. The settings and probe IDs are specific to this demo and must not be reused blindly on another mesh.

## Prepare a volume

Supply a completed viewer segmentation directory containing `mask.nrrd` and exactly one `segmentation.json` or `import.json`. The command verifies the mask's hash, binary labels, dimensions, origin, axes and selected count against that receipt. These checks do not authenticate the input or establish that the source is correct. The generated points use DICOM BIPED LPS coordinates in metres; `mesh.json` records the source content-set hash, mask and receipt hashes, affine, bounds and output hash.

`--stride` is an integer from 1 to 8 and cannot exceed any mask dimension. The mask grid is divided into non-overlapping blocks of up to that many voxels per axis. Blocks at the upper edge may be smaller; they use only in-bounds voxels and end at the original grid boundary. A block is retained when at least half its actual voxels are selected; ties are foreground. Each retained block covers the corresponding original voxel cells, whose corners are half a voxel from the outer voxel centers. It is split into six conforming linear tetrahedra. Stride 1 preserves the selected **voxel-cell union**, not the earlier marching-tetrahedra isosurface; larger strides explicitly change it. Compare `original_foreground_volume_m3`, `block_foreground_volume_m3` and `block_volume_change_fraction`, and inspect the geometry with an appropriate tool before research interpretation.

Admission is bounded to two million mask voxels, 5,000 vertices and 25,000 tetrahedra, with a 120-second cooperative processing deadline. A nonmanifold boundary, degenerate affine, unsupported NRRD or exceeded limit is rejected; valid-looking disconnected anatomy is not established. The electrical or mechanics runner can impose stricter work and stability limits. `mesh.vtu` carries an integer `mask_block_ijk` cell array mapping each tetrahedron to its coarsened source block. Mesh and source files can contain sensitive geometry; hashes can also be linkable. This is not an approved identifiable-patient-data workflow. The new directory and files are owner-only on Unix; an interrupted write can leave an incomplete directory.

## Evidence and open work

The [synthetic check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/mask-to-volume-plan.md) independently rebuilt block selection, affine coordinates, tetrahedra and volume and checked the electrical output. The [solid check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/mask-to-volume-mechanics-plan.md) records both an initial energy-audit failure and the later precision fix. This demonstrates file and numerical interoperability on a fabricated example. General surface meshing, anatomic tissue labels, mesh-quality and spatial-convergence studies, realistic boundary conditions, patient registration, independent solver comparison and clinical validation remain open. Rendering of the generated VTU has not been visually verified here.
