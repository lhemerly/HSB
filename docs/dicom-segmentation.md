# DICOM to a seeded research surface

`hemo-viewer segment` uses the existing Rust DICOM reader, seeded intensity threshold and marching-tetrahedra surface extractor. The caller chooses a series, a 3D voxel region, a seed, and an intensity range. The output can be passed to `hemo-sim prepare-vessel`. This is a simple **research segmentation**, not an anatomical classifier or diagnostic tool. An intensity-connected component may join unrelated tissue or fail to include the intended structure, even when extraction succeeds.

## Try the complete synthetic workflow

Build the two Rust commands and use the built-in synthetic DICOM ellipsoid. Choose new private output directories:

```sh
cargo build --release -p hemo-viewer -p hemo-sim --locked
./target/release/hemo-viewer segment --demo \
  --config examples/segmentation-demo.json --output /private/path/segmented
./target/release/hemo-sim prepare-vessel \
  --surface /private/path/segmented/surface.vtp \
  --config examples/svzerod/dicom-demo-vessel-setup.json \
  --case examples/svzerod/rcr.json --output /private/path/prepared
./target/release/hemo-sim --solver /path/to/svzerodsolver \
  --case /private/path/prepared/case.json --output /private/path/run \
  --units unverified --provenance 'synthetic DICOM ellipsoid and synthetic R-RCR'
```

The final step requires a trusted native svZeroDSolver as described in [the simulation runner instructions](svzerod-cli.md). The model's path, length, viscosity, unit conversion and boundary conditions are explicit synthetic assumptions. It is a 0D equivalent-resistance example, not a simulation of an anatomical heart.

The [linked imaging-to-fit workflow](imaging-to-multifield-fit.md) can carry this segmentation and its prepared vessel case into the 0D fitting preview with checked file identities.

## Segment a series

List available CT/MR series and independently confirm the intended series:

```sh
./target/release/hemo-viewer --list /path/to/dicom-export
./target/release/hemo-viewer segment --input /path/to/dicom-export --series CODE \
  --config /private/path/segmentation.json --output /private/path/segmented
```

Create the configuration from [the synthetic example](../examples/segmentation-demo.json). `roi_min`, `roi_max` and `seed` are zero-based `[x,y,z]` indices in the physically sorted DICOM volume; ROI endpoints are inclusive. Each ROI dimension must be at least three and the ROI may contain at most 2,000,000 voxels. Surface extraction is further bounded to 2,100,000 cells, 500,000 vertices, 1,000,000 triangles and 64 MiB of VTP output. `threshold_low` and `threshold_high` apply to modality-rescaled voxel values before display windowing or inversion; the tool does not verify their physical meaning. The seed must fall within both ROI and threshold range. `max_selected_voxels` bounds the selected 6-connected component and must be positive and no larger than the ROI. A selected component touching any ROI boundary is rejected; enlarging the region may change the result. All input must satisfy the existing DICOM reader's spatial-geometry, phase and encoding limits, and the coordinate convention must be DICOM BIPED. This does not establish correct acquisition phase, image quality, segmentation or anatomy.

Successful output contains:

- `mask.nrrd`: cropped 0/1 mask, with the cropped origin and original voxel axes in LPS millimetres. The NRRD contains image-derived data and coordinates. Import into an external tool and inspect alignment before interpreting it; 3D Slicer has not been run against this output.
- `surface.vtp`: a closed marching-tetrahedra surface with LPS coordinates in metres. Use `surface_scale_to_m: 1.0` in `hemo-sim` only when its path and the surface really share that frame.
- `config.json` and `segmentation.json`: input settings, source content-set digest, physical affine, mask and surface hashes, seed, counts and limits. The source digest is SHA-256 over the ASCII bytes `heart-dicom-content-set-v1` followed by a zero byte, a little-endian u64 file count and the lexicographically sorted 32-byte SHA-256 digest of each DICOM file. It is independent of filenames and input order and retains duplicates. It identifies bytes but does not authenticate the source or establish a clinical record.

The output directory and files are owner-only on Unix; other operating systems use their normal permission defaults. Outputs are not de-identified and may contain sensitive geometry or linkable hashes. This is not an approved identifiable-patient-data workflow. Existing output directories are not overwritten. If a write fails after directory creation, a partial directory may remain; do not treat it as a completed result.

If a segmentation has already been created in another tool, the separate [labelmap import workflow](dicom-labelmap.md) checks its full grid against the DICOM before extracting a surface. It does not resample or validate the segmentation.

## Evidence and limitations

On the synthetic DICOM ellipsoid, an independent voxel calculation matched all mask values, and tests matched the physical mask and surface coordinates on a regularly tilted stack. The synthetic mask selected 4,184 voxels and produced an 11,304-triangle surface. Three sections of that surface were used to prepare and run a native svZeroDSolver case for 2,001 samples; the pressure-drop equation's maximum residual was `3.38e-12` in the case's unverified numerical units. Hashes link the surface to preparation and the prepared case to the run. These are numerical pipeline checks, not evidence of anatomical or clinical accuracy.

The command also processed the [public 107-slice cardiac CT](https://zenodo.org/records/18225140) using a mechanically selected threshold-connected component in a fixed voxel ROI. An independent connected-component calculation matched all 1,783,701 ROI mask voxels, including the 155 selected voxels, and separately checked the cropped affine and source content-set digest. The selected component was not anatomically identified and was not used as a patient-specific vessel or clinical simulation. The output and source remain local.

To repeat the mask and affine calculation against a full-volume NRRD produced by the viewer, run the following local audit. It requires NumPy for the audit only; neither Rust command requires Python at runtime. The audit checks the mask and output hashes against the report, but does not independently verify that the exported NRRD came from the asserted DICOM files.

```sh
python3 scripts/validate_seeded_mask.py /private/path/volume.nrrd \
  /private/path/segmented/mask.nrrd /private/path/segmented/config.json \
  /private/path/segmented/segmentation.json /private/path/segmented/surface.vtp
```

The earlier [synthetic CT refinement study](ct-to-1d-phantom-plan.md) retains a failed predeclared segmentation-area refinement gate. This feature does not resolve that failure. External-tool segmentation and inspection, robust anatomy-specific segmentation, centerline identification and registration, patient measurements, uncertainty and validation all remain open.

A bounded [mask-to-volume research converter](mask-to-volume-cli.md) can turn the saved binary mask into a staircase tetrahedral volume. Coarsening changes geometry; it does not establish anatomical or clinical validity.
