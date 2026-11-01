# Short-axis MRI geometry: rounding investigation

## Observed input and planned check

The public [Sunnybrook preclinical sample](https://github.com/WrightGroupSRI/ep-dataset/tree/bc049db937a64261eb649b05369f9bcc8484a6ba) contains short-axis cine DICOM MRI and corresponding left-ventricle contours. Its electrophysiology points are explicitly simulated. This is a preclinical research dataset, not an identified human clinical case or an outcome benchmark. We selected every twentieth short-axis image from I0001 through I0381: the image headers show the same trigger time and declare 20 cardiac images. The repository includes 400 such DICOM files. This selects one recorded cardiac phase but does not independently verify contour-to-image registration, species, acquisition semantics or segmentation quality.

The local viewer rejected the 20 selected slices as nonuniform. An independent DICOM metadata reader projected the positions along the image normal: adjacent projected gaps range from approximately 4.99937 to 5.00039 mm. The current parser derives the entire stack step from the first pair and compares all slice positions with that extrapolation; an independent three-dimensional calculation gives a 0.01180 mm maximum residual, above the parser's existing approximately 0.00510 mm limit. Deriving the step from the first and last positions gives a 0.000985 mm maximum residual against the same limit. The input positions appear consistent with a regularly spaced grid within the existing tolerance, but this observation alone cannot establish why the metadata differs.

Change the estimated stack step to the endpoint displacement divided by the number of intervals, require each successive projection to be strictly increasing, and retain the current three-dimensional residual bound. Before considering this fixed, add tests that accept bounded coordinate rounding without cumulative extrapolation bias, retain regular tilt, reject a materially displaced middle slice and reject duplicate positions. Then rerun the viewer against the selected source and independently check the resulting affine and image pixels. This is an affine approximation within the stated tolerance, not resampling and not proof of anatomical or clinical accuracy. The real source and generated output remain private.

## Planned contour interoperability probe

As a separate follow-up, use the published inner and outer 2D contours for this same source phase to form a binary *outer-minus-inner* mask on the exported grid. Associate the selected contour files with image instance numbers, then order them by physical slice position rather than filename. Interpret contour x/y as zero-based column/row coordinates as an explicit exploratory convention; the dataset README identifies contours from the image series but does not specify the exact pixel-origin convention. Visually inspect selected contour overlays and retain the uncertainty about registration and anatomy. To meet the importer's closed-surface boundary requirement, set the first and last stack planes to background, explicitly truncating the source contours. Import the labelmap with the existing geometry check and, if admitted, try the existing coarse volume-mesh path. The edited contours, low slice resolution, potential segmentation errors and unverified semantics mean any resulting mesh is a research approximation only. Do not call it a validated myocardium model or connect unrelated subject physiology to it.

The imported experimental mask occupies a cropped grid whose X and Y dimensions are odd. Stride 1 reaches the mesher's tetrahedron limit, while stride 2 is currently refused solely because those dimensions are not divisible by two. To support coarsening without extending the source grid, test a change in which partial edge blocks use their actual voxel dimensions, majority selection uses the actual number of voxels, shared grid vertices stay conforming and the volume report sums actual retained block volumes. Continue rejecting nonmanifold geometry and work above the existing limits. First test an odd-sized synthetic grid with a partial-block tie and exact independently calculated volume; then rerun the public mask. This does not repair the observed contour overlap or validate the anatomical model.

## Observed result

The amended parser loaded the selected 20-slice phase and exported a 256 × 256 × 20 NRRD. An independent DICOM decoder produced the same 1,310,720 float32 values, in physically sorted order. An independent calculation of all source slice origins agreed with the reported maximum fit residual of approximately 0.000985 mm. This is one stack and one phase; it does not establish general MR compatibility or the meaning of the measured geometry.

Eight sampled image-and-contour overlays were visually inspected and the assumed filename-to-instance mapping appeared plausible, but this is not expert segmentation or registration validation. Rasterizing the selected inner and outer contours at zero-based integer pixel centers produced 16,643 wall-mask voxels after the first and last planes were discarded. On the retained planes, 37 rasterized inner-contour pixels were outside the corresponding outer contours. The preparation script **rejects** this case by default; the research probe used the explicit `--allow-crossing-contours` flag and recorded the discrepancy. An independently implemented even-odd ray crossing matched all 1,310,720 resulting mask voxels and reproduced the count of 37. It checks the chosen raster convention, not anatomical truth or subpixel contour crossing. The existing labelmap importer accepted the mask and reported a closed surface; the closed flag is not proof of a correct heart surface.

The partial-edge block change passed synthetic tests on all three odd axes, including a partial-block tie and exact mesh-volume check. The real mask still did **not** produce a usable volume mesh: stride 1 exceeded the tetrahedron limit; stride 2 exceeded the vertex limit; and strides 3 through 6 failed the existing nonmanifold-surface check. No mechanics or circulation simulation was run on this mask. A source-aware segmentation review and a suitable anatomy-preserving meshing approach remain necessary.

A later [external TetGen probe](tetgen-preclinical-probe.md) produced a geometrically admitted volume from the same imported surface after explicit image-grid conditioning. It exceeds preview-runner size limits and does not resolve the contour or anatomical uncertainties above.

## Reproduce the contour probe

The helper scripts require Python 3, NumPy and Matplotlib for the research preprocessing; the viewer and mesher remain Rust executables. Download the pinned public source separately and keep it and the outputs private. Select one phase only after independently verifying DICOM trigger times and physical slice order. For the exact inspected source, copy `I0001.dcm`, `I0021.dcm`, …, `I0381.dcm` into a new phase directory, build `hemo-viewer`, export its NRRD, and use this observed physical-order mapping:

```sh
./target/release/hemo-viewer --export-nrrd --output /private/path/phase.nrrd /private/path/phase
python3 scripts/prepare_sunnybrook_contour_mask.py \
  --image-nrrd /private/path/phase.nrrd --contours /private/path/lvContours \
  --slice-instances 381,361,341,321,301,281,261,241,221,201,181,161,141,121,101,81,61,41,21,1 \
  --discard-boundary-slices --allow-crossing-contours --output /private/path/new-mask
python3 scripts/audit_sunnybrook_contour_mask.py --prepared /private/path/new-mask \
  --image-nrrd /private/path/phase.nrrd --contours /private/path/lvContours
./target/release/hemo-viewer --list /private/path/phase
./target/release/hemo-viewer import-labelmap --input /private/path/phase --series CODE \
  --labelmap /private/path/new-mask/mask.nrrd --label 1 --labelmap-scale-to-m 0.001 \
  --output /private/path/new-import
```

`CODE` is the code printed by `--list`. The helpers record source hashes, caller-asserted instance mapping, excluded planes and the explicit crossing decision. They do not establish that the numbers or images belong together, or validate individual contour pixels. The generated mask, image, metadata and hashes can be sensitive. Do not use for diagnosis or treatment.
