# Import a labelmap on a DICOM grid

This research workflow accepts a caller-selected integer label from an external 3D NRRD labelmap, checks its grid against a DICOM series and extracts a mask and surface for the existing simulation-preparation command. It does not perform segmentation, identify anatomy or establish clinical suitability. The external labelmap and DICOM must already be registered; the program does not resample or register them.

## Synthetic example

Build the commands and choose new private paths:

```sh
cargo build --release -p hemo-viewer -p hemo-sim --locked
./target/release/hemo-viewer --demo-labelmap --output /private/path/demo-label.nrrd
./target/release/hemo-viewer list-labels /private/path/demo-label.nrrd --labelmap-scale-to-m 0.001
./target/release/hemo-viewer import-labelmap --demo \
  --labelmap /private/path/demo-label.nrrd --label 1 --labelmap-scale-to-m 0.001 \
  --output /private/path/imported
./target/release/hemo-sim prepare-vessel --surface /private/path/imported/surface.vtp \
  --config examples/svzerod/dicom-demo-vessel-setup.json \
  --case examples/svzerod/rcr.json --output /private/path/prepared
./target/release/hemo-sim --solver /path/to/svzerodsolver \
  --case /private/path/prepared/case.json --output /private/path/run \
  --units unverified --provenance 'synthetic labelmap, DICOM and R-RCR'
```

The example contains generated data and explicit, illustrative numerical assumptions. The model is an equivalent 0D vessel, not a 3D anatomical heart or a patient prediction. `list-labels` displays numerical values and voxel counts; it does not infer what they represent. Counts and file hashes may be linkable sensitive information.

The [linked fitting workflow](imaging-to-multifield-fit.md) can consume this import and the prepared vessel case, requiring the original labelmap so its hash is checked again.

The same parser, alignment and extraction implementation now serves the
[private anatomy API](exam-anatomy-api.md), which attaches labelmaps to owned
uploaded exams and records version-specific caller review.

## Import a DICOM-associated labelmap

For a CT/MR export, list the series and independently confirm which one is intended. Export a **3D scalar labelmap** from the segmentation tool using that volume as its reference geometry. [3D Slicer's documentation](https://slicer.readthedocs.io/en/latest/user_guide/modules/segmentations.html) describes the reference-volume export option. The direct Slicer workflow has not yet been run in this environment; inspect the exported labelmap and its label meaning independently.

```sh
./target/release/hemo-viewer --list /path/to/dicom-export
./target/release/hemo-viewer list-labels /private/path/labels.nrrd --labelmap-scale-to-m 0.001
./target/release/hemo-viewer import-labelmap --input /path/to/dicom-export --series CODE \
  --labelmap /private/path/labels.nrrd --label LABEL --labelmap-scale-to-m 0.001 \
  --output /private/path/imported
```

`LABEL` is a caller-selected positive integer; all voxels with that value are included, including disconnected components. No label is selected by name or anatomy. `labelmap-scale-to-m` converts the NRRD spatial coordinates to metres: `0.001` is appropriate **only if** the labelmap coordinates are in millimetres. If `space units` is present, the scale must agree with its declared `mm`, `cm` or `m` units. Supported coordinate spaces are LPS and RAS; RAS coordinates are converted to LPS. The DICOM must use BIPED coordinates and satisfy the existing reader's geometry and phase constraints.

The importer requires the same three dimensions and compares the labelmap and DICOM physical coordinate at all eight grid corners. The maximum allowed **per-coordinate-component** difference is the smaller of `1e-5 m` (0.01 mm) and 1% of the shortest DICOM voxel-axis length. It rejects a mismatch and never silently resamples. Matching headers are a consistency check, not proof that the mask was generated from that image or that either header is correct. The source label is rejected if it touches any image boundary; its bounding box plus a one-voxel margin must fit within 2,000,000 voxels. The existing surface limits are 2,100,000 cells, 500,000 vertices, 1,000,000 triangles and 64 MiB of VTP output.

Supported inputs are attached, 3D, spatial, scalar NRRD with raw or gzip data and 8-, 16- or 32-bit signed or unsigned integer voxels. Multibyte values require an explicit little or big endian field. Detached data, other encodings, nonspatial axes and 4D/overlapping segmentations are rejected. Slicer's segmentation-specific metadata is also rejected: `.seg.nrrd` may encode layers or extent offsets with semantics this importer does not implement. Export a conventional scalar labelmap with the reference volume instead, and verify it in the source tool. This is a limited NRRD subset, not general Slicer interoperability.

The new directory contains `mask.nrrd`, `surface.vtp` and `import.json`. The mask is cropped to the selected label's bounding box with a one-voxel margin and retains the DICOM LPS affine, in millimetres. The VTP uses LPS coordinates in metres; use `surface_scale_to_m: 1.0` only with a path in that same frame. The report records the selected label, the labelmap hash, DICOM content-set hash, both normalized affines, corner discrepancy, bounding box and output hashes. The source labelmap is not copied. Hashes identify bytes and do not authenticate them or establish source identity. Mask, geometry, labels and hashes can be sensitive; outputs are **not de-identified**. The directory and files are owner-only on Unix, existing directories are not overwritten, and a failed write can leave a partial directory. This preview is not an approved identifiable-patient-data workflow.

## Evidence and limits

Automated tests exercise raw LPS, gzip big-endian RAS, a regularly tilted DICOM grid, voxel-label extraction, source/output hashes and owner-only files. They reject shifted grids, missing or boundary-touching labels, scale conflicts, four-dimensional input and segmentation-specific metadata. A synthetic labelmap written by independently sourced [pynrrd 1.1.3](https://github.com/mhe/pynrrd/tree/v1.1.3) imported against the demo DICOM; the independent reader matched all 10,560 cropped mask voxels and the affine. Its surface was used for a three-section svZeroDSolver case that completed 2,001 samples. The labelmap was generated from the same synthetic mask, so this is an interchange and integration check, not an independent segmentation.

The external-writer check can be reproduced with NumPy and pynrrd 1.1.3 installed separately. Start with the synthetic seeded output from [the segmentation demo](dicom-segmentation.md#try-the-complete-synthetic-workflow), then create a new labelmap and import label 2:

```sh
python3 scripts/make_demo_external_labelmap.py /private/path/segmented /private/path/pynrrd-label.nrrd
./target/release/hemo-viewer import-labelmap --demo --labelmap /private/path/pynrrd-label.nrrd \
  --label 2 --labelmap-scale-to-m 0.001 --output /private/path/pynrrd-import
```

Python is used for this independent test only; the application and solver runner do not require it at runtime.

As a separate real-image grid check, the earlier numerical component from the public cardiac CT was placed into a full-volume labelmap by the independent writer, then imported against the original 107 DICOM slices. The independent reader matched all 1,920 cropped voxels and the affine. This labelmap came from the project's earlier threshold component; it is not an anatomical annotation or evidence of patient-specific simulation accuracy. The input data and results stayed local.

The Slicer application itself was not run: an attempt to download the official Linux distribution timed out without receiving bytes. Broader external-tool testing, actual expert-labeled anatomy, image identity and registration, physiological parameters, clinical validation and a secure patient-data lifecycle remain open.
