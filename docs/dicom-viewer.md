# DICOM viewer

The first viewer opens one CT or MR DICOM Part 10 series and creates a self-contained, offline HTML file. It shows slices in the three voxel planes and a rotatable 3D intensity surface. The 3D view is a sampled point cloud controlled by an intensity threshold; it does not automatically identify the heart or perform simulation. The viewer is a research preview, not for diagnosis or treatment.

## Try the synthetic demo

With Rust 1.88 or later installed, from the repository root run:

```sh
cargo run -p hemo-viewer --example demo -- /tmp/heart-viewer-demo.html
```

Open `/tmp/heart-viewer-demo.html` in a browser with WebGL enabled. The demo contains generated synthetic images, not patient data. The destination must not already exist.

## View a DICOM series

Choose a private output location and pass either a directory containing a single series or explicit files from one series:

```sh
cargo run --release -p hemo-viewer -- --output /private/path/viewer.html /path/to/dicom-series
```

Open the generated HTML file in your browser. Select XY, XZ or YZ and move the slider to browse slices; change the window limits for contrast. Change the 3D threshold and select **Update 3D view**; drag to rotate and scroll to zoom. The application runs locally and the HTML makes no network requests. No Python installation is required.

**The HTML contains the image-derived volume.** It does not include the original DICOM tags or file names, but it is not de-identified and must be treated as sensitive. On Unix the output is created with owner-only permissions; other platforms use their normal file-permission defaults. The program refuses to overwrite an existing file. Delete the file when it is no longer needed according to your local data policy.

For directories, only immediate files with a DICOM Part 10 header are considered. Mixed series, inconsistent geometry and unsupported transfer syntaxes are rejected; see [DICOM input details](io-formats.md#dicom-volumes). No physiological phase is inferred. Inputs are bounded by the existing DICOM reader limits.

For one CT or MR DICOM file that lacks required spatial geometry, the viewer can instead show its frames in stored order. It labels spatial geometry as unavailable and disables the 3D view: frames may represent time or another dimension, and no spacing or anatomical orientation is inferred. This fallback is limited to a single monochrome file; inconsistent or missing geometry across multiple files still fails.

For display, each volume axis is sampled with an integer stride to at most 256 voxels; the 3D view applies an additional sampling step to keep it responsive. Small structures may be missed. Voxel planes are not labeled as anatomical orientations, and the 2D canvas does not reslice oblique data. This is not a diagnostic viewer, a validated segmentation, or evidence of simulation accuracy.

The loader was also exercised on public pydicom samples: [one CT and four MR slices](https://github.com/pydicom/pydicom/tree/95bb2def92d55708f33272b9aa3d4a9e642b8ae9/src/pydicom/data/test_files) and a [two-frame enhanced CT](https://github.com/pydicom/pydicom-data/blob/39a2eb31815eec435dc26c322c27aec5cfcbddb6/data/eCT_Supplemental.dcm). A separate Rust DICOM decoder matched every displayed pixel, including the enhanced CT after physical frame sorting and 2× in-plane sampling. The four MR variants used uncompressed, RLE, big-endian and implicit-VR encodings.

Two other public enhanced-MR samples, uncompressed and RLE, were initially **rejected** because they lack required spatial attributes. They now load as ten-frame sequences with 3D disabled. Their displayed values match the fallback decoder's own output, a consistency check rather than an independent decoder comparison. These limited checks do not establish general DICOM compatibility or clinical accuracy. Browser rendering has not yet been visually verified in this environment.
