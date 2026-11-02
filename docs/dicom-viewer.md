# DICOM viewer

The first viewer opens one CT or MR DICOM Part 10 series and creates a self-contained, offline HTML file. It shows slices in the three voxel planes and a rotatable 3D intensity surface. The 3D view is a sampled point cloud controlled by an intensity threshold; it does not automatically identify the heart or perform simulation. The viewer is a research preview, not for diagnosis or treatment.

## Try the synthetic demo

Build the executable once with Rust 1.88 or later, then run the synthetic demo from the repository root:

```sh
cargo build --release -p hemo-viewer --locked
./target/release/hemo-viewer --demo --output /tmp/heart-viewer-demo.html
```

Open `/tmp/heart-viewer-demo.html` in a browser with WebGL enabled. The demo contains generated synthetic images, not patient data. The destination must not already exist. The compiled executable does not need Rust or Python at runtime; it still needs the operating system libraries it was linked against. Run `./target/release/hemo-viewer --help` to see the commands. Verified cross-platform downloads have not yet been published.

For a Windows x86-64 build, the equivalent PowerShell commands from the repository root are:

```powershell
cargo build --release -p hemo-viewer --locked
.\target\release\hemo-viewer.exe --demo --output "$env:TEMP\heart-viewer-demo.html"
```

The Windows executable cross-compiled locally, but it has not been run or visually verified on Windows. The attempted Wine smoke test was blocked because its server could not bind a local socket in the build environment. Use a new output filename if the demo file already exists.

## View a DICOM series

Choose a private output location and pass either a directory containing a single series or explicit files from one series:

```sh
./target/release/hemo-viewer --output /private/path/viewer.html /path/to/dicom-series
```

Open the generated HTML file in your browser. Select XY, XZ or YZ and move the slider to browse slices; change the window limits for contrast. Slice grayscale starts inverted for DICOM MONOCHROME1 and normal for MONOCHROME2; use **Invert grayscale** to change the display. The original modality-rescaled voxel values and the 3D intensity threshold are unchanged by this setting. Mixed grayscale polarities in one series are rejected. Change the 3D threshold and select **Update 3D view**; drag to rotate and scroll to zoom. The application runs locally and the HTML makes no network requests. No Python installation is required.

To focus the 3D preview, open **Limit 3D region**, enter inclusive X, Y and Z bounds and select **Update 3D view**. The coordinates are zero-based indices in the displayed volume, not anatomical coordinates. While the region controls are open, an outline marks the region on slices that cross it. **Reset region** returns to the full volume. Cropping only changes the preview: it does not remove data from the HTML or create a segmentation. The region boundaries can create artificial cut surfaces; use the threshold and slice views to explore them.

The viewer uses its own initial window limits and a simple linear contrast mapping. It does not apply DICOM VOI LUTs, window presets or presentation LUTs; adjust contrast manually. Display output is not a validated reproduction of a diagnostic workstation.

When spatial geometry and the DICOM BIPED coordinate convention are available, the slice view shows approximate patient directions for its screen edges: L/R (left/right), A/P (anterior/posterior), and S/I (superior/inferior). Multiple letters indicate an oblique direction, ordered by contribution; small components are omitted. The letters describe the displayed voxel axes and do not reorient or reslice the image into standard anatomical planes. They are unavailable when the coordinate convention is non-BIPED or unknown, or when spatial geometry is missing. The convention for an absent anatomical-orientation type follows the [DICOM Image Plane Module](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.7.6.2.html). These cues have not been visually or clinically validated.

If an export contains multiple series in nested folders, list the CT and MR series first, then select the code from the list:

```sh
./target/release/hemo-viewer --list /path/to/dicom-export
./target/release/hemo-viewer --series CODE --output /private/path/viewer.html /path/to/dicom-export
```

The list shows a stable code, modality, number of files and image matrix per series. A file may contain multiple frames, so file counts are not necessarily slice counts; a missing or varying matrix is labeled unknown. Codes are derived from series identifiers: they do not expose patient names or descriptions, but they can link repeated listings and are not de-identification. Confirm the intended series independently; the list does not determine anatomy or image quality. Discovery examines at most 10,000 directory entries, does not follow symbolic links inside the tree, and only includes Part 10 CT and MR files with a series identifier in numeric dotted form. Invalid or unreadable DICOM metadata stops discovery; other modalities and non-DICOM files are excluded. The selected series is checked again while loading and still must satisfy the viewer's input and geometry requirements.

**The HTML contains the image-derived volume.** It does not include the original DICOM tags or file names, but it is not de-identified and must be treated as sensitive. On Unix the output is created with owner-only permissions; other platforms use their normal file-permission defaults. The program refuses to overwrite an existing file. Delete the file when it is no longer needed according to your local data policy.

When passing a directory directly without `--series`, only immediate files with a DICOM Part 10 header are considered. Mixed series, inconsistent geometry and unsupported transfer syntaxes are rejected; see [DICOM input details](io-formats.md#dicom-volumes). No physiological phase is inferred. Inputs are bounded by the existing DICOM reader limits.

## Export a volume for other imaging tools

To pass the full decoded volume to tools that accept [NRRD](https://teem.sourceforge.net/nrrd/format.html), such as 3D Slicer, choose a new private output path:

```sh
./target/release/hemo-viewer --export-nrrd --output /private/path/volume.nrrd /path/to/dicom-series
```

For an export with multiple nested series, first use `--list` and select the code:

```sh
./target/release/hemo-viewer --series CODE --export-nrrd --output /private/path/volume.nrrd /path/to/dicom-export
```

The attached, uncompressed NRRD stores the full decoded volume as little-endian float32 modality-rescaled values, without the viewer's display downsampling. Its patient-space origin and voxel-axis vectors are in millimetres in the DICOM BIPED left-posterior-superior coordinate system; regular gantry tilt is retained. Missing or inconsistent geometry and non-BIPED coordinate conventions are rejected. A frame-only fallback cannot be exported as a spatial volume. Downstream tools may handle tilted or oblique volumes differently; verify alignment before use.

For multiple slices, the regular through-plane step is the displacement between the first and last physically ordered slice origins divided by the number of intervals. Each source origin must lie within `0.001 × step length + 0.0001 mm` of the resulting affine; duplicate projected positions are rejected. This is a bounded regular-grid approximation, not resampling. The viewer, NRRD comment, and segmentation/import receipts report the maximum source-origin fit residual. It is unavailable for a single slice and is not a measure of registration, contour, or diagnostic uncertainty. See the [preclinical MRI check](dicom-mri-geometry-rounding.md).

The NRRD includes image-derived data and the patient-space origin, even though it does not copy DICOM tags or file names. **It is not de-identified**. On Unix it is created with owner-only permissions; existing files are never overwritten and a failed write attempts to remove the partial file. The file can be large: it uses four bytes per voxel plus a header. This is a research interchange step, not a segmentation, a patient-specific simulation or a validated medical workflow.

The exported 107-slice public CT was read using the independently authored pynrrd 1.1.3 source reader, with a local exception-class shim because its exception module could not be downloaded. All 28,049,408 values matched the previously independent-decoder-checked DICOM viewer payload, and its voxel axes matched; a separate Rust DICOM reader also matched the NRRD origin to the first physical slice. Synthetic tests cover a nonzero origin and regular tilt. This is a limited format and data check: **3D Slicer itself has not been run or visually checked**.

For an explicit seeded intensity component and surface suitable for a research solver input, see [DICOM to a seeded research surface](dicom-segmentation.md). This is not an anatomical classifier or a diagnostic segmentation.

For one CT or MR DICOM file that lacks required spatial geometry, the viewer can instead show its frames in stored order. It labels spatial geometry as unavailable and disables the 3D view: frames may represent time or another dimension, and no spacing or anatomical orientation is inferred. This fallback is limited to a single monochrome file; inconsistent or missing geometry across multiple files still fails.

For display, each volume axis is sampled with an integer stride to at most 512 voxels. The embedded pixels are bounded to 66 MB before encoding; larger volumes are sampled further, prioritizing full in-plane resolution. Integer pixels that fit in 16 bits are stored without value loss; other finite pixels are stored as 32-bit floats. The original and displayed dimensions and stride are shown in the viewer. The 3D view applies an additional sampling step to keep it responsive, so small structures may be missed. The 2D canvas does not reslice oblique data. This is not a diagnostic viewer, a validated segmentation, or evidence of simulation accuracy.

The loader was exercised on a [public, de-identified CT series](https://zenodo.org/records/18225140). Its 107 slices loaded at their original 512 × 512 resolution; a separate Rust DICOM reader matched all displayed voxel values after physical slice sorting and checked the displayed volume axes against the source geometry. The source archive's MD5 was checked against the publisher's published value. The source and generated viewer are not included in this repository.

Earlier checks also used public pydicom samples: [one CT and four MR slices](https://github.com/pydicom/pydicom/tree/95bb2def92d55708f33272b9aa3d4a9e642b8ae9/src/pydicom/data/test_files) and a [two-frame enhanced CT](https://github.com/pydicom/pydicom-data/blob/39a2eb31815eec435dc26c322c27aec5cfcbddb6/data/eCT_Supplemental.dcm). A separate Rust DICOM decoder matched every displayed pixel in those checks, including the enhanced CT after physical frame sorting. The four MR variants used uncompressed, RLE, big-endian and implicit-VR encodings.

Two other public enhanced-MR samples, uncompressed and RLE, were initially **rejected** because they lack required spatial attributes. They now load as ten-frame sequences with 3D disabled. Their displayed values match the fallback decoder's own output, a consistency check rather than an independent decoder comparison. These limited checks do not establish general DICOM compatibility or clinical accuracy. Browser rendering has not yet been visually verified in this environment.

The earlier description of the PCIR sample as cardiac was incorrect. The
[pretrained reconstruction trial](exam-reconstruction-api.md#evidence-and-remaining-work)
found no heart labels, and inspected slices show abdominal anatomy. Its decoding
and grid checks remain valid; they do not demonstrate cardiac reconstruction.
