# Render a DICOM slice and reconstructed heart

The optional development command `scripts/render_reconstruction_preview.py`
produces static figures from the original DICOM and the reconstruction API's
exported labelmap/surfaces. The standalone visualization client remains a
separate project. This command renders actual pixel and mesh data; it does not
run inference or generate synthetic anatomy.

Use Python 3.11 with the isolated [rendering requirements](../scripts/requirements-reconstruction-preview.txt):

```bash
python3.11 -m venv /private/heart-preview-venv
/private/heart-preview-venv/bin/python -m pip install -r scripts/requirements-reconstruction-preview.txt
```

Download `labels.nrrd` and the available `label-44-surface.vtp` through
`label-50-surface.vtp` artifacts from one ready reconstruction. Keep them in a
private directory. Use the original matching DICOM, rather than a different
series, revision or reformatted volume.

```bash
MPLCONFIGDIR=/tmp/heart-matplotlib /private/heart-preview-venv/bin/python scripts/render_reconstruction_preview.py \
  --dicom /private/CoA_1_bSSFP.dcm \
  --labels /private/prediction/labels.nrrd \
  --surfaces /private/prediction \
  --output /private/new-preview \
  --model 'LinFlo-Net 0.6.0 / seven-region MRI' \
  --attribution 'Data: van Engelen et al., CoA_MRIData (2017), doi:10.18742/RDM01-55; paper doi:10.1186/s12968-017-0341-y. Images: CC BY-NC-SA 4.0.'
```

The output directory must be new. It contains:

- `dicom-and-3d.png`: side-by-side source slice and reconstructed 3D anatomy.
- `flat-dicom.png`: the original grayscale image with a recorded display window.
- `slice-overlay.png`: the same slice with predicted region colors for review.
- `heart-model.png`: the color-coded 3D model.
- `render-receipt.json` and `ATTRIBUTION.txt`: source hashes, slice selection,
  grid comparison, original/rendered triangle counts and dataset attribution.

The current preview input profile accepts classic single/multiframe MONOCHROME2
DICOM with global geometry, plus a labelmap on the identical original grid.
Enhanced per-frame geometry and other photometric formats require another
preview reader; the backend's DICOM support is documented separately. The command
checks dimensions, origin, orientation and spacing before combining images and
labels. It does not register or resample inputs. By default it selects the slice
with the largest predicted LV blood-pool area; `--slice-index` selects an explicit
zero-based acquired slice.

VTP input coordinates must follow the API contract: DICOM LPS **metres**. The
renderer converts these to millimetres. It uses headless Matplotlib, with VTK only
for mesh reading and display-only quadric decimation; an X server or GPU is not
required. `--maximum-render-faces` controls preview detail, default 40,000 across
the admitted surfaces. Original labelmaps and backend meshes remain unchanged;
this setting adds no limit to reconstruction or exported geometry.

The [public demonstration record](evidence/public-dicom-reconstruction-preview.json)
uses an original 200-slice bSSFP MRI from
[King's College London's CoA_MRIData](https://kcl.figshare.com/articles/dataset/CoA_MRIData/16473654).
The source is a previously downloaded public archive member, verified by its
retained SHA-256; a fresh local backend run produces the prediction used in the
figures. All seven regions export successfully, the correction retains its original
prediction, and all 55 artifacts pass size/hash checks after API restart. This
uses the actual HTTP router/store in process because the execution environment
rejects listening-socket binding. The model is an automatic anatomical proposal
requiring review.
Coordinate alignment and successful export do not establish anatomical accuracy.

DICOMs, masks, surfaces and rendered anatomy stay in private validation storage;
they are not published with this script. When sharing a figure, preserve its
source attribution and dataset license. The example dataset's derived figures
carry CC BY-NC-SA 4.0; that applies to these images separately from the repository's
code license.
