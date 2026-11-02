# Import and review anatomy for an uploaded exam

The Rust exam API now accepts an external scalar NRRD labelmap for a selected
CT/MR image group. It checks physical alignment, extracts one explicitly chosen
label and prepares a private mask, closed VTP surface and labeled 3D mask
preview. The source exam, labelmap and derived geometry stay linked by hashes
and an anatomy revision UUID. This supplies the anatomy-import step between
image upload and native model preparation.

Segmentation can be prepared in an existing tool. For example,
[3D Slicer documents exporting a scalar labelmap with a selected reference volume](https://slicer.readthedocs.io/en/latest/user_guide/modules/segmentations.html#export-segmentation-to-labelmap-volume).
Download the exam's `volume.nrrd`, use it as that reference and export the label
you intend to import. Application-level Slicer interoperability has not been
run here. The existing [NRRD subset and alignment requirements](dicom-labelmap.md)
apply: 3D spatial scalar integer data, raw/gzip, LPS/RAS and declared units.
Layered `.seg.nrrd`, detached data, NIfTI and mismatched grids are unsupported.
No registration, resampling or automatic anatomical identification is performed.

Multi-region sources can now retain [numeric neighboring-region interfaces](label-interface-pressure.md)
in the report. The API summary includes `surface_interfaces` with region labels,
facet counts/areas and unclassified coverage. The selected wall geometry remains
unchanged; these numeric tags require caller anatomical interpretation.

## Routes

All routes require the authenticated exam owner. Missing and foreign assets
both return 404. The generated [OpenAPI contract](openapi.json) describes
request schemas and error responses.

| Method | Route | Behavior |
| --- | --- | --- |
| POST | `/v1/exams/{id}/anatomy` | Multipart `options` and `labelmap`; returns 202 and the anatomy revision. |
| DELETE | `/v1/exams/{id}/anatomy/{anatomy_id}/job` | Cooperatively cancel that exact preparation job. |
| PUT | `/v1/exams/{id}/anatomy/{anatomy_id}/review` | Record the owner's explicit review attestation. |
| GET | `/v1/exams/{id}/anatomy/{anatomy_id}/artifacts/{artifact}` | Read an allowlisted artifact from that ready revision. |

Read `GET /v1/exams/{id}` to poll `anatomy.status`: `processing`,
`cancel_requested`, `ready`, `failed` or `cancelled`. Original exam-preview
status is separate. The preview-cancellation route cancels preview work only;
anatomy work uses its versioned route. Deleting an exam refuses active work.

The multipart options JSON has this shape:

```json
{
  "series_id": "SELECTED_SERIES_ID",
  "label": 1,
  "labelmap_scale_to_m": 0.001,
  "structure": "left_ventricle_myocardium",
  "source": {"kind": "provided_exam"}
}
```

`structure` is a caller declaration. Available values describe left/right
ventricular myocardium or blood pool, left/right atrial blood pool, aorta or
`other`. The service cannot verify their anatomical meaning. Source `reference`
and `license` are optional provenance assertions. Use the actual positive
integer label and coordinate scale; the example scale applies to millimetres.

Uploads require `X-Hemo-Exam-Policy-Ack: private-exams-v4`. The versioned policy
explicitly covers uploaded labelmaps and derived surfaces. New exams and
anatomy records retain their policy version; older exam records still open
with their original version. Host setup and ordinary DICOM upload remain as
described in the [exam API instructions](exam-api.md).

Ready artifacts are `source-labelmap.nrrd`, `mask.nrrd`, `surface.vtp`,
`preview.html` and `anatomy.json`. The cropped mask preserves the image affine;
VTP coordinates are LPS metres. The HTML explicitly identifies itself as a
selected-label mask. The report includes source hashes, selected-voxel count,
grid error/tolerance and surface counts. It provides geometric checks, not an
anatomical quality score. A closed surface is not necessarily a correct heart.

## Review and version behavior

Every imported anatomy begins with `review: pending`. After independently
checking the image/label association, physical geometry, segmentation meaning
and applicable limitations, the owner may submit:

```json
{
  "geometry_checked": true,
  "anatomical_label_checked": true,
  "limitations_acknowledged": true
}
```

All three must be true. The server records `caller_attested` and clears
`anatomical_review_required` for that revision. This is an authenticated caller
assertion; the service does not certify professional credentials, independently
review anatomy or establish clinical suitability. `simulation_ready` remains
false: a native simulation mesh, boundary labels, parameters and loading still
need preparation and validation.

Replacing anatomy assigns a new UUID, removes the previous anatomy assets and
resets review. Requests for stale revisions return 404. Only the current label
import is retained per exam. Exam preview replacement leaves its anatomy assets
intact. A future simulation case must freeze its own exact inputs and review
context rather than depend on mutable current-anatomy pointers.

The existing default work and storage bounds apply. The selected-label crop
plus its margin must fit within two million voxels; surface limits remain
500,000 vertices, one million triangles and 64 MiB encoded VTP. Labelmap and all
derived anatomy artifacts together must fit the store's 500 MB default artifact
budget, separately from the exam-preview budget. Processing is cooperative and
does not interrupt a decoder or surface-extraction call. Restart marks
interrupted work failed and removes incomplete assets. Owner deletion removes
the original exam and current anatomy, subject to the policy's separate handling
of downloaded/in-flight responses and operator backups.

## Observed evidence

The [anatomy API receipt](evidence/exam-anatomy-api.json) records synthetic
upload/review/replacement tests, failed metadata-commit handling, old-record
compatibility, cancellation/recovery and two public-image integration runs.

The public 107-slice cardiac CT plus a separately written numerical-component
labelmap passes alignment, artifact ownership and deletion. Its selected 155
voxels are not an anatomical annotation. A separate public preclinical MRI
phase with its retained LV contour-derived mask also passes the API path:
20 images, 16,643 selected voxels and a 66,760-vertex/133,496-triangle surface.
Its mask and VTP are byte-identical to the earlier CLI outputs. It remains
unreviewed: the source has 37 rasterized inner pixels outside the outer contour,
discarded boundary planes and an unverified pixel convention. See the
[source investigation](dicom-mri-geometry-rounding.md).

These runs exercise the actual Axum router, private file store and background
jobs in-process. They do not verify a network deployment, browser appearance,
anatomical validity, a simulation of either case or medical predictive accuracy.
Source images, masks and surfaces remain outside the repository.

The [native solid API](exam-solid-api.md) can prepare a research model from an
exact ready caller-attested revision and a supplied matching volume. It freezes
that revision and review in the model; later anatomy replacement does not change
or delete the model snapshot. This does not grant anatomical or clinical validity.
