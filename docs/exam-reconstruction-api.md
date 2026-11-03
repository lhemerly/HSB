# Cardiac reconstruction API

This repository delivers the backend. Visualization and interactive label editing
belong to a separate application. The reconstruction API returns data and jobs:
owned CT/MR prediction, full-grid labels, per-region masks and VTP surfaces,
immutable corrected revisions, and explicit selection into reviewed anatomy.
No new visualization or editing UI is included.

The current pretrained baseline is the published TotalSegmentator 1.5.7 Task253,
fold 0, using the vendor's preprocessing and nnUNet implementation. It proposes
five classes: 44 myocardium, 45 left atrium, 46 left ventricle, 47 right atrium and
48 right ventricle. The four chamber classes are blood pools. Class 44 is the
model's general myocardial class, not independently identified LV/RV tissue.
The short-axis cine MRI baseline is the published nnU-Net ACDC **2D fold 0** model,
using the installed nnunet-customized 1.2 inference implementation and vendor
plans/postprocessing. It predicts **44 LV myocardium, 46 LV blood pool and 48 RV
blood pool** from a **short-axis cine MR phase**. Atria are outside its coverage.
The class-44 meaning therefore depends on `runtime.profile`:
`ct_whole_heart`, `mr_cine_ventricles` or `mr_3d_whole_heart`. The cine MRI weights carry
[CC BY-NC 4.0 terms](https://zenodo.org/records/4003545); they are not bundled or
licensed for commercial use by HEART. This baseline uses one 2D fold, rather
than the published multi-network ensemble. Neither model establishes medical
suitability or a claim to the latest state of the art.

The optional **3D whole-heart MRI** profile uses published LinFlo-Net 0.6.0
combined-4 weights and the matching seven-region template. It proposes the four
blood-pool chambers, LV myocardium, ascending-aortic blood pool and pulmonary
artery: labels 44–50. The vessel coverage follows the
[MM-WHS proximal-trunk definitions](https://zmiclab.github.io/zxh/0/mmwhs/data.html).
It requires a 3D whole-heart MR acquisition, such as bSSFP, rather than a stack
of short-axis cine slices. The [weights](https://zenodo.org/records/20802633)
are CC BY 4.0 and the [vendor package](https://pypi.org/project/linflonet/0.6.0/)
is MIT licensed. Neither MRI profile supplies valve leaflets, fibers, scar,
material properties or an unloaded reference configuration. A template-shaped
prediction does not independently establish heart presence or correct anatomy.

## Routes

All routes require the existing bearer authentication. Foreign and missing assets
both return 404. The exam response includes `reconstructions` so clients can
reconcile a lost POST response before retrying.

| Method | Path under `/v1/exams/{id}` | Purpose |
| --- | --- | --- |
| POST | `/reconstructions` | Start a prediction with the selected series and optional/required profile; examples below. |
| GET | `/reconstructions/{reconstruction_id}` | Read status, provenance, region outcomes and artifact hashes. |
| DELETE | `/reconstructions/{reconstruction_id}/job` | Cancel that exact job. |
| DELETE | `/reconstructions/{reconstruction_id}` | Delete a terminal revision after its child corrections. |
| GET | `/reconstructions/{reconstruction_id}/artifacts/{artifact}` | Download an allowlisted artifact. |
| POST | `/reconstructions/{reconstruction_id}/corrections` | Upload a new full-grid corrected labelmap. |
| POST | `/reconstructions/{reconstruction_id}/anatomy` | Select `{"label":46}` into pending-review anatomy. |

Creation, correction and anatomy selection require the current
`X-Hemo-Exam-Policy-Ack: private-exams-v5` before the request body is read.
Select an available profile from `/v1/capabilities` →
`exams.reconstruction_profiles`:

```json
{"series_id":"...","profile":"ct_whole_heart"}
{"series_id":"...","profile":"mr_cine_ventricles","mr_short_axis_cine":true}
{"series_id":"...","profile":"mr_3d_whole_heart"}
```

Cine MRI requires the explicit short-axis cine attestation. Whole-heart MRI
requires explicit `profile: mr_3d_whole_heart` and `mr_short_axis_cine` omitted
or false, attesting that the caller selected a suitable 3D whole-heart
acquisition. DICOM modality alone does not establish acquisition suitability.
The selected profile is retained in `runtime.profile` on every revision.
Existing CT and cine MRI clients may omit `profile` when exactly one installed
worker matches the modality; cine still requires its attestation. If multiple
profiles match, clients must choose one explicitly. An unavailable worker
returns 503 and a mismatched profile/modality returns 422.

Prediction and correction return 202 with `Location`; poll that resource until
`ready`, `failed` or `cancelled`. `cancel_requested` is intermediate. Only one
exam processing job runs at a time. Status reads and cancellation use the
existing reserved control admission path.

`ready` means the labelmap and available region artifacts are prepared. It does
not mean that every region was found, the prediction is correct, or a simulation
mesh is ready. Each region reports its numeric label, nominal model class,
selected-voxel count, image-boundary contact and `ready`, `absent` or
`surface_rejected` or `not_predicted`. The last status means the original model
does not cover the region; it does not mean that the anatomy is absent. A user
correction can supply an atrial label, and a nonempty admitted surface then
reports `ready` while retaining the original model profile and correction source.
A rejected surface is not exposed as usable geometry. An
automatic prediction with no cardiac labels fails as `heart_not_detected`.
An intentionally empty user correction can remain a ready assessment with all
regions absent; it cannot be selected as usable anatomy.

Available artifacts are `labels.nrrd`, `source.json`, `prediction.json`,
`model.log`, `reconstruction.json`, and, for each admitted label,
`label-44-mask.nrrd`, `label-44-surface.vtp`, `label-44-anatomy.json` (similarly
45–50 where supported). Labels retain the complete source grid. VTP coordinates are DICOM BIPED
LPS **metres**; NRRD coordinates are LPS millimetres. Geometry checks do not
independently establish image identity, registration or anatomical meaning.
Failed/cancelled jobs expose available source/model diagnostics, never ready
labelmaps or region surfaces. Downloads are owner-scoped, no-store and checked
against their retained byte hashes. Hashes identify bytes; they do not authenticate a source or clinical review.

## Corrections and review

The separate editor downloads `labels.nrrd` and uses the exam's existing
`volume.nrrd` export as its image reference. Submit exactly two multipart fields,
`options` JSON and `labelmap` binary:

```json
{
  "parent_labels_sha256": "SHA256_FROM_THE_PARENT_RECONSTRUCTION",
  "source": {
    "kind": "provided_exam",
    "reference": "Caller-provided correction provenance",
    "license": null
  }
}
```

The correction must be a supported scalar integer NRRD on the complete original
image grid, containing only background 0 and labels 44–48 for CT/cine MRI, or
44–50 for 3D whole-heart MRI. Physical alignment
uses the same eight-corner checks as anatomy import; no registration, resampling,
automatic trimming or silent mesh repair occurs. Invalid files fail the new
revision while preserving the parent. `parent_labels_sha256` must match the exact
selected immutable parent. Branches from an older ready revision are allowed.

Every correction receives a new UUID and retains `parent_reconstruction_id`,
`parent_labels_sha256`, the original `prediction_id`, image/timing provenance and
model identity. The original prediction and previous corrections remain
unchanged. Delete children before their parents; deleting the whole exam removes
the retained tree. A correction is a caller assertion and does not prove accuracy
improved.

Select an admitted region through `/anatomy` to connect directly to the existing
[anatomy review](exam-anatomy-api.md) and [meshing API](exam-meshing-api.md), without
re-uploading labels. The resulting anatomy records its reconstruction origin and
starts with **pending review**, including when an earlier anatomy was reviewed.
Meshes from older anatomy revisions cannot become the new model's source.
Existing model snapshots retain their own inputs. A blood-pool surface must not
be substituted for myocardial tissue. No physiological setup or medical
validation is inferred from a successful reconstruction.

## Configure the model worker

Set `HEMO_EXAM_RECONSTRUCTION_CONFIG` to an owner-controlled configuration file:

```json
{
  "python": "/private/model-venv/bin/python",
  "worker": "/path/to/heart/integrations/totalsegmentator/predict_heart.py",
  "weights": "/private/preinstalled-models",
  "device": "cpu",
  "threads": 4
}
```

Relative paths resolve beside this file. Keep the virtual-environment interpreter
path, rather than replacing it with the base Python path. The optional model
environment is separate from the Rust API; see the
[adapter requirements](../integrations/totalsegmentator/requirements.txt).
Weights are separately installed, not bundled into HEART. Use the published
[Task253 archive](https://github.com/wasserth/TotalSegmentator/releases/download/v1.5.6-weights/Task253_TotalSegmentator_part3_cardiac_1139subj.zip),
SHA-256 `330a27f3a5e95b131e255af4bc03190f3132e67eed9ef5a86b0d8239aec64df2`.
Its directory belongs under
`weights/nnUNet/3d_fullres/Task253_TotalSegmentator_part3_cardiac_1139subj/`.

The adapter uses the unmodified
[published inference implementation](https://github.com/wasserth/TotalSegmentator/tree/951f07b9721404f5a4306236358d1d7cab1e3610).
It checks the exact checkpoint/plan hashes and explicitly filters noncardiac
classes from the cardiac model part. It uses the vendor's 1.5 mm inference grid,
then checks and restores labels to the original source grid. No runtime image
upload, model download or telemetry call is made by this adapter. It loads only
the checksum-pinned legacy checkpoints using PyTorch's documented legacy
serialization option. A GPU request fails when unavailable; it does not silently
fall back to CPU. GPU execution remains unverified here.

To enable MRI alongside CT, install the [MRI requirements](../integrations/nnunet_acdc/requirements.txt)
and set `HEMO_EXAM_MR_RECONSTRUCTION_CONFIG` to a configuration following the
[checked-in MRI example](../integrations/nnunet_acdc/runtime.example.json).
Its `profile`, `model` and four `model_files_sha256` entries are required as shown;
change the three installation paths and desired device/threads. Extract the
`2d/Task027_ACDC/nnUNetTrainerV2__nnUNetPlansv2.1/` directory from the official
[Task027 archive](https://zenodo.org/records/4003545/files/Task027_ACDC.zip?download=1)
under the configured MRI weights root. Only `plans.pkl`, `postprocessing.json`,
`fold_0/model_final_checkpoint.model` and its `.pkl` are used. The published
archive MD5 is `70723b2d5dd7237e38461128b5d5c601`; verify the four extracted SHA-256
values in the example before loading legacy checkpoint metadata. Our recorded
transfer fetched only selected ZIP byte ranges, verified member CRCs and pinned
those member SHA-256 values; it did not verify the whole-archive MD5.

All three profiles can be installed on one host. One worker per profile is
allowed; duplicate registration fails rather than silently replacing a runtime.
Existing CT configurations and persisted records default to `ct_whole_heart`.
The API advertises `automatic_ct_reconstruction` and
`automatic_mr_cine_reconstruction` and
`automatic_mr_whole_heart_reconstruction` independently in `/v1/capabilities` and its
host-specific OpenAPI contract. Corrections and downloads do not require model
weights after prediction. GPU requests remain strict and GPU execution is still
unverified in this environment.

To enable 3D whole-heart MRI, follow the [LinFlo-Net setup](../integrations/linflonet/README.md)
and [runtime example](../integrations/linflonet/runtime.example.json), then set
`HEMO_EXAM_MR_WHOLE_RECONSTRUCTION_CONFIG`. The adapter retains the vendor
model, normalization and predicted coordinates, and rasterizes its surfaces
directly onto original voxel centres. This fixes the tested vendor export's
changed dimensions for an oblique MRI. No labels are silently resampled, and
the exact seven-region template, checkpoint and vendor wheel are pinned.

The host also supports an explicitly named external worker profile with
`model` and `model_files_sha256` configuration fields. Relative manifest entries
must remain beneath the configured weights root. These are trusted host settings,
never client executable or shell parameters. A custom profile does not inherit
the published model's validation. Its worker must satisfy the same pinned
input/output, fixed-label and device contract; arbitrary new anatomy classes
are not accepted by this version.

At most eight reconstruction revisions are retained per exam. Each processing
directory uses the existing artifact-byte quota (default 500 MB). Linux workers
have 1,800 CPU seconds, 2,400 wall seconds, 12 GiB address space per process,
512 MiB per file, 256 open descriptors and an owned process group. Cancellation
and timeout stop that group, including preprocessing children. Temporary image
interchange files are removed after processing. Persisted masks, surfaces,
source/model identities and diagnostics remain private until owner deletion.
These bounds are not a security sandbox or anatomical-quality guarantee.

## Evidence and remaining work

The [reconstruction evidence](evidence/exam-reconstruction-api.json) distinguishes
synthetic contract checks from the published-model CT control. Ownership,
policy-before-body handling, cancellation of a nested worker, immutable edits,
restart recovery, artifact integrity and pending-review anatomy selection are
checked separately. The public positive control uses checksum-pinned Slicer
CTACardio NRRD and explicitly derived DICOM interchange files, not original
acquisition DICOM. No expert ground-truth labels or held-out evaluation are
available for this control. One deliberately changed voxel tests revision
handling and is not presented as an anatomical improvement.

The previously described PCIR 107-slice "cardiac CT" fixture shows abdominal
anatomy in inspected slices and yields no cardiac labels. Its decoding checks
remain useful, and its original receipts are retained, but it is not a cardiac
reconstruction control.

Broader CT/MRI coverage, independent anatomical accuracy and intended-use
medical validation remain open. Surface reconstruction does not establish a
solver-ready tetrahedral mesh. Earlier CT attempts hit the former 100,000-vertex
cap and exact-facet correspondence restriction; those failures remain recorded.
Current source removes the fixed count caps and verifies valid boundary
subdivisions. The [conditioned CT meshing control](evidence/image-grid-anatomy-meshing.json)
now passes on 763,223 tetrahedra, followed by separate native mechanics controls.
Reliable meshes across datasets and regions remain open. The v23 archive
predates reconstruction; the [v26 archive](linux-preview.md) includes the current
reconstruction and mechanics profiles.

## Public MRI acceptance evidence

The [MRI receipt](evidence/exam-mr-reconstruction-api.json) records the actual
owned API/router journey on original Sunnybrook SC-N-03 short-axis cine DICOM:
400 files, 20 nominal cardiac phases, phase 20 selected for prediction. The
pretrained model produced three admitted surfaces and two `not_predicted`
atria. A deliberately changed voxel tested correction lineage, then LV
myocardium selection reset anatomy to pending review. All 31 prediction,
correction and anatomy artifact downloads matched their sizes/hashes after
storage reopening; foreign label downloads returned 404. Raw images, full
labelmaps and coordinates remain private. This is a router/library test;
a live network listener and GPU execution were not observed.

On the ten planes with supplied expert LV contours, the unedited prediction
measured **0.9473 Dice for LV blood pool** and **0.8085 for LV myocardium**.
Unannotated planes were excluded, and no RV or atrial reference was available.
This is one-case reference agreement without tuning, not a general anatomical
accuracy or medical qualification claim. Independent clinician review, broader
acquisition coverage, additional anatomical classes, simulation-ready volume meshing
and patient-specific physiological validation remain open.

## Geometry size caps

At the user's request, labelmap geometry extraction no longer has fixed crop,
voxel-grid, cell, vertex, triangle or surface-export byte ceilings. The former
2-million-voxel crop, 500,000-vertex, 1-million-triangle and 64 MiB surface-export
limits are removed, along with the geometry layer's additional hard size ceilings.
Arithmetic overflow, representable mesh indices, finite coordinates, source-grid
alignment, valid triangles and closed-surface checks still apply. Upload,
retention, model-worker and job-admission settings are separate host controls.

## Public 3D whole-heart MRI acceptance

The [whole-heart MRI receipt](evidence/exam-whole-mr-reconstruction-api.json)
records the owned router/library journey on the original public CoA case-01
bSSFP DICOM object: 200 spatial frames, 560 × 560 × 200 source voxels. All seven
regions produce closed surfaces after removing the fixed geometry caps. The
myocardium has 605,508 surface vertices. A deliberate one-voxel correction
preserves its parent, and selecting the corrected LV myocardium creates
pending-review anatomy. All 55 retained artifacts match their sizes/hashes
after reopening storage, and foreign label downloads return 404.

All 62,720,000 adapted label voxels match the independently retained rasterization
control. Independently queried containment at 8,192 physical source-grid points
has zero disagreements with the predicted surfaces. The model's coordinates
are unchanged. These checks establish the tested coordinate and integration
behavior; there is no expert whole-heart reference accuracy estimate for this
case. The earlier cine MRI Dice measurements apply to that separate model and
case, not to this whole-heart model. Raw images, labels and patient-space
coordinates remain private. The v23 archive remains unchanged.
