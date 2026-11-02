# Classic cine MRI time-point selection

The DICOM discovery path now separates classic single-frame CT/MR files by
Series Instance UID and their declared Temporal Position Identifier and Trigger
Time. The API and workbench expose the available time points before preview.
This fixes the previous behavior in which a cine series with repeated spatial
positions entered one image group and could not form a single 3D volume.

The native parser also rejects differing classic trigger times, including a
mixture of present and missing values. A stack must not silently combine slices
from different time points merely because their spatial positions are distinct.
Empty trigger attributes are treated as absent; nonfinite/invalid values reject.
Equivalent numeric representations such as `40` and `4e1` identify the same
trigger, and zero is retained as a value. No filename/InstanceNumber-based phase
assignment or temporal interpolation is performed. Exact timing remains the
default; the explicit nominal-cycle option below supports varying RR intervals.

These attributes follow the [DICOM MR image module](https://dicom.nema.org/medical/Dicom/current/output/chtml/part03/sect_C.8.3.html).
The source timing values are metadata, not an independently validated cardiac
phase, ECG measurement or anatomical registration.

## API and client

Upload the complete supported cine study through the existing
[private exam API](exam-api.md). Each `series` entry now includes nullable
`temporal_position` and `trigger_time_ms`. Groups are ordered by these values,
then their opaque identifiers. Select an entry's `series_id` when requesting
its preview or importing its corresponding labelmap. Ownership, retention,
hash checks, cancellation and limits remain those of the private exam service.

The `/workbench` image-group selector shows supplied temporal position and
trigger time, including a zero-millisecond value. Its DOM/client checks pass;
real-browser/network acceptance remains open. The runtime remains Rust.

Untimed series keep their original discovery codes. Timed series receive codes
that identify the timing attributes; re-list them before using the CLI.
Existing stored exam mappings and model snapshots are not silently regrouped.
Reupload a previously stored mixed cine study to obtain the new time-point
groups. Existing records lacking the new fields still deserialize.

Multi-frame objects retain the existing handling: the exam API selects each
object separately. This feature does not split enhanced 4D objects into phases.

```sh
cargo build --release -p hemo-viewer -p hemo-api --locked
target/release/hemo-viewer --list /private/cine-study
target/release/hemo-viewer --series CODE --export-nrrd \
  --output /private/new-phase.nrrd /private/cine-study
```

Use the code printed beside the desired timing values. The destination must be
new. Source images, exported volumes and previews remain private.

## Public human MRI evidence

The [Sunnybrook Cardiac Data](https://www.cardiacatlas.org/sunnybrook-cardiac-data/)
release provides human cine MRI and expert LV contours under CC0 1.0. We retrieved
the original [SourceForge training release](https://sourceforge.net/projects/cardiac-mr/files/),
including the image and contour archives and the evaluation code. This is
separate from the earlier preclinical MRI probe.

`DICOMPart3.zip` has 208,345,315 bytes and publisher SHA-256
`b0a54336316e09e801e8175edaa01a75c108bcfb87be7cacc16d5d044e01bd38`.
All 3,752 ZIP member CRCs pass. Source images and coordinates are not committed.
The [aggregate receipt](evidence/sunnybrook-cine.json) links these checks:

- SC-N-02: all 180 original files produce 20 selectable trigger groups, each
  containing nine slices. Mixing time points rejects.
- The selected 929 ms group yields a 256 × 256 × 9 volume. All 589,824 float32
  voxel values and its affine agree with a separate DICOM library.
- The actual owned API/router/store passes upload, selection of 929 ms and
  10 ms groups, artifact hashes, owner isolation and deletion. Their volumes
  differ; the 929 ms NRRD payload exactly matches the independent decoder.
- The source-built release CLI lists the same groups and exports the same
  selected NRRD. This accepts local image/data logic, not browser appearance.

Reproduce the public checks after extracting only SC-N-02's original DICOMs:

```sh
HEART_SUNNYBROOK_CASE=/private/SC-N-02/DICOM \
HEART_SUNNYBROOK_PIXEL_EVIDENCE=/private/new-pixels.json \
  cargo test -p hemo-viewer --test discovery \
  public_sunnybrook_cine_groups_and_pixels --locked -- --ignored

HEART_SUNNYBROOK_CASE=/private/SC-N-02/DICOM \
HEART_SUNNYBROOK_API_EVIDENCE=/private/new-api.json \
  cargo test -p hemo-api --test exams \
  public_human_cine_upload_selection_preview_and_deletion --locked -- --ignored
```

The tests pin the original content set and require new evidence destinations.

## Explicit nominal-cycle phase association

Absolute trigger time is insufficient for studies with varying RR intervals.
SC-N-03 has one source Series UID, 400 files and 20 source cardiac phases, but
its nominal intervals vary from 1,034 to 1,111 ms. Exact-time grouping returns
100 subsets, not 20 complete phase volumes. A complete SC-N-03 phase export is
therefore **not accepted under exact timing**. Callers can instead select
`nominal_cardiac_cycle_bins` when uploading classic single-frame MR images.
The choice assumes equally spaced nominal-cycle phases and computes the
one-based index as `floor((TriggerTime / NominalInterval) * CardiacNumberOfImages) + 1`.
It associates existing slices without rewriting headers, resampling intensities,
interpolating time or registering motion. This is a caller-selected interpretation,
not a phase label specified by DICOM or a measured ECG signal.

The mode requires positive integer Nominal Interval and Cardiac Number of
Images (at most 1,000), finite `0 <= TriggerTime < NominalInterval`, and consistent
declared image counts within a source series. Missing/invalid values, multi-frame
or enhanced objects, CT, mixed derived phases, and contradictory source Temporal
Position Identifiers reject. The existing spatial, duplicate-position, identity
and resource checks still apply. Half-open bin boundaries do not wrap or clamp.

The multipart `options` JSON remains flat, for example:

```json
{"kind":"public_research","reference":"case reference","license":"CC0-1.0","cine_grouping":"nominal_cardiac_cycle_bins"}
```

Omitting `cine_grouping` selects `exact_timing`. The workbench has the same explicit
choice before upload. Each normalized image group includes `cardiac_phase`
with `index`, `count`, `trigger_time_range_ms` and `nominal_interval_range_ms`.
`temporal_position` retains the source tag; it never becomes the derived index.
`trigger_time_ms` is null when original trigger times vary. Study metadata,
anatomy records/reports and immutable anatomy/model snapshots retain the choice
and original ranges. Original per-file hashes and private DICOMs remain available.
Old records missing these fields use exact timing and keep their original mappings.

```sh
target/release/hemo-viewer --cine-grouping nominal-cardiac-cycle-bins \
  --list /private/cine-study
target/release/hemo-viewer --cine-grouping nominal-cardiac-cycle-bins \
  --series CODE --export-nrrd --output /private/new-phase.nrrd /private/cine-study
```

List and export with the same mode; normalized codes have a distinct namespace.
The NRRD contains the spatial volume; retain the selected grouping and source
context alongside CLI exports. The exam/anatomy API retains that context itself.

## Variable-RR public human case

The [variable-RR receipt](evidence/sunnybrook-variable-rr.json) records actual
SC-N-03 execution: 400 original images form 20 groups of 20 slices. Every
assignment matches the publisher evaluation code's independent image-number
phase convention; runtime grouping never uses those filenames or numbers.
All 26,214,400 float32 values and all 20 volume affines match a separate DICOM
library. The source-built release CLI exports the same phase-20 NRRD, and the
owned API passes phase-20/phase-1 preview, private artifacts and deletion.

An [expert-contour preparation](sunnybrook-human-anatomy.md) now passes the actual
anatomy API for that same phase, with timing provenance and source hashes retained.
That anatomy-only test leaves review pending. A separate explicit caller-fixture
attestation now exercises the full owned API-to-native small-load control,
including independent discrete balance and restart recovery. Meaningful
physiological setup, independent anatomical review and the browser journey remain
open; these controls do not establish medical predictive accuracy.
