# Private medical-exam API preview

The Rust HTTP host now accepts CT/MR DICOM files, discovers selectable image
groups, runs an asynchronous volume-preview job and serves owned HTML/NRRD
artifacts. This delivers the upload and imaging part of the product journey.
A preview is an intensity volume; a separate [anatomy-import API](exam-anatomy-api.md) now accepts external labelmaps
and records caller review. The [native static-solid API](exam-solid-api.md) and
[workbench](workbench.md) implement bounded model/job/result controls; independent
anatomical review and an accepted complete patient-heart workflow remain open.

[Classic cine time-point selection](dicom-cine.md) now separates supported
single-frame studies by temporal position/trigger time. A public human MRI
passes 180-file upload, selection of two of its 20 time points, private
preview/volume retrieval and deletion. Explicit nominal-cycle grouping also
passes a second, variable-RR human study: all 400 original images form 20 complete
phases, and its matched expert-contour mask passes the anatomy API with original
timing and source hashes retained. Add `"cine_grouping":"nominal_cardiac_cycle_bins"`
to the upload options to select that interpretation; omitting it preserves exact
timing. See [the timing contract](dicom-cine.md) and
[matched-contour evidence](sunnybrook-human-anatomy.md). Anatomical review,
physiological mechanics and browser acceptance remain open. A separate actual
API-to-native small-load control now completes on the matched human case,
including caller-fixture attestation, immutable timing snapshots, independent
discrete balance and restart recovery.

The host enables this feature under `HEMO_DATA_DIRECTORY/exams`, separately
from the scientific dataset and publication outbox. Library users explicitly
install `hemo_exams::ExamStore` with `Api::with_exam_store` before cloning the
API. Without it, exam operations return 503 and capabilities report disabled.
The generated [OpenAPI contract](openapi.json) includes the exam and anatomy routes.

| Method | Route | Behavior |
| --- | --- | --- |
| GET | `/v1/exam-policy` | Public retention disclosure and acknowledgment version. |
| POST | `/v1/exams` | Authenticated multipart upload: one `options` JSON field and repeated `dicom` files. |
| GET | `/v1/exams/{id}` | Owned source hashes, selectable groups, job state and volume/artifact metadata. |
| POST | `/v1/exams/{id}/preview` | Start a job with `{"series_id":"..."}`; returns 202 and a job UUID. |
| DELETE | `/v1/exams/{id}/preview` | Request cooperative cancellation; poll until terminal. |
| GET | `/v1/exams/{id}/artifacts/{artifact}` | Read `preview.html` or `volume.nrrd` with bearer authentication. |
| DELETE | `/v1/exams/{id}` | Delete source files, metadata and derived artifacts; active jobs return 409. |

## Try it

Use the existing [HTTP host configuration](api.md) to supply a bearer token,
owner UUID and private data directory, then run `cargo run -p hemo-api --release
--locked`. The commands below assume `HEMO_API_TOKEN` is already provisioned
and `EXAM_FILE` names a supported DICOM file. For a single-frame series repeat
the `-F "dicom=@..."` field for every instance. Filenames are ignored. ZIP
archives are not accepted.

```sh
curl --fail -H "Authorization: Bearer $HEMO_API_TOKEN" \
  -H 'X-Hemo-Exam-Policy-Ack: private-exams-v3' \
  -F 'options={"kind":"provided_exam"};type=application/json' \
  -F "dicom=@$EXAM_FILE;type=application/dicom" \
  http://127.0.0.1:3000/v1/exams
```

Select a `series_id` from that response, then submit it to the preview route.
Use the returned `exam_id` in the commands below. Poll the exam until its status
is `preview_ready`, `preview_failed` or `cancelled`; inspect `failure` if needed.

```sh
curl --fail -H "Authorization: Bearer $HEMO_API_TOKEN" \
  -H 'Content-Type: application/json' \
  --data "{\"series_id\":\"$SERIES_ID\"}" \
  "http://127.0.0.1:3000/v1/exams/$EXAM_ID/preview"
curl --fail -H "Authorization: Bearer $HEMO_API_TOKEN" \
  "http://127.0.0.1:3000/v1/exams/$EXAM_ID"
curl --fail -H "Authorization: Bearer $HEMO_API_TOKEN" \
  --output preview.html \
  "http://127.0.0.1:3000/v1/exams/$EXAM_ID/artifacts/preview.html"
```

Open the downloaded preview locally. It contains image data and may contain
identifying anatomy. Direct browser navigation does not supply a bearer header;
a client must fetch the artifact with authentication. The same-origin
`/workbench` implements that client flow; browser/network acceptance remains open.

## Bounds and retention

Authentication and exact policy acknowledgment precede upload-body polling.
Source metadata is caller-declared provenance, not verified authorization or
de-identification. The default host permits eight stored exams, 4096 files per
exam, a 500 MB complete upload, 500 MB decoded input, 100 million voxels and
500 MB total derived artifacts per exam. Uploads share the existing work budget
(two workers by default). Preview jobs use that same budget and drain during
host shutdown. Cancellation is checked between processing stages; it cannot
interrupt an individual decoder call. Unsupported geometry fails explicitly.

Raw exams are retained until owner deletion. Neither raw nor derived data is
automatically published or used for training. Foreign and absent assets both
return 404. The store uses an exclusive host lease, owner-only directories and
files, atomic metadata updates and source/artifact SHA-256 verification.
Interrupted jobs recover as failed; uncommitted upload/job artifacts are cleaned
on restart. There is no automatic expiry or encrypted-at-rest implementation;
deployment storage encryption, backups and already downloaded/in-flight copies
need separate handling. No clinical application is validated.

## Observed checks

Synthetic in-process HTTP tests cover upload, source grouping, preview status,
physical volume metadata, HTML/NRRD hashes, foreign-owner rejection and deletion.
Store tests additionally cover exclusive opening, restart recovery, capacity,
cancelled/dropped jobs and tampered source/artifact rejection. These use the
actual router and file store without a network listener.

The separately retrieved [CoA MRI case](https://doi.org/10.18742/RDM01-55)
passes the same upload-to-preview/artifact/deletion journey: its pinned
125,442,980-byte bSSFP object yields a 560 × 560 × 200 volume, a 41,831,576-byte
HTML preview and a 250,880,564-byte NRRD. The HTML is byte-identical to the
standalone release viewer output. The debug integration test took 94.25 s;
this is test timing, not a server throughput benchmark. See the
[public-case receipt](evidence/exam-api-public-mri.json). Raw images are not
committed. The publisher's CC BY-NC-SA 4.0 terms apply to the source data.

```sh
cargo test -p hemo-exams -p hemo-api --locked --offline \
  --test store --test exams --test openapi
HEART_PUBLIC_MRI_DICOM=/private/CoA_1_bSSFP.dcm \
  cargo test -p hemo-api --test exams --locked --offline \
  public_coa_mri_upload_to_volume -- --ignored --nocapture
```

This accepts one public MRI imaging path. It does not establish broad DICOM
compatibility, reviewed heart anatomy, phase-to-velocity scaling or simulation
of that patient's heart. New exams require anatomical review. The separate anatomy API can record a
caller attestation for a prepared labelmap; `simulation_ready` remains false.

The optional [native solid API](exam-solid-api.md) retains model/review snapshots,
native trial diagnostics and results under the same owned exam. Its current
policy is `private-exams-v3`; source anatomy replacement retains existing model
snapshots until explicit model or exam deletion.

`GET /v1/exams` lists only the authenticated owner’s study summaries, bounded by
the configured exam capacity. It omits source hash vectors and detailed model/run
records. The [workbench](workbench.md) uses this list to reopen retained studies.
