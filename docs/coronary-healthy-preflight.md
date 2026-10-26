# Healthy coronary acquisition and import checkpoint

The public VMR case `0066_H_CORO_H` is acquired and its project mesh passes
native admission. Its full simulation-field preparation is **unfinished**.
This checkpoint preserves the current implementation, passing preflight checks
and both failed preparation attempts without claiming an accepted new CFD
reference or model.

The latest trained coronary endpoint remains rejected: it meets all training
thresholds but fails development validation, with 94.957% global and 155.405%
regional velocity error. See the frozen [validation report](coronary-velocity-gate.md).
No new fit, training split change or reserved evaluation access occurred here.

## Acquired inputs

The receipt in `data/coronary-healthy-validation/assets/acquisition.json` binds
the publisher catalog, expected sizes and ETags, locally computed SHA-256 hashes,
ZIP member inventory and complete outer ZIP CRC checks. The publisher did not
supply SHA-256 hashes. The existing research copyright notice is retained.

| Asset | Bytes | Local SHA-256 |
| --- | ---: | --- |
| Project ZIP | 316,457,300 | `d375d7bc3620a13cbc302c8fb579992856efa38b903442553415e505209ae0f2` |
| Rigid simulation result ZIP | 4,775,031,976 | `1c8f05560d5cb0a3ef22fb9d304312a1c35fb3208b00a67d4aca171f776e5358` |

The result ZIP contains a 6,328,999,990-byte VTU member. It is preserved compressed;
the checkpoint has not decoded its pressure or velocity arrays. Header inspection
identifies appended base64 data, 201 pressure/velocity snapshot pairs and source
step suffixes 10020 through 11020. Those suffixes and the solver input do not by
themselves certify physical timestamps or field units.

The project volume has 701,795 vertices, 3,831,813 tetrahedra and 221,382 boundary
faces. It passes the existing native geometry checks with unchanged determinant
tolerance (`1e-12`) under an explicit larger capacity profile. The supplied scale
of 0.01 metres per coordinate unit is a declared interpretation, not a verified
physical-unit claim. Nonadjacent cell nonintersection is not certified.

## Implementation and checks

Six added files keep this research path separate from the service and model:

- `fetch_coronary_healthy_assets.py`: conditional downloads, size and ETag
  checks, inventories, hashes and streaming ZIP CRC verification.
- `vtk_stream_reference.py`: bounded forward-only raw/appended-base64 zlib
  decoding and selected compressed-array copying without numerical decoding.
- `vtk_inline_reference.py`: bounded inline binary/base64 zlib decoding for
  project meshes and surfaces.
- `validate_vtk_stream_reference.py`: authored fixtures, malformed-input and
  resource-limit checks, and comparison with the existing independent decoder.
- `prepare_coronary_healthy_reference.py`: unfinished orchestration for geometry
  correspondence, boundary partition, sampling, field traces and native witnesses.
- `volume_admission_reference.rs`: isolated native research example admitting
  supplied geometry and optionally exporting at most six selected field arrays.

The [checkpoint evidence](evidence/coronary-healthy-preflight-checks.json) pins
365 source files, preserving all preceding 359 unchanged. The codec preflight
passes 63 authored checks and exactly matches ten selected arrays from the
existing coronary reference. Native formatting and scoped Clippy pass on Rust
1.99 and 1.88; the retained build record also includes a successful 1.88 release
build. The checkpoint collector verifies 23 command outcomes: seven successful
commands and sixteen expected rejections. Native raw, inline and appended-base64
fixture fields match exactly on both toolchains, together with analytic geometry
and overwrite/request/scale guards. These are 22 native parity and guard checks.
Both downloaded archives are rehashed. No new full-workspace, GPU or healthy
full-volume field comparison is claimed.

## Exact stopping point

1. `prepared/` stopped before native launch because the copied executable lacked
   executable mode. Its bytes were unchanged when the mode was corrected.
2. `prepared-v2/` admitted the project mesh, then stopped before result-array
   decoding because the initial reader supported raw appended data only.
3. The reader now supports appended base64 and passes the new fixture checks.
   The full healthy preparation has **not** been rerun after that correction.

Both failures, source snapshots and logs remain in the private archive. The next
preparation must use a fresh output directory, for example:

```sh
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 \
  data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/prepare_coronary_healthy_reference.py \
  --output data/coronary-healthy-validation/prepared-v3 \
  --binary data/coronary-healthy-validation/native/volume_admission_reference-rust199
```

That run must establish exact project/result correspondence before field
decoding, complete wall/port partitioning, all snapshot traces, and selected
full-volume native field parity. An independent artifact audit, geometry
features, a declared training/validation protocol, physical-unit/time provenance
and model fitting still follow. Existing rejected models cannot be promoted by
this acquisition or these parser checks.

## Private backup

The [private checkpoint release](https://github.com/lhemerly/heart/releases/tag/coronary-healthy-preflight-2026-10-26)
supplements the previous 34 releases. It contains the complete acquired archives,
licenses, extracted project inputs, native binaries, exact source snapshots,
preflights, both failed preparations and checkpoint logs. Source, this report and
the [archive manifest](evidence/coronary-healthy-preflight-archive.json) are in Git.
The [coverage record](evidence/coronary-healthy-preflight-backup-coverage.json)
reconciles all current validation files against the 35 manifests. Rebuildable
environments, build outputs and caches remain excluded. This private engineering
backup does not publish the planned scientific dataset or establish clinical
acceptance.
