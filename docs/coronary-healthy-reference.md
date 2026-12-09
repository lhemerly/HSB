# Healthy coronary reference preparation

Public VMR case `0066_H_CORO_H` now has a complete, checked reference preparation:
701,795 vertices, 3,831,813 tetrahedra, 221,382 boundary faces, one inlet and 25
outlets, and all 201 published pressure/velocity snapshot pairs. Geometry features,
regional training selections and model fitting remain pending. This work changes
no existing training split or model-acceptance decision.

## Geometry and label correspondence

The project and simulation volume coordinates match exactly in source order;
tetrahedra match exactly by global element ID. Both volumes pass native admission
with unchanged geometry tolerances. The result has no `GlobalNodeID` field, so its
point identity is established by exact coordinate/order correspondence with the
project volume. The declared 0.01 coordinate scale is not independently verified.

The supplied label surfaces have coordinates that differ from the volume. The
solver's `check/initial.vtp` instead matches all 110,693 boundary nodes exactly,
with the complete boundary-face and owner-element identities. The isolated
`SurfaceIdentity` module requires this exact solver witness before resolving any
labels. Every label face must then match exact global node IDs, triangle vertices
and owner-element IDs. Displaced label coordinates must lie within half the
nearest-other-volume-vertex spacing around their ID-selected volume vertex; this
provides a geometric identity check with disjoint neighborhoods. Calculations use
the unchanged admitted volume coordinates.

Across all 28 declared surfaces, the largest displacement is
`7.160857471011855e-5` source coordinate units, and the largest displacement/spacing
ratio is 0.034950. These are measured discrepancies, not a claim about their
publisher-side cause or surface accuracy. The wall/cap partition is complete and
disjoint. Legacy `Float32` node IDs are accepted only when they are finite,
nonnegative exact integers in their consecutive-integer range and survive an
integer round trip; fractional, duplicate and out-of-range identifiers are rejected.

## Fields and outputs

The source member is 6,328,999,990 bytes inside its retained ZIP. The forward-only
reader selects 402 arrays, decoding 4,513,945,440 bytes across all 201 snapshots.
Its largest field array is 16,843,080 bytes; source reads are at most 65,536 bytes
and zlib output blocks are at most 32,768 bytes. These bounds describe individual
reads/arrays, not total process memory. Average-pressure arrays are not selected
or certified. The complete result is not expanded to a multi-gigabyte local VTU.

`data/coronary-healthy-validation/prepared-v5/` contains:

- The exact geometry correspondence and admission records, complete wall/port
  partition, source IDs, and deterministic 2,048-node interior sample.
- All 201 sampled velocity/pressure frames and lumped nodal volumes, in source
  units. Source step suffixes span 10020–11020 at stride 5.
- Separate conditioning containing only inlet flow and outlet pressures, plus
  all-port diagnostics. Interior CFD targets are stored separately.
- Six full-volume witness arrays at source steps 10020, 10520 and 11020, plus a
  compact VTU preserving their original compressed bytes and original geometry
  blocks for native decoding.
- The solver input, copyright notice, exact source snapshots and provenance.

All selected field values are finite. Maximum wall speed is zero for every
snapshot; maximum absolute net boundary flow is `0.00025430440902013407` source
flow units. These observations do not establish a conservative momentum solution
or physical accuracy. The source-step interval inferred from solver input is
0.005; physical timestamps and field-unit provenance remain unverified.

## Verification

The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-healthy-reference-checks.json) pins **369
sources**: 362 of the preceding 365 are unchanged, and all 359 sources from the
earlier model-validation checkpoint remain unchanged. Three research adapter/
preparation files changed, and four isolated source files were added.

- **83 codec checks** pass, including inline/appended-base64 surfaces, exact
  legacy ID conversion and malformed inputs. Ten arrays from the preceding
  coronary reference still match its independent decoder exactly.
- **18 surface-identity checks** cover exact solver witnesses, topology/owner
  disagreement, displaced coordinates, ambiguity, immutability and rejection.
- Native example formatting, scoped Clippy and release builds pass on both
  Rust 1.99 and 1.88: **six successful commands**.
- Preparation takes **274.99 seconds** in the recorded run. All six full-volume
  witness arrays match native import exactly.
- The separate [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-healthy-reference-audit.json) takes
  **74.93 seconds** and passes **14 checks**. It verifies eleven original encoded
  geometry/field blocks byte for byte against the source ZIP, independently
  recomputes sample volumes, checks conditioning separation, and compares the six
  full-volume fields with the other toolchain.
- The new `volume_boundary_reference` example uses the existing native volume
  and boundary-observation interfaces. Both toolchains verify the complete face
  partition and three full port/sample snapshots: **156 port comparisons**.
  Native geometry, sampled fields and observation reports are exact between
  toolchains. Request and overwrite guards also pass.

Native field/port witnesses cover three snapshots, not all 201. No new full-
workspace or GPU run is claimed. No library, API, existing model or earlier
geometry-admission tolerance changed. The previous model remains rejected after
development validation; reserved evaluation assets remain unopened.

A later [cycle-closure diagnostic](coronary-cycle-closure.md) found that the 10020-to-11020 full-volume velocity and mean-free pressure differences fail predeclared closure checks, despite close port-flow vectors. It is independently audited and does not change source-unit or timestamp uncertainty.

## Preserved failures and next work

Four preparation attempts remain in the archive: executable mode, appended
result encoding, appended surface encoding, and label-surface coordinate
disagreement. Each stopped before result pressure/velocity decoding. The fifth
attempt succeeds. The initial native-example formatting failure and corrected
checks are also retained.

Next: construct the mesh-geodesic geometry features and declared regional
selections, define the expanded training/validation protocol, establish physical
unit/time provenance, and fit a model that passes independent anatomy validation.
Full-volume model inference, stateful circulation coupling and clinical workflow
acceptance remain separate unfinished requirements.

The [private release](https://github.com/lhemerly/heart/releases/tag/coronary-healthy-reference-2026-10-26)
preserves all new inputs, outputs, binaries, successful and failed logs, scripts
and snapshots, supplementing the preceding 35 releases. Source and the
[preparation record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-healthy-reference-preparation.json) are in
Git; the [archive manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-healthy-reference-archive.json) and
[coverage record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-healthy-reference-backup-coverage.json) identify
every retained artifact. The private backup does not deploy the planned public
scientific dataset.
