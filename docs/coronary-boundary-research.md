# Public coronary boundary-conditioned research checkpoint

The public-data pipeline now prepares four admitted coronary volumes for a
pressure/velocity model conditioned on inlet flow and outlet pressure history.
**There is no accepted trained model.** The initial fit included a subsequently
rejected mesh; five further fits use only admitted volumes but still fail accuracy
gates. The code adds per-port mesh descriptors and corrects a nonphysical
dependence on time-varying uniform pressure offsets. The completed corrected
full fit also fails. A [regional audit](coronary-regional-research.md) identifies
large coronary errors that the global volume-weighted objective underweights.
The subsequent [region-aware fit](coronary-region-objective.md) implements a
balanced loss and stricter validation selection, but remains rejected. Its exact
selected coefficients pass normalized native CPU/Vulkan parity on one sample.
The optional [local-return graph](coronary-context.md) now allows boundary
anchors to gather surrounding geometry. Its controlled fit remains rejected:
regional errors improve, but its combined score and native sample timing worsen.

This work uses public assets as requested. Individual de-identified case
retention and the approximately 85 ms ordinary geometric bypass acceptance
remain unchanged. Public research inputs and private backup releases are
separate from the future open scientific dataset.

## Source and cohort

The manifests pin the [SimVascular Vascular Model Repository catalog](https://github.com/SimVascular/vascularmodel/tree/7a1c17dfc9ce4b34eec587fd12f709e8e7baea4e)
and retain the publisher's research-and-development copyright notice. Project
and rigid-CFD archives come from vascularmodel.com. Receipts contain byte counts,
HTTP provenance and locally computed SHA-256 hashes; the hashes are not claimed
to be publisher-signed checksums. The cases share a source study and do not
constitute independent clinical validation.

| Case | Role | Points | Tetrahedra | Ports |
| --- | --- | ---: | ---: | ---: |
| 0136_H_CORO_KD | Training | 252,887 | 1,390,566 | 10 |
| 0140_H_CORO_KD | Training | 106,315 | 583,400 | 8 |
| 0139_H_CORO_KD | Training | 552,269 | 3,143,060 | 9 |
| 0141_H_CORO_KD | Validation | 226,142 | 1,256,962 | 8 |
| 0143_H_CORO_KD | Reserved evaluation | Unacquired | Unopened | Uninspected |

Each admitted case has 20 reference snapshots and 2,048 sampled interior nodes.
The reference geometry is checked in full; model targets are sampled interior
fields. Coordinates, velocity, pressure and flow use declared CGS conversion
factors. **Physical units and timestamp provenance remain unverified.** Numerical
values labelled with declared SI units must not be treated as certified clinical
measurements.

Three immutable manifests preserve the progression. The original cohort used
0145; native admission later rejected it. An independent exact rational check of
the stored binary floating-point coordinates confirms six shared faces whose
opposite vertices lie on the same side. Replacement 0144 has twelve such faces.
Both are excluded, with original data and failed logs retained. No tolerance was
relaxed and no source cell was repaired. These checks do not prove absence of
every possible nonadjacent intersection.

The final manifest uses 0139. Its preparation runs native geometry admission
before decoding pressure/velocity targets. Full native field/port comparison is
also required before the revised trainer can start. Earlier failed preparation
and training attempts retain their original script snapshots.

## Implemented pipeline

`fetch_coronary_boundary.py` verifies archive receipts, reuses only hash-matching
assets and skips the reserved evaluation case. `prepare_coronary_boundary.py`
matches project/result point and cell identities, resolves the source boundary
commands, verifies the exact wall/port partition and samples only interior nodes.
The coarse graph follows Voronoi regions of actual tetrahedral-edge geodesics.

Inference inputs contain geometry, three samples of inlet flow and outlet
pressure history, and the source step interval. Interior and initial CFD states,
inlet pressure, outlet flow and ordinal phase are excluded. Outlet pressures
provide a distance-weighted pressure baseline; this interpolation is not a
pressure PDE solution. Supplied boundary traces are conditions, not a prediction
of coupled circulation.

The trainer adds an inlet/outlet-derived coordinate frame and optional
mesh-distance-gradient/nearest-wall direction features. It can also append each
port's mesh-geodesic distance and its local unit gradient to boundary-anchor
edges. These four extra channels expand the edge input from four to eight; mesh
edges receive zeros in the additional channels. All port distances and the
earlier inlet gradient match exactly. Those directions are
geometric features, not validated centerlines, wall normals or velocity fields.
Normalization fits training cases only. Selection uses validation interior
error, including the zero-initialized residual baseline, and keeps the reserved
evaluation closed until quality gates pass. Full native inference validation for
an accepted candidate remains pending.

The current default omits time differences of the absolute pressure reference.
For rigid incompressible flow with prescribed inlet flow and outlet pressures,
adding a spatially uniform offset `C(t)` changes pressure by `C(t)` and leaves
velocity unchanged. Inlet-flow history and outlet-pressure differences retain
their physical roles. The output pressure baseline restores the supplied gauge.
New normalizers explicitly record `time_dependent_offset_invariant` and use 28
node channels with direction features, or 22 without them. Missing mode metadata
means the historical 30/24-channel layout only for exact research replay.
Unknown modes are rejected. This convention does not assert a compliant-wall
model with an independently fixed external pressure.

## Observed results and checks

The first 2,000-update fit selected update 1,400. Its validation velocity relative
L2 error is **70.942%** and pressure-difference relative L2 error is **65.417%**,
exceeding the fixed 20% and 30% gates. Pressure RMSE is **634.355 declared Pa**.
It beats the recorded simple baselines but fails absolute accuracy acceptance.
Its later-discovered invalid training mesh is an additional rejection reason.

Three subsequent 4,000-update runs use only the admitted cohort, 64 hidden channels,
four processors and inlet-based coordinates:

| Selected fit | Update | Validation velocity relative L2 | Pressure-difference relative L2 | Pressure RMSE, declared Pa |
| --- | ---: | ---: | ---: | ---: |
| Inlet/wall direction features, four edge channels | 1,500 | 66.977% | 57.589% | 558.444 |
| Per-port descriptors, eight edge channels | 3,500 | 66.447% | 60.166% | 583.438 |
| Corrected pressure-offset contract, eight edge channels | 2,000 | 71.089% | 65.539% | 635.538 |

All three beat the recorded simple baselines but fail the unchanged 20%/30% absolute
gates. The second selection's training velocity errors are 26.2–37.6%, versus
51.9–54.2% for the first selection. The runs have different selected updates and
are not a controlled feature ablation. A separate training-only diagnostic
fine-tunes one already-seen peak-flow frame to 15.51% velocity error after 400
updates; it establishes fitting capacity on that frame, not transfer accuracy.
The reserved coronary case remains unacquired.

The first admitted selection also fails the time-dependent pressure-gauge check:
a common sinusoidal outlet offset with amplitude 1,000 declared Pa changes its
velocity prediction by 11.626%, and produces a 126.245 declared Pa pressure
residual after removing the expected offset. A constant offset passes. The two
earlier large fits retain the old absolute-reference history layout and are preserved
without relabelling their coefficients as corrected models.

The preceding [preparation checkpoint record](evidence/coronary-boundary-checks.json) pins
**307 source files and nine successful commands**. It records:

- **70 field/IO tests on each of Rust 1.99 and 1.88**, workspace Clippy with
  warnings denied, formatting, Python syntax and a release example build.
- **2,116 native/Python comparisons** across the four admitted cases: full
  position/cell identity, all sampled target components over all 20 snapshots,
  and port area, signed flow and area-mean pressure.
- **97 checkpoint audit checks**, including exact decoder regression against
  the frozen 0140 geometry and all 61 arrays, bounded-decoder rejection,
  coordinate round trips, label-free feature construction, constant-pressure
  offset behavior, validation-normalization rejection, independent recomputation
  of the failed pilot metrics, and six native input/overwrite guards.

The preceding [model/conditioning check record](evidence/coronary-model-checks.json)
pins **310 sources**, including two new collected commands for the corrected
one-update training/export smoke run and its independent audit. It also binds
the completed larger-fit audits and conditioning regression records:

- Training-only normalization, exact coefficient reload, independent metric
  recomputation, minimum-loss checkpoint selection, label-free inference and
  exact reverse-query-order prediction pass for both rejected selections.
- Both selections reproduce exactly under the tested source rotation/translation.
- The corrected layout passes **216 frame comparisons** covering constant,
  sinusoidal and nonperiodic pressure offsets across all four geometries. Maximum
  normalized output difference is below `3.9e-14` for the untrained fixture.
- Both historical selections retain exact predictions over all 18 validation
  frames. Four unknown-mode rejections and four label-free checks also pass.
- The corrected one-update smoke run executes preparation binding, training,
  export, selection and audit; its pressure-offset error is below `1.3e-14`.
  It is not a model-accuracy experiment or an accepted trained solver.

This increment changes Python research preparation/training/audit code only.
No Rust library, production API, Cargo dependency or GPU kernel changes, and no
new Cargo/GPU test run is claimed. The preceding source checkpoint
[passed hosted CI](https://github.com/lhemerly/heart/actions/runs/40292980577).

The latest [regional check record](evidence/coronary-regions-checks.json) preserves
the completed corrected fit and its passing independent numerical/selection
audit. Its time-dependent pressure-offset error is below `1.3e-14`, but model
quality fails. Twelve source-selected regions pass parent-mesh correspondence,
36 native complete-array comparisons, 23 analytic/rejection checks and independent
volume-weight recomputation. The supplied validation right-coronary region has
121.753% velocity error under the corrected fit. See the
[regional report](coronary-regional-research.md) for coverage and interpretation.

## Resume and remaining work

Restore the release archives listed in the [current checkpoint](checkpoint-current.md).
The current prepared data, native comparison report and all-port direction
features are complete. The corrected full fit is frozen and rejected. Reproduce
it in a new output directory:

```sh
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/train_coronary_boundary.py \
  --manifest scripts/coronary-boundary-admitted-assets.json \
  --output data/coronary-boundary-model-validation/gauge-invariant-fit-reproduction \
  --hidden 64 --processors 4 --steps 4000 --validate-every 500 \
  --coordinate-frame inlet_outlet --directions \
  --port-features data/coronary-boundary-model-validation/port-features
```

The Python environment and native executable are rebuildable exclusions from
backups. Rebuild the native example on Rust 1.99; if its hash changes, rerun
preparation and native comparison in a new evidence root rather than editing old
receipts. Existing evidence paths refuse overwrites.

The [regional loss imbalance](coronary-region-objective.md) is now explicitly
addressed in an optional objective, but its full fit still fails accuracy gates.
Required work includes an accepted fit, native inference checks for its exact
weights, frozen evaluation on an untouched geometry, certified units/times,
broader anatomy/intervention coverage and full-volume accuracy. The complete
0D/1D/3D time-stage loop, pressure feedback, twin/API integration and scientific
acceptance remain unfinished. The open scientific dataset still needs its
license, dataset card, hosting and publication governance.
