# Public coronary boundary-conditioned research checkpoint

The public-data pipeline now prepares four admitted coronary volumes for a
pressure/velocity model conditioned on inlet flow and outlet pressure history.
**There is no accepted trained model.** The first fit failed its accuracy gates
and included a subsequently rejected mesh. The revised feature pipeline is
checked, but its new fit has not been run at this checkpoint.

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

The revised trainer adds an inlet/outlet-derived coordinate frame and optional
mesh-distance-gradient/nearest-wall direction features. Those directions are
geometric features, not validated centerlines, wall normals or velocity fields.
Normalization fits training cases only. Selection uses validation interior
error, including the zero-initialized residual baseline, and keeps the reserved
evaluation closed until quality gates pass. Native inference/export parity for
the revised candidate remains pending because that fit has not run.

## Observed results and checks

The first 2,000-update fit selected update 1,400. Its validation velocity relative
L2 error is **70.942%** and pressure-difference relative L2 error is **65.417%**,
exceeding the fixed 20% and 30% gates. Pressure RMSE is **634.355 declared Pa**.
It beats the recorded simple baselines but fails absolute accuracy acceptance.
Its later-discovered invalid training mesh is an additional rejection reason.
No fit from either replacement cohort is claimed.

The [checkpoint check record](evidence/coronary-boundary-checks.json) pins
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

The existing Rust libraries are unchanged. Only the shared Python reference
decoder gained configurable bounded limits with unchanged defaults; the Rust
addition is a research example. This checkpoint makes no new full-workspace GPU
or clinical-accuracy claim. The preceding conservative-flux commit
[passed hosted CI](https://github.com/lhemerly/heart/actions/runs/40285164704).

## Resume and remaining work

Restore the release archives listed in the [current checkpoint](checkpoint-current.md).
The current prepared data, native comparison report and direction features are
already complete. The next fit can use a new output directory:

```sh
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/train_coronary_boundary.py \
  --manifest scripts/coronary-boundary-admitted-assets.json \
  --output data/coronary-boundary-admitted-validation/fit \
  --hidden 64 --processors 4 --steps 4000 --validate-every 500 \
  --coordinate-frame inlet_outlet --directions
```

The Python environment and native executable are rebuildable exclusions from
backups. Rebuild the native example on Rust 1.99; if its hash changes, rerun
preparation and native comparison in a new evidence root rather than editing old
receipts. Existing evidence paths refuse overwrites.

Required work includes an accepted fit, native inference checks for its exact
weights, frozen evaluation on an untouched geometry, certified units/times,
broader anatomy/intervention coverage and full-volume accuracy. The complete
0D/1D/3D time-stage loop, pressure feedback, twin/API integration and scientific
acceptance remain unfinished. The open scientific dataset still needs its
license, dataset card, hosting and publication governance.
