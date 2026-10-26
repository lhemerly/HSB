# Direct geometry and snapshot-index operator

The research pipeline can now predict all four source fields directly from
geometry and a snapshot index, without true current, preceding or initial CFD
fields. This removes a dependency of the earlier autoregressive experiments.
**The trained candidate still fails validation and is not a usable physiological
solver.** The new `stable_5` evaluation case remains unopened.

## Model and fixed experiment

The data remains the pinned [AneuG-Flow reference](public-pulsatile-reference.md),
revision `2253227047eab52ae5aba79b6b68cad71f368462`. Training uses the immutable
2,048-node samples of `stable_0`, `stable_1` and the previously observed
`stable_3`; validation uses `stable_4`. All 80 snapshots are retained. The
[asset manifest](../scripts/phase-operator-assets.json) pins the existing sample
and metadata hashes as well as the new evaluation file. The original sample
metadata is unchanged; the new experiment explicitly reclassifies `stable_3`
as training/development data.

The fresh `stable_5` blood-field file is 3,198,269,794 bytes, verified against
publisher SHA-256
`a452d4a548a409758836b1a3feac1a66319ba94358b6c860724ad813579d5bd9`.
Acquisition reads bytes for integrity checking without decoding tensors.
It was reserved before field inspection, and no evaluation command was run
because the selected candidate already fails its validation baseline gate.

The model has width 64, four DeepMind-order processor blocks and 176,836
parameters. Its 15 input channels are:

1. XYZ centered on the input geometry's centroid and divided by a shared
   training geometry scale.
2. Three input-geometry axis extents divided by that same scale.
3. `index / 79` and sine/cosine pairs for harmonics 1–4 with ordinal period 80.

The four outputs are normalized velocity components and absolute pressure.
Output means and population standard deviations use the three training cases
only. The shared coordinate scale is the mean maximum axis extent of those
training samples. No field labels reach the geometry feature or prediction
functions. Pressure mean subtraction is statistical normalization, not conversion
to gauge pressure. The source units and physical time mapping remain unresolved.

Training uses 6,000 Adam updates, learning rate 0.001 with cosine decay to 10%,
gradient norm cap 1, seed 20261026 and four CPU threads. Each update selects a
training case and snapshot uniformly. The objective is normalized field MSE;
validation covers all 80 independently predicted snapshots every 500 updates,
including the initialized global training-mean predictor. Selection uses only
validation MSE. The corrected run took 433.4 seconds and selected update 1,500.

## Validation result and stronger baselines

All scores below are on the already-used `stable_4` validation geometry, with
2,048 sampled nodes and all 80 snapshots. These have a different inference input
contract from the preceding forecasts initialized with true CFD fields.

| Predictor | Velocity relative L2 | Pressure RMSE, source units |
| --- | ---: | ---: |
| Selected direct model | **67.877%** | 118.535 |
| Training phase mean, spatially constant | 85.625% | 288.408 |
| Mean nearest-point transfer from all training geometries | 83.921% | **59.551** |
| Nearest-point transfer from the closest training geometry by axis extents | 88.279% | 74.819 |

The transfer baselines use centered/scaled input geometry to retrieve only
training-case fields at the requested snapshot. They never access validation
labels during prediction. The closest-extent training case is `stable_0`.
The model improves velocity over all three baselines but loses the pressure
comparison to both spatial-transfer baselines. Absolute velocity error is also
large. The candidate is rejected without consuming the fresh evaluation case.

An independent audit found that the initial report computed two relative-error
denominators in float32. The final script computes every metric in float64.
Both runs are retained. Rerunning the corrected script reproduces the selected
coefficients exactly, with unchanged normalized selection loss and selected
update. The selected model SHA-256 is
`9c73e24b770aa2dbcffde829c62df856cbb3934c8bbf0d150fedf72f97acc238`.
This reporting correction does not change the pressure-baseline rejection.

## Native interface

[`mgn_source_phase`](../crates/hemo-surrogate-3d/examples/mgn_source_phase.rs)
accepts `hemo-mgn-source-phase-v1`: positions, directed proximity edges,
training output scales, a shared position scale and requested snapshot indices.
It has no CFD state input. Unknown fields, including a supplied `current` field,
are rejected. Geometry centroids, extents and all phase features are constructed
natively. Each requested index is evaluated independently; arbitrary ordering
and duplicate indices are supported.

Admission bounds geometry to 500,000 nodes, edges to 4,000,000, requested indices
to 80 in the range 0–79, output scalars to 16,000,000 and each input JSON record
to 256 MB. The existing operator's graph and inference work limits also apply.
Source-unit output reconstruction uses float64 after the float32 network.
CPU and explicit discrete Vulkan paths both run twice and record repeatability.
This opt-in research example is not connected to twins or physiological APIs.

The [source-pinned check record](evidence/phase-operator-checks.json) contains
**285 source files and 18 successful commands**, with all preceding 280 sources
unchanged. Workspace formatting/lint and GPU crate lint pass on Rust 1.99 and
1.88. The [independent audit](evidence/phase-operator-audit.json) verifies
geometry-only inputs, training-only scales and transfer baselines, reported
metrics and validation selection. Both CPU and RX 6600 XT Vulkan pass all 19
normalized stages and all 80 direct field predictions, with exact repeats.
Seventeen input, freeze, overwrite and query-order checks pass.

The maximum native/PyTorch difference divided by the training output standard
deviation is **3.6955e-6**, and normalized RMSE is at most **1.8389e-7**, below
the predetermined 1e-4 and 2e-5 limits. For this 2,048-node sample, median native
time per snapshot is 207.6 ms on CPU and 28.9 ms on Vulkan, including graph
preparation and transfer/readback. The maximum observed Vulkan snapshot time is
91.5 ms. These are sampled-graph measurements, not full-volume or complete-system
latency acceptance. No full-workspace test rerun is claimed for this addition.

The graph still consists of symmetric six-nearest-neighbor edges on sampled
points. It supplies no CFD cell connectivity, no wall/cap labels and no variable
boundary-condition coverage. Those omissions, sparse geometry coverage and
unresolved physical units/time remain material barriers to the full specification.

## Reproduce

Restore the preceding public-reference and multicase releases so the immutable
sample paths in the manifest are available. Use the existing pinned reference
Python environment; no new dependency was installed. Output directories must
not exist.

```bash
python3 scripts/fetch_phase_operator.py
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/train_phase_operator.py train --output data/direct-phase-rerun/fit
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/validate_phase_operator.py audit data/direct-phase-rerun/fit \
  data/direct-phase-rerun/audit.json
cargo +1.99.0 build --release --locked -p hemo-surrogate-3d \
  --features gpu --example mgn_source_phase
target/release/examples/mgn_source_phase \
  data/direct-phase-rerun/fit/validation-reference/model.json \
  data/direct-phase-rerun/fit/validation-reference/phase-input.json \
  data/direct-phase-rerun/native gpu
```

The separate evaluation command verifies the frozen training source,
configuration, model and scaling hashes before loading its evaluation case.
For this rejected candidate, the archived decision keeps `stable_5` unused.

## Structured coronary reference for the next stage

The [Vascular Model Repository](https://www.vascularmodel.com/) provides project
meshes and simulation results under research-and-development terms with retained
copyright notices. Its [documentation](https://github.com/SimVascular/vascularmodel/blob/7a1c17dfc9ce4b34eec587fd12f709e8e7baea4e/md_docs/documentation/readme.md)
describes volume meshes, surface models, flow files and simulation inputs.
The repository catalog, documentation and license are pinned to commit
`7a1c17dfc9ce4b34eec587fd12f709e8e7baea4e`. Exact Git blob identities are verified;
the connector's normalized CSV copies are retained separately from the original
raw bytes.

Case `0140_H_CORO_KD` was selected for a bounded data-format preflight, not as
independent patient accuracy evidence. Its 216,767,354-byte project archive and
149,582,491-byte rigid-wall volume-result archive match the pinned catalog sizes,
recorded server ETags and every ZIP-member CRC. Their locally computed SHA-256
values are respectively
`9ed57201cd4b5531285cc0d1e7a8e15ef7d2d7895cba9edb889f46ccf8551d52`
and `85f41b28f9e2821ea7cb75c40f01a24275ec8e83d55440a9e577d6ed636f4807`.
The catalog supplies no publisher SHA-256 for those archives; local hashes are
not mislabeled as publisher attestations.

The result header declares an unstructured grid with **106,315 points and
583,400 cells**, and 20 matching pressure, velocity, WSS and time-derivative
suffixes from 4000 through 4950 in steps of 50. It uses raw appended,
zlib-compressed VTK arrays. The project includes named walls and caps, source
surface IDs, a volume mesh and closed-loop coronary simulation configuration.
Its solver input records `Time Step Size: 0.000603`, density 1.06 and viscosity
0.04. These numeric settings are retained without asserting SI units or a
verified mapping from result suffixes to physical timestamps.

Only archive integrity, selected text metadata and VTK headers have been checked.
Field payload decoding, cell types, exact volume/boundary correspondence, units,
timestamps and physical output validation remain to be established before this
reference can drive the field or coupling modules. It is separate from the
AneuG training experiment and the eventual retained scientific dataset service.
