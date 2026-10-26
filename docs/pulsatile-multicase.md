# Geometry-separated pulsatile experiment

The selected trained checkpoint improves one-step pressure and velocity on a
held-out synthetic geometry, but **fails the full forecast comparison against
persistence**. It is not a usable pulsatile solver. This experiment tests whether
training across complete source snapshot ranges improves prediction on a
different synthetic geometry. It follows the
[failed same-geometry pilots](pulsatile-training.md). The physical units,
timestamps, CFD connectivity and boundary labels remain unresolved; this is an
opt-in research workflow, not a physiological solver or API integration.

## Fixed data split

The source is [AneuG-Flow](public-pulsatile-reference.md), pinned to revision
`2253227047eab52ae5aba79b6b68cad71f368462`. The publisher's CC BY-SA 4.0 terms
and author attribution are retained in that reference document. Three additional
complete blood-field files total 11,436,270,854 bytes; the previously verified
`stable_1` file is reused without a duplicate archive copy.

| Role | Cases | Use |
| --- | --- | --- |
| Training | `stable_0`, `stable_1` | All 80 source frames; fit weights and field scales. |
| Validation | `stable_4` | Choose the checkpoint using one-step and 78-step forecast error. |
| Evaluation | `stable_3` | Decode only after model selection and its hashes are frozen. |

These assignments were fixed before inspecting the new field tensors.
`stable_2` was absent at the pinned revision, so `stable_4` replaced it as the
validation case before fields were loaded. Distinct cases from the same
synthetic generator do not constitute independent patient validation.

The [asset manifest](../scripts/pulsatile-multicase-assets.json) fixes each file's
publisher SHA-256 and size. Acquisition checks bytes without decoding evaluation
tensors. The training command filters evaluation entries before any tensor
loader call. The separate evaluation command verifies the frozen model, scales,
configuration, training source and dependency hashes before loading its case.

Each geometry contributes a deterministic sample of 2,048 volume points and
symmetric six-nearest-neighbor edges. Sample identities, coordinates, all 80
four-channel states and directed edges are retained. These proximity edges are
not original CFD cells and are not certified to stay inside the vascular lumen.
Only sampled field values and sampled coordinate identity are inspected for the
three new cases; complete byte integrity is checked for every downloaded file.

## Training and evaluation contract

The model uses the existing DeepMind-order MeshGraphNet implementation: width
32, three processor blocks, 35,844 parameters and 14 node features. Inputs are
current normalized velocity/pressure, centered geometry, ordinal features and
the normalized preceding field increment. Outputs are normalized corrections to
linear extrapolation, `next = 2 * current - previous + correction`.

Population statistics are computed in float64 using training fields only. The
shared position scale is the mean maximum axis extent of the two training
geometries. Each case's coordinate centroid supplies its own translation; this
uses input geometry, never validation/evaluation field labels. Pressure mean
subtraction is statistical normalization, not a gauge-pressure conversion.

The fixed experiment uses 6,000 Adam updates, learning rate 0.001 with cosine
decay to 10%, gradient norm cap 1, seed 20261026 and four CPU threads. Initial
current and previous normalized states receive independent Gaussian noise with
standard deviation 0.0005. Each update differentiates through three forecast
steps. The objective is first-step normalized second-difference MSE, adjusted
for the noisy initial state, plus 0.2 times mean normalized-state forecast MSE.
Window starts are 1–76; their three-step targets cover transition starts 1–78.

The decoder begins with zero source-unit correction, giving a linear
extrapolation baseline. Validation runs at initialization and every 500 updates.
Selection minimizes validation one-step plus full 78-step normalized-state MSE.
The evaluation case plays no part in that choice. The selected step, coefficient
and scaling hashes, configuration and validation-report hashes are frozen before
the separate evaluation command starts.

One-step forecasts receive true preceding states. Autonomous forecasts receive
only source snapshots 0 and 1, then feed their own predictions back for frames
2–79. Both velocity and pressure are compared against persistence and linear
extrapolation. Passing those basic comparisons would still not establish
physiological accuracy, SI validity, conservation or boundary-condition support.

## Observed result

Training completed all 6,000 updates in 479.5 seconds. Validation selected update
**3,000**, before the evaluation case was decoded. The selected model SHA-256 is
`2e405abece1aec5106c653a2dece00c77c41ebe8550a2f7ea8eebb590348ff69`.
These are trained coefficients, unlike the earlier step-zero selection.

On the previously unread `stable_3` geometry:

| Predictor | One-step velocity relative L2 | One-step pressure RMSE | 78-step velocity relative L2 | 78-step pressure RMSE |
| --- | ---: | ---: | ---: | ---: |
| Selected trained model | **2.076%** | **3.654** | 73.487% | 192.354 |
| Persistence | 4.582% | 12.625 | **40.859%** | **111.604** |
| Linear extrapolation | 2.414% | 5.066 | 93.823% | 416.156 |

Pressure errors use unverified publisher units, not an asserted Pascal or mmHg
mapping. One-step predictions receive true preceding fields; the 78-step column
uses only the first two source frames for initialization. The trained model
beats both baselines for both one-step fields, but loses to persistence for both
full-forecast fields. Validation shows the same qualitative outcome: model
forecast velocity relative L2 is 65.286%, versus 39.507% for persistence. The
basic baseline gate fails on both validation and evaluation geometries.

The source volume counts are 535,785 (`stable_0`), 441,558 (`stable_1`), 522,550
(`stable_4`) and 643,488 (`stable_3`). Each contributes only 2,048 sampled nodes
to this experiment. Their directed graph edge counts are 14,804, 14,730, 14,820
and 14,854 respectively. These scores do not measure the full source volumes.

The [independent audit](evidence/pulsatile-multicase-audit.json) passes. The
[software check record](evidence/pulsatile-multicase-checks.json) pins **280 source
files and 21 successful commands**, with all preceding 276 sources unchanged.
Both validation and evaluation exports pass all 15 normalized stages and their
complete 78-step trajectories on CPU and RX 6600 XT Vulkan, with exact repeated
native outputs. The largest trajectory difference divided by the training state
standard deviation is **1.6531e-5**, below the predetermined 1e-4 tolerance; the
largest normalized RMSE is 2.4781e-7, below 2e-5. Seven frozen-artifact and
existing-output rejection checks pass before evaluation tensor loading.

The existing native executables match the preceding checkpoint's recorded
hashes. No Rust sources or dependencies changed, and no new Cargo/full-workspace
test run is claimed. The first collector launch failed before training because
`/usr/bin/time` was unavailable; that launch log is retained. The successful run
uses Python's built-in wall timer. All inputs, failed-launch evidence, selected
weights, arrays and logs are included in the private supplemental backup.

The next scientific work is to address autonomous error growth, establish
physical timing/units and boundary-condition support, and evaluate on additional
geometries reserved before further development. `stable_3` has now been observed
and must be treated as development data if used to guide later changes. This
result does not justify connecting the model to physiological twin/API outputs.

## Reproduce

Use the existing pinned reference environment described in
[the initial experiment](pulsatile-training.md). No new dependency is required.
Output directories must not already exist.

```bash
python3 scripts/fetch_pulsatile_multicase.py
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/train_multicase_pulsatile.py train --output data/multicase-rerun/fit
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/train_multicase_pulsatile.py evaluate \
  --fit data/multicase-rerun/fit --output data/multicase-rerun/evaluation
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/validate_multicase_pulsatile.py audit \
  data/multicase-rerun/fit data/multicase-rerun/evaluation \
  data/multicase-rerun/audit.json
```

The independent audit recomputes sampling, graph adjacency, training-only
statistics, metrics, baseline comparisons and selection from retained arrays.
Native `mgn_inference` and `mgn_pulsatile_rollout` use the exported reference
records through their existing CPU/Vulkan interfaces. Per-stage parity and
complete trajectory parity are software checks, separate from model quality.
