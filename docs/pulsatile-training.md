# Pulsatile pressure/velocity training experiment

The project now has a reproducible training/export workflow for the normalized
MeshGraphNet core and a native CPU/Vulkan driver for complete source-unit
trajectories. **Neither pilot produced a usable trained pulsatile model.** The
first trained checkpoint loses to persistence; the refined validation selector
retains its untrained linear-extrapolation baseline. Both experiments and their
failed results are preserved, rather than promoted to the physiological API.

## Data, model and evaluation boundary

The source is the pinned [AneuG-Flow `stable_1` case](public-pulsatile-reference.md),
revision `2253227047eab52ae5aba79b6b68cad71f368462`, under the publisher's CC BY-SA
4.0 dataset terms and attribution documented there. The original 80 snapshots
remain unchanged. A deterministic sample of **2,048 of 441,558 volume points**
forms a graph with **14,816 directed proximity edges**. These are symmetric
six-nearest-neighbor edges on the sampled points, not original CFD connectivity.
They do not certify that an edge stays inside the vascular domain. No volume
mesh, anatomical boundary labels or physical timestamps are inferred.

The four source channels are `x_velocity`, `y_velocity`, `z_velocity` and the
publisher's `absolute_pressure`. Pressure mean subtraction is statistical
normalization, not conversion to gauge pressure. Values retain unverified
publisher units. Inputs contain normalized current fields, centered/scaled XYZ,
and dimensionless ordinal features: `index/79`, `sin(2*pi*index/80)` and
`cos(2*pi*index/80)`. This basis does not assign a physical cardiac period.

Each model has latent width 32, three processor blocks, three linear layers per
MLP and four output channels. The first has 35,716 parameters and learns the next
ordinal increment. The second has 35,844 parameters, adds the preceding field
increment to its inputs and learns a correction to linear extrapolation. Its
decoder starts at zero physical correction, and selection includes step zero.
Both fits use 2,000 Adam updates, learning rate 0.001, gradient norm cap 1.0,
fixed seed 20261026 and four CPU threads. No new vendor dependency was installed.

The initial split uses transition starts 0–47 for training, 48–63 for validation
and 64–78 for evaluation. The second-difference variant starts training at index
1 because it needs the preceding frame. Adjacent splits share only the necessary
initial-condition frame; their target transitions are distinct. State statistics
use training inputs only, and target statistics use training transitions only.
Coordinates belong to the same known geometry throughout.

This is **not independent anatomy or patient validation**. The first evaluation
range was inspected before refining the formulation, so the second experiment
explicitly treats that range as reused development data. Checkpoint selection
uses validation loss, never evaluation loss. No claim of an untouched test set
is made for the refined experiment.

## What the pilots showed

| Predictor | Selected update | One-step velocity relative L2 | One-step pressure RMSE, source units | 15-frame rollout velocity relative L2 |
| --- | ---: | ---: | ---: | ---: |
| First learned increment model | 500 | 4.986% | 10.866 | 46.390% |
| Persistence | none | 1.384% | 5.243 | 12.174% |
| Refined selector: untrained linear extrapolation | **0** | 0.225% | 7.626 | 2.035% |

The first learned model fails the elementary persistence comparison for both
velocity and pressure. In the refined fit, every trained candidate has worse
validation loss than the initialized baseline, so the exported selection is
**untrained**. Its improved velocity score is the behavior of linear
extrapolation, not a neural-network training gain. Pressure is less accurate
than one-step persistence even for this baseline. These observations establish
neither a scientific accuracy target nor physiological usefulness.

The records also preserve pressure fluctuation error relative to the training
mean, absolute pressure errors, per-frame rollout metrics and both persistence
and linear-extrapolation baselines. This avoids reporting a misleadingly small
relative error against the roughly 100,000-valued pressure offset.

## Native validation and reproducibility

The [training script](../scripts/train_pulsatile_meshgraphnet.py) uses the
project's independently implemented DeepMind-order network, not unlicensed
third-party training code. Each run saves its source digest, fitted statistics,
sample point identities, graph, model record, progress history and predictions.
The archived per-run script snapshots preserve the exact versions used. The
final script also corrects a generic reference `kind` label that incorrectly
described the step-zero selection as trained; the original metadata is retained,
and the correction changes no coefficients or numerical arrays.

The [audit/comparison script](../scripts/validate_pulsatile_training.py) checks
split separation, recomputes normalization statistics, checks validation-only
selection and authenticates exported records. The existing `mgn_inference`
example compares every normalized stage against PyTorch. The new
[`mgn_pulsatile_rollout`](../crates/hemo-surrogate-3d/examples/mgn_pulsatile_rollout.rs)
driver independently builds features, reconstructs all four source channels and
feeds its own outputs back for all 15 forecast frames. It never reads ground
truth after initialization. Exact repeated native trajectories and finite
per-channel comparisons distinguish implementation parity from model quality.

The [acceptance record](evidence/pulsatile-training-checks.json) pins **276 source
files and 26 successful commands**. All preceding 273 source files are unchanged.
Workspace formatting/lint and GPU crate lint checks pass on Rust 1.99 and 1.88.
Both selections pass all 15 normalized stages on CPU and RX 6600 XT Vulkan, and
their complete 15-frame native trajectories match the frozen PyTorch rollouts.
Six invalid-input/overwrite checks pass. These are software checks; the two
model-quality failures above remain failures.

This driver is an opt-in research example, not a twin/API solver. Its record
accepts only `unverified_publisher_units`, bounded ordinal ranges and explicit
positive finite scales. Invalid indices, missing previous fields and existing
output paths are rejected. No pressure reference, SI conversion, boundary
forcing, conservation or time integration in seconds is implied.

```sh
# New directories are required. The final workflow marks this evaluation range
# as development data because it has already been inspected.
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/train_pulsatile_meshgraphnet.py \
  --output /tmp/pulsatile-fit --formulation second_difference
cp scripts/train_pulsatile_meshgraphnet.py /tmp/pulsatile-fit/train_script.py
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/validate_pulsatile_training.py audit /tmp/pulsatile-fit \
  /tmp/pulsatile-rollout.json
cargo run --release --locked -p hemo-surrogate-3d --features gpu \
  --example mgn_pulsatile_rollout -- /tmp/pulsatile-fit/model.json \
  /tmp/pulsatile-rollout.json /tmp/pulsatile-native gpu
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/validate_pulsatile_training.py compare /tmp/pulsatile-fit \
  /tmp/pulsatile-native /tmp/pulsatile-parity.json
```

The audit uses an archived `train_script.py` alongside the run to authenticate
historical source. For a new run, copy the exact script used into that filename
before auditing. Hardware timing covers this small sampled research model only.
It does not supersede the complete-pipeline latency requirements.

## Additional public-source discovery and next work

The [BenchAnXplore paper](https://www.nature.com/articles/s41746-026-02404-z) and
[pinned graph-physics repository](https://github.com/DonsetPG/graph-physics/tree/e4ac523d749b126f504665fb6270fcb91ac3cbd2)
link a public coarse-mesh archive. A generation-pinned range inspection found
211 archive entries. The selected `MESH_193-1.xdmf` describes 16,470 nodes,
81,797 tetrahedra and 80 ordinal frames, but its only attributes are `Vitesse`
and `wall_mask`; it supplies no pressure array. This does not establish the
contents of all other archive members. The full archive and its volume arrays
were not downloaded, and no upstream code was run or incorporated.

The current pilots do not justify deploying a pressure-capable neural solver.
Next model work needs complete-cycle training and geometry-separated evaluation,
with explicit inflow/temporal contracts and baseline comparisons. Physical unit
and timestamp provenance, genuine CFD connectivity or a validated alternative,
boundary-condition coverage, conservative 0D/1D/3D exchange and independent
scientific validation remain required. The full specification remains open.
