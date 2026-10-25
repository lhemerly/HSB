# Experimental trained 3D velocity inference

`hemo-surrogate-3d` is an isolated native Rust inference module for the released
[SEGNN hemodynamics model](https://github.com/sukjulian/segnn-hemodynamics) from
Suk, Brune and Wolterink, [FIMH 2023](https://arxiv.org/abs/2302.08780). It uses
Burn 0.18.0 with an NdArray CPU backend and an optional Wgpu backend. Python is
used for reference export and validation, not by the Rust library or API hosts.
The dependencies select `burn-core`, `burn-ndarray` without default features,
and optional `burn-wgpu` explicitly. This avoids the aggregate `std` feature's
transitive SIMD dependency on newer compiler intrinsics and preserves Rust 1.88
without downgrading the workspace's existing dependencies.

This is an experimental source-unit velocity adapter. It does not complete
specification §3.7. The checkpoint predicts steady three-component velocity on
volume-mesh vertices. It has no pressure, WSS, cardiac-phase or variable boundary
condition inputs/outputs. The published study used synthetic coronary
bifurcations. Its study-wide accuracy numbers are not acceptance evidence for
this port or this downloaded checkpoint.

The specification's NVIDIA `bloodflow_1d_mgn` reference is a
[one-dimensional pressure/flow ROM](https://github.com/NVIDIA/physicsnemo/blob/main/examples/healthcare/bloodflow_1d_mgn/README.md).
It cannot substitute for volumetric velocity/pressure inference.

## Model and tensor contract

The fixed schema is `segnn-hemodynamics-fimh2023-per-case-v1`:

* Upstream commit: `9fe4e852fb1ae174b4a9861a42a6291ec569710f`.
* Original checkpoint SHA-256: `b9540e1bec63c2c58944220b6a1e291e68e44927f6e3d2597aea24fbfbf4bf2a`.
* Converted per-case model JSON SHA-256 in the recorded environment: `8b3b31a116aa17ebfc4c57a3219fd8a802088ef39cb20cfc1efe1cf0ebde3cb6` (identical for all three reference exports).
* Released HDF5 SHA-256: `7c6b6d2f33b0a9036704bc4555daf76199e01fff10835c61027d4e416dc2c7ad`.
* 20,868 trainable parameters; 3 input vectors, 12 scalar and 4 vector hidden
  channels; 8 message layers with two pooling levels and skip connections.
* Message order is receiver features, sender features, then edge length.
  Aggregation is a sum. Cluster pooling is a mean; unpooling copies features.
* Spherical harmonics use degrees zero and one, unit-vector normalization and
  integral normalization. Node attributes are the mean of incoming edge attributes.
* Tensor products, scalar biases, per-case normalization with learned affine parameters, normalized
  SiLU scalars and sigmoid vector gates retain the released architecture.

`ModelRecord` holds four bilinear matrices per tensor product. The exporter
evaluates basis tensors through the frozen e3nn operator, then checks random
non-basis inputs against that operator. Affine normalization parameters, epsilon
and gate constants are exported explicitly. `Segnn::new` validates identity, the fixed layer schedule,
all dimensions, normalization placement and finite coefficients before allocating
backend tensors. Identity fields are assertions, not a digital signature or hash
of the supplied coefficients; callers must verify their trusted artifact hashes.

Upstream `main.py:assessment_loop` deliberately leaves SEGNN normalization in
training mode for single-case inference. Scalar means and scalar/vector variances
therefore come from the entire current case; running means/variances do not
contribute to predictions. Native inference computes these statistics without
mutating the model. Message normalization covers all edges in the case, across
the bounded message batches. It must not normalize each batch separately.

`GraphRecord` supplies nine features per vertex, three scales of positions and
directed edges, and two cluster maps. `PreparedGraph::new` checks indices,
nonfinite/degenerate positions, feature lengths, empty neighborhoods/clusters and
resource limits. It constructs geometric attributes natively. Graph admission
does not certify tetrahedral validity, boundary labels, preprocessing fidelity or
the scientific applicability of a model.

[Native tetrahedral preprocessing](surrogate-preprocessing.md) now accepts a
labelled source-unit volume, validates its element/boundary complex and constructs
nearest-boundary features, farthest-point samples, clusters and ordered radius
graphs. Surface-to-volume meshing and automatic anatomical boundary labels remain
pending. It preserves the released four-cycle-edge tetrahedron conversion, ratios
`(1, .04, .1)`, radii `(None, .0568, .1372)` and at most 32 radius neighbors. Its
explicit initial samples define a separate reproducible profile. The older
reference exporter sets a Torch seed, which does not control the CPU FPS
extension's C-library RNG; the frozen graph files, not that seed alone, identify
those earlier comparisons. Frozen graph inputs separate inference parity from
preprocessing changes.

The HDF5 files contain no unit attributes, and units are not specified in the
released input contract. `UnspecifiedSourceUnits` is therefore mandatory in both
input and output records. No SI scaling is inferred from plausible magnitudes.
There is no twin, REST or MCP connection for this adapter; `compute_3d_fields`
remains unsupported until the physical contract and scientific requirements are met.

## Resource and execution behavior

Default admission bounds all three scales together to 250,000 nodes and 4,000,000
directed edges, limits neighborhood/cluster width to 512, and caps padded
reduction indices at 32,000,000. Runtime message batches default to 32,768 rows;
gather reductions default to at most 8,388,608 values per batch. These are tensor
work limits, not a complete process/device memory quota. Full message arrays and
backend workspaces also occupy memory.

Padded gather reductions avoid a serial GPU scatter and floating-point atomics.
Per-case moments use hierarchical sums with at most 256 rows per reduction
level, limiting long float32 accumulations and counting padded final groups
correctly. Scalar features are centered; vector features retain their directions
and use one component-averaged second moment per vector channel. The three
components use direct arithmetic. Every other intermediate reduction is split
into at most 65,535 scalar outputs per dispatch, independently of backend
vectorization. This avoids the truncated multidimensional dispatch in
[CubeCL 0.6's reduction configuration](https://github.com/tracel-ai/cubecl/blob/v0.6.0/crates/cubecl-reduce/src/config.rs#L205).
A discrete-GPU regression verifies every output at sizes through 1,822,168 rows,
including non-power-of-two dispatch tails and repeated executions.
CPU and GPU share the same Burn tensor program. GPU support is opt-in with
`--features gpu`. The validation executable requests a discrete Vulkan GPU
explicitly and records its adapter; it does not count a software adapter as
hardware evidence. Backend/device initialization failures may originate in Burn;
this experimental module is not yet integrated with host worker recovery.

Cancellation is checked before submission, between message/reduction batches and
between layers. A submitted kernel cannot be interrupted. No partial prediction
is returned on cancellation, trace failure or nonfinite output. Trace collection
is optional and synchronizes/readbacks intermediate arrays. Timing reports
separate traced execution from ordinary execution, and ordinary execution
includes graph transfer and output readback. Model loading and graph preparation
are reported separately. No latency waiver for the geometric bypass is applied
to this solver.

## Reproduction and provenance

Use a project-local Python 3.11 environment. The recorded reference uses Python
3.11.14, PyTorch 2.6.0 CPU, e3nn 0.5.1 and PyG 2.3.1. The upstream environment used
PyTorch 2.0.1/CUDA 11.7; this reference is not a rerun of the original training
environment. The exact validation packages are pinned in
[`requirements-segnn-reference.txt`](../scripts/requirements-segnn-reference.txt).

```sh
python3 scripts/fetch_segnn_assets.py --root data/surrogate-3d-validation
# Install the requirements into a separate Python 3.11 virtual environment.
data/surrogate-3d-validation/environment/reference/bin/python scripts/export_segnn_reference.py \
  --upstream data/surrogate-3d-validation/upstream/segnn-hemodynamics \
  --assets data/surrogate-3d-validation/assets \
  --sample sample-0018 --output data/surrogate-3d-validation/reference-new
cargo run --release --locked -p hemo-surrogate-3d --features gpu --example segnn_inference -- \
  data/surrogate-3d-validation/reference-new/model.json \
  data/surrogate-3d-validation/reference-new/graph.json \
  data/surrogate-3d-validation/native-new gpu 2
data/surrogate-3d-validation/environment/reference/bin/python scripts/validate_segnn_parity.py \
  --reference data/surrogate-3d-validation/reference-new \
  --native data/surrogate-3d-validation/native-new \
  --output data/surrogate-3d-validation/parity-new.json
```

The self-contained large-reduction hardware regression requires no downloaded
checkpoint or dataset:

```sh
cargo test --release --locked -p hemo-surrogate-3d --features gpu --lib gpu_reductions -- --ignored --nocapture
```

Use `--sample synthetic` for the small procedural operator fixture or
`--sample sample-0019` for the second released case. Native `cpu` mode requires
no GPU feature. Outputs are exclusive-create; choose fresh directories/filenames.
The exporter checks source commit, clean checkout and both downloaded hashes,
loads the state dictionary with `weights_only=True`, matches every parameter,
and never invokes the training entry point. Source, exported records, traces,
binary and comparison hashes must remain tied to the corresponding acceptance run.

Upstream code is MIT; its notice is retained in
[`LICENSE-segnn.txt`](../crates/hemo-surrogate-3d/LICENSE-segnn.txt). Separate
redistribution terms for the external weights and HDF5 data have not been
established. The fetcher obtains their public release for local evaluation;
those assets and derived weight/graph/trace files remain under ignored `data/`.
They are not added to the open individual-case dataset or bundled into source.

## Acceptance boundaries

Operator parity, scientific accuracy and performance are separate checks. The
parity validator compares all 11 recorded stages with fixed f32 criteria:
relative L2 at most `2e-4` and maximum error divided by the reference peak at
most `5e-4`. At least two ordinary runs must also reproduce the traced output
exactly. Scientific error compares the final prediction against the supplied
CFD velocity field with an independently computed relative L2 and vector error.
Training/test membership of the downloaded checkpoint has not been verified;
the released cases are reused public synthetic examples, not independent patient
accuracy evidence.

With the released per-case normalization semantics, the two Python references
have relative L2 velocity errors **5.86%** (`sample-0018`, 139,063 vertices) and
**9.38%** (`sample-0019`, 160,363 vertices) against their supplied CFD fields.
These are descriptive errors on two reused synthetic cases, not a validated
clinical accuracy threshold or an independent reproduction of the paper's full
test population.

## Recorded native acceptance

The [final check record](evidence/surrogate3d-checks.json) pins 231 source files,
22 successful commands, both compiler versions, the release executable,
reference manifests and all six parity reports. Rust 1.95 default and Rust 1.88
CPU workspace runs each passed **296 tests**. Workspace Clippy passed with
warnings denied on both; optional GPU compilation passed on Rust 1.88, GPU
Clippy passed on Rust 1.95, and formatting passed. Three existing intervention
hardware tests and the new large-reduction GPU regression passed on the
**AMD Radeon RX 6600 XT**, Vulkan/RADV, Mesa 26.2.3-arch3.1.

All 11 stages passed the unchanged numerical thresholds for each row below.
Both untraced repeats reproduced the traced output exactly.

| Input / native backend | Final relative L2 vs Python | Ordinary inference observations | Report |
| --- | ---: | ---: | --- |
| Procedural 40-node graph / CPU | 3.50e-5 | 11.90–11.93 ms | [CPU](evidence/surrogate3d-accepted-synthetic-cpu.json) |
| Procedural 40-node graph / GPU | 2.77e-5 | 14.88–16.63 ms | [GPU](evidence/surrogate3d-accepted-synthetic-gpu.json) |
| sample-0018, 139,063 vertices / CPU | 3.12e-6 | 18.362–18.366 s | [CPU](evidence/surrogate3d-accepted-sample0018-cpu.json) |
| sample-0018, 139,063 vertices / GPU | 1.63e-6 | 0.590–0.593 s | [GPU](evidence/surrogate3d-accepted-sample0018-gpu.json) |
| sample-0019, 160,363 vertices / CPU | 3.35e-6 | 20.847–21.046 s | [CPU](evidence/surrogate3d-accepted-sample0019-cpu.json) |
| sample-0019, 160,363 vertices / GPU | 1.80e-6 | 0.6861–0.6863 s | [GPU](evidence/surrogate3d-accepted-sample0019-gpu.json) |

These are two wall-time observations after a traced run, including graph upload
and final readback. They are not an isolated benchmark distribution or cold-start
latency. Graph preparation and model upload are recorded separately. The earlier
approximately 85 ms bypass acceptance is unchanged and does not apply here.

The [rigid-motion check](evidence/surrogate3d-equivariance.json) rotates and
translates the procedural graph while preserving its edge and cluster hierarchy.
Both backends pass all 11 stages and repeatability. Maximum stage relative L2 is
1.36e-6 on CPU and 2.99e-5 on GPU. This checks operator equivariance, not native
preprocessing invariance or patient accuracy. Reproduce it with
[`validate_segnn_equivariance.py`](../scripts/validate_segnn_equivariance.py),
the accepted CPU/GPU baselines, the pinned executable and the acceptance snapshot.

The preceding Boolean-recovery snapshot has **216 existing source files
unchanged**. Only `Cargo.lock` and CI configuration changed among its tracked
inputs; the adapter and its validation tools are new isolated files. No existing
API, retention schema, solver or geometry implementation was altered.

## Preserved diagnostics and remaining work

An initial diagnostic used conventional frozen batch-normalization statistics,
producing relative L2 errors approximately **1.088** and **0.913** on the two
released cases. Inspection of the upstream assessment loop identified that as
the wrong evaluation mode for this model. Those original traces remain under
`data/surrogate-3d-validation/reference-*`; corrected per-case references are
stored separately under `reference-case-*`. Only the corrected contract is
eligible for the acceptance records.

The first full GPU run exposed a separate backend correctness defect: large
reductions could leave tail outputs unwritten, corrupting vector normalization
and making predictions depend on earlier allocations. A constant-input
regression reproduced an unwritten output at index 262,144 for 65,537 rows.
The bounded reductions and direct component arithmetic fix that path without
changing weights, normalization semantics or parity thresholds. The failing
runs and before/after regression logs remain in the validation directory;
those earlier GPU timings are not accepted performance evidence.

Pressure/WSS prediction, pulsatile and 0D/1D coupling, physical units,
general anatomy coverage, verified clinical accuracy and the specified runtime
target remain required work.
