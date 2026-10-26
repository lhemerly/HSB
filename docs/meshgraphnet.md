# Normalized MeshGraphNet operator

`hemo_surrogate_3d::meshgraphnet` provides an isolated CPU/optional Vulkan
encode-process-decode multigraph operator. It accepts explicit normalized node
and edge features and an admitted coefficient record. Its output remains a
normalized matrix bound by a Rust borrow to the exact prepared graph. This is
inference infrastructure, not a trained cardiovascular model or a time integrator.
It adds no transport, storage, twin-state, meshing or Python dependency.

## Architecture and provenance

The update equations follow the Apache-2.0
[DeepMind core](https://github.com/google-deepmind/deepmind-research/blob/f5de0ede8430809180254ee957abf36ed62579ef/meshgraphnets/core_model.py),
copyright 2020 DeepMind Technologies Limited. The
[license](../crates/hemo-surrogate-3d/LICENSE-meshgraphnets.txt) is retained.
This Rust implementation uses Burn tensors, bounded batches and
[adaptive degree-grouped gather reductions](mgn-reduction.md). It does not execute the upstream TensorFlow/Sonnet implementation.
The corresponding upstream `cfd_model.py` wrapper is a **2D velocity** model;
it is not a source of released 3D cardiovascular pressure weights.

Separate MLPs encode nodes and each ordered edge type. Each processor has its
own edge and node MLPs. For every edge, the edge MLP receives the old sender
features, old receiver features and old edge features, in that order. Incoming
**edge deltas** are summed by receiver separately for each edge type. The node
MLP receives old node features followed by those sums in declared edge order.
Only then are both node and edge residuals added. This ordering matters: feeding
residual-updated edges into the node update would implement a different network.

Each MLP applies linear layers with ReLU except after the last linear. Encoders
and processors then apply per-row affine LayerNorm with population variance and
explicit positive epsilon. The decoder has no LayerNorm. Hidden widths, message
steps and channel counts are explicit; linear weights use row-major
`[input, output]`, requiring a transpose when exporting PyTorch weights.
The record does not promise compatibility with every model called MeshGraphNet.

## Contract and resource limits

`contract::SCHEMA` is `meshgraphnets-encode-process-decode-normalized-v1`.
Serde records reject unknown fields. Model admission checks the entire
architecture, dimensions, finite coefficients, normalization and parameter budget
before backend allocation. Graph admission checks finite feature matrices,
indices, dimensions, distinct edge names and aggregate resource budgets before
expanding incoming-edge indices. Parsing must have its own byte limit; the
example demonstrates bounded file reads.

Graphs contain one to eight named, nonempty directed edge sets. Edge order,
duplicate edges and self edges persist. Isolated nodes are supported and receive
zero incoming aggregates. Node and edge feature widths and ordered edge names
must match the model. Geometry, dimensionality, boundary labels and physical
meaning are supplied by a future model-specific adapter; the core cannot infer
them from a generic matrix.

Default admission limits are 500,000 nodes, four million total edges, degree
1,024, 32 million reduction indices (including any node restoration permutations)
and 64 million input feature elements.
Model defaults are latent width 512, 32 processors, eight layers per MLP and
16,777,216 parameters. Explicit hard ceilings additionally constrain model
limits to width 4,096, 256 processors, 32 layers and 67,108,864 parameters.
These are admission limits, not claims that every combination fits inference.

Inference separately budgets resident logical tensor elements, matrix
multiply-add work and batch/gather sizes. Default ceilings are 67,108,864 resident
elements, 50 billion multiply-adds, 2,048 batch rows and 8,388,608 gather elements.
MLP batch size respects the widest input/layer. Reduction groups separately
respect their incoming degree, and the resident estimate includes full node
aggregates and restoration copies. Every
reduction dispatch produces at most 65,535 scalar outputs, avoiding the known
CubeCL 0.6 Vulkan reduction-tail limitation. Driver allocations and allocator
caches are outside these logical estimates; no hard device-memory guarantee or
raw/GPU cleanup certificate is implied.

Cancellation is cooperative during graph expansion and between inference
batches/stages. Submitted kernels cannot be interrupted. A prediction is returned
only after a finite final readback and final cancellation check. Optional trace
sinks can contain partial diagnostics if inference fails or is cancelled. Calls
do not mutate model or graph state. Trace sink failures propagate to the caller.

## Reproducible validation

The independent [PyTorch reference](../scripts/meshgraphnet_reference.py) uses
`nn.Linear`, `nn.LayerNorm` and receiver `index_add_`, independently of the Rust
padded-gather reduction. Deterministic authored coefficients, nontrivial affine
normalization, three processors and two edge types exercise all stages. The
procedural graphs have actual three-coordinate geometry, 12 input features,
four output channels, repeated/self edges and an isolated node. **The four output
channels have no assigned pressure or velocity meaning. These are untrained
coefficients and numerical test fixtures, not a training or accuracy dataset.**

The checked-in small fixture contains 28 nodes and 125 edges. The larger opt-in
fixture contains 68,922 nodes and 437,904 edges, exceeding 65,535 nodes so the
dispatch-tail path is exercised. Tests cover every intermediate stage, batching,
node/edge permutations, invalid records and resource limits, cancellation,
trace failure and nonfinite-result rejection. The default tests need no Python,
external assets or GPU.

```sh
cargo test --locked -p hemo-surrogate-3d

# Requires the pinned PyTorch reference environment documented for SEGNN.
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/meshgraphnet_reference.py /tmp/mgn-reference --side 41
cargo run --release --locked -p hemo-surrogate-3d --features gpu \
  --example mgn_inference -- /tmp/mgn-reference/model.json \
  /tmp/mgn-reference/graph.json /tmp/mgn-native gpu 2
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/validate_meshgraphnet_parity.py /tmp/mgn-reference \
  /tmp/mgn-native /tmp/mgn-parity.json
```

Output directories/reports must be new. Traces use little-endian float32 arrays
and small manifests. The parity checker requires every stage to pass fixed
elementwise and norm tolerances and at least two exactly repeated untraced
predictions. Hardware observations apply only to the specified operator/fixture;
they do not establish complete-pipeline or clinical latency.

The original [acceptance record](evidence/meshgraphnet-checks.json) pins 273 source files
and 17 successful commands. **25 surrogate tests pass on each of Rust 1.99 and
1.88**, with workspace lint/format and GPU-enabled crate lint checks on both.
All 22 stages pass the fixed tolerances in four comparisons:
[small CPU](evidence/meshgraphnet-small-cpu.json),
[small GPU](evidence/meshgraphnet-small-gpu.json),
[large CPU](evidence/meshgraphnet-large-cpu.json) and
[large GPU](evidence/meshgraphnet-large-gpu.json). Every repeated prediction is
exact. The maximum stage relative L2 error across these comparisons is
`3.23e-7` rounded upward; maximum absolute error is below `3.88e-6`.

On the AMD Radeon RX 6600 XT with Vulkan/RADV, two untraced large-graph calls took
219.2 and 219.7 ms, including graph upload and output readback. CPU calls took
1.15–1.16 s. These are observations on the authored 16-wide, three-processor
fixture, not a trained production model or a benchmark distribution. The 262
preceding source files are unchanged; the remaining preceding file only gains
the new module declaration. Earlier full-workspace and SEGNN hardware results
remain pinned to their historical source snapshots.

## Remaining integration

An authenticated trained checkpoint, feature construction, normalization
statistics, physical units and pressure reference, temporal semantics and
boundary-condition domain are still required. Training or evaluating the
[public pulsatile reference](public-pulsatile-reference.md) additionally needs its
missing timestamps and connectivity resolved. A conservative 0D/1D/3D time-stage
exchange, SI field conversion, twin/API integration and independent held-out
accuracy remain separate work. The existing SEGNN adapter and its historical
full-size validation evidence remain separate from this core.
