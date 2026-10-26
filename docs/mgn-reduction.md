# Compact MeshGraphNet message reductions

The native normalized MeshGraphNet operator now prepares incoming-edge reductions
according to receiver degree. A few highly connected boundary anchors previously
forced every node to allocate and gather a row as wide as the largest degree.
The new layout removes that graph-wide padding while preserving the declared
neural update equations, input graph, coefficients and node identities.

## Layout and execution

The isolated `meshgraphnet::reduction` module groups nodes by incoming degree:
zero, one, two, 3–4, 5–8, and successive doubling intervals. Each group uses its
actual maximum degree. Edge indices inside each receiver row preserve original
record order, including self edges and duplicates. A permutation restores the
original node order after the grouped sums. An isolated group produces zeros
without gathering messages.

The planner compares grouped padding plus its restoration permutation with the
original rectangular index count. It keeps a rectangular, identity-order layout
when that uses no more indices. Each edge type selects its own plan; different
hub and isolated-node patterns do not force a common layout. Total stored
reduction indices never exceed the preceding rectangular layout. The grouped
candidate uses at most twice the edge count in message slots, plus one node
permutation per edge type.

`GraphLimits::maximum_reduction_indices` now budgets both padded message indices
and restoration permutations. Degree and total-index checks precede index
expansion. `PreparedGraph::reduction_statistics()` reports group count, message
slots, restoration indices, actual maximum degree and the old rectangular count.
The latter is optional if its hypothetical size would overflow `usize`.

Inference builds original-order aggregates for each edge type, then supplies
those incoming **edge deltas** to the existing node MLP before adding residuals.
Ordinary MLP batches no longer inherit the largest incoming degree. Each
reduction group separately respects the gather budget and the existing Vulkan
limit of 65,535 scalar reduction outputs per dispatch. The resident logical
estimate includes full node aggregates and restoration copies. Actual backend
allocator caches and physical device memory are not guaranteed by this estimate.

Inputs and coefficients retain their existing normalized record schema. The
public core still assigns no physical units, clinical meaning or time semantics
to channels. This change does not make any previously rejected learned model
accurate. Floating-point reductions can differ in their final bits; every-stage
comparison uses the existing fixed tolerances and exact within-backend repeats.

## Validation

The existing independent PyTorch reference uses receiver `index_add_`, rather
than the native grouped gather. The new procedural fixture has 4,099 nodes, two
edge types, distinct hubs, isolated nodes, repeated/self edges and degrees from
zero through 1,024, including every doubling boundary. Its coefficients are
explicitly authored and untrained.

Focused tests verify exact message ordering and restoration, both layout choices,
exact aggregate index budgets, high-degree admission, gather/resident rejection,
cancellation and batch invariance. Frozen small and large procedural references
and both previous coronary graph variants retain their exact graph and weight
files. The [final check record](evidence/mgn-reduction-checks.json) pins all source,
command, input and executable hashes. The [independent comparison](evidence/mgn-reduction-comparison.json)
recomputes layout counts from edge lists and checks every stage against both
PyTorch and the preserved previous native executable.

The final record pins **324 source files and 37 successful commands**: **29
surrogate tests pass on each of Rust 1.99 and 1.88**, with workspace and GPU-enabled
crate Clippy warnings denied and formatting on both. All **208 native stage
arrays across ten CPU/Vulkan comparisons are bit-for-bit identical** to the
previous native executable. Every independent PyTorch comparison also passes;
three untraced repeats per backend are exact. No full-workspace test rerun is
claimed for this isolated crate change; the preceding 369-test circulation
checkpoint retains its original source scope.

Observed medians on the AMD Radeon RX 6600 XT (Vulkan/RADV), in milliseconds:

| Graph | CPU before → after | GPU before → after |
| --- | ---: | ---: |
| 28-node procedural | 0.450 → 0.484 | 3.437 → 3.804 |
| 68,922-node procedural | 1138.984 → 1141.886 | 216.850 → 209.971 |
| 2,056-node coronary, send-only | 536.243 → 557.806 | 69.161 → 44.329 |
| 2,056-node coronary, return edges | 951.038 → 594.889 | 130.650 → 46.446 |
| 4,099-node high-degree stress | 3904.947 → 44.995 | 64.377 → 11.883 |

The return-edge graph's total reduction indices fall from **526,336 to 62,016**;
the stress graph falls from **8,394,752 to 25,840**. The large regular graph keeps
its 482,454-index identity layout. Small-graph GPU time and send-only CPU time
increase slightly in these observations, so no universal speedup is claimed.
These are three-repeat descriptive measurements with the same frozen weights,
features, edges and host. The coronary models remain rejected for field accuracy,
and the graphs are sampled volumes. This does not establish full-volume,
clinical or complete-phase latency acceptance.

## Reproduction

```sh
cargo test --locked -p hemo-surrogate-3d
cargo build --release --locked -p hemo-surrogate-3d --features gpu \
  --example mgn_inference
PY=data/surrogate-3d-validation/environment/reference/bin/python
$PY scripts/meshgraphnet_reduction_reference.py /tmp/mgn-hubs
./target/release/examples/mgn_inference /tmp/mgn-hubs/model.json \
  /tmp/mgn-hubs/graph.json /tmp/mgn-hubs-native gpu 3
$PY scripts/validate_meshgraphnet_parity.py /tmp/mgn-hubs \
  /tmp/mgn-hubs-native /tmp/mgn-hubs-parity.json
```

Use new output paths. The [private checkpoint](checkpoint-current.md) includes
baseline and candidate executables, input hashes, every stage array, reference
scripts, successful command logs and the initial non-adaptive experiment.
Descriptive timings include graph upload and output readback; they are separate
from tracing/file IO, graph preparation, full-volume inference and the complete
coupled pipeline. The accepted 85 ms ordinary geometric bypass timing is unrelated.

An accurate unsteady 3D model, verified physical units/time metadata, native
model-specific geometry preparation, complete circulation/twin/API integration,
patient validation and full-system performance acceptance remain unfinished.
