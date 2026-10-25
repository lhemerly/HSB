# Native tetrahedral preprocessing for the experimental 3D surrogate

`hemo-surrogate-3d::preprocess` converts a labelled tetrahedral volume into the
released SEGNN's graph inputs without Python. The module depends only on the
existing crate dependencies. It does not construct a volume mesh from a surface,
identify anatomical inlet/outlet labels, resolve physical units or certify a
clinical model. The [inference contract](surrogate-3d.md) remains experimental.

## Standard records and execution

`VolumeRecord` uses schema `segnn-tetrahedral-source-volume-v1` and the mandatory
`unspecified_source_units` tag. It supplies f32 positions, u32 tetrahedra, and
ordered inlet/wall/outlet vertex sets. Each original vertex keeps its scale-zero
index, so the resulting velocity vectors retain their input correspondence.
Unknown fields and unsupported unit claims are rejected by deserialization.

`preprocess(record, options, limits, cancelled)` returns `PreprocessingOutput`:

* The existing `GraphRecord` accepted by `PreparedGraph::new` and `Segnn::predict`.
* Sorted sample indices into each preceding scale and explicit initial samples.
* A versioned preprocessing profile and validation/work diagnostics.

The caller can store the graph record or admit it directly to the existing
inference interface. The output graph is also checked against the normal graph
admission and padded-reduction limits before preprocessing returns. No API,
twin, transport or scientific-retention schema has been changed.

```sh
cargo run --release --locked -p hemo-surrogate-3d --example segnn_preprocess -- \
  VOLUME.json NEW_OUTPUT_DIRECTORY
```

The optional final two arguments select the initial vertex at each pooling
level. The default is `0 0`. The example bounds the JSON input to 256 MB and
creates its output directory/files exclusively. Its elapsed preprocessing time
includes volume validation, feature/hierarchy construction and derived graph
admission; JSON IO and neural inference are excluded.

## Volume admission

Before spatial queries or sampling, the adapter checks finite, distinct f32
positions and a finite squared coordinate range; tetrahedron indices and unique
vertices; nondegenerate element determinants; face incidence at most two;
opposite-side shared-face neighbors; one face-connected element component; and
use of every input vertex. Boundary labels must be nonempty, contain no
within-set duplicates, reference actual external-face vertices and cover the
complete external boundary. Sets can share rim vertices.

Element degeneracy uses an absolute determinant threshold of `1e-12` times the
cube of that element's longest edge. The determinant is calculated in f64 from
the supplied f32 coordinates. Either orientation is accepted and preserved.
Admission does **not** reorder cells: the released model's four-cycle edge set
depends on the input tetrahedron's vertex order.

These checks do not establish full tetrahedral embedding. Nonadjacent cell
intersections, element quality suitable for a CFD discretization, anatomical
boundary correctness and checkpoint applicability require separate validation.

The fixed sampling ratios require at least two vertices at the coarsest level
(at least 251 input vertices). Empty radius neighborhoods are rejected. Volumes
must already use the checkpoint's source coordinate scale; the adapter does not
rescale arbitrary coordinates to make a radius graph connected.

Default limits are 250,000 input vertices, 1,500,000 tetrahedra, 6,000,000 face
records, 12,000,000 directed edge candidates, 2,000,000,000 FPS distance
evaluations and 200,000,000 spatial-work units. Normal graph admission further
limits the combined hierarchy. Work units count tree construction visits,
query-node visits and candidate distances; they are not time estimates or a
complete process-memory quota. Cancellation is checked during element traversal,
spatial work and FPS sweeps, and before returning. Sorting and final derived-graph
admission are bounded synchronous sections that cannot be interrupted midway.

## Reproducible model-specific semantics

The profile is `segnn-cpu-f32-nanoflann132-explicit-fps-v1`:

1. The fine graph contains the four cycle edges `(0,1), (1,2), (2,3), (0,3)`
   for every supplied tetrahedron, in both directions, then coalesced in
   sender/receiver order. This preserves the released graph's edge definition.
2. Features are displacements to nearest inlet, wall and outlet **vertices**,
   in that order. They are not nearest-triangle projections.
3. Farthest-point sampling uses ratios `0.04` and `0.1`, the reference's f32
   sample-count rounding, explicit first indices, and first-index argmax ties.
   Selected indices are sorted before nearest clustering.
4. Nearest clustering and radius graphs reproduce the inspected CPU adapter's
   nanoflann 1.3.2 tree, leaf size 10, first-visited nearest ties and unsorted
   radius traversal. Radius thresholds are `(0.0568², 0.1372²)` converted from
   f64 to f32. Radius edges exclude self, keep at most 32 neighbors and preserve
   receiver/traversal ordering.

The [released pooling transform](https://github.com/sukjulian/segnn-hemodynamics/blob/9fe4e852fb1ae174b4a9861a42a6291ec569710f/transforms/pooling_cluster_sampling.py)
uses the CPU extension's random start. That extension calls the C library RNG,
so setting only `torch.manual_seed` does not specify its initial index. This
adapter removes that process-global state: `[0,0]` matches the reference
`fps(random_start=False)` at both levels. Earlier frozen input graphs and their
reported errors remain valid for those graphs, but are not relabelled as this
new preprocessing profile.

The inspected torch-cluster source is pinned locally at
`e9a855c284b45edcbf0282cf70ac09bee0ce4e49`; its
[FPS implementation](https://github.com/rusty1s/pytorch_cluster/blob/e9a855c284b45edcbf0282cf70ac09bee0ce4e49/csrc/cpu/fps_cpu.cpp)
and
[radius implementation](https://github.com/rusty1s/pytorch_cluster/blob/e9a855c284b45edcbf0282cf70ac09bee0ce4e49/csrc/cpu/radius_cpu.cpp)
explain those semantics. The exact build commit of the installed
`1.6.3+pt26cpu` wheel is not attested by its version string; behavioral comparison
against that frozen runtime is the acceptance evidence. The adapted tree's BSD
notice and the torch-cluster MIT notice are retained in
[`LICENSE-nanoflann.txt`](../crates/hemo-surrogate-3d/LICENSE-nanoflann.txt) and
[`LICENSE-torch-cluster.txt`](../crates/hemo-surrogate-3d/LICENSE-torch-cluster.txt).

Capped unsorted radius selection can depend on coordinate orientation. This
profile preserves the reference behavior; it does not establish preprocessing
rotation invariance. The earlier fixed-hierarchy SE(3) inference test does not
prove invariance of a regenerated graph.

## Validation and reproduction

Seven self-contained Rust tests cover an entire frozen 343-vertex hierarchy,
explicit-start repeatability, cell-order preservation, malformed geometry and
labels, element adjacency/component failures, work limits/cancellation and
strict JSON records. The [fixture notes](../crates/hemo-surrogate-3d/tests/fixtures/README.md)
identify its independent Python operators and byte-identical generator. Default
tests require no external checkpoint, Python environment or GPU.

The two opt-in released volumetric cases use the same pinned HDF5 and trained
checkpoint as the inference module. The new reference exporter changes only the
sampling starts; normalization and weights remain the same. It exports the
labelled input volume, exact graph tensors, all 11 reference inference stages,
CFD fields and file hashes into a fresh directory.

```sh
data/surrogate-3d-validation/environment/reference/bin/python scripts/export_segnn_volume.py \
  --upstream data/surrogate-3d-validation/upstream/segnn-hemodynamics \
  --assets data/surrogate-3d-validation/assets --sample sample-0018 \
  --output data/surrogate-preprocess-validation/reference-new
cargo run --release --locked -p hemo-surrogate-3d --example segnn_preprocess -- \
  data/surrogate-preprocess-validation/reference-new/volume.json \
  data/surrogate-preprocess-validation/native-new
data/surrogate-3d-validation/environment/reference/bin/python scripts/validate_segnn_preprocessing.py \
  --reference data/surrogate-preprocess-validation/reference-new \
  --native data/surrogate-preprocess-validation/native-new \
  --output data/surrogate-preprocess-validation/comparison-new.json
```

Run `segnn_inference` with the reference model and the **native graph** to check
the full native-volume-to-velocity path. Use the existing all-stage parity
validator and at least two untraced repeats. Preprocessing equality is exact for
all f32 and integer tensors, including edge ordering; inference retains its
unchanged f32 numerical tolerances. The fixture and two reused synthetic CFD
cases do not establish independent patient accuracy.

## Accepted local snapshot

The [final check record](evidence/surrogate-preprocess-checks.json) pins 243
source/contract/fixture/script files and 28 successful commands. **303 workspace
release tests pass** with Rust 1.95 default features and Rust 1.88 CPU-only.
Clippy passes with warnings denied on both; formatting and the MSRV GPU build
check pass. All four opt-in RX 6600 XT regressions pass: the three existing
intervention tests and the large-reduction test. The committed procedural
fixture was regenerated byte for byte with the independent Python operators.

| Released case | Input vertices / tetrahedra | Native preprocessing, two runs | CPU inference, two runs | Vulkan inference, two runs |
| --- | --- | --- | --- | --- |
| sample-0018 | 139,063 / 810,399 | 3.019 / 3.048 s | 19.186 / 19.269 s | 0.596 / 0.590 s |
| sample-0019 | 160,363 / 939,178 | 3.777 / 3.802 s | 22.236 / 22.094 s | 0.689 / 0.686 s |

All 11 preprocessing arrays match exactly on both cases: features, three
position arrays, three ordered edge arrays, two cluster maps and two sample
index arrays. Repeated native graph JSON files are byte-identical. See the
[0018 preprocessing comparison](evidence/surrogate-preprocess-sample0018.json)
and [0019 preprocessing comparison](evidence/surrogate-preprocess-sample0019.json).

All 11 inference stages pass the existing tolerances using these **native**
graphs. Final-output relative L2 differences from Python are 2.88e-6 / 3.57e-6
on CPU and 1.63e-6 / 1.83e-6 on GPU; repeated predictions have zero maximum
difference. Reports: [0018 CPU](evidence/surrogate-preprocess-sample0018-cpu.json),
[0018 GPU](evidence/surrogate-preprocess-sample0018-gpu.json),
[0019 CPU](evidence/surrogate-preprocess-sample0019-cpu.json) and
[0019 GPU](evidence/surrogate-preprocess-sample0019-gpu.json).

The descriptive GPU-versus-CFD relative L2 errors are 5.44% and 8.99%. These
are a different sampling profile from the earlier checkpoint's 5.86%/9.38%
observations; the values do not establish an accuracy improvement. Both cases
are reused synthetic data with unverified training/test membership. Physical
units, independent patient validation and complete physiological outputs remain
unresolved.

Times are observed wall times with the scopes described above, not an isolated
benchmark distribution. Python reference preprocessing also performs dataset
reads and omits native volume admission, so these records do not establish a
like-for-like speedup. The roughly 85 ms geometric bypass acceptance is
unrelated to this preprocessing/inference path.

Only the module export and graph-contract comment changed among the preceding
scientific implementation's files. Existing inference, geometry, API,
retention, model weights and dependency versions remain unchanged. The local
check record preserves the CI file as it existed during those checks; a
separate hosted-runner storage correction disables dev/test debug information
and records disk use. The [delivery verification](evidence/surrogate-preprocess-delivery-verification.json)
distinguishes that workflow change from the validated scientific sources.

## Private validation backup

The private `native-preprocessing-2026-10-25` release supplements the original
`checkpoint-2026-10-25` backup. It preserves both source volumes, frozen graphs,
CPU/GPU stage traces, successful and failed development runs, inspected upstream
sources and command logs. The [archive inventory](evidence/surrogate-preprocess-archive.json)
records every file's size and SHA-256. It does not establish permission to
redistribute the external research assets publicly.

Restore the original checkpoint release first for its model/data assets and
reference-environment requirements, then restore this supplement at the repo
root:

```sh
gh release download native-preprocessing-2026-10-25 --repo lhemerly/heart \
  --dir preprocessing-assets
(cd preprocessing-assets && sha256sum -c SHA256SUMS)
tar --zstd -xf preprocessing-assets/heart-native-preprocessing-2026-10-25.tar.zst
```
