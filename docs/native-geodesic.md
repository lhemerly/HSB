# Native volume graph distances

`hemo_geom::geodesic` supplies bounded geometry descriptors on an already admitted
`TetrahedralMesh`. It does not change mesh admission tolerances or existing CFD
preparation. The module has no field, boundary-condition, model or storage input.

`VolumeEdgeGraph` owns a symmetric CSR graph of the actual tetrahedral edges.
Distances use admitted SI coordinates. `shortest_paths` accepts explicit source
vertices and returns optional distances, source ownership and predecessors;
unreachable components stay explicit. An indexed decrease-key queue holds at
most one pending entry per vertex. Exact floating-point ties choose the lowest
source vertex ID independently of request order. `GeodesicPaths` borrows its
originating graph, preventing accidental reuse with a different mesh.

`quotient_edges` creates symmetric, sorted mesh-Voronoi adjacency indexed by
canonical source slots and rejects uncovered components. `local_gradients`
computes unit-edge-weighted least-squares distance gradients at explicit nodes.
These dimensionless vectors may be zero at a cut locus. They are neither flow
directions nor anatomical wall normals. Graph, query and quotient work limits
and cooperative cancellation are separate; sorting is a bounded indivisible
operation. No hard latency guarantee is attached.

The five native tests cover exact tetrahedral distances/gradients, rigid-coordinate
and scale behavior, independent dense Floyd-Warshall distances on a warped grid,
predecessor certificates, source-order ties, disconnected components, resource
limits, invalid requests and cancellation without graph mutation.

The research-only `volume_geodesic_reference` example imports geometry through
the existing native VTU and volume admission modules. Its explicit profile allows
one million vertices and five million tetrahedra, then bounds graph candidates,
CSR arcs, source groups, selected vertices and quotient output separately. It
exports full graph/query witnesses and sampled gradients. It refuses existing
output directories and does not select any pressure or velocity array.

The independent Python auditor reconstructs the actual tetrahedral edge set,
compares every distance with SciPy, certifies every predecessor through an actual
edge and strictly decreasing distance, checks sampled gradients with NumPy SVD
least squares, and reconstructs quotient adjacency. It uses only the frozen
healthy mesh and compact geometry VTU. The second native build receives reversed
source lists, checking seed-order invariance across toolchains.

The healthy reference scale remains declared and unverified. This step does not
establish continuum geodesics, anatomical regional labels, sufficient coronary
sampling, physical model accuracy or clinical suitability. The sampled port
features are a reusable intermediate; wall features, anchor construction,
regional selections and the new training-data adapter remain pending. Earlier
training manifests and rejected model decisions remain unchanged. Reserved
case 0143 and the sealed AneuG evaluation asset remain unopened.

Source interfaces:

- [`geodesic.rs`](../crates/hemo-geom/src/geodesic.rs)
- [Native tests](../crates/hemo-geom/tests/geodesic.rs)
- [Native reference exporter](../crates/hemo-fields/examples/volume_geodesic_reference.rs)
- [Independent auditor](../scripts/validate_native_geodesic.py)

## Checkpoint evidence

Both Rust 1.99.0 and 1.88.0 pass **378 workspace tests**, formatting and
workspace Clippy with warnings denied. Three explicit hardware tests remain
ignored; no new GPU run is claimed. The record pins **373 sources**, with 368 of
the preceding 369 unchanged and only the module declaration changed among those
sources. Eleven validation commands pass, and the original coronary admission
executable remains byte-for-byte unchanged.

On the 701,795-vertex / 3,831,813-tetrahedron healthy volume, the independently
reconstructed CSR has **9,288,596 directed edges**. All 26 port queries plus the
2,048-source sampling query match SciPy distances exactly. Every predecessor is
certified; the largest sampled gradient difference from NumPy SVD least squares
is **1.355e-14**. All **114 numerical files** match exactly between toolchains
with reversed source requests. The independently reconstructed quotient has
**19,560 directed edges**. Six request/output guards also pass. The complete
independent audit takes 47.32 seconds on this host.

The exported `features.npz` contains the unchanged 2,048 volume-node IDs, 26 port
labels, sampled declared-SI distances, raw gradients, normalized gradient
directions and quotient edges. It is not yet the complete training adapter.
The original uniform sample remains frozen; its coronary representation has not
been certified. The native graph build takes 1.32–1.37 seconds in these two runs;
these are reference-run observations, not latency acceptance or a benchmark.

Validation results and artifact hashes are recorded in
[native checks](evidence/native-geodesic-checks.json) and
[healthy-volume audit](evidence/native-geodesic-audit.json).

Reproduction (from the repository root, using the pinned reference environment):

```sh
cargo +1.99.0 test --workspace --locked
cargo +1.88.0 test --workspace --locked
cargo +1.99.0 build --release --locked -p hemo-fields --example volume_geodesic_reference
# Preserve this binary, build again with +1.88.0, and preserve the second binary.
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 \
  data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/validate_native_geodesic.py --output NEW_AUDIT_DIRECTORY \
  --binary PATH_TO_RUST_199_BINARY --binary PATH_TO_RUST_188_BINARY
```

The private release includes both exact executables, all witness arrays, source
snapshots, command logs, the collector and initial lint failures. Rebuildable
Cargo outputs and Python environments remain excluded from the backup.

The [archive manifest](evidence/native-geodesic-archive.json) contains 674 new
files (892,268,439 raw bytes); the compressed archive is 598,156,791 bytes, SHA-256
`53a79bac1bb5b565d48baad19688703acf06eaa44fef5227bcb8aaf0d21f755c`.
The [coverage check](evidence/native-geodesic-backup-coverage.json) verifies all
8,686 validation files against 37 manifests. Remote upload verification is kept
separately to bind the final commit and uploaded asset digests.
