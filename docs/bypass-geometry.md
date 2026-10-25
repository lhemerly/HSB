# Spline bypass geometry and closed-solid CSG

The geometric bypass primitive constructs a cubic Bézier lumen between two explicitly selected branch coordinates, performs a triangle-mesh union with the host, reopens its original ports and smooths the two junctions. The separate geometry primitive lives in `hemo-intervene::graft`. `Intervention::BypassGraft` now integrates it into immutable anatomy revisions, twin network assembly and retained scientific cases. REST and MCP select bypasses through shared explicit parameters. Stent/angioplasty after bypass uses [topology-guided Voronoi refresh](post-bypass-expansion.md) with fixed prior junction positions.

## Module interfaces

```mermaid
flowchart LR
  G[hemo-geom: spline and embedding checks] --> I[hemo-intervene: construct_bypass]
  B[hemo-geom: MeshBoolean interface] --> I
  K[Boolmesh backend] --> B
  I --> S[Separate bypass surface and diagnostics]
  S --> C[Explicit graph splits and interval correspondence]
  C --> R[Revision material and radius transfer]
  R --> T[Twin and retained scientific case]
  T -. pending .-> A[REST / MCP bypass inputs]
```

`hemo-geom::csg::MeshBoolean` accepts immutable closed surfaces, `Union`, `Intersection` or left-minus-right `Difference`, and explicit controls. `BooleanResult.surface` is `None` for an empty result. The default `Boolmesh` implementation pins [boolmesh 0.2.1](https://docs.rs/crate/boolmesh/0.2.1), uses f64 with optional backend features disabled, and normalizes both operands in one translated/scaled frame. The upstream package declares Rust 1.88 and MPL-2.0; it is an unmodified dependency, not copied into workspace sources. Its API and closed-manifold precondition are described in the [upstream repository](https://github.com/komietty/boolmesh).

The wrapper checks closedness, geometric embedding and shell orientation on both inputs and the nonempty result. A connected shell is outward oriented; nested cavity shells alternate orientation with nesting depth. Shell nesting uses solid-angle sums at a face-interior witness. The adapter recognizes the pinned backend's two specific empty-output constructor errors; other errors and caught backend panics become static domain errors. It never modifies either operand.

An output contact can now trigger [bounded planar recovery](boolean-recovery.md), followed by the same complete validation and source-support checks. Recovery flips eligible diagonals without moving vertices, has a separate work/deviation budget, and leaves already valid outputs unchanged. Unresolved contacts still fail.

`SourceFace` identifies an input face containing the output triangle's centroid and supporting its plane and orientation. These checks use independent surface indices after CSG. Coplanar output triangles may span several original triangles or overlapping operands; coincident support prefers the left operand. **This is geometric support, not unique triangle ancestry or a material-transfer rule.** The backend can retriangulate and change corner attributes during simplification, so those attributes are not treated as authoritative face identities.

The default admission controls allow at most 200,000 triangles in each input, a 100-million input face-product score, one million output triangles and 20 million embedding/shell-validation work units. The score is conservative input admission, not a count of backend instructions. Output limits are checked after the backend returns, so they are not a bound on its internal peak allocation. BVH traversal and leaf comparisons consume validation work; nearest-source support queries are bounded by output size but are not included in that counter. The backend has no interruptible-step API or hard wall-time guarantee.

## Spline tube

`CubicBezier` stores four control positions in metres. `spline_tube` recursively subdivides with de Casteljau: each accepted chord must meet the physical length limit, the control-hull flatness tolerance and a tangent-turn criterion. Positive chord projections of all three derivative control vectors also certify a nonzero forward derivative throughout each accepted interval, preventing coarse sampling from hiding a stationary reversal. Limits on rings and depth reject unresolved curves. Zero endpoint or sampled stationary tangents are rejected. A curve that remains unresolved between samples eventually exhausts subdivision rather than generating a degenerate segment.

Cross-sections use rotation-minimizing transported frames and a constant specified radius. Rings are connected by triangles and the two ends are capped. The radius is the ring-vertex radius; a regular N-sided cross-section has inradius `r cos(pi/N)`. Defaults are 24 radial segments, 1 mm maximum chord, 10 µm curve flatness, 4,096 rings and 1 nm embedding tolerance. The delivered mesh is polygonal; the bounds on centerline chords do not assert an exact analytic swept-surface error bound. Geometry must remain embedded at the requested numerical tolerance.

The tests compare a straight tube to its exact polygonal-cylinder volume, and refine a bent tube toward an independently integrated swept-volume expression. Nonplanar graft paths and rigid coordinate changes are also tested. This is geometric convergence evidence for synthetic curves, not a model of a vein's mechanical behavior.

## Host union and junctions

`BypassPlan` requires proximal and distal `(branch_id, normalized_s)` sites, two inner spline controls and a typed lumen radius. Endpoint locations come from the supplied centerline graph. No route, anatomical name, graft caliber, vein/LIMA material, prestress or physiological flow direction is inferred.

`construct_bypass` performs these steps:

1. Validate the plan and require one connected host surface.
2. Generate and validate the closed spline tube. Temporarily cap the host's planar ports using the existing constrained Delaunay capper.
3. Check graft end-disk vertices and centers strictly inside the host. Union the two closed solids.
4. Require one connected result and exactly one additional topological handle. Reject surviving artificial graft caps.
5. Remove faces supported by the temporary host caps, compact connectivity and match each resulting boundary to an original boundary. Accepted ports retain their original cyclic order and **exact original coordinates** after tolerance-bounded matching.
6. Require exactly two simple closed junction seams between host-supported and graft-supported faces. Select an explicitly bounded neighborhood of those seams, keeping all open-port vertices fixed.
7. Apply local uniform Laplacian smoothing with backtracking. Every accepted step preserves triangle orientation, the displacement ceiling and embedding. Re-cap the final surface for solid validation and recheck its handle count.

Defaults use one neighbor ring, two smoothing iterations, relaxation 0.1 and at most 0.1 mm displacement from the unsmoothed union. Each iteration has at most 20 backtracking attempts. Failure returns no partially modified surface. Smoothing changes the lumen geometry and can change its volume; it is not volume-preserving remeshing, a tissue simulation or a calibrated anastomosis model. Output source support describes the pre-smoothing surface. The original host and centerline graph remain immutable.

The geometric embedding validator uses BVH candidate pairs, triangle-plane crossings and projected coplanar intersections. Indexed neighboring triangles may meet only on their shared vertex/edge within tolerance. Unindexed contacts, crossings and folded overlaps are rejected. The implementation uses f64 and explicitly rejects tolerances below coordinate precision; it is not an exact-arithmetic proof. Features below tolerance remain unresolved. A future independently curated adversarial geometry corpus would strengthen robustness evidence beyond the current analytic and generated fixtures.

## Graph correspondence

`hemo-intervene::graft_topology::attach_graft` takes a connected host graph, two branch coordinates and an explicitly sampled graft path. It splits the host at those coordinates and adds the new branch without reducing the graph to a tree. Existing cycles survive; each successful attachment adds one cycle. Original host nodes, radii and external terminals remain intact. Landing on an external terminal, connecting a disconnected host or selecting the same junction twice is rejected.

The first piece of a split branch retains its original ID. Other pieces and the graft receive unused IDs in source-branch ID order, independent of the input branch vector order. `BranchCorrespondence` records the source interval for every host piece. `map_interval` partitions a wall annotation, ROI or historical interval across all descendant pieces, preserving orientation and excluding zero-length intersections. `map_port` identifies the descendant containing an original start/end port. The revision layer now consumes these mappings to transfer wall patches, historical intervals, restrictions and terminal ancestry; the graph module itself remains independent of that state.

Landings within 1 nm of an existing sample along the host polyline snap to that sample, with the effective coordinates returned explicitly. Supplied path endpoints must match the effective landing positions within that tolerance. New split host pieces must be at least 1 µm long by default. Node/branch limits are checked before and after splitting. The host graph and supplied path remain immutable on both success and failure.

This interface deliberately separates connectivity from geometric and physiological validation. Interior graft radii are supplied by the caller; shared endpoint nodes retain the host radius. No post-union clearance refresh, cross-sectional area measurement, material inference or flow prediction occurs here. The release example labels its original host and nominal graft radius provenance explicitly. The revision layer performs final-lumen clearance validation and requires explicit graft wall properties before network assembly.

## Immutable revision and flow integration

`Intervention::BypassGraft { plan, effective_wall }` runs geometry construction, graph splitting, final-wall radius measurement and annotation transfer inside the existing atomic batch. A new revision ID appears only after every action succeeds. Earlier action records retain their original `applied_interval`; `current_intervals()` provides all descendant locations in the current graph. Existing wall patches retain precedence and physical endpoint anchors, and the new graft receives the explicitly supplied full-branch effective wall. Annotation count is bounded separately from action count (4,096 by default).

Resistance multipliers transfer to every piece of the split host branch. A `Closed` restriction transfers only to the piece containing the original distal end, matching the solver's barrier semantics. The graft begins unrestricted. Terminal ancestry follows the same root port through repeated splits, allowing `NetworkConfiguration::for_revision` to remap prescribed, RCR and cardiac circuit boundaries when applying or selecting a revision. It preserves the submitted boundary parameters and branch orientation.

`hemo-geom::centerline_refit::refit_clearances` keeps the prescribed sample positions and connectivity and measures node distances to the actual final wall. Temporary caps provide containment only; their faces do not reduce wall radii. Nonterminal nodes on cap faces are rejected. Segment ray queries reject exits/reentries, and recursive distance lower bounds use the 1-Lipschitz wall-distance property to check clearance along each complete segment. Defaults require 1 µm clearance, use 1 nm numerical tolerance, allow two million public spatial queries and 20 million solid-validation work units. Query counts do not bound internal BVH instruction counts. Sample radii interpolate along branches; this is not exact cross-sectional area measurement or a newly extracted medial axis.

At graft insertion, the host path remains the pre-existing extracted path and the graft path is prescribed by the spline. Later stent/angioplasty rebuilds interior Voronoi paths within nearest-reference-branch regions, preserving branch IDs, orientation and fixed junction anchors. The tree extractor is not used as a fallback for a loop. Unrecoverable regions, nonembedded paths and invalid lumen clearance fail before commit. Resistance/closure operations remain available. See the [post-bypass contract](post-bypass-expansion.md).

The twin builds the candidate network and remapped configuration before cancelling old work or replacing state. Failure preserves anatomy, numerical state, result, regions and worker reservation. Success commits the anatomy/configuration/network together, clears revision-bound regions/results and resets both arterial and optional cardiac state. Retained-revision selection maps the same physical terminals back to their earlier branch IDs.

The lifecycle runs the actual scientific de-identification admission checks on the candidate before the twin commits it. This rejects excessive split annotations or an unrepresentable case without leaving a live revision that cannot be checkpointed. The retained list describes intervention annotations on current branches, so one historical action can produce several entries after splitting; it is not a procedure count. Raw spline controls, graph coordinates, physical anchors and session identities do not enter the retained case.

The [release revision workflow](evidence/bypass-revision-workflow.json) uses a synthetic stenosed tube, a material-only stent annotation spanning both future landing sites, a baseline simulation, a real graft revision, stale-worker rejection and a fresh simulation. It verifies exact checkpoint/final/reopened case bytes. Independent Python checks cover mesh/graph topology, original ports, brute-force triangle distances at every graph node, interval projection, retained radii and rounded observation-window results, and stored-volume ledger arithmetic. The [revision check record](evidence/bypass-revision-checks.json) pins source and command logs. Native tests additionally exercise closed cardiac circulation, retained-revision switching, assembly failure, annotation limits and retention preflight rollback. Patient accuracy, public hosting and API bypass selection are not established by this workflow.

That native integration check passed 231 default workspace tests on each of Rust 1.88.0 and 1.95.0, full-workspace Clippy on both, formatting, 109 CPU-only integration tests and both GPU regressions. Existing REST/MCP/streaming/closed-circulation recovery workflows also passed. The release node-radius comparison differs by at most 1.85e-18 m; its revised stored-volume ledger residual is approximately 1.68e-22 m³. The native lifecycle intervention took approximately 112 ms in that observation, including geometry, final-wall validation, network assembly and durable checkpointing. This differs in fixture and scope from the earlier approximately 85 ms geometric primitive timing.

## Reproduction and evidence

```sh
cargo test -p hemo-geom --test csg --test spline --locked
cargo test -p hemo-intervene --no-default-features --test graft --locked
cargo test -p hemo-intervene --no-default-features --test graft_topology --locked
cargo build --release -p hemo-intervene --no-default-features --example graft_demo --locked
python3 scripts/validate_bypass_workflow.py \
  --output docs/evidence/bypass-topology-workflow.json \
  --figure docs/evidence/bypass-topology-preview.png

# Native revision / twin / retained-case integration:
cargo test -p hemo-intervene --no-default-features --test bypass_revisions --locked
cargo test -p hemo-twin-state --test twin -p hemo-lifecycle --test checkpoints --locked bypass
cargo build --release -p hemo-lifecycle --example bypass_workflow --locked
python3 scripts/validate_bypass_revision.py
```

The [explicit fixture](../crates/hemo-intervene/tests/common/graft.rs) is a 40 mm long, 4 mm diameter polygonal host with landing sites at 10 and 30 mm, a 1.2 mm diameter graft and explicitly supplied spline controls. It is synthetic and is not a clinical graft recommendation.

The [release workflow](evidence/bypass-workflow.json) retains all input/output vertices, connectivity, curve samples, controls, source-support labels and diagnostics, together with source/binary hashes and resource observations. Its Python verifier independently checks edge incidence/orientation, connectivity, Euler characteristic, two seam loops, exact original boundary cycles, signed volumes, solid-angle containment of the graft path, an open space inside the bypass loop, and GLB binary arrays. These checks are independent arithmetic and topology, not a second boolean engine or clinical ground truth. The [preview](evidence/bypass-preview.png) shows geometry without simulated scalar fields.

The [geometry check record](evidence/bypass-checks.json) pins that source snapshot and commands. Downstream [REST](evidence/api-workflow-bypass.json), [MCP](evidence/mcp-workflow-bypass.json), [WebSocket](evidence/stream-workflow-bypass.json) and [closed cardiac crash recovery](evidence/checkpoint-workflow-bypass.json) workflows exercise existing supported operations after the new geometry dependency. They do not imply that the adapters already support bypass revisions.

The subsequent [topology workflow](evidence/bypass-topology-workflow.json) adds the actual graph and correspondence tables to the same synthetic lumen example. Independent Python checks verify connectivity, one added cycle, unchanged terminals, host position/radius interpolation, complete descendant coverage, port identities, interval partitioning and agreement with the generated spline samples. Its [check record](evidence/bypass-topology-checks.json) identifies the exact source delta from the preceding geometry pass and the focused checks applied to it.

That addition passed 25 intervention tests with default features on Rust 1.95.0 and CPU-only on Rust 1.88.0, plus full-workspace Clippy with warnings denied on both and formatting. The release graph contains 67 nodes and four branches with one cycle. Its original terminals are unchanged, an interval crossing both landings maps to three pieces, and independent host resampling differs by at most 7e-18 m with identical interpolated radii.

The release primitive took approximately 85 ms in the first run and 86 ms in the preview rerun on this host. On 2026-10-25 the user accepted approximately 85 ms for now; further bypass performance optimization is deferred. These are individual synthetic operation timings, not a throughput or full-system latency guarantee.

Remaining work includes local refresh optimization and independent validation of the geometric/physiological model. Patient-based geometry accuracy remains unproven. Backend/work buffers are not all zeroized or page locked. Individual de-identified case retention and the existing API acknowledgment remain unchanged; this standalone synthetic example publishes no case externally.

## REST and MCP selection

Both adapters accept the shared `BypassInput` contract in `hemo-service`. The [REST request](api.md) places it in `bypass_graft.parameters`; [MCP](mcp.md) uses `apply_intervention` with `intervention_type: bypass_graft` and the same `parameters` object. It requires two current branch locations, two inner cubic controls in absolute mesh-frame millimetres, a lumen radius in millimetres and effective wall properties. Strict parsing rejects missing and unknown fields, and native validation rejects inadmissible geometry before a revision commits. Status responses expose the revised branch IDs; clients must refresh them after a split.

The release verification command is:

```sh
cargo build --release -p hemo-api -p hemo-mcp --bins --examples --locked
data/mcp-validation/venv/bin/python scripts/validate_bypass_adapters.py
```

The verifier uses real loopback HTTP and the official MCP SDK with identical synthetic geometry, controls and a specified flow startup ramp. It checks contract agreement, strict errors, atomic failure, updated status, a four-branch simulation, GLB topology and preserved ports, receipts and exact scientific-case agreement between adapters. Both adapters use the same native engine, so this agreement is an integration regression, not independent physical validation. Cases stay in local validation storage.

The [adapter workflow record](evidence/bypass-adapter-workflow.json) contains its inputs, output topology, case/receipt values, per-call observations and source/binary hashes. The [adapter check record](evidence/bypass-adapter-checks.json) preserves the native baseline relationship and transport regression results.

The adapter pass completed 235 default workspace tests on each supported Rust toolchain, full-workspace Clippy on both, formatting and 48 CPU-only adapter tests. Its five release workflows passed. Native module source hashes match the prior revision baseline, so earlier GPU and independent numerical/geometry evidence is explicitly reused; hardware tests were not rerun for this transport-only addition.

The separate [tagged-lumen bypass geometry](lumen-bypass.md) preserves original ports and cut caps, supports disconnected remnants and reports component joins. Its [revision, flow, retention and REST/MCP integration](post-resection-bypass.md) is now implemented.
