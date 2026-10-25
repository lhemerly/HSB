# Bypass geometry in a resected lumen

The isolated geometry and known-path graph layers now support grafts in a tagged lumen. A graft within one retained component adds a handle. A graft between two components joins them without adding a graph cycle. All other components remain explicit, and all original ports and cut patches must survive. The subsequent [bypass after resection](post-resection-bypass.md) integration connects this primitive to revisions, flow, retention and REST/MCP.

## Tagged union

`hemo_geom::lumen_union::union_wall(host, physical_wall_solid, backend, options)` returns a new `LumenSurface`, geometric source support, boolean diagnostics and an input-to-output boundary-patch mapping. Existing physical-wall ancestry is transferred; new wall source IDs are allocated above existing IDs with overflow checks. The input is immutable.

A boolean face's supporting source triangle is not unique ancestry: coplanar regions can be retriangulated. The new layer therefore checks each artificial boundary independently. Existing cap/rim vertices are snapped back to their exact input coordinates when the backend result is within the declared tolerance. Bidirectional cap-vertex distances reject moved or extended closures. Coplanar triangle clipping then measures overlap area in both directions, with matching face roles and orientation. Every input and output cap triangle must be covered, and the patch mapping must be bijective with unchanged original-port or cut-plane identity.

Retriangulation within a cap is permitted. The area allowance is one tolerance-wide perimeter strip plus floating-point roundoff; this is bounded numerical geometry, not exact arithmetic or a universal Hausdorff proof. Ambiguous semantic support, consumed/enlarged caps, split/merged patches, invalid embeddings and exhausted budgets return errors. The default cap-work limit is 20 million face-pair visits and vertex queries; the boolean admission and embedding limits remain separate. These scores do not promise a wall-clock deadline.

## Graft and graph interfaces

`construct_lumen_bypass` is separate from the existing open-wall `construct_bypass` entry point. It shares spline construction, strict interior end-disk checks and seam smoothing. The tagged path uses the closed host domain directly, verifies the expected component count and Euler change, rejects surviving graft end caps and requires exactly two simple junction seams. A seam cannot touch an artificial boundary. Smoothing protects every cap vertex and rim, then validates the resulting closed solid.

`attach_graft` now accepts disconnected graphs, retains every source component and reports `joins_components`. It still rejects terminal consumption, coincident attachments, short split pieces, unmatched endpoints and resource exhaustion. Host nodes, branch orientation, interval correspondence and terminal addresses are preserved; the first piece keeps its branch ID and new pieces use the existing deterministic allocator. A caller must attach the returned graft path, refit physical-wall radii and check graph/surface correspondence before publishing a revision. Geometry alone does not assign physiological routing or boundary conditions.

The ordinary connected-host bypass path shares only the factored tube/end-disk and smoothing helpers. Its coordinate/graph outputs are compared against frozen evidence. The accepted approximately 85 ms ordinary bypass observation remains unchanged in scope; tagged union validation adds separate work.

## Evidence and limitations

The [release workflow](evidence/lumen-bypass-workflow.json) covers a loop after nonplanar resection, joining two cut remnants while retaining a third, and adding a loop while retaining another disconnected component. Independent Python arithmetic checks closed mesh components and Euler characteristic, graph components/cycles, host path correspondence, original terminal nodes, winding containment, every node's physical-wall clearance, exact cap vertex/rim coordinates and cap area by provenance. The fixtures include intersecting cut planes. Native tests also apply a subsequent resection and verify complete graph/cap correspondence.

At this earlier geometry snapshot, negative tests covered removed caps, corrupt partial-cap labels, work exhaustion and an unresolved Boolean output. A centered cross-component graft produced a contact at the 1 nm validation scale; its diagnostic coordinates remain in `data/lumen-bypass-validation/development/aligned-cross-component.log`. The subsequent [bounded planar recovery](boolean-recovery.md) now retriangulates that output with fixed coordinates and passes the unchanged embedding guard. Disabling recovery preserves the original rejection, and one other native contact remains unresolved. Cap and budget rejection tests remain in place.

```sh
cargo test --release -p hemo-geom --test lumen_union --locked
cargo test --release -p hemo-intervene --test lumen_bypass --test graft_topology --locked
cargo build --release -p hemo-intervene --example lumen_bypass --no-default-features --locked
python3 scripts/validate_lumen_bypass.py
```

The [final check record](evidence/lumen-bypass-checks.json) pins 211 source/contract/fixture/script files, 13 successful commands and three release artifacts. **278 workspace release tests pass on Rust 1.95.0 default features and 278 on Rust 1.88.0 CPU-only**, with Clippy warnings denied on both, formatting and **three existing RX 6600 XT GPU regressions**. Geometry and CPU intervention dependency boundaries are verified. The previous root/pre-graft/post-bypass expansion/final arrays and all three post-resection expansion surface/graph/tagged-lumen arrays remain identical. Source, log, artifact, final native-executable and frozen-baseline hashes are verified. Solver, twin, retention, service, transport and contract sources remain unchanged from the preceding snapshot.

These are synthetic geometry and integration checks. They do not establish patient accuracy, independent CFD validation, clinical benefit, trained 3D fields or external scientific publication. The full system remains in progress.
