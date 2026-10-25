# Resection topology and branch ancestry

`hemo_intervene::resection_topology::clip_topology` clips a supplied centerline graph to the intersection of one or more `hemo_geom::surface_ops::ClipPlane` halfspaces. Each plane retains its nonpositive side. The module returns retained paths, branch-interval correspondence, cut terminals, every connected component and work diagnostics. It depends on geometry and core types; it does not assign flow boundaries or publish a revision.

## Correspondence contract

Each original polyline segment is intersected with the planes. Retained consecutive segments form a piece; an excluded gap separates pieces even when both descend from one branch. Original retained samples and shared junctions keep their coordinates. New cut samples interpolate coordinates and radii along the original segment. These radii are provisional; the caller must measure the new wall before assembling a network.

The first retained piece keeps its source branch ID. Additional pieces receive the lowest unused IDs in source-ID and arc order, with all original IDs reserved, including IDs of removed branches. Source vector ordering therefore does not change identity. Disconnected retained pieces are all reported; no component is silently discarded and no inflow is inferred.

`hemo_intervene::correspondence::BranchCorrespondence` now supplies the common ancestry interface for graft insertion and resection. The existing `graft_topology` type paths remain re-exports. For each known source branch, `pieces()` returns its retained intervals, including an empty list if the branch disappeared. Unknown IDs return an error. `map_interval()` intersects an annotation with retained pieces and omits removed portions. A newly cut terminal cannot inherit a removed external port: `retained_port()` returns `None` unless the original endpoint survives, and `map_port()` returns an error in that case.

Each `CutTerminal` identifies its new branch, start/end orientation, node, original branch/arc coordinate and all incident cut-plane indices. A point at the intersection of several cut planes requires an explicit geometry-level cap association. Graph correspondence alone does not establish that association or prove surface/graph topology agreement.

## Admission and failure behavior

Defaults bound input/output graphs to one million nodes and 100,000 branches, with at most 64 planes and 20 million signed plane-distance evaluations. Temporary per-branch sample arrays are also bounded. The default minimum retained piece is 1 micrometre and the contact tolerance is 1 nanometre. The distance counter is a work score, not a wall-clock guarantee.

Cuts through existing branch endpoints, retained coplanar edges, interior contacts with a cut plane, undersized pieces and empty output return errors. The tolerance detects ambiguous contact; it does not expand the retained halfspace. Inputs remain immutable on success and failure. The graph constructor also enforces finite positive radii, distinct samples and shared-node incidence only at branch endpoints.

## Synthetic composition and evidence

The [release workflow](evidence/resection-topology-workflow.json) composes this topology module with existing immutable mesh clipping, constrained-Delaunay capping, solid validation and wall-clearance refitting. It uses the exact source surface and graph from the preceding frozen bypass topology fixture.

| Cut | Retained branches | Components | New cut terminals |
|---|---:|---:|---:|
| Distal truncation | 3 | 1 | 2 |
| Middle slab | 2 | 2 | 4 |
| Graft middle removed | 5 | 1 | 2 |

An independent Python implementation splits source segments at every plane intersection and classifies subinterval midpoints. It checks the Rust ancestry, stable IDs, interval coverage, removed-port mapping, connected components and cycle counts. It separately checks mesh orientation/topology/volumes, cut-terminal membership in cap triangles, segment-midpoint winding and every measured node radius against triangle distances. Maximum ancestry-position discrepancy is below 7.8e-18 m; measured-wall radius discrepancy is below 2.5e-18 m. This is arithmetic and integration evidence on a reused synthetic fixture, not independent patient accuracy.

```sh
cargo test --release -p hemo-intervene --test resection_topology --no-default-features --locked
cargo build --release -p hemo-intervene --no-default-features --example resection_demo --locked
python3 scripts/validate_resection_topology.py \
  --output data/resection-topology-validation/reproduced.json
```

The six focused tests additionally cover reversed orientation, exact sample cuts, multiple crossings, a cycle, a bifurcation, full branch removal, source-order invariance, removed-ID reservation, resource exhaustion, ambiguous contacts and input immutability.

The [check record](evidence/resection-topology-checks.json) pins 185 source/contract/fixture/script files and eight successful commands. It records **70 intervention/twin/lifecycle release tests on Rust 1.95.0 with default features** and **70 on Rust 1.88.0 with CPU-only features**, full-workspace Clippy with warnings denied on both, formatting and the release workflow. Production CPU intervention dependencies remain independent of IO, solvers, state, lifecycle and transports. Of the preceding snapshot's 180 files, 178 are unchanged; two existing intervention files move/re-export correspondence types and declare the new modules. Five files are new. GPU and transport evidence remains explicitly tied to the preceding snapshot; no new hardware or transport run is claimed here.

## Remaining integration

The subsequent [geometry layer](resection-geometry.md) now binds cut caps to terminal identities, maintains separate physical-wall and artificial-cap provenance, and supports intersecting and repeated cuts. The [native revision integration](resection-revisions.md) now adds a resection action, material/history transfer, sealed cut boundaries, original-terminal restoration and atomic flow/retention commits. Regions follow the existing revision-invalidation policy. All retained components remain explicit; [REST/MCP resection](resection-adapters.md) is now implemented; [bypass after resection](post-resection-bypass.md) is implemented; [expansion after resection](post-resection-expansion.md) is implemented. This module does not change the accepted bypass timing or scientific retention policy.
