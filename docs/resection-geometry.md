# Resection geometry and boundary correspondence

`hemo_intervene::resection` composes plane clipping, known-path topology, wall-clearance measurement and terminal-to-cap correspondence. It returns a validated `ResectionGeometry` without modifying its inputs or assigning flow laws. `construct_resection` starts from physical wall with open ports; `resect_lumen` accepts the result of an earlier resection and preserves its cap provenance.

## Tagged lumen interface

`hemo_geom::lumen::LumenSurface` owns a closed containment surface and a role for every face: original physical wall, an original port cap, or a cut plane. Its fields are private. Construction caps the original openings, and subsequent clips transfer source roles through `clip_surface_with_sources`. Split triangles retain their parent face identity; newly triangulated cap faces carry the supplied cut-plane ID. Plane-tolerance snapping remains explicit, so ancestry is not a claim of exact coplanarity at arbitrary numerical scales.

Three views serve different purposes:

| View | Included faces | Purpose |
|---|---|---|
| `solid()` | Physical wall and every cap | Closed containment and embedding validation |
| `wall_mesh()` | Retained original wall fragments | Radius/clearance queries |
| `display_surface()` | Wall and cut closures | Rendering/export with surviving original ports open |

`refit_lumen` measures clearances against the physical-wall view while checking containment and complete segments against the closed solid. This allows nonplanar wall openings from intersecting cuts. The existing `refit_clearances` interface retains its original open-surface behavior through the same internal validation code.

Connected cut faces form one boundary patch even when several planes meet at a ridge. Original port patches remain separate. Each patch records its solid-face indices, perimeter edges and original port or cut-plane provenance. Internal edges between cut planes are excluded from the perimeter. An original annular cap spanning multiple boundary loops is rejected as ambiguous port identity; the general surface-capping kernel continues to support that geometry.

## Geometry-to-graph checks

Both the input and resulting graph are validated in their lumen. Every external graph endpoint must lie strictly inside exactly one boundary patch, every patch must have one terminal, and no terminal may lie within the matching tolerance of a patch rim. A point on an internal ridge between cut planes can belong to the single combined cut patch.

Each graph component must correspond to one closed mesh component. Its cycle rank must equal that shell's handle count computed from the Euler characteristic. Every graph node is checked against the same component association. These are necessary consistency checks, supplemented by containment and segment clearance; they are not a general topological-equivalence or anatomical-labeling proof. Unrepresented caps, omitted loops, component mismatches and nested cavity shells are errors.

Retained terminals preserve their original port or prior cut provenance. Removed endpoints cannot donate their boundary identity to a new cut. New terminals must bind to patches containing their newly assigned cut-plane IDs. Repeated resection allocates IDs above the retained input IDs and retains physical-wall ancestry.

Defaults allow 100,000 boundary patches, a 10 nm matching tolerance and a 20-million correspondence-work score. The score charges four units per solid face, graph membership units, indexed queries and perimeter-edge tests; it is not an instruction count or time guarantee. Existing surface, topology, solid-validation and clearance limits also apply. Invalid options, exhausted budgets and failed correspondence return errors before a result is available.

## Evidence

The [release workflow](evidence/resection-geometry-workflow.json) records six synthetic cases: distal bypass truncation, two disconnected retained vessels, graft-middle removal, intersecting planes, repeated resection and a terminal exactly on a cut-plane ridge. The final three use an analytic box whose retained volumes are independently checked as 9.975e-8, 8.4e-8 and 9.9e-8 m³.

Independent Python arithmetic checks each face's declared source support, physical-wall/display selections, connected cap patches and their perimeter edges, terminal membership, graph/shell components and cycle counts, retained branch intervals and measured wall radii. Maximum face-support discrepancy is below 1.8e-18 m; wall-radius discrepancy is below 2.5e-18 m. The bypass source arrays exactly match the earlier frozen fixture, and the three preceding cuts retain identical graph positions and branch arrays. These are reused synthetic comparisons, not independent patient validation.

```sh
cargo test --release -p hemo-geom --test lumen --locked
cargo test --release -p hemo-intervene --test resection --no-default-features --locked
cargo build --release -p hemo-intervene --no-default-features --example resection_geometry --locked
python3 scripts/validate_resection_geometry.py \
  --output data/resection-geometry-validation/reproduced.json
```

The focused tests also exercise face ancestry, an analytic clipped volume, input immutability, multi-ring port rejection, unsupported cap/graph correspondence, omitted bypass loops, rim ambiguity and exact work-limit boundaries.

The [final check record](evidence/resection-geometry-checks.json) pins 192 source/contract/fixture/script files, 15 successful commands and three release artifacts. **251 workspace release tests pass on Rust 1.95.0 with default features and 251 on Rust 1.88.0 CPU-only**, with full-workspace Clippy warnings denied on both and formatting checked. Both actual RX 6600 XT tests pass. Existing [native post-bypass](evidence/post-bypass-workflow-resection-geometry.json) and [HTTP/MCP](evidence/bypass-adapters-resection-geometry.json) regressions pass; the prior native root, pre-graft, both expansion stages and final surface/graph arrays match exactly. Dependency boundaries, source/log/artifact/current-executable hashes and the unchanged baseline records were verified.

## Remaining integration

The [native revision integration](resection-revisions.md) now retains this lumen representation, transfers wall/history annotations, seals new cut terminals and commits geometry, flow state and retention atomically. Regions follow the existing revision-invalidation policy. [REST/MCP resection](resection-adapters.md) is now implemented; [bypass after resection](post-resection-bypass.md) is implemented; [expansion after resection](post-resection-expansion.md) is implemented. All retained components remain explicit; physiological routing is not inferred. Radii describe clearance to retained original wall fragments with artificial caps excluded, not independently measured cross-sectional areas. The accepted bypass timing and individual-case retention policy are unchanged.
