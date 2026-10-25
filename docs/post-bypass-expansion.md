# Stent and angioplasty after bypass

The native revision engine, REST and MCP support expansion after graft insertion. Geometry, material/history locations, numerical state and the retained scientific projection commit through the existing atomic revision path. The approximately 85 ms accepted bypass timing still refers to the earlier geometric insertion fixture; full centerline refresh is a separate operation and is not optimized for that latency.

## Geometry interface

`CenterlineExtractor::refresh_topology(surface, reference, extraction_options, refresh_options)` returns a new graph, an old-to-new junction-node map, the actual interior Voronoi diagram and work/validation diagnostics. `VoronoiCenterlines` implements it in `hemo-geom`; other backends must opt in and otherwise return unsupported. No geometry module depends on an intervention, solver or transport.

The reference graph supplies branch IDs, orientation and endpoint connections. Its endpoint positions are fixed physical anchors, including internal junctions. Interior paths are recomputed from Delaunay tetrahedra of the new wall vertices and checked interior Voronoi edges; they are not just the old coordinates with new radii. Tree extraction and guided refresh share the same interior-diagram builder.

Each Voronoi node belongs to its nearest reference branch, with branch-ID/arc ordering for ties. Search excludes nodes beyond the configured distance. Each branch attaches its two anchors to nearby reachable nodes in its own region, then minimizes the inverse-wall-clearance path cost. Different branches cannot share interior Voronoi nodes. Original branch IDs, direction and endpoint incidence are retained, so an existing cycle is not replaced with a tree.

Resampling retains necessary corners when a chord would leave the lumen. Every output sample must remain within the reference-branch corridor, and each reference sample must remain near its corresponding refreshed branch. These are sampled two-way checks, not a continuous Hausdorff-distance or general topological-isotopy proof. A segment sweep rejects unindexed contacts and overlapping junction rays. Final closed-surface validation and full-segment clearance certification use the existing refit interface; artificial end caps never contribute to wall radii.

The default corridor is 5 mm, with at most 4,096 branches, a two-billion reference segment/query score, 20 million candidate/search work units and 20 million segment-pair checks. The Delaunay, resampling, capping and clearance budgets remain explicit. These counters do not promise instruction counts or wall-clock deadlines. Invalid anchors, disconnected branch regions, ambiguous geometry and exhausted budgets return errors. The method requires useful prior paths and does not discover unknown anatomy, move junctions freely, infer labels or independently measure cross-sectional area.

## Revision and API behavior

Tree revisions continue to match extracted branches by downstream terminal identities. Bypass revisions use the guided method. [Resected revisions](post-resection-expansion.md) use its tagged-lumen variant, keeping artificial caps fixed and excluding them from wall distances. Wall patches and historical locations are projected onto the new paths from their physical anchors. Graft wall patches remain explicit; stents add their effective material, while angioplasty retains the existing wall. Branch restrictions and external terminal ancestry retain their IDs.

The twin assembles the revised network and validates scientific retention before committing. Failure leaves the active geometry, result, regions and worker reservation intact. Success invalidates old results/work, resets the configured arterial and optional cardiac state, and checkpoints the revised individual case. Existing [REST](api.md) and [MCP](mcp.md) stent/angioplasty shapes are unchanged. Use current branch IDs from status; an admissible request can still fail geometric validation.

## Hardware projection at hard unions

Hard unions of curved capsules can have almost equal distances with different gradients. An f32 minimum can select another valid projection even if both CPU and GPU satisfy the field residual. The initial curved-graft comparison exposed approximately 8 micrometres of coordinate disagreement, so the residual tolerance alone was insufficient as a positional-parity claim.

The GPU now flags competing hard-union minima within a precision-derived distance bound when their gradients differ materially. The host recomputes those vertices with the existing f64 CPU projector. `DeformationStats::cpu_refined_vertices` reports the count; CPU runs report zero. Identical endpoint directions remain on the GPU path. GPU timestamps still measure the real compute pass, and full-operation timing includes refinement and validation. This is an explicit hybrid calculation, not an all-GPU claim or a universal positional-error theorem.

The hardware regression exercises both tree expansion and a graft stent on the AMD RX 6600 XT. It checks actual dispatch timing, surface-coordinate and midpoint-radius differences, loop preservation and the presence of both ordinary GPU results and refined vertices. The final curved-graft run refined 429 of 936 moved vertices; the maximum surface difference was 4.873e-10 m and the midpoint-radius difference was 5.963e-9 m. The compute pass took 78.84 microseconds, deformation including readback/refinement/validation took 2.258 ms, and centerline refresh took 520.2 ms. These are individual fixture observations, not latency guarantees. Earlier failed comparisons remain in development logs rather than being relabelled as successes.

## Reproduction and evidence

```sh
cargo test -p hemo-geom --test topology_refresh --locked
cargo test -p hemo-intervene --test topology_refresh --no-default-features --locked
cargo test -p hemo-intervene --test gpu --locked -- --ignored --nocapture
cargo build --release -p hemo-lifecycle --example bypass_workflow --locked
python3 scripts/validate_bypass_revision.py --post-bypass \
  --output docs/evidence/post-bypass-native-workflow.json
cargo build --release -p hemo-api -p hemo-mcp --bins --examples --locked
data/mcp-validation/venv/bin/python scripts/validate_bypass_adapters.py \
  --post-bypass-stent --output docs/evidence/post-bypass-adapter-workflow.json
```

The [native workflow](evidence/post-bypass-native-workflow.json) applies a bypass, graft stent and host angioplasty, then simulates and retains one individual case. Independent Python arithmetic checks every final graph radius against triangle distances, verifies original ports, branch/junction identity and mesh topology at both expansion steps, reconstructs retained rounded values, and checks the stored-volume ledger. Checkpoint, final and reopened bytes must match.

The [adapter workflow](evidence/post-bypass-adapter-workflow.json) performs a graft stent through both actual release hosts and compares geometry, branch status and scientific cases. Both hosts use the same native engine, so agreement is integration evidence rather than independent physical validation. The synthetic torus test separately checks a cycle with deliberately off-center guides, branch-order invariance and bounded rejection. These results do not establish patient accuracy, clinical outcomes, trained 3D inference or external dataset publication.

The [final check record](evidence/post-bypass-checks.json) pins 180 source/contract/fixture/script files, 18 successful commands and seven release artifacts. It records **239 default workspace tests on each of Rust 1.88.0 and 1.95.0**, Clippy with warnings denied on both, formatting, **161 CPU-only release tests** and **two opt-in hardware tests**. Bypass-only, HTTP, MCP, streaming and closed-circulation crash/recovery regressions pass. The original root, pre-graft and initial-bypass surface/graph arrays exactly match the preceding frozen native workflow; this is explicitly reused-fixture regression evidence. Source, log, artifact and current executable hashes were verified after completion.
