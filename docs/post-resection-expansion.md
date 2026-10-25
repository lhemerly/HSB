# Expansion after resection

Native revisions, REST and MCP support stents and angioplasty after resection. Physical-wall deformation, refreshed paths, material/history locations, terminal conditions, numerical state and the individual scientific case commit through the existing atomic revision path. [bypass after resection](post-resection-bypass.md) is now integrated through tagged-lumen CSG.

## Geometry and module interfaces

`LumenSurface::fixed_boundary_vertices()` identifies every vertex incident to an artificial closure, including original port rims, cut rims and ridges between intersecting cut planes. `with_wall_vertices(vertices)` replaces coordinates using the same indexing, rejects any change to those fixed vertices, and preserves triangle connectivity and face provenance. Its caller must validate the resulting embedding; coordinate replacement alone does not prove geometric validity.

The revision engine computes branch influence on the closed solid, zeros influence at all artificial boundary vertices, and passes the result to the existing CPU or GPU deformer. Successful deformation preserves each cap's exact coordinates. The display surface is regenerated from the tagged domain: physical wall and sealed cut faces remain visible, while retained original ports remain open. Material-only changes with no moved vertices need no geometric refresh.

`CenterlineExtractor::refresh_lumen(lumen, reference, extraction_options, refresh_options)` is a separate opt-in interface. A backend that does not implement it returns unsupported. `VoronoiCenterlines` shares the existing guided Delaunay/Voronoi path builder with ordinary topology refresh, using physical-wall vertices as sites, the complete closed solid for containment and only physical wall faces for distances. It supports disconnected remnants and intersecting cut patches whose wall openings are nonplanar. It never reconstructs those caps from the wall-only mesh.

Branch IDs, direction, endpoint connections and exact endpoint coordinates remain fixed. Interior paths are rebuilt from the new diagram, with disjoint reference-branch regions, a bounded search corridor, sampled two-way correspondence, path-contact checks and final closed-solid/whole-segment clearance validation. Existing extraction, projection, search, embedding and refit budgets remain in force. Radii are nearest-wall clearances, with a circular-area approximation in flow assembly; this does not independently measure cross-sectional area or discover unknown anatomy.

## State and adapters

Existing stent and angioplasty input shapes are unchanged. Read current branch IDs after each topology-changing operation. Sealed terminals keep their stable identities and closed conditions; surviving original terminals retain their configured conditions. Wall patches and historical locations are reprojected from physical anchors. A subsequent resection consumes the updated tagged domain and can replace a cut without treating the old cap as physical wall.

Success invalidates old runs and worker reservations, resets the assembled network and checkpoints the revised scientific case. Failure leaves the committed revision and its state intact. Retention still publishes the disclosed, coarse individual scientific representation; exact mesh coordinates, plane parameters, terminal identities and private session/revision identifiers are excluded. These checks cover local publication, not external dataset hosting or licensing.

## Validation

Geometry tests exercise two disconnected vessels with nonplanar cut patches, deliberately off-center guide samples, genuine path reconstruction, fixed terminals, wall-only clearance, rejected cap motion and work limits. Revision tests exercise full-interval expansion next to nonplanar closures, resection after expansion, disconnected host/graft remnants, material/history transfer and rollback after failed refresh or a later invalid action. REST/MCP tests cover successful expansion, sealed status, simulation and retained history; unsupported bypass still preserves the committed run.

The [native workflow](evidence/post-resection-native-workflow.json) applies graft stenting and host angioplasty in three reused synthetic resection cases. Independent Python arithmetic checks unchanged caps and endpoints, branch/component identity, every node radius against triangle distances, radius increases, retained rounded profiles/history/results and volume conservation. Revision selection, stale-job rejection, checkpoint/final/reopened bytes and cleanup are checked. The unexpanded input matches the frozen earlier bypass fixture.

The [adapter workflow](evidence/post-resection-adapter-workflow.json) applies a stent after distal, middle and graft cuts through the actual HTTP server and official MCP SDK. It compares exported geometry, terminal and branch status, numerical run summaries and individual cases. Its distal case uses explicit cardiac coupling; the fully sealed middle case has no external exchange. Adapter agreement shares the native engine and is integration evidence, not independent physical validation.

```sh
cargo test --release -p hemo-geom --test lumen_refresh --locked
cargo test --release -p hemo-intervene --test resection_revisions --locked
cargo test --release -p hemo-intervene --test gpu --locked -- --ignored --nocapture
cargo build --release -p hemo-lifecycle --example resection_workflow --locked
python3 scripts/validate_resection_revision.py --expand \
  --output docs/evidence/post-resection-native-workflow.json
cargo build --release -p hemo-api -p hemo-mcp --bins --examples --locked
data/mcp-validation/venv/bin/python scripts/validate_resection_adapters.py --expand \
  --output docs/evidence/post-resection-adapter-workflow.json
```

The new RX 6600 XT hardware case expands a vessel with intersecting cut caps. All protected vertices remain exact. Against CPU projection, maximum solid-coordinate difference was 2.186e-10 m and midpoint-radius difference was 6.371e-12 m. The actual GPU pass took 121.12 microseconds, deformation including transfer/validation took 1.927 ms and guided refresh took 34.16 ms. These are individual synthetic-fixture observations; the API hosts continue to use CPU deformation.

The [final check record](evidence/post-resection-checks.json) pins 204 source/contract/fixture/script files, 16 successful commands and four release artifacts. **270 workspace release tests pass on Rust 1.95.0 default features and 270 on Rust 1.88.0 CPU-only**, with Clippy warnings denied on both, formatting and **three actual RX 6600 XT hardware tests**. The previous native root/pre-graft/post-bypass expansion/final arrays and all three unexpanded resection surface/graph/tagged-lumen arrays remain exact. Dependency boundaries, generated contracts and source/log/artifact/final-executable hashes are verified. The adapter workflows were rerun against final default-build hosts after MSRV testing replaced their executables. At that snapshot, post-resection bypass remained pending; [bypass after resection](post-resection-bypass.md) is now implemented. Trained 3D fields, patient validation and external dataset hosting/licensing remain unfinished.

The approximately 85 ms accepted standalone bypass observation remains unchanged in scope. Tagged-lumen refresh is a separate operation; no new latency guarantee, patient accuracy, trained 3D-field result or external publication is claimed. The complete specification remains in progress.
