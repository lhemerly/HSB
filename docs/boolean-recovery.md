# Bounded planar recovery for Boolean output

`hemo-geom::planar_remesh::improve_thin_triangles` improves a closed or open mesh by flipping eligible interior diagonals. The CSG wrapper uses this isolated interface only after the pinned backend's output fails the existing embedding check with an unresolved triangle contact. Inputs, spline controls and landing sites remain unchanged. Outputs that already pass validation take the original path and omit repair diagnostics.

## Geometry contract

The helper retains every vertex index and coordinate, face count, boundary edge and component topology. It considers triangles whose minimum altitude is at most the configured length or whose `double_area / longest_edge_squared` is below the configured quality threshold. CSG uses its existing tolerance for the altitude and `0.01` for quality, so narrow triangles above the absolute tolerance can also be considered.

A proposed flip needs two consistently oriented triangles, four distinct vertices, a convex projected quadrilateral, and no existing replacement diagonal. All four vertices must lie within a small distance of the same reference plane. The replacement must improve the smaller triangle quality by more than 25%. Folded, nonplanar, concave or topologically conflicting proposals are skipped. An unchanged thin neighbor is reconsidered when its adjacent pair changes. Work and cumulative surface-deviation budgets bound the pass; exhausted budgets return no result.

For Boolean tolerance `t` and maximum absolute output coordinate `M`, the plane tolerance is `min(64 * f64::EPSILON * M + 1e-6 * t, 0.01 * t)`. Each accepted flip charges twice that plane tolerance to the cumulative deviation budget, which cannot exceed `0.1 * t`. In exact arithmetic, both triangulations cover the same projected convex quadrilateral and their heights lie within the plane tolerance, giving the local two-tolerance distance bound. Summing local bounds accounts for repeated flips. These are f64 predicates and a computed bound, not a certified interval or exact-arithmetic guarantee. Coordinates never move, but a nearly coplanar diagonal change can alter triangle interiors slightly.

The helper does not establish embeddedness or preserve arbitrary face labels. CSG revalidates the entire output at the **same original embedding tolerance**, including shell orientation, then recomputes verified source support. Tagged-lumen union subsequently rechecks artificial caps, their bidirectional area support, boundary identities and protected coordinates. Graft construction and graph binding retain their topology, clearance and terminal checks. Any unresolved failure aborts the revision.

## Budgets and diagnostics

`BooleanOptions.maximum_repair_work` defaults to two million additional work units; zero disables recovery and preserves the original rejection. This covers face/edge visits and local proposals plus repaired-output embedding/shell validation. It is not an instruction, allocation or wall-time guarantee. The original input/initial-output validation budget remains 20 million by default. A failed initial output check conservatively charges the entire remaining initial budget because the validator does not return its partial count on error.

`BooleanDiagnostics.repair`, present only after successful recovery, records flips, remeshing work, maximum measured plane residual and the cumulative surface-deviation bound. `validation_work` contains the initial budget charge plus actual repaired-output validation work; adding `repair.work` gives the combined charged work. Existing source-support queries remain bounded by output size and outside this work counter.

## Evidence and remaining limit

The [synthetic contact workflow](evidence/boolean-contact-workflow.json) exercises all eleven preserved contact failures and one previously valid control. Ten failures are recovered; `native_plan_1` still fails with the original contact error. The control remains exactly unchanged. The example records raw backend surfaces, both operands, disabled-recovery results, repaired geometry, source supports, graph/cap correspondence and explicit plans. Its extra diagnostic backend calls make its elapsed values unsuitable as ordinary bypass benchmarks.

Independent NumPy checks compare every coordinate and topology count, surface area and enclosed volume, two-way samples on changed triangles, verified source planes/centroids and sampled union membership. Cap vertices/rims, terminal components, cycle ranks, host paths and final physical-wall radii are checked separately. Sampled distance and membership checks do not certify the continuous geometry. These are reused synthetic cases, not patient or independent CFD validation.

The [native contact workflow](evidence/boolean-contact-native-workflow.json) uses the formerly rejected middle-remnant plan through revision, flow, revision selection, checkpointing and local individual-case publication. The [HTTP/MCP contact workflow](evidence/boolean-contact-adapter-workflow.json) uses the formerly rejected repeated-distal-cut plan and requires identical exported geometry, terminal status, numerical summaries and scientific cases across transports. The [check record](evidence/boolean-recovery-checks.json) also preserves regressions for previously successful plans.

The final check record pins **218 source/contract/fixture/script files, 20 successful commands and nine release artifacts**. **286 workspace release tests pass on both Rust 1.95.0 default features and Rust 1.88.0 CPU-only**, with Clippy warnings denied on both, formatting, generated-contract equality and **three actual RX 6600 XT hardware regressions**. Previously successful ordinary, expansion and tagged-bypass anatomy arrays remain exact. Tagged adapter geometry/status/scientific cases remain exact after excluding random case IDs. All recorded source, log, artifact, retained-case and final-executable hashes are checked. Across the recovered fixtures, the maximum sampled two-way surface distance is approximately `2.89e-18 m`; the largest computed cumulative bound is `4.08e-14 m`, below the `1e-10 m` budget. These figures describe the finite synthetic corpus.

General Boolean robustness remains unfinished: this pass cannot repair arbitrary intersections, missing topology or contacts that need moving/collapsing vertices. It never substitutes a different graft plan. The approximately 85 ms ordinary standalone bypass acceptance is unchanged; recovery and tagged revision timings have separate scopes. Trained 3D fields, patient validation, external dataset hosting/licensing and complete memory cleanup remain separate work.

```sh
cargo build --release -p hemo-intervene --example boolean_contacts --no-default-features --locked
python3 scripts/validate_boolean_contacts.py --output docs/evidence/boolean-contact-workflow.json
cargo build --release -p hemo-lifecycle --example resection_workflow --locked
python3 scripts/validate_resection_revision.py --bypass-contact --output docs/evidence/boolean-contact-native-workflow.json
cargo build --release -p hemo-api -p hemo-mcp --bins --examples --locked
data/mcp-validation/venv/bin/python scripts/validate_resection_adapters.py --bypass-contact --output docs/evidence/boolean-contact-adapter-workflow.json
```
