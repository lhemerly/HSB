# Geometric intervention contract

`hemo-intervene` depends on `hemo-core` and `hemo-geom`. Its production path has no file-format, storage, HTTP, session or solver dependency. `MeshDeformer` accepts an immutable half-edge surface, an expansion field, per-vertex influence and numerical controls; it returns a separate validated surface and timing diagnostics. `CpuDeformer` is the f64 reference. The optional, default-enabled `gpu` feature provides `GpuDeformer` using native wgpu compute. CPU-only builds use `--no-default-features`.

## Expansion field and projection

`Capsule` represents a finite line segment with a positive radius, in metres. Its exact distance and analytic gradient use the closest clamped point on the segment, including spherical end caps. `ExpansionField::from_branch` selects a normalized arc interval from an explicit centerline branch and preserves its internal polyline corners. A field accepts at most 4,096 capsules.

Capsules are combined in their supplied order with the polynomial smooth minimum:

```text
h = clamp(0.5 + 0.5 * (b - a) / k, 0, 1)
phi = b * (1 - h) + a * h - k * h * (1 - h)
gradient(phi) = h * gradient(a) + (1 - h) * gradient(b)
```

Zero blend uses a hard minimum. Smooth union is order dependent and expands beyond nominal capsule radii; the blend parameter must be recorded with intervention parameters. It is a geometric choice, not an inferred tissue property. The field is not generally an exact signed-distance function after blending, so projection uses bounded Newton steps `p -= phi * gradient / squared_norm(gradient)` with a residual check. Undefined gradients, excessive displacement and failure to converge return errors.

The full projection is multiplied by an explicit retained fraction and per-vertex influence, each in `[0,1]`. Zero influence preserves the original f64 point exactly. Vertices already outside the tool or within the requested distance tolerance are preserved. The displacement ceiling applies to the full projection before those factors. The result is an expansion geometry; it does not predict deployment pressure, tissue plasticity, wall stress or a device's clinical behavior.

The low-level deformer accepts explicit influence weights. The revision engine supplies a geometric branch mask using exact closest-polyline queries: it protects open ports, neighboring branches and ambiguous branch ties, then applies a smooth longitudinal taper within the selected arc interval. This does not identify anatomical names or repair incorrect input centerlines. Pressure-to-radius calibration remains pending.

## Validation and immutability

No operation writes to the supplied surface. New coordinates retain the existing connectivity, revalidate all triangles and must preserve each face's orientation relative to its original normal. A failure exposes no partial surface. Reusing validated half-edge connectivity avoids rebuilding the edge map when only coordinates change.

These checks establish local triangle and topology properties. They do not detect all global self-intersections or guarantee a valid deformation for every capsule configuration. A dense synthetic tube with 32 capsules, 0.1 mm blending and large radial expansion produces folded faces; the regression suite requires rejection while preserving the baseline. General mesh repair/remeshing remains pending. A separate [spline/CSG bypass primitive](bypass-geometry.md) now performs validated lumen union and local junction smoothing; it is now integrated into revisions and native twin flow state. The synthetic revision example now runs a piecewise 1D/RCR network from refreshed geometry and wall parameters.

## Revisions, material state and centerlines

`AnatomyRevision::extract` initializes an immutable root from the surface and actual Delaunay/Voronoi centerline extraction. Each successful `InterventionEngine::apply_batch` returns a new random revision ID, root ID, parent ID and generation. Actions run in their supplied order against the intermediate state. Failure discards the entire batch, including geometry, wall patches, branch restrictions and history. The caller retains whichever root and branches it needs; revisions do not keep an unbounded chain of ancestor meshes alive.

The implemented actions are stenting on a normalized branch interval, angioplasty at a branch coordinate with a physical balloon length and retained expansion fraction, branch resistance scaling or complete closure, and spline bypass with explicit effective graft wall properties. A batch accepts up to 64 actions, with a default accumulated history limit of 1,024. ROI and annotation queries have a separate conservative work ceiling. Empty batches, invalid parameters and exhausted limits return errors.

Stent/angioplasty actions on a tree recompute the full centerline graph when vertices actually move. The engine uses the existing `CenterlineExtractor` interface, while the default implementation is `VoronoiCenterlines`. Stable branch IDs are matched by their sets of downstream requested terminals, independent of temporary extraction IDs or ordering. Changed, disconnected, uncompressed or ambiguous tree topology is rejected. This currently supports directed terminal trees; the new [geometric bypass primitive](bypass-geometry.md) creates a loop. Explicit graph splitting, material/history transfer, final-wall clearance measurement and terminal ancestry now integrate that loop into revisions and twins. Subsequent stent/angioplasty on the loop uses the [topology-guided refresh interface](post-bypass-expansion.md), with fixed junction anchors and branch identities. Resistance/closure operations remain available. Full refresh provides a correctness path, but is not the optimized local update required for interactive performance.

The separate [resection topology module](resection-topology.md) clips known branch paths to plane halfspaces and shares interval ancestry with graft insertion. It reports removed ports, new cut terminals and every retained component. The [geometry layer](resection-geometry.md) now binds caps to terminals, checks graph/shell components and cycles, and preserves wall/cap provenance across intersecting and repeated cuts. The [native revision integration](resection-revisions.md) now transfers annotations, seals cut terminals, restores removed original-port conditions on revision selection and commits through flow assembly and retention preflight. [REST/MCP resection](resection-adapters.md) is now implemented; [bypass after resection](post-resection-bypass.md) is implemented; [expansion after resection](post-resection-expansion.md) is implemented.

Stenting assigns explicit effective wall properties to the selected interval. Patches retain their original physical endpoint anchors and are projected onto the refreshed branch; they are rejected if correspondence is reversed or moves beyond the configured anchor tolerance. Historical intervention locations are projected onto the refreshed branches as well. Overlapping patches use the latest assignment. Angioplasty changes geometry while retaining the existing material parameters. Geometry, new radii, annotations and history become visible together.

`hemo-core::wall::ElasticWall` stores positive Young's modulus and thickness with a Poisson ratio in `[0,0.5]`. `Tube::from_wall` in the 1D solver converts these parameters to the existing square-root pressure law. With a circular reference area, the thin-wall relation gives `K = E h / ((1 - nu²) r0)`; this is the rescaled form of equation (11) in [Sherwin et al., *One-dimensional modelling of a vascular network in space-time variables*](https://kparker.bg-research.cc.ic.ac.uk/wave_intensity_web/pubs/Sherwin%20J%20Eng%20Math%202003.pdf). The input is an effective homogeneous wall model, not the bare material modulus of stent struts. Thickness evolution, nonlinear plasticity and deployment-pressure calibration are not inferred.

`section` returns the refreshed nearest-wall radius, effective wall and branch restriction. That radius is a clearance, not a measured cross-sectional area. The example and circular-tube tests explicitly assume `A = pi r²`. A resistance multiplier is finite and at least one; complete occlusion is the `Closed` enum variant, not floating-point infinity. The [network solver](networks.md) now consumes this shared type: finite factors scale distributed viscous drag and `Closed` blocks the distal port while retaining lumen storage. Branch-to-segment mapping remains the caller's responsibility. The revision module contains no simulation state; [twin-state integration](twin-state.md) now rebuilds the network and invalidates prior results on a revision change.

The tests include independent stent/balloon branches from one baseline, second-intervention wall-anchor remapping, whole-batch rollback, injected refresh failure, finite resistance composition, unchanged ports and neighboring vessels, and a segmented Y vessel with preserved terminal branch identities after deformation. Hardware checks also run a complete GPU stent revision followed by actual centerline extraction and material-state validation.

The earlier [recorded CPU/GPU revision example](evidence/revision-cpu-gpu.json) retains both synthetic outputs, source/binary hashes and check-log hashes. Both runs expanded the central wall-clearance radius from approximately 0.981 mm to 1.765 mm, changed the supplied effective modulus from 0.3 MPa to 1.2 MPa and produced the corresponding 1D reference wave speed. The 400-vertex example took approximately 36 ms on the CPU path and 34 ms on the GPU path, including full refresh; these are single observations, not a latency distribution or clinical result. No scientific case was published by the example. That historical v1 artifact predates network simulation and is preserved unchanged; the current v2 example additionally builds and advances separate baseline, stented and restricted 1D/RCR networks. Its network timings are reported separately from intervention timing.

## GPU execution and precision

`GpuDeformer::new` requests a hardware adapter and reports its identity. There is no software fallback hidden behind a GPU success result. `prepare` uploads an immutable baseline; `deform_prepared` can reuse that buffer. Its borrow binds the input to the original surface, influence array and GPU device.

Positions are translated to the mesh bounding-box center and scaled by its largest extent before f32 encoding. Capsules, bounds, tolerance and displacement limits use the same frame. Inputs below the conservative f32 precision bound or with unresolved segment endpoints are rejected. After readback, the host applies influence factors in f64 and independently checks the original field's residual for projected vertices. The tolerance is a field-residual criterion, not a general positional-error theorem. Near hard-union minima with competing gradients, the GPU explicitly requests f64 CPU projection; `cpu_refined_vertices` reports that work. Hardware comparisons measure coordinate and radius errors separately, including curved post-bypass stenting. Zero-influence and exterior vertices retain their original f64 representation.

Work is bounded before dispatch by `vertices * capsules * (maximum_iterations + 4)`, covering shader evaluation and host residual checks conservatively. The default ceiling is two billion capsule evaluations; iterations are limited to 64. A device mutex serializes error scopes. Submission/readback errors and a 10-second GPU poll timeout are reported without committing geometry. A timeout is not proof that submitted GPU work was cancelled.

Host upload/readback byte arrays and influence arrays use zeroizing storage. This is not an OS page-locking or GPU-memory-erasure guarantee. Session teardown, device-lost reconciliation and secure memory lifecycle remain system integration work.

## Acceptance commands

```sh
cargo test -p hemo-intervene --locked
cargo test -p hemo-intervene --no-default-features --locked
cargo test -p hemo-intervene --test gpu --locked -- --ignored --nocapture
cargo build --release -p hemo-intervene --example benchmark_deformation --locked
python3 scripts/benchmark_intervention.py
cargo run --release -p hemo-intervene --example revision_demo --locked
cargo run --release -p hemo-intervene --example revision_demo --locked -- --gpu
```

Ordinary tests validate the WGSL with Naga without requiring a GPU. The explicitly ignored hardware test fails if an actual adapter is unavailable; it never silently passes by skipping work. It compares hard and smooth unions, retained fractions, large coordinate offsets, fixed ports and recovery after rejected operations.

The benchmark uses a synthetic 40 mm stenosed open tube and records raw timing samples, hardware identity, CPU/GPU coordinate errors, process resources and source/binary hashes. GPU timestamps measure only the compute pass. Full-operation timings include baseline upload, field/control upload, dispatch, readback, f64 residual checks, face validation and output construction. Prepared-operation timings exclude baseline upload. Adapter and pipeline setup are reported separately. These measurements establish neither clinical prediction accuracy nor performance on untested hardware.

## Recorded hardware observation

The [frozen benchmark record](evidence/intervention-rx6600xt.json) predates revision integration and measures the low-level deformation module. It excludes ROI construction, material mapping and full centerline refresh. It contains 30 measured operations after three prepared warmups, on an AMD Radeon RX 6600 XT through Vulkan/RADV, Mesa 26.2.3-arch3.1, with an Intel i7-8700K host and a Rust 1.95 release build. GPU/driver caches were not cleared. The fixture has 99,968 vertices and 199,680 triangles; 99,712 vertices move and the 256 port vertices stay fixed. It uses 32 capsules, a 2.5 mm nominal radius and 1 mm smooth blending. Blending enlarges the actual tool surface beyond that nominal radius.

| Measurement | Observed value |
|---|---:|
| GPU compute pass, median / p95 | 0.497 / 0.498 ms |
| Validated prepared operation, median / p95 | 26.045 / 27.045 ms |
| First / subsequent full operation in this process | 28.440 / 29.603 ms |
| Baseline preparation | 1.234 ms |
| Adapter and pipeline setup | 15.342 ms |
| GPU vs tighter CPU reference, maximum / RMS coordinate difference | 0.195 / 0.018 µm |
| Complete benchmark process wall / user CPU time | 1.244 / 4.538 s |
| Peak process resident memory | 612,143,104 bytes |

The GPU uses a 1 µm residual tolerance; the CPU comparison uses 1 nm. Reference timing is recorded but is not a controlled speedup comparison. The process memory observation includes retained comparison surfaces and driver allocations; it is not GPU VRAM usage.

**The full sub-10 ms requirement is not met by this workload.** The GPU compute pass is below 10 ms, while upload/readback, CPU residual/face validation and constructing the returned surface take the total beyond it. A future GPU-resident twin path or other verified optimization is still needed; dropping validation is not an accepted substitute. The narrower 0.1 mm blend that folds dense triangles remains an explicit failing-geometry regression, rather than a successful timing sample.

The frozen record's SHA-256 is `7b34625f1af002a59aa2935e23e236b21df8ab646572eaa554e27172e25aec4a`. Its runtime source hashes and binary hash matched the files after this run. Rebuild before repeating the script: it records current source hashes and checks that sources/binary stay unchanged during execution, but does not attest which compiler produced an arbitrary pre-existing binary.
