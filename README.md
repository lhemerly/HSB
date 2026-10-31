# Cardiovascular digital twin engine

Modular native Rust implementation of the [system specification](cardiovascular_digital_twin_system_specification.md). Development is in progress. The workspace currently provides physical types, geometry and spatial queries, seeded volume segmentation, surface extraction/clipping/capping, bounded clinical/mesh/DICOM ingestion, visualization exports, CPU/GPU intervention revisions, closed-solid CSG and spline bypass and sealed resection revisions through REST and MCP, 0D circuits, 1D wave networks with junctions and RCR outlets, closed cardiac 0D/1D coupling in twin sessions and both API adapters, anatomical network assembly, revision-bound twin state, session expiry, durable de-identified checkpoints and publication retries, individual scientific case storage, a runnable authenticated REST server, bounded live WebSocket pressure/flow streams, a generated OpenAPI 3.1 contract, and a native stdio MCP server with six typed tools. An isolated experimental trained 3D velocity adapter has CPU/GPU reference parity, repeatability and fixed-hierarchy rigid-motion checks on pinned synthetic inputs. Its [native preprocessing module](docs/surrogate-preprocessing.md) now constructs the model graph from a supplied labelled tetrahedral volume. Physical units, scientific suitability, pressure/WSS, unsteady flow and API integration remain unresolved. See [the surrogate contract](docs/surrogate-3d.md). The separate [physical field module](docs/volume-fields.md) computes velocity gradients, boundary flow, wall shear and temporal shear metrics from supplied SI fields on an immutable tetrahedral mesh. Its [boundary observation module](docs/volume-ports.md) reduces explicit ports to signed flow, mean pressure and pressure power for future circulation coupling. The [flow prescription module](docs/volume-flow-conditions.md) maps signed flow and an explicit profile to sparse SI port velocities, including one-way transfer from actual 0D/1D observations.

The experimental moving FSI solver also supports a [faceted mortar interface](docs/faceted-mortar.md): explicit coplanar patch pairs share one surface projection, including at corners. A separate [charted interface](docs/charted-mortar.md) accepts explicit correspondences between nonmatching faceted surfaces. An optional [rigid-mode correction](docs/rigid-mortar-correction.md) preserves reference translations, infinitesimal rotations, and moments. A separate [objective transfer](docs/objective-mortar.md) handles current-configuration rigid motions and moments; experimental [backward-Euler FSI](docs/objective-step.md) and [circulation trials, runs and checkpoints](docs/objective-circulation.md) carry its discrete history. [Objective initialization](docs/objective-initialization.md) prepares hydrostatic or stationary flowing states for this path. Synthetic tests cover circulation restart for matching, fixed-reference mortar and objective interfaces. Anatomical accuracy and clinical validation remain open.

A [pinned public pulsatile CFD reference](docs/public-pulsatile-reference.md) now provides inspected pressure/velocity data for model preparation. Its timing, unit metadata and volume connectivity remain explicit integration gaps; no pressure-capable weights or physiological API output are claimed.

The [training-only representation diagnostics](docs/coronary-representation.md)
led to a new [geometry-conditioned response operator](docs/coronary-response-operator.md).
Its shared model reduces training velocity errors to 13–19%. A subsequent
[matched regional-weight experiment](docs/coronary-regional-weighting.md)
reaches 12–17% globally, but regional errors still reach 42–44%; both endpoints
remain unaccepted and validation/evaluation fields stay closed for these fits.
Independent equations, coefficient round trips and frozen-model replay pass.
See the [current checkpoint](docs/checkpoint-current.md) for completed
modules, remaining work and private artifact backups.

The latest [healthy-case training adapter](docs/healthy-coronary-case.md) adds a
separate stratified 2,048-node sample, native geometry features and all 201 field
frames. A pinned cohort loader now prepares four training cases with 253 usable
frames and 36 regional selections. Independent case/cohort audits pass; targets
and region weights remain outside inference inputs. No new model has been trained
or accepted, and reserved evaluation remains unopened.

The preceding [native geometry module](docs/native-geodesic.md) adds bounded
shortest paths on actual tetrahedral edges, deterministic source ownership,
mesh-Voronoi coarsening and local distance gradients. Its geometry-only healthy
reference export provides per-port distance/direction features without reading
CFD fields or boundary traces. The new case adapter above completes the sampled
training-feature assembly and provides explicit geometric regional selections.

The preceding [healthy-coronary reference](docs/coronary-healthy-reference.md)
completes preparation of a 701,795-vertex volume, its complete wall/26-port
partition and all 201 pressure/velocity snapshots. An exact solver-boundary
witness anchors the surface labels. Independent native checks verify six
full-volume fields and three complete port/sample snapshots on Rust 1.88/1.99.
Model fitting and physical unit/time verification remain pending.

The latest model's [training-gated validation](docs/coronary-velocity-gate.md) completes
another fixed 5,000-call exact resume and passes every training gate: worst
regional velocity error reaches 19.502%. The frozen endpoint then fails
validation, with 94.957% global and 155.405% regional velocity error and pressure
errors above their limits. Independent trajectory/state and all-baseline metric
audits pass over 359 pinned sources; all preceding 358 sources remain unchanged.
The model is rejected and reserved evaluation remains unopened.

The preceding [exact optimizer resume](docs/coronary-velocity-resume.md)
completes 5,000 additional calls from the prior saved L-BFGS state. Worst
regional training velocity error falls from 24.190% to 20.107%; one region
still fails the unchanged 20% gate. Pressure stays exact. Six commands pass
with 358 pinned sources and all preceding 356 unchanged. Independent audits
cover 33 case trajectories and reproduce a 500-step cross-run continuation
with exact model and optimizer state. Validation and reserved evaluation stay
closed for this run; the 3D model remains unaccepted.

The preceding [fixed-budget velocity continuation](docs/coronary-velocity-continuation.md)
adds exact, model-bound L-BFGS checkpoints and completes 5,000 further calls.
Worst regional training velocity error falls from 31.088% to 24.190%, but four
regions still fail the 20% gate and average error worsens. Pressure stays exact.
The 356-source check keeps all preceding 353 sources unchanged, audits all 33
reported case trajectories, and reproduces a real 500-step continuation from
saved state exactly. Validation and reserved evaluation remain closed.

The preceding [nonlinear velocity refinement](docs/coronary-velocity-refinement.md)
adds an isolated velocity-response module with an immutable pressure response.
Its fixed 1,000-call fit reduces worst regional training velocity error from
34.127% to 31.088%, but increases average error and still fails acceptance.
Pressure stays exact. All 353 sources are pinned, with the preceding 350
unchanged; 42 checks, 24 numerical derivatives and independent audits of all
33 reported case trajectories pass. Validation and reserved evaluation remain
closed. A separately checked affine diagnostic lowers the limiting region's
numerical fit floor from 30.481% to 28.731%, still above the 20% gate.

The preceding [regional velocity feasibility diagnostic](docs/coronary-velocity-feasibility.md)
fits each failing training region separately with frozen Fourier features and
unchanged pressure. Even fitting 0140/lad1 alone leaves 30.481% velocity error,
with all 1,110 nonzero columns retained, above the 20% gate. Independent solves
and all 45 exported case trajectories pass their audits; all fifteen exports
fail complete accuracy acceptance, and six also fail numerical realization.
The 350-source check preserves all preceding 348 sources. No model is selected
and no validation/evaluation fields are opened. The next fit must change the
nonlinear spatial features or representation, rather than only final weights.

The preceding [frozen-feature residual-head fit](docs/coronary-spatial-heads.md)
uses QR/SVD to solve the final decoder layers directly. Its independently audited
Fourier selection retains full affine rank, but worst regional training velocity
error remains 34.127%. Every candidate still fails the accuracy gate; validation
and reserved evaluation remain closed.

The preceding [full-batch spatial refinement](docs/coronary-spatial-refinement.md)
updates only the residual decoders over 500 calls per arm. Training objectives
improve by 1.62–1.75%, but worst regional velocity error remains 34.1% for the
Fourier model, above the 20% gate. Independent gradient, field and model audits
pass; validation and reserved evaluation remain closed.

The [matched spatial response comparison](docs/coronary-spatial-fit.md) now
completes 3,000 updates per arm. Fourier features improve training fit over the
plain control, reaching 8.9–12.7% global velocity error. Worst regional error is
still 34.4%, above the unchanged 20% gate. Independent audits pass; validation
and reserved evaluation remain closed, and no 3D model is accepted.

The preceding [direct head fit](docs/coronary-linear-heads.md) and
[full-batch nonlinear refinement](docs/coronary-feature-refinement.md) retain
the ordinary field objective. They improve training fit modestly, ending at
11.2–16.2% global velocity error but 40.7% worst regional error. Both independent
audits pass; scientific acceptance still fails and validation remains closed.

An earlier [bounded temporal-objective experiment](docs/coronary-temporal-objective.md)
tests correlated boundary histories against that frozen control. It worsens
worst regional training velocity error to 57.2%, despite lowering its transformed
loss. Independent algebra, identity-control replay and endpoint audits pass;
the default objective and failed scientific acceptance status are unchanged.

The separate [normalized MeshGraphNet core](docs/meshgraphnet.md) provides a general
multigraph encode-process-decode operator with bounded CPU/Vulkan inference. Its
procedural reference fixtures use authored untrained coefficients. Trained
pressure/velocity weights, physical feature mappings and unsteady coupling remain
unfinished.

A [pulsatile training experiment](docs/pulsatile-training.md) now exports learned
pressure/velocity increment records and verifies complete native source-unit
rollouts. Both initial pilots fail model acceptance: the first loses to
persistence, and the refined selector retains its untrained baseline. No usable
trained pulsatile solver is claimed. A subsequent
[geometry-separated experiment](docs/pulsatile-multicase.md) improves one-step
pressure/velocity prediction on an untouched synthetic geometry, but its 78-step
forecast still loses to persistence. Both complete native trajectories pass
CPU/Vulkan parity; the model remains research-only.

A [direct geometry-and-index operator](docs/direct-phase-operator.md) removes
the need for true CFD initial fields and passes complete native CPU/Vulkan
parity. Its selected candidate still loses the validation pressure comparison
to training-field transfer, so the new evaluation case remains unused.

A separate [tetrahedral VTU importer and coronary reference workflow](docs/vtu-reference.md)
now preserves exact volume/field identity and connects supplied CFD snapshots to
the existing gradient, traction and port-observation modules. The public case's
106,315 points, 583,400 tetrahedra and complete wall/eight-port partition are
verified; all 61 selected arrays match an independent decoder. Physical units
and timestamp provenance remain explicit interpretation limits.

The [conservative face-flow module](docs/conservative-flux.md) now corrects
supplied tetrahedral face flows to satisfy local cell balances while preserving
explicit boundary prescriptions. Its full-volume coronary run and independent
constrained-minimum checks are separate from pressure, momentum and trained
model acceptance; the correction does not alter nodal velocities or WSS fields.

The [boundary-conditioned coronary research checkpoint](docs/coronary-boundary-research.md)
adds four admitted public volumes, per-port mesh-geodesic features and inlet-flow /
outlet-pressure conditioning without interior CFD inputs. Native field and port
comparisons pass. The trained candidates fail accuracy acceptance and two
source meshes are excluded. New fits use a corrected pressure-offset-invariant
contract; the completed full run also fails accuracy gates. A separate
[regional audit](docs/coronary-regional-research.md) binds twelve published
coronary selections to admitted geometry and exposes large local errors that
the global volume-weighted objective underweights.
The [region-aware objective](docs/coronary-region-objective.md) now balances
global and regional training errors and requires both validation gates to pass.
Its full fit still fails accuracy acceptance. The selected coefficients pass
19-stage CPU/Vulkan numerical parity on one sampled validation frame.
The optional [bounded geometry-context graph](docs/coronary-context.md) adds
return messages to boundary anchors and preserves historical replay. Its
controlled fit also fails accuracy and is slower on the sampled native graph;
the default remains unchanged.

A [rigid multiport coupling module](docs/multiport-coupling.md) now matches
caller-supplied static pressure/flow maps to multiple vessel ends at both 0D/1D
stages. Synthetic resistor tests cover conservation, feedback and rollback,
with exact replay of the previous cardiac workflow. An accepted 3D solver,
stateful domain integration and twin/API wiring remain unfinished.

The [native MeshGraphNet reduction planner](docs/mgn-reduction.md) now chooses
compact degree groups or an identity layout per edge type. It reduces hub-driven
padding and separates MLP batching from high-degree reductions while preserving
frozen model/graph inputs and checking all CPU/Vulkan stages.

The retention requirement supersedes the original specification: **de-identified individual cases are retained for an open scientific dataset**. They are not aggregate-only records. See [the retention policy](docs/data-policy.md). Raw clinical inputs and publicly retained scientific cases have separate types and storage paths.

The [current checkpoint](docs/checkpoint-current.md) summarizes implemented behavior, validation, remaining work and the private backup releases. The [original checkpoint](CHECKPOINT.md) remains a frozen historical snapshot.


**Current checkpoint:** The current direction is the broader heart simulation platform described in [HEART_VISION.md](HEART_VISION.md) and [HEART_SPEC_ADJUSTMENT.md](HEART_SPEC_ADJUSTMENT.md). A new experimental direct numerical flow module passes its fixed synthetic channel and shear gates on CPU and Vulkan, but fails a separate three-component pressure-refinement gate. It is not accepted as general 3D flow or clinical physics. See the [current checkpoint](docs/checkpoint-current.md) and [direct-flow results](docs/direct-flow-benchmark.md).

## Build and check

```sh
cargo test --workspace --locked
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo fmt --all -- --check
```

Rust 2024 edition, minimum Rust 1.88. Dependencies are pinned by `Cargo.lock`. The current compatibility pass exercises tests, Clippy and formatting on Rust 1.88 and 1.99; earlier frozen snapshots also cover Rust 1.95. CI checks the minimum and stable toolchains. The [compatibility notes](docs/rust199-compatibility.md) document the runner-storage correction and Rust 1.99 lint update. Current hosted status is available in [GitHub Actions](https://github.com/lhemerly/heart/actions); local acceptance does not imply that a hosted run has completed. Default tests require no external service, model download or GPU. Explicit hardware checks and a synthetic benchmark are documented in [the intervention contract](docs/interventions.md).

## Module boundaries

| Crate | Responsibility | Dependencies within this workspace |
|---|---|---|
| `hemo-core` | SI quantities, blood/wall models, boundary parameters, waveforms, biomarkers, error contract | None |
| `hemo-geom` | Validated surfaces, BVH/k-d queries, segmentation/extraction, clipping/caps, checked CSG, spline tubes, 3D Voronoi centerlines and branch graphs | Core |
| `hemo-io` | Buffer-only surface/DICOM/clinical ingestion, separate tetrahedral VTU field selection, compressed visualization exports | Core, Geometry |
| `hemo-intervene` | CPU/GPU expansion, atomic anatomy revisions, branch masks, centerline refresh, wall patches, flow restrictions and geometric bypass construction | Core, Geometry |
| `hemo-solver-0d` | Adaptive ODE integration, RCR circuits, compliant chamber/valve networks, parallel cases | Core |
| `hemo-solver-1d` | Elastic wave networks, characteristic junctions, RCR/external ODE coupling and conservative restrictions | Core |
| `hemo-fields` | SI tetrahedral field/traction metrics, boundary interfaces and bounded conservative face-flux correction | Core, Geometry |
| `hemo-surrogate-3d` | Released experimental SEGNN velocity adapter, labelled-volume preprocessing, and a separate normalized MeshGraphNet core with CPU/optional Vulkan inference | Core |
| `hemo-coupling` | Closed chamber/vascular circulation, shared 0D/1D stages, valve ports, rigid multiport matching and volume exchange | Core, Solver 0D, Solver 1D |
| `hemo-twin-state` | Anatomy-to-network assembly, revision ownership, ROI state and cancellable simulation transactions | Core, Geometry, Interventions, 0D/1D Solvers, Coupling, Dataset |
| `hemo-lifecycle` | Owned sessions, idle expiry, worker leases, scientific checkpoints, crash recovery and publication retries | Core, Interventions, Twin State, Dataset |
| `hemo-dataset` | Fixed-schema de-identification and immutable persistent scientific cases | Core |
| `hemo-service` | Shared clinical/mesh construction, strict model inputs and scientific wire records | Core, Geometry, IO, Interventions, 0D/1D Solvers, Coupling, Twin State, Lifecycle, Dataset |
| `hemo-mcp` | Native stdio MCP protocol, six schema-derived tools, scoped cancellation and local host lifecycle | Service, Core, Geometry, IO, Interventions, Twin State, Lifecycle, Dataset |
| `hemo-api` | Authenticated bounded HTTP transport, public scientific downloads and local server lifecycle | Service, Core, Geometry, IO, Interventions, 1D Solver, Twin State, Lifecycle, Dataset |

Public physical interfaces use SI quantities. Admitted geometry coordinates explicitly use metres; the separate VTU research decoder preserves source coordinates/fields until declared conversions. Stateful modules validate their construction, expose immutable views, and return structured errors. Solvers do not depend on HTTP, file formats or storage. The dataset repository accepts only the output of the de-identification boundary.

## Scope and evidence

[Implementation tracking](docs/implementation-status.md) maps every specification area to its status and acceptance evidence. [Numerical notes](docs/numerics.md) describe the equations, conventions, known limits and synthetic analytic tests. Those tests establish numerical properties of the implemented components; they do not establish clinical predictive accuracy.

The [MCP contract](docs/mcp.md) describes native stdio tools, individual-case disclosure, cancellation and shutdown. The shared service module keeps scientific DTOs and construction independent of both transports. The [generated OpenAPI contract](docs/openapi.md) shares route registration and request/response types with the server. The [streaming contract](docs/streaming.md) describes actual solver progress, browser tickets, packet provenance and backpressure. The [REST contract](docs/api.md) documents the runnable local server, authenticated operations and scientific downloads. The [checkpoint contract](docs/checkpoints.md) describes active snapshots, uncertain mutation outcomes and verified crash recovery. The [lifecycle contract](docs/lifecycle.md) describes expiry, owner isolation and final publication. The [twin-state contract](docs/twin-state.md) describes assembly, result provenance, cancellation and revision changes. The [cardiac coupling contract](docs/coupling.md) describes the closed-loop solver, shared volume exchange and synthetic validation; the [cardiac integration contract](docs/cardiac-integration.md) covers twin/API configuration. The [network contract](docs/networks.md) describes conservative 1D/RCR coupling, restrictions and numerical validation. The [IO format contract](docs/io-formats.md) lists supported encodings, resource limits and known exclusions. The [geometry contract](docs/geometry.md) covers volume segmentation, immutable surface operations and automatic centerlines with explicit terminal selection. [Centerline validation](docs/centerline-validation.md) records synthetic tests and an opt-in public aortic fixture comparison. The [intervention contract](docs/interventions.md) describes atomic revisions, material updates, GPU execution and timing boundaries. Next work includes Boolean robustness, local refresh optimization, patient-specific assembly validation, neural 3D exchange, dataset licensing/hosting and complete memory cleanup. The overall system is not complete.


Explicit closed 0D/1D circulation is connected to twin sessions and both API adapters; see the [cardiac integration contract](docs/cardiac-integration.md) for configuration, state ownership, retained case provenance and verification. The full specification remains in progress.

The [bypass geometry contract](docs/bypass-geometry.md) covers spline lumen construction, true mesh union, preserved host ports, local junction smoothing and explicit graph splits with interval/port correspondence. Material/history transfer, final-wall radius measurement, atomic twin integration and individual-case retention are implemented. REST and MCP accept the same explicit bypass parameters and expose revised branch IDs. Subsequent stent/angioplasty uses topology-guided Voronoi refresh with fixed junction positions; see the [post-bypass contract](docs/post-bypass-expansion.md). The approximately 85 ms synthetic geometric operation is accepted for now; optimization is deferred.

The [resection topology contract](docs/resection-topology.md) covers clipping known branch paths, retained intervals, removed ports, new cut terminals and disconnected components. The [geometry and boundary contract](docs/resection-geometry.md) adds persistent wall/cap provenance, intersecting cut planes, terminal-to-cap binding and graph/shell consistency checks. The [native revision integration](docs/resection-revisions.md) adds annotation transfer, sealed cut boundaries, original-terminal restoration, atomic flow-state changes and individual-case retention. The [REST/MCP integration](docs/resection-adapters.md) now exposes shared validated cut parameters, current terminal conditions, geometry exports and retained individual cases. [Expansion after resection](docs/post-resection-expansion.md) is implemented; [bypass after resection](docs/post-resection-bypass.md) is implemented.

[Tagged-lumen bypass geometry](docs/lumen-bypass.md) now supports loops within resected components and grafts joining two remnants, while preserving caps and unrelated components. Its [revision, flow, retention and REST/MCP integration](docs/post-resection-bypass.md) is now implemented.

[Bounded Boolean recovery](docs/boolean-recovery.md) now retriangulates eligible nearly planar output slivers with fixed coordinates, explicit budgets and unchanged final embedding checks. It recovers ten of eleven preserved synthetic failures; one unresolved contact remains rejected. Previously valid outputs retain the original path.
