# Cardiovascular digital twin engine

A Rust workspace developing the cardiovascular simulation platform described in the [system specification](cardiovascular_digital_twin_system_specification.md), [project vision](HEART_VISION.md), and [specification adjustments](HEART_SPEC_ADJUSTMENT.md). The implementation is **in progress**: components and synthetic research fixtures exist, but the complete patient-specific system and its clinical validation are not finished.

## Implementation status

A checked item means that the described, bounded implementation and focused evidence exist; it does **not** mean that the full specification, general physical accuracy, or clinical use has been validated. Unchecked items identify work that remains open. The REST and MCP hosts are research interfaces, not a clinically validated or production-ready patient-specific system.

- [x] Core SI quantities, vascular geometry and spatial queries, bounded clinical/mesh/DICOM ingestion, and visualization exports. DICOM ingestion is a library capability, not a REST or MCP creation format. See [geometry](docs/geometry.md) and [IO formats](docs/io-formats.md).
- [x] Bounded intervention revisions, including expansion, bypass and resection, with REST and MCP integration. Robustness and patient-specific validation remain open. See [interventions](docs/interventions.md), [bypass](docs/bypass-geometry.md), and [resection](docs/resection-adapters.md).
- [x] 0D circuits, 1D vascular networks, and closed 0D/1D circulation connected to twin sessions and both API adapters. Evidence is scoped to the documented fixtures; see [coupling](docs/coupling.md), [networks](docs/networks.md), and [cardiac integration](docs/cardiac-integration.md).
- [x] Session lifecycle, authenticated REST server, local stdio MCP server, streaming, and local storage of individual de-identified scientific cases. External dataset hosting and production identity/TLS provisioning remain open. See [API](docs/api.md), [MCP](docs/mcp.md), [lifecycle](docs/lifecycle.md), and [data policy](docs/data-policy.md).
- [x] Experimental 3D flow, field analysis and fluid–structure interaction (FSI) components, including CPU and optional Vulkan paths with bounded synthetic tests. These are research implementations with the limits below; see [direct flow](docs/direct-flow-benchmark.md) and [volume fields](docs/volume-fields.md).
- [x] Experimental [finite-strain solid](docs/hyperelastic.md) with neo-Hookean/Miehe material, bounded static and dynamic solves, a [selected source-equation comparison](docs/svmultiphysics-material-parity.md), and a [standalone matching-interface FSI path](docs/hyperelastic-matching-fsi.md) checked on synthetic cases, with an opt-in [extended iteration allowance](docs/hyperelastic-fsi-extended-iterations.md) and [five-step sequence](docs/hyperelastic-fsi-sequence.md). Finite-strain mortar, circulation, and checkpoint integration remain open.
- [x] Experimental [multisecant coupling update](docs/multisecant-fsi.md), including an opt-in [filtered-history variant](docs/filtered-multisecant.md), checked on stiff linear and bounded coupled fixtures. A [full-pipe filtered trial](docs/svmultiphysics-pipe-fsi-filtered-plan.md#observed-result) did not converge; general FSI accuracy remains open.
- [x] Experimental [P2 fluid warm start](docs/p2-warm-start.md) for backward-Euler Stokes and finite-strain matching-interface coupling, checked on bounded synthetic cases. General speedup is not established.
- [x] One [converted-pipe finite-strain FSI step](docs/svmultiphysics-pipe-fsi-warm-80-plan.md#observed-result) accepted after 51 iterations and independently checked for solid and interface consistency. Source units, refinement, external solver agreement, and clinical validation remain open.
- [x] Experimental objective midpoint FSI coupled to circulation, with bounded multi-step runs, retry, checkpoint/restart, and an optional pressure-iterate convergence check. The checkpoint checksum detects accidental corruption; storage authentication, rollback protection and solver-build binding remain the caller's responsibility. See [midpoint stage and checkpoint](docs/objective-midpoint-stage.md).
- [ ] Accept general unsteady 3D flow and coupled FSI physics across geometry, spatial and temporal refinements. The midpoint baseline failed its fluid velocity and pressure refinement gates; tighter coupling passed the velocity gate but failed pressure refinement and pressure sensitivity. Tightening the fluid linear-solver target did not resolve that pressure failure. A subsequent tighter-coupling study passed pressure refinement but failed pressure sensitivity. The [pressure-iterate study](docs/objective-midpoint-pressure-iteration.md) also failed overall. A follow-up [pressure-tail diagnostic](docs/objective-midpoint-pressure-tail.md) passed its selected refinement and sensitivity checks at tighter limits on the same synthetic fixture, but does not reverse the earlier failures or establish a root cause. An [optional two-stage pressure estimate](docs/objective-midpoint-pressure-estimate.md) has lower stopping-threshold sensitivity but larger adjacent timestep differences on an archived fixture; it does not replace accepted solver state or establish accuracy. A [manufactured pressure comparison](docs/midpoint-pressure-manufactured.md) found the recursive endpoint more accurate in every tested static-mesh case. A [coupled cubic-ramp comparison](docs/objective-midpoint-cubic-pressure.md) passed its scoped indicators, but stage-based estimates had much larger absolute timestep differences. A [moving-mesh manufactured reference](docs/midpoint-moving-pressure.md) passed its consistency checks and found a geometry-related pressure offset in that fixture; it does not resolve the FSI gates. See also the [baseline](docs/objective-midpoint-temporal.md), [coupling-tolerance study](docs/objective-midpoint-tolerance.md), [linear-solver control](docs/objective-midpoint-algebraic.md), and [tighter-coupling study](docs/objective-midpoint-tight-coupling.md). The separate [direct-flow benchmark](docs/direct-flow-benchmark.md) also has a failed pressure-refinement gate.
- [x] Stateless synthetic 0D circuit comparison via REST and MCP, with bounded numerical results. This does not create a twin or retained case; see the [REST contract](docs/circuit-http.md) and [MCP contract](docs/circuit-mcp.md).
- [x] Experimental native [0D/1D repair comparison](docs/repair-comparisons.md) with isolated baseline and candidate scenarios and matched external terminals. An optional owner-scoped native session path retains two de-identified cases with a separate acknowledgment and permits repeatable result retrieval until explicit release, session closure or process restart; hosts can opt into [private pair recovery](docs/comparison-journal.md#optional-host-startup).
- [x] Expose the managed repair comparison through REST with a separate disclosure, owner-scoped result access and retention retry. The existing synthetic circuit comparison is a separate, stateless workflow; see the [REST contract](docs/api.md#managed-repair-comparisons).
- [x] Expose the managed repair comparison through MCP with separate disclosure, owner-scoped status, cancellation, result pages and retention retry. See the [MCP contract](docs/mcp.md#managed-repair-comparisons).
- [x] Expose saved 0D/1D comparison scenario frames through REST and MCP, paginated by branch and circuit compartment. These are research traces, not 3D fields or clinical validation.
- [ ] Extend repair comparisons with uncertainty analysis, broader boundary assumptions, 3D/FSI scenarios and independent validation. Native, REST and MCP callers can run a bounded [owner-scoped study](docs/managed-study.md) with a separate disclosure and recover its private journal; REST and MCP support prescribed-boundary and closed-circuit variations, configuration export and reapplication, and an optional exact-anatomy check. Native, REST and MCP callers can analyze [explicit discrete scenario probabilities](docs/discrete-study-uncertainty.md); broader uncertainty, server-persisted assumptions and independent validation remain open. See [matched assumption scenarios](docs/repair-comparisons.md#matched-assumption-scenarios).
- [ ] Establish whole-system accuracy and stability over anatomical geometries and full cardiac cycles, including the complete 3D/0D/1D and structural coupling, valves, tissue and electrophysiology required by the vision.
- [ ] Accept a trained 3D surrogate for pressure, velocity and wall shear on independent data. The documented coronary model fails transfer validation; see [coronary validation](docs/coronary-velocity-gate.md) and the [surrogate contract](docs/surrogate-3d.md).
- [ ] Validate patient-specific predictions against suitable physiological and clinical reference data, and complete the remaining production deployment, data hosting, licensing and governance work.

The detailed [implementation tracker](docs/implementation-status.md) maps specification areas to their evidence, and the [current checkpoint](docs/checkpoint-current.md) records research progress and remaining work. An [external FSI review](docs/external-fsi-comparison.md) identifies a verified upstream reference and a [domain-aware node map](docs/svmultiphysics-reference-node-map.md). Its [converted tetrahedral geometry](docs/svmultiphysics-pipe-conversion.md) supports a fixed-wall fluid step and the independently checked coupled step above. Earlier fixed, Aitken, and shorter multisecant trials failed their declared checks; their plans retain those outcomes. [Comparison tooling](docs/svmultiphysics-pipe-comparison.md) has synthetic guard tests, but matched physics and an actual cross-solver comparison remain open. [Numerical notes](docs/numerics.md) describe equations, conventions, and test scope. A passing software test or fixture is not a claim of clinical predictive accuracy.

## Build and check

The workspace uses Rust 2024, requires Rust 1.88 or newer, and pins dependencies in `Cargo.lock`.

```sh
cargo test --workspace --locked
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo fmt --all -- --check
```

The default tests do not require an external service, model download or GPU; hardware GPU tests are ignored unless explicitly selected. WebSocket integration tests bind a loopback socket and require an environment that permits it. Optional features and hardware experiments are described in the relevant component documentation. Hosted CI results are available in [GitHub Actions](https://github.com/lhemerly/heart/actions); local results do not imply a hosted run has completed.

## Workspace modules

| Crate | Responsibility |
| --- | --- |
| `hemo-core` | SI quantities, physical models, boundary parameters and error types |
| `hemo-geom` | Surfaces, spatial queries, segmentation, geometry operations and centerlines |
| `hemo-io` | Bounded geometry and clinical input, field selection and visualization export |
| `hemo-intervene` | Anatomy revisions and intervention operations |
| `hemo-solver-0d`, `hemo-solver-1d` | Lumped circuits and vascular wave networks |
| `hemo-solver-3d`, `hemo-mechanics` | Experimental 3D flow and structural mechanics |
| `hemo-fields`, `hemo-surrogate-3d` | Field and boundary metrics; experimental learned 3D models |
| `hemo-coupling` | Circulation, multiscale exchange and experimental fluid–structure coupling |
| `hemo-twin-state`, `hemo-lifecycle` | Twin state, sessions, checkpoints and recovery |
| `hemo-dataset` | De-identification and individual scientific case storage |
| `hemo-service`, `hemo-api`, `hemo-mcp` | Shared service and REST/MCP transports |
| `hemo-research` | Research tooling and experiments |

Public physical interfaces use SI quantities; research input formats may preserve source units until an explicit conversion. For route and protocol details, see the [REST contract](docs/api.md), [OpenAPI contract](docs/openapi.md), [streaming contract](docs/streaming.md), and [MCP contract](docs/mcp.md).
