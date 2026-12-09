# Closed circulation in twin sessions

The twin, REST and MCP layers can now select the existing `hemo-coupling` 0D/1D solver. Explicit compartment pressure laws, initial volumes, internal resistors and vessel connections define the closed circuit. Cuff pressure and supplied cardiac output do not fit a heart model. These interfaces support synthetic research simulations; clinical predictive accuracy, LVEF-based fitting and trained 3D exchange remain unvalidated or unavailable.

## Shared input contract

Both transports use `hemo-service::cardiac::ClosedCirculationInput` through:

```json
{"inflow":{"kind":"closed_circulation","circuit":{}}}
```

The empty circuit above is a shape illustration, not a valid configuration. The complete [synthetic test circuit](../crates/hemo-service/tests/fixtures/closed-circuit.json) specifies every required value and can be used with the test stenosed tube. Its two compartments are a software fixture, not a calibrated patient or four-chamber heart. The lower-level [coupling module](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coupling.md) separately tests an explicit four-chamber circulation.

| Field | Meaning |
|---|---|
| `compartments` | 2–128 entries with positive `initial_volume_ml`, nonnegative `unstressed_volume_ml` and a tagged `pressure_law`. Array order defines compartment indices. |
| Vascular law | `kind: vascular`, positive `compliance_ml_per_mmhg` and finite `reference_pressure_mmhg`. Pressure equals reference pressure plus stressed volume divided by compliance. |
| Chamber law | `kind: chamber`, positive minimum/maximum elastance in `mmhg_per_ml`, maximum at least minimum, active fraction strictly between zero and one, and phase in `[0,1)`. Every chamber uses the supplied clinical heart-rate period. |
| `connections` | 1–1024 internal links, each with distinct in-range `from`/`to` indices and positive forward/reverse resistance in `mmhg_s_per_ml`. The internal graph must be connected. |
| `inlet` | The selected anatomical inlet connects to the specified compartment with separate positive `vessel_to_compartment_mmhg_s_per_ml` and `compartment_to_vessel_mmhg_s_per_ml` resistances. |
| `outlets` | Every extracted anatomical outlet connects to this one specified compartment through its own resistor with the submitted directional values. There is no radius-based rescaling. Programmatic branch-port assembly also supports distinct compartments/resistances per outlet. |
| `maximum_step_seconds` | Positive upper bound. CFL, circuit stiffness, chamber activation and whole-run work limits can make the actual step smaller. |

Omit `venous_pressure_mmhg`, `proximal_resistance_fraction` and the inflow CSV in closed mode. Supplying them is rejected, preventing an unintended fixed reservoir or a second prescribed inflow. They remain required for the existing prescribed-inflow/RCR modes. Unknown fields are rejected. Size, positivity, finite-value, graph and cross-field constraints are enforced by typed domain construction in addition to JSON schema validation.

The original cuff readings and measured/estimated cardiac-output input remain required provenance. Cuff MAP initializes the arteries at their reference area with zero arterial flow; compartment initial volumes and pressure laws determine their separate initial pressures and internal flows. The `ModelInfo` initial pressure/flow fields describe the arteries. Supplied cardiac output is retained as an input measurement/estimate in closed mode; generated flow is determined by the circuit and arterial load. The service regression changes supplied CO tenfold and verifies identical closed-loop trajectories. A non-null LVEF remains rejected because LVEF-to-elastance fitting is unavailable.

REST simulation requests must specify `solver: "coupled0d1d"` for this configuration. Selecting `wave1d` on a closed twin, or `coupled0d1d` on a prescribed twin, fails before numerical execution. MCP `run_simulation` uses the configured model when `compute_3d_fields` is explicitly false; duration is `cardiac_cycles` times the supplied heart-rate period. No conditioning cycles or periodic-convergence guarantee are implied.

## State, output and retention

`BoundaryConditions::closed_circulation` binds stable anatomical branch ports to an explicit `CircuitConfiguration`. Assembly translates those ports to the revision's solver nodes and owns either a prescribed network or a `Circulation`. The numerical module owns the staged equations; assembly owns anatomy mapping; twin workers own transaction identity; the service owns wire inputs; lifecycle owns retention. No transport or storage type enters the numerical interfaces.

A successful run commits the arterial cells, compartment volumes and common clock together. A subsequent run continues both states. Cancellation, failed intervals, exhausted budgets and stale completions commit neither. A successful revision selection, intervention or reconfiguration rebuilds both from their initial configuration; it does not transfer compartment volumes between different anatomies. A failed rebuild leaves the current joint state and reservation intact. The frame-record budget counts compartments as well as branches.

REST result frames and WebSocket samples contain nullable `circuit` data: pressure and volume arrays in submitted compartment order, plus combined circulation volume. Prescribed runs use null. `RunInfo.solver` reports `coupled0d1d`; `total_circulation_volume_change_m3` reports combined final minus initial volume. The existing volume-balance error is the arterial network balance, and `external_volume_in_m3` means exchange across the arterial boundary even when that exchange is internal to the complete circulation. No anatomical labels, 3D velocity or wall-shear fields are inferred.

Individual de-identified cases retain the `coupled0d1d` solver label, generalized branch results, sampling-window provenance and existing generalized inputs/interventions. Raw circuit parameters and compartment time series are excluded from the public projection. Schema version 2 gains this solver enum value; the current reader still accepts earlier version-2 prescribed cases. Older binaries that do not know this enum cannot recover new closed-loop cases. Recovery publishes the last durable scientific case; it does not restore a raw numerical session. The API/MCP policy acknowledgment and indefinite individual-case disclosure continue to apply. External hosting and a dataset license remain pending.

## Verification

The [integration check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/cardiac-integration-checks.json) pins compiled sources, schemas, fixture files, commands and logs: 203 default tests pass on each of Rust 1.88/1.95, with Clippy warnings denied on both, formatting checked, and 94 CPU-only adapter/coupling tests. It records correction of an over-limit verifier page request and reuse of passing checks against unchanged compiled source. Focused regressions cover joint state continuation/reset, late cancellation, output/work budgets, solver selection, strict mixed-input rejection, CO-independent generated flow, REST frame records and both adapters' retained solver provenance.

The [closed-loop release workflow](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/closed-circulation-workflow.json) runs both hosts with the explicit synthetic fixture, changes their anatomical resistance/material, records a completed run, verifies its durable checkpoint, kills the process and performs two restarts. MCP is killed during a later uncommitted run. It checks exact recovered case bytes, receipt hashes, no duplicate case, rejected malformed checkpoints and competing-host exclusion. REST frames additionally undergo independent compartment-plus-vessel volume summation and generated-pulse checks. Across the 81 REST frames, the independently summed total volume differs from its initial value by at most `9.76e-18 m³`. These are arithmetic and lifecycle checks on one local filesystem, not clinical or power-loss validation.

Prescribed paths are rerun through [crash recovery](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/checkpoint-workflow-cardiac.json), [REST](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/api-workflow-cardiac.json), [official MCP SDK](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/mcp-workflow-cardiac.json) and [WebSocket](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/stream-workflow-cardiac.json) workflows. Earlier numerical coupling and hardware evidence remains tied to its own recorded source snapshot.
