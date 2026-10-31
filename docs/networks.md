# 1D networks and coupled RCR outlets

`hemo-solver-1d` now evolves connected vessel segments, zero-volume junctions and terminal RCR capacitors on a shared clock. Its only production workspace dependency is `hemo-core`. Geometry, intervention revisions, boundary calibration and persistence remain caller responsibilities. The separate `hemo-solver-0d` dependency is used only by an independent integrator replay test.

## Construction and orientation

`NetworkSegment::new(id, start_node, end_node, tube, cells)` supplies an oriented uniform vessel. Positive `Q` points from start to end. Segment IDs are unique and stable within that network; nodes are indexed by their position in the supplied vector. At a vessel port the outward normal sign is `n=-1` at the start and `n=+1` at the end, so `n Q` is flow leaving that vessel. Trees, cycles and disconnected components are accepted; self-edges and unused nodes are rejected. Disconnected components do not exchange blood.

Nodes are `Junction(StaticPressure | TotalPressure)`, `External`, `Closed`, or `Rcr { parameters, initial_capacitor_pressure }`. Junction degree must be 2–1024; other nodes must have degree one. All segments use the same blood density. A network accepts at most 100,000 nodes and segments, and a configurable total cell limit (default one million, maximum five million). Each segment retains the vessel's 8–100,000 cell limit. Configuration, initial storage and finite state are validated before construction succeeds.

The boundary callback receives `(node_index, time_seconds)` only for active external nodes, returning a typed pressure, flow, transmissive or closed condition. Its flow is signed in that segment's local orientation. Callbacks must be deterministic and free of effects: trial stages may evaluate the same time again. `boundary_states` resolves the current physical face states without advancing; closed faces report exactly zero flow.

## Junction equations

Each port preserves its outgoing characteristic `j = n u_i + 4 c_i`. With the square-root tube law from [numerical contracts](numerics.md), a candidate wave speed gives:

```text
A = A_i (c/c_i)^4
u = n (j - 4c)
sum_ports(n Q) = 0
H = P                         (StaticPressure)
H = P + rho u²/2              (TotalPressure)
```

The solve finds one shared `H` using a bracketed Newton iteration inside the intersection of every port's subcritical interval. The speed interval is slightly inset from `j/5 < c < j/3` to keep the inverse total-pressure relation well conditioned near its sonic turning point. Very near-sonic solutions can therefore be rejected. Reverse flow is permitted. A final residual correction enforces mass balance, and both outgoing invariants and head agreement are rechecked. No solution is accepted merely because the iteration budget expired.

Total-pressure matching is the lossless junction model described by [Sherwin et al., *One-dimensional modelling of a vascular network in space-time variables*](https://kparker.bg-research.cc.ic.ac.uk/wave_intensity_web/pubs/Sherwin%20J%20Eng%20Math%202003.pdf). Static-pressure matching is separately selectable, consistent with the junction description in [SimVascular's reduced-order modeling documentation](https://simvascular.github.io/documentation/rom_simulation.html). Neither option adds anatomical junction losses, an empirical stenosis loss model or a 3D flow prediction. Abrupt area/material transitions are represented as junctions between uniform segments; continuously varying vessel coefficients are not implemented.

## RCR coupling and conservation

At a terminal, the vessel characteristic is solved simultaneously with `P = Pc + Rp nQ`. Capacitor pressure evolves according to:

```text
Q_distal = (Pc - Pv) / Rd
dPc/dt = (nQ - Q_distal) / C
```

All vessels use the shared MacCormack predictor/corrector kernel. Capacitors use an explicit Heun step with the exact same old and predicted terminal flow used by the vessel's physical boundary mass flux. Junctions are resolved at both stages. The global step is bounded by vessel wave speed, viscous drag and `0.5 C / (1/Rp + 1/Rd)` for each RCR. A tighter predictor CFL bound causes a smaller retry, counted against a separate attempt budget. The capacitor step is explicit; severe stiffness can exhaust the configured budget.

`NetworkAdvance` reports accepted steps, attempts, signed external inflow, signed distal reservoir outflow and the volume residual. Its storage measure is `sum_vessels(integral A dx) + sum_capacitors(C (Pc-Pv))`. The capacitor term is signed excess storage relative to its distal reference, not an estimate of absolute blood volume. With fixed parameters:

```text
volume_balance_error = stored_final - stored_initial
                     - external_volume_in + distal_volume_out
```

Fresh advance reports also expose `external_port_volumes`: accepted-stage
signed volume into the network for each External node, including zero for a
blocked port. This is an in-memory diagnostic and is deliberately omitted from
serialized reports; a deserialized report has `None`, so callers cannot
mistake a missing historical port ledger for zero exchange. Summing the ports
matches the aggregate ledger up to floating-point accumulation differences.

The default outgoing characteristic uses linear face extrapolation at coupled ports; this can be disabled. No slope limiter or positivity repair is applied. Invalid areas, nonfinite flux/storage, supercritical ports, failed roots and exceeded budgets return errors. Every `advance` commits all vessels, capacitor pressures and the clock together only after the complete requested interval succeeds. This transaction does not undo effects performed by a caller's callback.

`advance_controlled` additionally polls a caller control callback between steps, trial attempts and vessel sweeps, and before commit. It propagates cancellation/error with the same rollback semantics. `advance_bounded` accepts remaining accepted-step and attempt budgets, tightening the configured limits for that call without changing future limits. Twin workers use this to share one work budget across output intervals. Cancellation is cooperative; these checks do not establish a hard wall-clock deadline.

## External ODE coupling

`BoundaryDynamics` supplies independently owned external state, pure boundary/RHS queries and a step bound. `advance_coupled_bounded` advances it with Heun's method using the exact two external mass-flux stages from the network. Network and external state commit together after the full interval succeeds. Prescribed boundary callbacks use this interface with an empty state. Rejected predictor steps do not advance the external clock/volume; malformed state/derivatives fail transactionally.

`Boundary::Resistive` adds a typed reservoir pressure and two directional resistances, solving the outgoing characteristic simultaneously with `P_face = P_reservoir + R(nQ) nQ`. A symmetric resistance is the existing RCR proximal relation. Active network resistive ports use the configured characteristic extrapolation. The separate [cardiac coupling module](coupling.md) maps external nodes to 0D compartments and verifies closed-loop conservation and load feedback without adding a cardiac-model dependency to this crate.

## Restrictions and revisions

`hemo-core::boundary::FlowRestriction` is shared with intervention revisions and re-exported from their previous public path. A finite `ResistanceMultiplier(m)` with `m >= 1` scales distributed Poiseuille drag. It does not multiply inertance, wall stiffness or terminal RCR parameters. `Closed` blocks a segment's **distal** port, retaining lumen storage and its upstream connection. A junction with fewer than two remaining active ports closes those ports. An isolated RCR capacitor still discharges through its distal resistor.

`set_restriction` sets an absolute restriction; cumulative intervention factors are composed by the revision module. When a physical branch is subdivided, its multiplier must be applied to all its pieces, while complete branch closure belongs only at its distal piece. The solver cannot infer that mapping from geometric branch IDs.

The runnable `revision_demo` assembles the known single synthetic branch from refreshed anatomy, sampling circular areas and effective wall properties at piece midpoints. It inserts material patch boundaries, builds a fresh network for each revision and runs the same 0.2-second prescribed inflow pulse. This demonstrates stent geometry/material changes and a further fourfold resistance restriction in actual flow calculations. General anatomical graph assembly and fresh state rebuilding now live in [twin state](twin-state.md). Cardiac coupling is implemented separately; its integration into twin workers and state transfer between revisions remain unfinished.

```sh
cargo test -p hemo-solver-1d --locked -- --nocapture
cargo run --release -p hemo-intervene --example revision_demo --locked
python3 scripts/validate_network_revision.py
python3 scripts/validate_network_revision.py --gpu --output data/network-validation/gpu.json
```

## Validation scope

The focused suite checks manufactured static/total-pressure junction states in both flow directions, mixed vessel orientations, equilibrium, conserved closed-tree and cyclic storage, impedance-predicted bifurcation reflections, transmitted-pulse grid refinement, analytic RCR steady state and isolated decay, reverse RCR flow at either vessel end, analytic resistance-scaled loop decay, construction limits and transactional failures. The existing six uniform-vessel tests still run against the shared spatial kernel.

For the matched bifurcation pulse, mean absolute pressure error over the daughter normalized by the incoming peak fell from approximately `0.02657` at 160 cells per segment to `0.006972` at 320 cells. This is a small-amplitude analytic wave comparison. It does not establish convergence for discontinuities or patient geometries.

The unsteady RCR check replays sampled terminal flow through the separate adaptive RK4 implementation. Maximum capacitor-pressure disagreement fell from `0.006388 Pa` at 1 ms output intervals to `0.001778 Pa` at 0.125 ms intervals, the latter also reducing the maximum network step. This verifies capacitor integration against another numerical method using the network's own forcing; it is not an independent prediction of arterial flow.

The recorded [CPU-anatomy](evidence/network-revision-cpu.json) and [GPU-anatomy](evidence/network-revision-gpu.json) examples include source and binary hashes, revision identities, numerical results and process resources. Both use CPU network integration; the backend label selects anatomy deformation only. The sampled peak vessel pressure drop was approximately `57.71 Pa` before the stent, `31.15 Pa` after it and `80.06 Pa` after adding a fourfold distributed resistance factor. The largest summed storage residual was below `5e-20 m³` over a supplied pulse volume of `2e-8 m³`. These numbers describe this fixture and prescribed pulse, not a clinical treatment effect. The separate simulations took roughly 0.4–2.9 seconds for 0.2 seconds of modeled time; host load was not controlled and this is not a CPU/GPU speed comparison or a real-time acceptance result.

These original network-only tests do not establish clinical accuracy, a valve-driven dicrotic notch, neural 3D inference, hyperemic FFR or real-time network latency. The separate [closed-circulation workflow](evidence/coupling-workflow.json) now exercises actual cardiac 0D ↔ 1D feedback with synthetic parameters. The synthetic revision example's simulation timing excludes anatomy reconstruction and GPU setup and is not a benchmark distribution.
