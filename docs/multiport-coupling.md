# Rigid multiport coupling

`hemo-coupling::multiport` matches a caller-supplied rigid-domain pressure/flow
map to several 1D vessel ends at both existing 0D/1D integration stages. The map
can feed load changes back into a declared cardiac circuit. This is a numerical
interface and matching algorithm; no accepted 3D pressure model, volume-field
solver or physiological default is supplied.

## Interface and transaction

`BoundaryDynamics::resolve_boundaries` receives every external endpoint once in
node order for the current trial stage. Its default retains existing prescribed
callbacks. An implementation can instead return jointly matched physical face
states. The network verifies identities, positive area, subcritical velocity and
the outgoing characteristic before using the same mass flux in both the vessel
and external-state updates. Each `BoundaryExchange` now includes static pressure
at that physical face. Blocked ports remain closed.

`CircuitBoundary::new` exposes the existing 0D boundary implementation for
composition with a subset of external nodes. `Circulation::new` continues to
require every external node to belong to its closed circuit. No arithmetic or
boundary default is intentionally changed in that existing workflow.

`RigidDomainBoundary<D, M>` composes an outer `BoundaryDynamics` with a
`RigidPressureFlow` map and 2–32 explicit `(network_node, domain_port)` bindings.
The map receives SI static pressures and trial-stage time, returns outward SI
flows in identical port order, and must conserve volume on every query. A closed
port receives `None` and must return exactly zero. Nested rigid adapters are
supported; each removes its own exchanges before calling the outer ODE RHS.

Clones must own their state independently. Queries must be pure, bounded and
cooperative with cancellation. The map has no accepted-step history mutation or
compliant storage. Requested-interval rollback covers the network and owned
outer state, not side effects hidden inside a caller's callback. Complete
closure of a rigid domain bypasses its map and returns closed faces.

## Matching and limits

For each active port, the solver finds a common pressure satisfying
`Q_1D_out(P) + Q_domain_out(P) = 0`. It uses the existing outgoing characteristic,
an analytic 1D pressure derivative, finite differences of the external map, a
row-scaled pivoted solve and bounded damped Newton iterations inside subcritical
pressure intervals. Defaults are 32 iterations, 2,048 map evaluations, `1e-6 Pa`
pressure tolerance and `1e-14 m³/s` flow tolerance; hard bounds are 128 iterations
and 8,192 evaluations. Map execution itself remains the caller's responsibility.

The iteration limit counts Newton updates. The state reached by the last allowed
update is checked against the same flow-residual and estimated pressure-update
tolerances before acceptance. If its residual already exceeds the flow limit,
matching fails without another Jacobian; otherwise any final Jacobian probes and
post-correction map check still consume the evaluation budget. Exhausting that
budget fails even if the last update may have reached a solution.

Only the converged net-flow roundoff residual is removed from the last active
port. The characteristic is checked again and the map is reevaluated at the
actual resulting tube pressures. Invalid IDs, nonfinite or nonconservative maps,
closed-port leaks, singular updates, stalled roots, cancellation and exhausted
budgets return errors. No global convergence guarantee is made for arbitrary
nonlinear maps.

The network retains its conservative MacCormack update and the external state
retains shared Heun stages. This is not a globally implicit Navier–Stokes method.
Static-pressure/flow matching and volume closure do not establish complete
interface energy conservation.

## Evidence and reproduction

Multiport tests cover analytic two/three-port solutions, both orientations,
characteristic derivatives, malformed maps, bounds, closed ports, volume
conservation, load feedback, time refinement, nested adapters and rollback.
A separate joint-stage test rejects malformed responses atomically. The
[check record](evidence/multiport-coupling-checks.json) binds final sources,
commands, logs, toolchains, executables and the independent arithmetic audit. It
pins 321 sources and 12 successful commands, including all 369 workspace tests,
Clippy with warnings denied and formatting on each of Rust 1.99 and 1.88.

A later [final-iteration regression](multiport-final-iteration.md) verifies the
last permitted update, both port orientations, genuine nonconvergence and the
map-evaluation limit. Its focused and coupling/1D CPU checks are newer than that
historical full-workspace record.

The [native example](../crates/hemo-coupling/examples/rigid_ports.rs) connects two
1D vessels and a four-chamber 0D circuit through an explicitly authored,
memoryless resistor. Two loads are sampled over one cycle after four conditioning
cycles. Their mean aortic inflows are approximately `1.14614e-4` and
`9.86384e-5 m³/s`. Maximum total-volume drift is below `1.5e-17 m³`, and the
largest static-pressure equation residual is below `9.4e-7 Pa`. These are
synthetic mechanism checks, not treatment predictions. Endpoint compartment
changes remain about 2.61 and 5.58 mL; periodic convergence is not asserted.

The Python auditor checks 2,422 arithmetic conditions, exact native repeat,
and exact equality with both the fresh prechange cardiac run and the original
frozen cardiac workflow. With maximum steps 200, 100, 50 and 25 µs, observed
volume-state errors against the finest run decrease from `1.05e-9` to `4.48e-10`
to `1.52e-10 m³`. The auditor verifies actual step counts. An initial refinement
experiment using larger configured steps failed its reduction test because
internal stability/resolution limits already restricted those steps; its
outputs, source snapshots and failed audit remain preserved.

```sh
cargo test -p hemo-coupling -p hemo-solver-1d --locked
cargo build --release -p hemo-coupling --examples --locked
target/release/examples/rigid_ports > multiport.json
target/release/examples/rigid_ports > repeat.json
target/release/examples/closed_loop > legacy.json
python3 scripts/validate_multiport_coupling.py \
  --native multiport.json --repeat repeat.json --legacy legacy.json \
  --baseline data/multiport-coupling-validation/prechange/stdout.json \
  --output multiport-audit.json
```

Restore the baseline from the [private checkpoint](checkpoint-current.md).
Output paths must be new. No model weights or GPU kernels changed in this
increment. Existing hardware/model results retain their earlier scope.

## Remaining integration

A validated boundary-conditioned pressure/velocity solver still needs to supply
the domain map, with physical units, geometry, field consistency and supported
inputs established. Stateful or compliant 3D integration needs an explicit
history/storage transaction contract. Twin/API wiring, patient calibration,
independent scientific validation, full-volume accuracy and latency remain
unfinished. Individual-case retention and the accepted ordinary bypass timing
are unchanged.
