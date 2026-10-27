# Integrated circuit transfers: fixed verification plan

The synthetic shunt experiment's 4 ms trapezoidal sampling missed some rapid
valve-flow variation. Before running new experiments, add an optional 0D solve
that integrates a signed cumulative transferred volume for each connection at
the same adaptive Runge–Kutta stages as the compartment volumes. Positive
transfer follows the connection's `from` to `to` orientation. Cumulative values
are in m³ and start at zero at the first requested time, including when that
time is not zero. They are net signed transfers: a small net does not exclude
large opposing flows. Output times are integration boundaries. This is not
pressure work or a patient/clinical model.

Keep the existing volume-only solver and its output semantics. The optional
method must validate the same inputs, report step counts, preserve the caller's
model and initial state, reject failed solves, and return sampled positive
compartment volumes and finite transfers. Each node's volume change must equal
incoming minus outgoing integrated transfers. Test an analytical two-node
equilibration, reversed flow, nonzero starting time, invalid shape, solver work
limit and isolation from the original model. Handle multiple edges and closure
by preserving the current connection ordering.

Re-run all three shunt candidates in the three systemic-resistance scenarios
from the [preceding plan](synthetic-shunt-comparison-plan.md), with its 500
cycles, two adaptive settings, initial states and last-two-cycle samples. Save
all volumes and edge transfers. Compare volumes to the archived standard
volume-only simulation and the tighter new solve using `0.01 ml + 1e-4*max(V)`
at each sampled last-two-cycle state. Check finite positive samples, total
volume drift <=1e-9 relative, and every node's balance for each adjacent
requested output interval within `1e-7 ml + 1e-10*sum(abs(edge transfers))`.
Check the cycle-to-cycle volume convergence against the previous 0.5% gate.

Independently reimplement the augmented ODE in ml and mmHg, with fixed-step RK4
at 0.00025 s and 0.000125 s from the new saved state at the beginning of the
last two cycles. Compare reference refinements and each edge's cumulative net
transfer **relative to that start**, at all saved times, to the standard run,
within `0.001 ml + 1e-4*max(abs(reference transfer))`. Compare standard and
refined solver transfers relative to the same two-cycle start with the same
tolerance. For each final cycle report systemic, pulmonary and shunt transfer
and their means; independently report the closed-loop net-flow residual and
compare these means with the older 4 ms trapezoidal output. A failure must be
reported rather than used as accepted evidence. The independent reference only
checks the final two cycles, not independently equilibrating all 500 cycles.

Preserve exact inputs, raw trajectories, source and executable hashes, failed
runs, wall time, peak RSS, and acceptance results. Use 120 s/process, 2 GiB
RSS, 1800 s campaign and 1 GiB output. Use synthetic data only, and do not
upload or publish. Numerical bookkeeping and an idealized resistor do not
validate patient anatomy, tissue, pressure power, clinical intervention or
the separate unresolved 3D pressure-refinement gate.
