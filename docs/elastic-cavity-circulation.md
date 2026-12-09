# Synthetic elastic cavity with 0D/1D circulation

The opt-in `elastic-cavity` feature now connects the synthetic quasi-static
elastic cavity to a vascular compartment in the existing closed 0D/1D
circulation through a resistor. For each candidate cavity pressure, the wall is
solved, the circulation is cloned and advanced with a constant compartment
source equal to the negative cavity volume change divided by the exchange
interval. The resulting end-compartment pressure drives the resistor. The
candidate cavity and circulation are committed together; rejected, cancelled
or discarded trials leave the committed inputs unchanged.

The caller supplies the pressure bracket. Both endpoints are evaluated and
must bracket a residual sign change before bisection. This does not establish
that the coupled residual is globally monotone or that its root is unique.
The last fully evaluated network candidate is reused, and completed network
steps and attempts across the search are charged against a shared budget.
A failed network advance aborts the trial; its diagnostic counts successful
completed advances and cannot separately report work inside the rejected call.
Endpoint port observations are instantaneous, not integrated transfers.

The [fixed synthetic plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/elastic-cavity-circulation-plan.md) uses a 16-cell
vessel, two vascular compartments and a small-strain synthetic cavity, with six
0.002 s exchanges and three 0D/1D maximum substeps. The independently scripted
[trajectory audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-circulation-audit.json) reconstructs
compartment pressures, vessel volume from all cell areas, cavity volume from
an analytical slab compliance, source and combined-volume ledgers, resistor
and port laws, clocks, and pressure-bracket residual arithmetic. Endpoint
source pressures are recorded by the circulation solver; the audit does not
independently rerun the 0D/1D endpoint solves. All three cases passed the
predeclared tests; the largest reconstructed volume-ledger discrepancy was
`2.26e-15 m³` (configured bound `1e-12 m³`), and the largest vessel cell flow
was `9.37e-9 m³/s`.

Four-phase pressure differences from the finest same-solver substep, normalized
by 0.5 Pa, were `8.86e-8` and `2.76e-8` for the coarser runs, below the
predeclared 0.05 threshold. Cavity pressure is limited by the pressure-search
tolerance, and this comparison does not demonstrate independent accuracy or
an order of temporal convergence. Reverse flow and vessel orientation,
equilibrium, trial discard and split replay, bracket and work-budget failures,
model identity, clock consistency and cancellation are covered by tests. The
previous fixed-pressure and closed-reservoir trajectories were both
[replayed bit for bit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-circulation-replays.json).

The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-circulation-checks.json) records
commands, logs and selected source hashes; those hashes do not cover the full
transitive dependency closure. The audit's local process measurement includes
Cargo and is not a hardware performance benchmark.

This is a synthetic lumped cavity connected to a 0D/1D flow network. It has no
3D fluid momentum, solid inertia, cardiac activation or complete network energy
ledger, and is not general fluid–structure interaction or clinical validation.
Independent anatomical validation, outer exchange time refinement, 1D spatial
refinement, full energy accounting and physiological acceptance remain open.
The original 3D Beltrami pressure-refinement failure remains unresolved.

A subsequent [outer exchange-step refinement](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/elastic-cavity-exchange-refinement.md)
keeps the inner network step fixed and passes its predeclared sensitivity and
volume checks for this synthetic case. It does not establish independent
physical accuracy or vessel spatial convergence.

An [endpoint energy diagnostic](elastic-cavity-network-energy.md) now estimates
storage, physical losses and signed port kinetic-energy transport for a
synthetic 128-cell case. Its residual meets the predeclared bounds but is not a
complete discrete network energy ledger.
