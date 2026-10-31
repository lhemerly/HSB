# Objective FSI and circulation

`tetra_p2_fsi_circulation::trial_objective` pressure-matches the experimental
backward-Euler objective FSI trial to a closed 0D/1D circulation. Every pressure
probe starts from the same supplied old fluid, solid, circuit and interface
history. Only the converged candidate's physical state and objective interface
step are returned. Continuation supplies that interface step together with the
accepted fluid, solid, circuit and endpoint face pressures. An [objective initializer](objective-initialization.md) can construct a hydrostatic or stationary flowing starting state.

The trial applies the existing pressure, source-volume, combined-volume and
clock acceptance checks. It also reserves worst-case objective mortar work for
all allowed probes, in addition to the FSI and network budgets. A failed probe,
cancellation or rejected trial does not mutate the supplied physical state.
The `run_objective` and `continue_objective_run` APIs retain the accepted
interface across multiple steps, alongside the original volume baseline and whole-run work limits. Continuation requires the same objective
operator, port assignment and source profile. `attempt_continue_objective`
returns the unchanged endpoint on rejection and reserves worst-case ordinary
and objective mortar work when a failed attempt passed preflight. [Observed objective runs](objective-observed.md) expose accepted endpoint fields and support bounded observed retries.

`ObjectiveRun::to_objective_checkpoint_bytes` wraps the physical checkpoint
and saves the inputs needed to reconstruct the accepted transfer.
`restore_objective_checkpoint` requires trusted reference models, a matching
objective operator and the last accepted step options. It checks the physical
state, history and budget policies and reconstructs the transfer under the
provided work limit. The byte and JSON limits do not bound model construction
or all allocations. Its hash detects corruption; callers must provide
authentication, rollback protection, atomic persistence and solver-build
binding. Midpoint time stepping remains unsupported.

The objective frame and time-discrete correction are nonlocal and may reject
near-rigid incompatible steps under their configured conditioning and gain
limits. See [the objective step documentation](objective-step.md). Successful
synthetic tests do not establish anatomical accuracy, full-cycle convergence or
clinical validity.

In the synthetic two-step fixture, each accepted step required four FSI and
network evaluations. Continuous and split objective runs reproduce the
individual trial endpoints; a failed probe preserves the endpoint and charges
its retry reservation. An independent audit reconstructs the component states,
P2 port fluxes, quadratic mesh sweep and combined volume ledger. The [trial validation record](../../validation/objective-circulation-v1/run.json)
and [run validation record](../../validation/objective-run-v1/run.json) retain
the source snapshots, tests and audits. The saved component data in those
earlier records are evidence rather than a resumable checkpoint. The
[objective checkpoint record](../../validation/objective-checkpoint-v1/run.json)
contains the restart validation.
