# Finite-strain objective-interface circulation runs

The experimental backward-Euler objective-interface circulation path supports
bounded multi-step runs and continuation. Each accepted endpoint retains the
objective transfer history associated with the original interface operator.
Continuation preserves the original combined circuit/fluid volume baseline,
run work limits, port definitions and source profile; it rejects incompatible
interface or traction history. [Checkpoints](hyperelastic-circulation-checkpoint.md)
retain the accepted transfer history and run ledgers. A separate
[finite-strain objective midpoint run](hyperelastic-objective-midpoint.md)
supports pressure matching, bounded continuation and retries; midpoint
checkpoints remain open.

The run accounts for fluid, structure, mesh, network and conservative objective
mortar work across pressure probes and steps. An owned one-step continuation
reserves worst-case work before admission: a rejected admitted attempt returns
the previous physical state and charges both ordinary and mortar retry ledgers.
A rejected preflight does not charge them. Borrowed continuation leaves the
original run unchanged on error and does not charge a retry ledger. Observers
see accepted endpoints only; their external side effects cannot be rolled back.
The work cap does not include interface construction or arbitrary observer work.

The bounded synthetic test uses curved nonmatching fluid and solid interfaces.
It compares individual advances with a two-step run and continuation, checks
history and ledgers, and exercises a rejected observer followed by retry. This
fixture is a software consistency check, not a mesh or timestep refinement study,
a comparison with another solver, or evidence of clinical accuracy.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_objective_run
```
