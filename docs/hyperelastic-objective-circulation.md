# Finite-strain objective-interface circulation trial

`tetra_p2_fsi::trial_hyperelastic_objective` connects the existing objective
interface transfer to finite-strain structural dynamics. Its returned
`ObjectiveStep` records the accepted transfer and must be supplied as history
for a subsequent step. The endpoint formulation uses backward Euler;
a separate [finite-strain objective midpoint path](hyperelastic-objective-midpoint.md)
supports pressure-matched circulation trials.

`tetra_p2_fsi_circulation::trial_hyperelastic_objective` adds pressure matching
to a closed 0D–1D circulation. Each pressure probe replays the old fluid,
solid, circulation and objective history without committing them. Only the
accepted probe's interface history is returned. The trial applies the existing
pressure, time, volume, interface geometry and power checks, and reserves
objective-mortar work across all permitted probes. Its work cap excludes
construction, allocations and vector operations.

A bounded synthetic test uses curved nonmatching interfaces, checks a second
step with retained history, and compares the accepted FSI result with a
separate standalone replay. It checks transferred force, interface velocity,
pressure and volume limits, cancellation, work admission, incompatible
operators and the unsupported midpoint mode. This is not an upstream solver
comparison, mesh or timestep convergence study, or clinical validation.
[Managed multistep runs](hyperelastic-objective-run.md) retain objective
history and support bounded continuation, retry accounting and
[checkpoints](hyperelastic-circulation-checkpoint.md). Finite-strain objective
midpoint runs support bounded continuation and retries; midpoint checkpoints
remain open.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_objective_circulation
```
