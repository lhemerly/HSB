# Finite-strain objective midpoint FSI

`tetra_p2_fsi::trial_hyperelastic_objective_midpoint` advances a finite-strain
solid and an ALE fluid with the objective midpoint interface transfer. Its
accepted history retains the interface stage, endpoint wall velocity, fluid
momentum residual and extrapolated structural interface load. A continuation
must supply the previous finite-strain history and matching physical states;
its type is separate from small-strain midpoint history. The diagnostic variant
observes tentative iterations; callback side effects cannot be rolled back.

`tetra_p2_fsi_circulation::trial_hyperelastic_objective_midpoint` adds
transactional pressure matching to the closed 0D/1D circulation. Pressure probes
replay the same old states and only the accepted probe returns history. The
trial applies the existing pressure, volume, geometry, power and energy gates,
and reserves objective mortar work across all allowed pressure probes. The work
bounds exclude interface construction, allocations and vector operations.
Callers can explicitly supply the accepted states and history to a subsequent
trial. `run_hyperelastic_objective_midpoint` and its continuation variants
retain the history, initial volume baseline and work limits across a bounded
run. An owned retry reserves worst-case ordinary and mortar work and returns
the prior physical endpoint on rejection; borrowed continuation failures leave
the original run unchanged and do not charge a retry ledger. External observer
side effects cannot be rolled back. A separate [finite-strain midpoint
checkpoint](hyperelastic-circulation-checkpoint.md) retains transfer and load
history; restore requires trusted templates and work limits.

The standalone synthetic fixture advances two steps on curved nonmatching
interfaces, checks stage-load extrapolation, old-history rejection, work
admission and cancellation. A separate pressure-matched fixture replays the
accepted pressure through the standalone FSI path and advances a second step.
A managed-run fixture compares individual steps, continuation and a two-step
run, and checks a rejected observer followed by a charged retry. A separate
process restart fixture compares a resumed checkpoint with an uninterrupted
run and exercises corruption and inconsistent history.
These checks do not establish accuracy across geometries or timesteps,
agreement with another solver, a full cardiac cycle or clinical validity.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi \
  --test tetra_p2_hyperelastic_objective_midpoint
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_objective_midpoint_circulation
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_objective_midpoint_run
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_objective_midpoint_checkpoint
```
