# Finite-strain FSI/circulation checkpoints

`HyperelasticRun::to_hyperelastic_checkpoint_bytes` saves an accepted
matching-interface run; `HyperelasticMortarRun::to_hyperelastic_mortar_checkpoint_bytes`
saves a fixed-reference mortar run, and
`HyperelasticObjectiveRun::to_hyperelastic_objective_checkpoint_bytes` saves
an objective-transfer run. `HyperelasticObjectiveMidpointRun::to_hyperelastic_midpoint_checkpoint_bytes`
saves a finite-strain objective midpoint run. Each has a distinct format marker. Each versioned
envelope contains the endpoint
fluid mesh and state, finite-strain structural layout and state, circulation
layout and state, interface fingerprint, step records, budgets and retry
reservations. It has bounded component lengths and a SHA-256 corruption check.

`restore_hyperelastic_checkpoint`, `restore_hyperelastic_mortar_checkpoint`,
`restore_hyperelastic_objective_checkpoint` and
`restore_hyperelastic_objective_midpoint_checkpoint` require trusted reference
fluid and solid models, circulation, interface,
options and a restore policy. It checks
component layouts, structural energy and free-DOF force balance, fluid and
circulation state, interface geometry, port pressures, clocks, run counters,
retry reservations and cumulative volume. Restore produces an accepted run
that can be continued within its original budget. The physical endpoint and
work accounting are both retained after a failed owned attempt.

The checksum does **not** authenticate the envelope or prevent rollback; a
forged, rehashed payload can change compatible history or budgets. The caller
must authenticate storage, prevent rollback, bind solver-build provenance and
supply appropriate structural tolerance. The objective envelope also retains
the accepted transfer history and verifies the operator fingerprint, step
options, displacement and velocity history, and endpoint interface geometry
and wall velocity. The midpoint envelope additionally verifies the P2 interface
velocity, midpoint fluid residual and transferred structural-load extrapolations.
Reconstruction uses the supplied work limit.

Bounded synthetic tests restart matching, fixed-reference mortar, objective and
objective midpoint runs in a separate process after a charged retry and compare
the final checkpoint bytes with uninterrupted endpoints. The objective tests
also check corruption, incompatible options and budget, and rechecksummed
changes to the saved step time; the midpoint test also alters load and residual
history. These checks do not establish general physical or clinical
validity.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_fsi_circulation finite_strain_matching_fsi_circulation_advances_transactionally
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_checkpoint finite_checkpoint_restart_in_separate_process_preserves_retry_and_endpoint
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_mortar_checkpoint finite_mortar_checkpoint_separate_process_preserves_retry_and_endpoint
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_objective_checkpoint finite_objective_checkpoint_restart_in_separate_process_preserves_history_and_retry
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_objective_midpoint_checkpoint finite_midpoint_checkpoint_restart_in_separate_process_preserves_history_and_retry
```
