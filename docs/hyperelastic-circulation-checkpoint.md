# Finite-strain FSI/circulation checkpoints

`HyperelasticRun::to_hyperelastic_checkpoint_bytes` saves an accepted
matching-interface run. The separate versioned envelope contains the endpoint
fluid mesh and state, finite-strain structural layout and state, circulation
layout and state, interface fingerprint, step records, budgets and retry
reservations. It has bounded component lengths and a SHA-256 corruption check.

`restore_hyperelastic_checkpoint` requires trusted reference fluid and solid
models, circulation, interface, options and a restore policy. It checks
component layouts, structural energy and free-DOF force balance, fluid and
circulation state, interface geometry, port pressures, clocks, run counters,
retry reservations and cumulative volume. Restore produces an accepted run
that can be continued within its original budget. The physical endpoint and
work accounting are both retained after a failed owned attempt.

The checksum does **not** authenticate the envelope or prevent rollback; a
forged, rehashed payload can change compatible history or budgets. The caller
must authenticate storage, prevent rollback, bind solver-build provenance and
supply appropriate structural tolerance. Checkpointing currently supports the
matching interface only; managed finite-strain mortar runs, checkpoints and
objective-interface history remain open. A bounded synthetic test saves after a charged retry in one
process and restores and continues in another; its final checkpoint bytes
match the uninterrupted run. A separate integration test checks corrupted and
incompatible inputs. These checks do not establish general physical or clinical
validity.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_fsi_circulation finite_strain_matching_fsi_circulation_advances_transactionally
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_checkpoint finite_checkpoint_restart_in_separate_process_preserves_retry_and_endpoint
```
