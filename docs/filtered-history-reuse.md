# Experimental cross-step filtered FSI history

`trial_hyperelastic_sequence_reused_filtered_full_inspected` is an opt-in
finite-strain, matching-interface, backward-Euler Stokes sequence. It retains
bounded filtered multisecant differences from accepted steps within one call.
At each new time step it clears the previous iterate, so it never forms a
secant across two different time-step maps. The configured depth remains at
most eight, and the same coupling, fluid, structural, geometry and energy gates
and per-step work reservations apply. The sequence requires constant loads and
is limited to five steps. The existing sequence and all default solver paths
still start with fresh history per step.

The history is local to the sequence: failed trials do not publish it, and a
caller cannot reuse it with a different interface, another call or a restart.
Callbacks can have external effects that cannot be rolled back. This is a
single-field, depth-bounded experiment, not a preCICE implementation or
algorithmic parity claim. Its filtering, scaling and history choices differ from
preCICE's IQN-ILS.

A stiff two-mode fixed-point test with a shifted known solution checks that
retained history improves the first update on that fixture, stays within the
depth bound, and does not create a cross-window secant. A three-step coupled
fixture compares the accepted fields with the fresh-history filtered method,
checks time continuity and error handling, and verifies that the original
states remain unchanged. These tests do not establish general FSI convergence,
clinical accuracy, or a performance improvement on the pipe.

The pipe probe offers `filtered_continuity_80_sequence` and
`reused_filtered_continuity_80_sequence`, with matching setup modes
`preflight_filtered_continuity` and `preflight_reused_filtered_continuity`.
Both retain the strict displacement and row-wise continuity gates and use the
same filtered method, limits and initial conditions; only history reuse differs.
The [comparison protocol and start receipt](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/filtered-history-pipe-plan.md#observed-start)
define the independent checks and remaining limits. Both arms have started; no
accepted step is recorded yet.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi --lib filtered_history_reuse_solves
cargo test --locked -p hemo-coupling --features p2-fsi --test tetra_p2_fsi_reused_history
```
