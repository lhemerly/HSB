# Finite-strain structural checkpoints

`hemo_mechanics::hyperelastic::dynamics::checkpoint` encodes a committed
finite-strain Newmark state and a separate canonical body layout. The layout
binds reference vertices and cells, material, lumped masses, stationary fixed
DOFs, and all finite-strain solver and geometry limits. Restore requires a
trusted body template and checks exact layout identity, lengths, finite values,
fixed DOFs, recomputed energies and free-DOF nonlinear force balance against a
caller-supplied tolerance. Both components have bounded lengths and check
cancellation. No trial can be encoded as an accepted state.

These raw byte components do not authenticate their contents, prevent
rollback or establish solver-build provenance. A caller must protect and bind
them to the rest of its simulation state. A forged but internally consistent
state, including a changed time, may pass. These raw components describe only
the solid. The separate [matching-interface circulation checkpoint](hyperelastic-circulation-checkpoint.md)
binds the coupled state and run history.

Tests restore a nonlinear oscillator on a reconstructed body, compare
uninterrupted and restarted endpoint bytes in separate processes, exercise
force histories, and reject truncated, nonfinite, incompatible, fixed-DOF,
energy and force-balance mutations. They also check template material,
geometry, constraints and solver-limit mismatches. These are bounded software
checks, not physical or clinical validation.

```sh
cargo test --locked -p hemo-mechanics --test hyperelastic_dynamics_checkpoint
```
