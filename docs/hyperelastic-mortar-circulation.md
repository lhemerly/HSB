# Finite-strain circulation on nonmatching meshes

`tetra_p2_fsi::trial_hyperelastic_mortar` uses the existing fixed-reference
coplanar mortar transfer with finite-strain structural dynamics.
`tetra_p2_fsi_circulation::trial_hyperelastic_mortar` couples that step to a
closed 0D–1D circulation. It replays old fluid, solid and circulation states
for each pressure probe and applies the same pressure, clock, port-volume and
total-volume gates as the matching-interface trial. The caller supplies a
mortar, gap and normal limits, and a per-step mortar work cap; the matcher
reserves the worst-case mortar work across all permitted pressure probes.

The trial can be committed and rebound for a subsequent step. The separate
`run_hyperelastic_mortar` and continuation APIs manage prescribed steps,
cumulative volume, total solver work and a whole-run mortar ledger. Owned
continuation attempts reserve worst-case solver and mortar work when an
admitted attempt fails; borrowed continuation failures are uncharged. The
accepted state and the original limits are retained. Observer side effects
cannot be rolled back.

The [mortar checkpoint](hyperelastic-circulation-checkpoint.md) retains the
physical state, step history, interface identity and mortar and retry ledgers.
This is limited to a fixed-reference coplanar mortar. A separate
[objective-transfer run](hyperelastic-objective-run.md) supports finite-strain
steps, bounded continuation, retries and checkpoints. Separate [finite-strain
objective midpoint runs](hyperelastic-objective-midpoint.md) support pressure
matching, bounded continuation and retries; midpoint checkpoints remain open. Mortar construction and vector
operations are outside the work reservation. No cross-solver or clinical
accuracy is implied.

The bounded synthetic regression uses different fluid and solid interface
meshes. It checks nonzero pressure-driven circulation exchange, volume and
pressure gates, mortar work admission, cancellation, force transfer and power,
current gap and orientation, replay of the accepted standalone FSI step,
unchanged old states and a second manually rebound coupled step. It also
compares a managed two-step run with continuation, checks cumulative mortar
work, rejects a changed source profile, and exercises a charged failed retry
and a successful retry.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_mortar_circulation
```
