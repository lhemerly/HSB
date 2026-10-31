# Finite-strain circulation on nonmatching meshes

`tetra_p2_fsi::trial_hyperelastic_mortar` uses the existing fixed-reference
coplanar mortar transfer with finite-strain structural dynamics.
`tetra_p2_fsi_circulation::trial_hyperelastic_mortar` couples that step to a
closed 0D–1D circulation. It replays old fluid, solid and circulation states
for each pressure probe and applies the same pressure, clock, port-volume and
total-volume gates as the matching-interface trial. The caller supplies a
mortar, gap and normal limits, and a per-step mortar work cap; the matcher
reserves the worst-case mortar work across all permitted pressure probes.

The trial can be committed and rebound for a subsequent step. It is limited to
a fixed-reference coplanar mortar. Managed multistep mortar runs, retry
accounting, mortar checkpoints and objective transfer are not yet implemented
for finite strain. Mortar construction and vector operations are outside its
work reservation. No cross-solver or clinical accuracy is implied.

The bounded synthetic regression uses different fluid and solid interface
meshes. It checks nonzero pressure-driven circulation exchange, volume and
pressure gates, mortar work admission, cancellation, force transfer and power,
current gap and orientation, replay of the accepted standalone FSI step,
unchanged old states and a second manually rebound coupled step.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_hyperelastic_mortar_circulation
```
