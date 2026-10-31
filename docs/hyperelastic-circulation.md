# Finite-strain matching FSI with circulation

`tetra_p2_fsi_circulation::trial_hyperelastic` connects the existing
finite-strain matching-interface FSI step to the closed 0D–1D circulation.
Each pressure probe replays the fluid, solid and circulation from the same
old states. It converts each moving port's relative exchanged volume into
the selected constant or linear source profile, matches circuit and fluid
pressures, and applies the existing pressure, clock and total-volume checks.
Work admissions cover the configured maximum number of FSI evaluations, and
network work uses the shared bounded runner. An error or cancellation does not
commit the old states; `HyperelasticTrial::commit` returns the accepted FSI
and circulation states together.

The API is a single-step matching-interface path. A caller can bind the
returned endpoint fluid model and supply the accepted solid, circulation and
face pressures for another step. It supports the finite-strain FSI step's
backward-Euler and midpoint modes, and inherits its coupling-iteration and
material limits. Finite-strain mortar, objective-interface history, managed
multistep runs and checkpoint integration remain open. This research path is
not a patient-specific or clinically validated circulation model.

The focused integration test uses a small synthetic coupled mesh and closed
network. It exercises pressure and volume matching, two successive steps,
unchanged old states, cancellation, pressure-history mismatch and work
admission. It separately replays the accepted finite-strain FSI step and the
circulation with its recorded source waveform. The same test exercises a
midpoint FSI step with a constant source. These checks do not establish
anatomical accuracy, timestep or mesh convergence, external-solver agreement,
or clinical validity.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_fsi_circulation finite_strain_matching_fsi_circulation_advances_transactionally
```
