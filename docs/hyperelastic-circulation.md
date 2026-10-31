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

The single-step API supports the finite-strain FSI step's backward-Euler
and midpoint modes and inherits its coupling-iteration and material limits.
The matching-interface `run_hyperelastic` and `continue_hyperelastic_run`
APIs advance prescribed steps with an aggregate solver-work budget and a
cumulative fluid-plus-circulation volume limit. Continuation retains the
original limits and baseline, and rejects changes to the interface, ports or
source profile. Observed variants return one caller-defined observation for
each accepted endpoint. A failed run or continuation leaves its supplied
initial state unchanged, although external observer side effects cannot be
undone. Failed external retries are not charged; callers must bound them
separately. Finite-strain mortar, objective-interface history, budgeted retry
reservations and checkpoint integration remain open. This research path is
not a patient-specific or clinically validated circulation model.

The focused integration test uses a small synthetic coupled mesh and closed
network. It exercises pressure and volume matching, two successive steps,
unchanged old states, cancellation, pressure-history mismatch and work
admission. It separately replays the accepted finite-strain FSI step and the
circulation with its recorded source waveform. The same test exercises a
midpoint FSI step with a constant source. It compares a managed run and
continuation against the separately advanced endpoint, checks accumulated
work and volume, rejects a changed source profile and a step-limit overrun,
and checks rollback after a later invalid step. These checks do not establish
anatomical accuracy, timestep or mesh convergence, external-solver agreement,
or clinical validity.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_fsi_circulation finite_strain_matching_fsi_circulation_advances_transactionally
```
