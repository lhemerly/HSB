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
undone. The owned `attempt_continue_hyperelastic` APIs preflight worst-case
work and, when an admitted attempt fails, return the unchanged physical state
with a conservative reservation deducted from subsequent work limits. These
reservations are bounds, not measurements. Borrowed continuation failures do
not charge work, so callers using those APIs must bound retries separately.
A separate [matching-interface checkpoint](hyperelastic-circulation-checkpoint.md)
retains coupled state, run history and retry reservations. A separate
[fixed-reference mortar path](hyperelastic-mortar-circulation.md) supports
nonmatching meshes, bounded runs, owned retries and checkpoints. A separate
[objective-interface run](hyperelastic-objective-run.md) retains history
across steps and supports bounded continuation, retries and checkpoints;
separate [finite-strain objective midpoint runs](hyperelastic-objective-midpoint.md)
support pressure matching, bounded continuation and retries; midpoint checkpoints
remain open. This research path is
not a patient-specific or clinically validated circulation model.

The focused integration test uses a small synthetic coupled mesh and closed
network. It exercises pressure and volume matching, two successive steps,
unchanged old states, cancellation, pressure-history mismatch and work
admission. It separately replays the accepted finite-strain FSI step and the
circulation with its recorded source waveform. The same test exercises a
midpoint FSI step with a constant source. It compares a managed run and
continuation against the separately advanced endpoint, checks accumulated
work and volume, rejects a changed source profile and a step-limit overrun,
and checks rollback after a later invalid step. Owned retry checks cover
unadmitted cancellation and budget rejection, an observer failure after a real
step, charged work and a successful continuation under the remaining budget. These checks do not establish
anatomical accuracy, timestep or mesh convergence, external-solver agreement,
or clinical validity.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi-circulation \
  --test tetra_p2_fsi_circulation finite_strain_matching_fsi_circulation_advances_transactionally
```
