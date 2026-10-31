# Beeler–Reuter reaction–diffusion tissue protocol

This work connects the historical isolated [Beeler–Reuter cell](beeler-reuter-plan.md)
to the tetrahedral mass-lumped diffusion solver. The cell voltage is mV, cell
kinetics use ms, diffusion uses m²/s and the tissue clock uses seconds. An
explicit Euler step advances diffusion, voltage reaction and cell gates from
the same old time; the stimulus is held constant over the step. The state and
model identities, ionic gate bounds, per-step work limits, and cancellation
must be checked before an immutable candidate is returned. Failure must leave
all old domains and activation history unchanged. This research model is not
calibrated for a human patient or intended for medical decisions.

Before running, declare these checks:

1. On a single tetrahedron with uniform cells and current, one step must match
   independent per-cell Beeler–Reuter Euler steps to `1e-11 mV` for voltage
   and `1e-12` for each other state variable. Reject mismatched model identity,
   combined FitzHugh–Nagumo and Beeler–Reuter reactions, bad dimensions,
   invalid state, work budgets, time-step limits and cancellation without
   modifying the original state.
2. On the same homogeneous tetrahedron, reproduce the published CellML
   reference pacing experiment from the isolated-cell protocol, with a
   `0.0005 ms` tissue step. At all its sample times, require each node's state
   to satisfy the same absolute error gates as the isolated-cell follow-up.
3. Explore a synthetic 6 mm x 1 mm x 1 mm slab discretized with 0.5 mm cells
   (six tetrahedra per cube). Supply effective diffusion 1.15e-4 m²/s along
   x and 1.5e-5 m²/s across x, and the default CellML cell state at each node.
   Apply 0.5 µA/mm² to nodes with x <= 1.5 mm for the first 1 ms, then zero.
   Run to 35 ms, with a -40 mV activation threshold, at 0.0005 ms and
   0.00025 ms. Predeclare that every near-face and far-face node must cross;
   mean far-face activation must occur at least 2 ms after mean near-face
   activation, and the two time steps must agree within 1 ms at each face.
   If either run fails these checks, preserve and report the failure; do not
   change the gates after seeing data.

The slab parameters are selected numerical values, not a patient or an
independent external benchmark. Even a passing result does not establish
physiological conduction velocity, spatial convergence, realistic human ionic
kinetics, electromechanical feedback, a complete heartbeat, or clinical value.

## Observed results

The uniform one-step and transactional guard checks passed on Rust 1.95 and 1.88. They cover a
cancellation after the diffusion candidate was produced as well as one during
candidate construction; both retain the original state. The full homogeneous
reference experiment passed all original state-error limits; its largest
voltage error at the declared sample times was `0.0558380821955 mV`.

Both slab time-step runs met the declared face activation and temporal
sensitivity gates on Rust 1.95 and 1.88. All nine nodes on each face activated. The mean near and
far face activation times were, respectively, `0.810410 ms` and `11.928292 ms`
for the 0.0005 ms step, and `0.810313 ms` and `11.927324 ms` for the
0.00025 ms step. Their mean-face differences were about `0.0000965 ms` and
`0.000968 ms`. These differences measure only sensitivity to this pair of time
steps and do not establish spatial convergence or accuracy against an
independent tissue solver.

```sh
cargo test -p hemo-electrophysiology --test beeler_reuter_tissue --locked -- --nocapture
cargo test -p hemo-electrophysiology --release --test beeler_reuter_tissue homogeneous_tissue_matches_cellml_reference --locked -- --ignored --exact --nocapture
cargo test -p hemo-electrophysiology --release --test beeler_reuter_tissue paced_slab_wave_propagation_and_temporal_refinement --locked -- --ignored --exact --nocapture
```

`beeler_reuter_tissue::Model` requires a diffusion-only model and associates
its state with that exact model object. `initial_state` accepts one cell state
per mesh vertex, an activation threshold in mV, and optional reset/refractory
settings. `step` takes the interval in seconds, nodal inward stimulus current
in µA/mm², explicit per-step node/cell work bounds and cancellation. Each
candidate advances all ionic variables and the finite-element voltage in
parallel from the old state; the returned ionic and voltage values are kept
synchronized. The provided diffusion stability bound does not establish
reaction stability. The caller must choose and refine the time step and
account for work across steps.

The historical [receipt](evidence/beeler-reuter-tissue.json) binds the earlier tested source and
logs. The model has no Beeler–Reuter tissue checkpoint, no integration with
the electromechanical FSI wrapper, and no deformation feedback. These selected
fixtures are not human calibration, an external tissue-solver comparison,
physiological validation, or evidence of suitability for medical decisions.
