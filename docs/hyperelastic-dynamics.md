# Experimental finite-strain structural dynamics

`hemo_mechanics::hyperelastic::dynamics` advances the finite-strain P1 solid
with lumped mass and average-acceleration Newmark (`beta = 1/4`, `gamma =
1/2`). Each endpoint displacement solves the nonlinear equilibrium with the
existing bounded Newton-CG operator plus the positive diagonal inertial term.
Density is uniform; constraints are stationary zero-displacement components;
loads are explicit endpoint nodal forces, not follower pressure or fluid loads.

`DynamicBody::initial_state` computes initial acceleration from equilibrium.
`State::trial_step` leaves the prior state unchanged and returns diagnostics;
`Trial::commit` requires the caller's energy-residual tolerance. The reported
residual is final minus initial kinetic and strain energy minus trapezoidal
endpoint-force work. For nonlinear material, this Newmark discretization does
not preserve that identity exactly, so passing a chosen energy tolerance is a
numerical acceptance check, not a proof of energy conservation. Invalid
Jacobians, nonpositive tangent curvature, failed line searches, exhausted
budgets and cancellation fail without producing an accepted state.

Tests cover rigid translation, constant acceleration and work, failed
acceptance without state mutation, invalid inputs, and a nonlinear
single-degree oscillator compared with an independently integrated RK4
reference. At 100, 200 and 400 steps, its displacement errors decrease by
more than a factor of 3.5 at both refinements. These are component checks,
not a general dynamic accuracy guarantee.

A separate [structural checkpoint](hyperelastic-dynamics-checkpoint.md) saves
committed finite-strain states and verifies template identity, stored energy and
free-DOF force balance on restore. A separate [matching-interface circulation
checkpoint](hyperelastic-circulation-checkpoint.md) also retains coupled state.

The [fixed manufactured pipe plan](svmultiphysics-solid-dynamics-plan.md)
uses the prepared 7,680-tetrahedron solid with one source unit temporarily
treated as one metre, one `0.01 s` step and an artificial nodal force. The
[result](evidence/svmultiphysics-solid-dynamics-result.json) used three Newton
and 98 linear iterations. Maximum displacement and velocity component errors
were `1.78e-17 m` and `3.56e-15 m/s`; the independently reconstructed free
equilibrium residual was `4.30e-10 N`. The energy residual was `0.0418 J`
against approximately `3,151 J` final total energy. An [independent audit](evidence/svmultiphysics-solid-dynamics-audit.json)
reassembled mass, stress, applied forces, energy and Newmark identities from
the [saved fields](evidence/svmultiphysics-solid-dynamics-fields.json.gz).
The field audit rejected separate corruptions of each of its six arrays.

To repeat after preparing `/tmp/heart-sv-pipe-tetra` with the
[conversion guide](svmultiphysics-pipe-conversion.md):

```sh
cargo run --release -p hemo-mechanics --example svmultiphysics_solid_dynamics --locked -- /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-solid-dynamics-result.json /tmp/heart-solid-dynamics-fields.json
python3 scripts/audit_svmultiphysics_solid_dynamics.py /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-solid-dynamics-fields.json /tmp/heart-solid-dynamics-result.json /tmp/heart-solid-dynamics-audit.json
```

The output files must not already exist. This manufactured structural step
is not the upstream pressure-driven problem, a cross-solver comparison, or
clinical validation. The [matching-interface FSI path](hyperelastic-matching-fsi.md)
accepts finite-strain states, and a separate matching-interface circulation
link supports bounded runs and matching-interface checkpoints. A separate
[objective-transfer circulation run](hyperelastic-objective-run.md) supports
finite strain, bounded continuation, retries and checkpoints. Separate
[finite-strain midpoint runs](hyperelastic-objective-midpoint.md) support
pressure-matched circulation, continuation and retries; midpoint checkpoints
remain open. Broader
coupled validation and the upstream unit and pressure-gauge conventions remain open.
