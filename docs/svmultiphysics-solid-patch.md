# Finite-strain patch on the prepared pipe solid

The [fixed plan](svmultiphysics-solid-patch-plan.md) applies an affine
deformation to the boundary of the prepared 7,680-tetrahedron solid pipe.
The interior starts at zero displacement; constant first Piola stress gives
an exact affine P1 equilibrium. Young's modulus is `1e6 Pa` and Poisson ratio
is `0.3`. One source coordinate unit is treated as one metre **only for this
synthetic check**. It is not the upstream FSI case or an established unit
conversion.

The native solve passed all fixed checks in six Newton iterations and 128 total
linear iterations. Maximum displacement component error was `5.56e-17 m`, the
reported free residual was `2.41e-10 N`, and energy differed from direct
evaluation of the affine field by `3.74e-15` relative. See the
[solver report](evidence/svmultiphysics-solid-patch-result.json).

An [independent NumPy audit](evidence/svmultiphysics-solid-patch-audit.json)
reconstructed element deformation gradients, stress, energy, forces and
boundary reactions from the [saved fields](evidence/svmultiphysics-solid-patch-fields.json.gz).
Its free residual was `2.37e-10 N`; maximum force discrepancy was `1.58e-11 N`,
and energy differed by `2.18e-13` relative. The audit rejected separately
corrupted displacement, internal-force and reaction fields. A first run with
the plan frozen was followed by a byte-identical result from a rerun that
added field output; the independent auditor was frozen before that rerun.

To repeat after preparing `/tmp/heart-sv-pipe-tetra` as described in the
[conversion guide](svmultiphysics-pipe-conversion.md):

```sh
cargo run --release -p hemo-mechanics --example svmultiphysics_solid_patch --locked -- /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-solid-result.json /tmp/heart-solid-fields.json
python3 scripts/audit_svmultiphysics_solid_patch.py /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json /tmp/heart-solid-fields.json /tmp/heart-solid-result.json /tmp/heart-solid-audit.json
```

Output files must not already exist. This verifies a static affine patch on
one geometry; it does not validate nonlinear dynamic coupling, non-affine
structural convergence, pressure-driven flow, physical units, or clinical
predictions. The existing FSI solver still uses small-strain structural
dynamics, and the upstream nonlinear FSI solution has not been reproduced.
