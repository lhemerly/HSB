# Experimental finite-strain solid mechanics

`hemo-mechanics::hyperelastic` implements an isotropic neo-Hookean material
with the Miehe-1994 volumetric penalty on P1 tetrahedra. For deformation
gradient `F`, `J = det(F) > 0`, shear modulus `mu` and bulk modulus `kappa`,
the reference-volume energy is

```text
W(F) = (mu / 2) * (J^(-2/3) * (F:F) - 3) + kappa * (J - ln(J) - 1).
```

This matches the energy definitions in the upstream svMultiPhysics tests for
[neo-Hookean](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/tests/unitTests/material_model_tests/test_material_neohookean.h)
and [Miehe volumetric penalty](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/tests/unitTests/material_model_tests/test_material_miehe_94_volumetric_penalty.h).
It does not establish agreement with an upstream solver run. Young's modulus
and Poisson ratio determine `mu` and `kappa`; the bounded displacement-based
model accepts `-1 < nu <= 0.49` and can lock near incompressibility.

The library evaluates energy, first Piola stress, assembled internal nodal
forces, and the analytic directional tangent. It rejects invalid parameters,
inverted or insufficiently positive cell Jacobians, non-finite values, work
limits and cooperative cancellation. The static solver applies prescribed
displacement components and fixed nodal loads using bounded Newton iterations,
matrix-free conjugate gradients and residual-reducing backtracking. It returns
only after a fresh free-degree residual satisfies the requested tolerance.
Nonpositive tangent curvature, failed line search and exhausted budgets are
errors; this is not a general buckling solver.

Tests check analytical isotropic dilation and uniaxial loading, material
objectivity under rotation, energy-to-stress and stress-to-tangent finite
differences, tangent symmetry, assembled force/energy consistency, invalid
inputs and a nonlinear static solve. A separate
[pipe-geometry affine patch](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-solid-patch.md) passes both native
and independent field reassembly checks. A separate [finite-strain dynamic
state](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/hyperelastic-dynamics.md) supports bounded Newmark trials and a
[standalone matching-interface FSI path](hyperelastic-matching-fsi.md).
Finite-strain matching and fixed-reference mortar circulation runs support
checkpoints; [objective-interface circulation runs](hyperelastic-objective-run.md)
retain history between steps and support bounded continuation, retries and
checkpoints. Separate [finite-strain objective midpoint runs](hyperelastic-objective-midpoint.md)
support pressure-matched circulation, bounded continuation, retries and
checkpoints. No patient-specific or clinical accuracy is claimed.
