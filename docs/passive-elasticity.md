# Static passive elasticity component

This local research component implements homogeneous isotropic small-strain,
static linear elasticity on an admitted tetrahedral mesh. It uses P1 displacement
fields in the fixed reference geometry and the standard
[linear elasticity constitutive equations](https://olddocs.fenicsproject.org/dolfin/dev/python/demos/elastodynamics/demo_elastodynamics.py.html).
Lengths and displacements are in metres, stress and traction in pascals, force
in newtons, and strain energy in joules. Reference-face tractions are explicit
global vectors; the solver does not infer pressure direction or fluid loading.

The matrix-free solver applies prescribed displacement components exactly,
checks that each face-connected component has its rigid modes constrained, and
uses Jacobi-preconditioned conjugate gradients. A fresh free-degree residual is
checked before returning the solution. It reports per-cell strain and stress,
constrained reactions and energy. Mesh, iteration, operator-work and maximum
strain limits, cancellation and invalid-input checks bound or reject unsupported
work. The maximum permitted small strain is at most 0.05. The displacement-based
element may lock near incompressibility; Poisson ratios above 0.49 are rejected.

The fixed [verification plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/passive-elasticity-plan.md) was tested with a
separate NumPy calculation of geometry, strain, stress, reactions and energy,
and analytical unit-cube solutions. All declared checks passed:

| Case | Largest nodal displacement error | Largest cell stress error | Free residual | Energy |
| --- | ---: | ---: | ---: | ---: |
| Tension, 2 subdivisions | 4.31e-13 m | 6.86e-7 Pa | 3.32e-7 N | 0.499999999999947 J |
| Tension, 4 subdivisions | 3.27e-13 m | 8.06e-7 Pa | 2.67e-7 N | 0.500000000000000 J |
| Prescribed shear, 2 subdivisions | 1.08e-19 m | 2.92e-13 Pa | 2.23e-13 N | 0.192307692307693 J |

Force balance, reactions, virtual work, boundary geometry and reported fields
also passed the fixed checks. Tests cover a rigid rotation, zero load,
nonzero prescribed displacements, disconnected and underconstrained bodies,
invalid inputs, cancellation, strain and work limits. Rust 1.88 and 1.99 tests
and strict Clippy, formatting and a workspace check passed under the recorded
resource limits. See the [numerical evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/passive-elasticity.json)
and [build evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/passive-elasticity-build.json); the raw fixtures,
source snapshots and logs are in `data/passive-elasticity-v4` and
`data/passive-elasticity-build-v2` locally. The first audit attempt
(`data/passive-elasticity-v1`) produced numerical fixtures but failed to write
its report because of a NumPy boolean serialization error. The first recorded
build check failed Rust 1.88 Clippy; the warnings were fixed and the checks rerun.

This is synthetic component verification, not tissue calibration, nonlinear
mechanics, myocardial activation, dynamic mechanics, moving walls, fluid–structure
interaction, clinical validation or general anatomical acceptance. The original
3D flow pressure-refinement gate remains failed. The component and its evidence
are local work after the prior private GitHub checkpoint.

A subsequent [non-affine manufactured-solution refinement](passive-elasticity-refinement.md)
found a failed coarse-grid displacement-order gate and a separately passing
finer-grid trend. These results do not replace the affine patch evidence or
reclassify the failed gate.
