# Fixed-reference fluid traction transfer

The opt-in `surface-traction` feature connects evaluated tetrahedral fluid
fields to the [work-conjugate surface map](interface-transfer.md). The caller
selects fluid boundary faces and maps three quadrature points per face to
actual admitted structural boundary faces. The operator holds references to
both meshes, checks the fluid field's mesh identity, checks point-to-surface
gaps, and requires outward normals to oppose within a caller-chosen limit.
The caller still owns surface coverage, correspondence quality, case identity,
pressure reference and the choice of structural mesh passed to the solid solver.

`VolumeFields` now retains the supplied face-vertex pressures in boundary-face
vertex order. Missing pressure is rejected. For a fluid outward normal `n`, the
bridge computes the **fluid-on-structure** traction `-σn`, with
`σ = -p I + μ(∇u + ∇uᵀ)`, and multiplies by each quadrature weight. Pressure,
tangential viscous stress and normal viscous stress are included; the caller
must ensure that pressure's reference is compatible with the structural model.
The bridge applies no additional sign flip. Transposed interpolation transfers
the resulting forces to structural nodes. Kinematics map in the opposite
direction with the same operator, preserving discrete interface virtual power
up to floating-point rounding.

The [predeclared verification](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/fluid-traction-transfer-plan.md) passes on two
tetrahedra sharing a planar interface. Constant and affine pressure and an
affine fluid velocity with tangential and normal viscous stresses agree with
independent exact triangular integrals. The tests check total force, moment,
velocity power, elastic displacement and energy, and repeat with reordered
fluid vertices. They also exercise absent pressure, wrong mesh identity,
incorrect normals, duplicate/invalid faces, bad correspondence and
cancellation. The three-point triangle rule is degree-two accurate for a
single smooth P1-to-P1 mapping; see the [quadrature rule catalog](https://people.math.sc.edu/Burkardt/datasets/quadrature_rules_tri/quadrature_rules_tri.html).
The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fluid-traction-transfer-checks.json) records the
toolchains, commands, selected source hashes and logs. An initial Rust 1.88
Clippy run caught an unnecessary test allocation; it was fixed before the final
checks.

For the original per-fluid-face rule, if a triangle crosses structural element boundaries, the mapped basis is
piecewise and this three-point rule is **not** guaranteed to integrate the
interface correctly. A subsequent [coplanar overlap builder](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coplanar-interface-overlap.md)
subdivides such intersections for fixed near-planar patches; general curved
surface intersection and convergence studies remain necessary. This component also does not
advance either domain, update the mapping after deformation, enforce
moving-domain mass conservation, or prove temporal energy stability. It is
not anatomical or clinical validation.
