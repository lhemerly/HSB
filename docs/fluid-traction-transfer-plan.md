# Admitted fluid traction transfer: verification plan

Connect a fixed-reference fluid field to the existing work-conjugate surface
transfer. A selected fluid boundary face uses the three equal-weight interior
triangle quadrature points with barycentric permutations of `(2/3, 1/6, 1/6)`.
Each point maps to a caller-selected *actual admitted structural boundary face*
and barycentric weights in that face's vertex order. Reject duplicate fluid
faces, invalid faces and weights, incompatible normal orientation, mismatched
reference points, missing pressure, wrong fluid-mesh identity and overflow.
Bind both immutable admitted meshes to the operator; require opposite outward
normals above a caller-specified cosine threshold.

For each fluid quadrature point interpolate the **same nodal pressure supplied
to field evaluation**, and use that face's owning-cell P1 velocity gradient and
viscosity. The force on the structure is `-σ n_fluid * area / 3` with
`σ = -p I + μ(grad u + grad uᵀ)`. This includes the normal viscous stress,
not just wall shear. The caller supplies a pressure reference compatible with
the structural model. Use the transpose mapping for nodal forces and the
original mapping for velocities; no extra sign change is applied. The pressure
interpolation requires retaining the three face vertex pressures with the
evaluated boundary field. Reject absent pressure rather than assuming zero.

Before execution, verify on separately admitted tetrahedra sharing a planar
face with opposite normals: (1) constant and affine pressure, an affine velocity
field with nonzero tangential *and normal* viscous stress, and exact integrated
P1 triangular nodal forces calculated independently using barycentric moments;
(2) total force, moment, and velocity-power equality within `1e-12` scaled
absolute tolerance; (3) transferred nodal loads produce the same elastic
response as independently assembled forces; (4) reject wrong mesh identity,
opposite orientation failure, invalid or duplicate faces, missing pressure and
misaligned points. Repeat the test under reversed fluid face ordering, use
both Rust 1.88 and installed default Rust for focused checks and strict Clippy.

For a face whose quadrature samples cross structural element boundaries,
three-point quadrature need not integrate the resulting piecewise mapping
exactly. This test establishes the declared shared planar P1 case only, not
general mesh-to-mesh integration, moving-domain accounting, coupled dynamics,
anatomical mapping, convergence or clinical validity.
