# Work-conjugate surface transfer

`hemo_coupling::surface_transfer` provides a reference-configuration mapping
from structural vertices to caller-specified sample points. Every sample has
three structural vertex indices and nonnegative barycentric weights. Its
kinematic map is `u_sample = H u_structure`, and its force map is
`f_structure = Hᵀ f_sample`. Thus their discrete virtual work is equal up to
floating-point rounding, including for non-affine nodal displacements. With
partition-of-unity weights, resultant force is preserved. The transferred
vectors must be **integrated forces acting on the structure**, in newtons; if
they represent forces on the fluid, the caller must reverse their sign. No
traction, surface-normal, area or quadrature conversion is implicit.

Inputs use a shared SI reference coordinate frame. Construction checks finite
coordinates, triangle conditioning, indices, weights and each sample's
distance to its interpolated position. The caller specifies the maximum
acceptable gap and can inspect the actual maximum. Coincident points preserve
moment up to rounding; with nonzero gaps, the resultant moment discrepancy is
bounded by the sum of each gap times its corresponding force magnitude, plus
rounding. A tolerance that is too large can therefore admit a physically poor
mapping; this component does not choose it on the user's behalf.

The mapping is immutable, with bounded allocation and explicit failure on
nonfinite inputs or arithmetic overflow. It does not establish that a triangle
is actually on the structural boundary, that samples cover the whole intended
interface, or that corresponding geometry belongs to the same case revision.
The caller must validate topology and provenance and rebuild the operator when
the reference geometry or sample locations change. There is no automatic
projection, kinematic update or geometric-conservation law.

The [fixed verification plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/interface-transfer-plan.md) passes the synthetic
nonmatching-surface, force, moment, virtual-work, gap and invalid-input checks.
An additional tetrahedral test compares a transferred centroid quadrature load
against the existing elasticity solver's constant face-traction assembly;
nodal loads, displacements, reactions and strain energy agree at the declared
tolerances. The complete `hemo-coupling` default-feature test suite and strict
Clippy passed with Rust 1.88 and the installed Rust 1.95, as did formatting.
Pressure-channel feature results are recorded separately in the
[check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/interface-transfer-checks.json).

This is an interface building block and static mechanics integration test, not
an evolving fluid–structure simulation. Moving-wall flow, interface normals
and traction evaluation, moving-domain volume accounting, temporal energy
balance, atomic coupled advancement, anatomical mapping and independent
physical validation remain outstanding.

The opt-in [fluid traction bridge](fluid-traction-transfer.md) subsequently
adds a fixed-reference route from evaluated pressure and viscous stress on
admitted fluid faces to admitted structural faces. The moving-domain and
general nonmatching-integration limitations remain.
