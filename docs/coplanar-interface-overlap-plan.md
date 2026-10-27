# Coplanar nonmatching interface integration: fixed plan

Add a bounded, opt-in overlap builder for two explicitly selected boundary
patches of admitted tetrahedral meshes. It projects both patches into one
reference plane, clips each fluid triangle against each structural triangle,
triangulates the convex intersections and uses three-point degree-two
quadrature on each intersection triangle. It creates fluid and structural
barycentric coordinates from the same points and passes the resulting mapping
to the existing work-conjugate traction transfer. No automatic anatomical
patch selection or moving geometry is implied.

Require finite positive length tolerance, a bounded relative area tolerance,
opposing normals, near-coplanar coordinates, unique admitted face identities,
nondegenerate projected faces and positive representable areas. Reject
positive-area overlaps *within either selected patch* beyond the declared area
tolerance. Independently compare the accumulated overlap area with every
fluid and structural face area; reject missing or multiply-covered area beyond
the tolerance. Bound face-pair checks, generated quadrature samples and work;
check cancellation and fail without a partial mapping. Record actual maximum
coverage error and maximum reference gap. This is floating-point geometry;
tolerances are explicit and do not prove exact topology or anatomy.

Before running results, test two unit-square patches with opposite diagonals
and different P1 meshes. Apply constant and affine pressure plus affine
velocity with both shear and normal viscous traction. Compare structural nodal
loads against independent exact P1 integrals on each structural triangle,
not against the implementation's overlap quadrature. Require `1e-12` absolute
force, moment and virtual-power differences. Check order/winding invariance,
both-patch coverage, expected overlap area and reference-gap metrics. Reject
an omitted face, duplicate face, disjoint/out-of-plane patch, wrong normal,
too-small work budget and cancellation. Compare elastic responses to the
independent nodal forces. Verify unchanged pre-existing matching-interface
tests, combined pressure-channel feature tests and strict Clippy on Rust 1.88
and the installed default toolchain.

Only planar, stationary synthetic interfaces are in scope. Nonplanar surface
intersection, broad-phase scalability, temporal conservation, moving walls,
clinical accuracy and general FSI remain unverified.
