# Tetrahedral ALE geometry and fluid plan

For a linearly moving, topology-preserving tetrahedral mesh, validate positive
oriented Jacobian throughout the entire interval, including interior extrema
of the cubic determinant; reject invalid or under-resolved motion, limits and
cancellation. Construct the endpoint geometry with the existing admission
checks. Compute swept boundary volume using two-point time quadrature of the
moving face area vectors and nodal mesh velocity, and independently compare
it with the endpoint minus initial mesh volume. This local certificate does
not prove absence of nonadjacent cell intersections.

Add an explicit P2 ALE trial on an endpoint model. The old field is supplied
at corresponding P2 nodes, and mesh velocity is an explicit P2 field. Keep
the old field in the time derivative; use `u_advecting - w_mesh` for lagged or
nonlinear convection and `-w_mesh` for Stokes. Preserve existing fixed-mesh
paths. For a linearly moving P1 mesh, validate the P2 mesh-velocity values at
vertices and shared edge midpoints. Check a translating constant field, a
volume-preserving moving shear with no slip, an expanding open-boundary case,
the geometric volume identity, intermediate inversion rejection, failure
rollback, and fixed-mesh replay. These are kinematic synthetic checks, not
two-way FSI, patient motion or clinical validation.

Independently reconstruct the expanding-case ALE momentum equations with
quadrature, including all traction loads, and require normalized momentum
residual <=1e-9, weak divergence <=1e-10 m³/s, maximum analytic velocity and
pressure error <=1e-8, swept-volume mismatch <=1e-12 m³ and the independently
integrated endpoint relative-flux ledger <=1e-10 m³. Preserve prior P2 and
multiscale results. Bound each process to 120 s, 2 GiB RSS and 256 MiB output
with 2 GiB disk headroom.
