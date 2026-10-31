# Bounded tetrahedral transient Stokes reference

Implement backward-Euler unsteady incompressible Stokes on an admitted SI
tetrahedral mesh, with continuous P1 velocity and pressure, full prescribed
velocity on the exterior, a pinned pressure gauge, and residual-based
pressure-gradient stabilization. Per element use consistent P1 mass, scalar
velocity-gradient viscosity and the P1 strong momentum residual in the
pressure test; the P1 element Laplacian is zero in its interior. The caller
supplies nodal body force and prescribed boundary velocity at the endpoint.
Validate connectedness, finite values, explicit velocity-flux compatibility,
work limits, pressure gauge and an independently recomputed algebraic residual;
return a separate state only after the whole trial succeeds. Use bounded dense
CPU linear algebra as an initial reference, not a scalable production or GPU
solver. Record stabilization parameter and weak/divergence residuals; do not
interpret them as exact local conservation.

Test rest, exact manufactured affine divergence-free velocity and linear
pressure with matching force, independently assembled dense equations, and a
nontrivial transient analytic problem on multiple mesh resolutions if resource
limits allow. Test pressure gauge, nonzero flow boundary compatibility,
cancellation, shape/finite checks, residual and work-limit failure, and
transactional replay. The solver has no advective inertia, moving boundary,
traction outlet, circulation coupling or validation against anatomy. The
stabilized equal-order formulation must not be claimed pressure-robust or
accurate for arbitrary meshes without independent evidence.

For an initial non-affine manufactured test, before observing results use the
unit cube with `u = (a sin(pi*y) sin(pi*z), 0, 0)`, `p = 0.4x - 0.2y +
0.1z`, zero initial velocity, `a = 1-exp(-0.1)`, density 2, viscosity 0.3,
and dt 0.1 s. The forcing uses the exact backward-Euler amplitude difference
and continuous viscous Laplacian; prescribe the exact velocity at every
boundary vertex and gauge pressure at the origin. Use 2, 3 and 4 subdivisions
per axis, with exact nodal field errors normalized by the exact velocity and
pressure nodal L2 norms. Fix gates before execution: both errors strictly
decrease with refinement, and finest velocity <=0.30 and pressure <=0.50.
Report cell and weak divergence and algebraic residual; these are not an exact
pointwise incompressibility claim. Independently rebuild the element integrals,
constraints and scaled solve from saved vertices, cells and boundary data, and
compare all velocity and pressure DOFs <=1e-8 absolute. Preserve all cases
and failures; limits are 120 s and 2 GiB RSS per process, 256 MiB output and
2 GiB free disk. The bounded single-step manufactured case is not a general
unsteady or anatomical verification.
