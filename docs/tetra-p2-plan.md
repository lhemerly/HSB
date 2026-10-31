# Quadratic tetrahedral velocity experiment plan

Implement a separate bounded P2/P1 tetrahedral mixed finite-element solver,
with shared midpoint velocity degrees of freedom on each mesh edge and P1
pressure. Assemble transient mass, vector-Laplacian viscosity, incompressible
pressure coupling and full P2 lagged convection using sufficiently accurate
tetrahedral quadrature. Support a bounded Picard nonlinear endpoint solve,
retain old P2 velocity for the time derivative, use explicit full-boundary
P2 velocities and one pressure gauge, and solve the sparse system with checked
residual, work and cancellation limits. Enforce compatible integrated P2
boundary flux and rollback on failure. This is a separate experimental path;
the MINI and its failed acceptance verdicts remain unchanged.

First test rest, analytic affine and quadratic manufactured fields, sparse
resource limits, continuity, multiple steps and cancellation. Then use the
same non-affine nonlinear manufactured case and unchanged pressure criterion:
on 4/5/6 grids require full-volume velocity and pressure errors to decrease,
the finest pressure error <=0.50, independent uncondensed nonlinear
momentum residual <=1e-9 relative, weak divergence <=1e-10 m³/s and 8/12
volume quadrature agreement <=1e-8. Audit prior failed MINI verdict separately.
Use bounded 120 s / 2 GiB RSS / 256 MiB output per process with 2 GiB disk
headroom. A reused synthetic case does not establish clinical, open-boundary,
moving-wall or multiscale acceptance.
