# Quadratic tetrahedral traction plan

Extend the P2/P1 solver with explicitly selected exterior faces carrying
piecewise constant natural traction `(mu grad u - p I)n`. All P2 nodes on
other exterior faces remain velocity constrained, including shared edges.
Integrate a constant traction with the P2 face basis: vertex basis integrals
are zero and edge basis integrals are one third of the triangle area. Reject
selections that do not anchor constant pressure through a free edge degree of
freedom. Retain every continuity equation on the mixed path, omit the pressure
gauge, and compute net P2 boundary flux from the solved face traces. Reject
nonfinite values, incompatible solved flux, budget failures and cancellation
without committing. Preserve the original fully prescribed path.

Check constant pressure and zero flow, and an exact quadratic pressure-driven
channel with both end tractions and prescribed side velocities. Test transient
Stokes and nonlinear modes, absolute pressure, analytical flux, weak
continuity, invalid selections, cancellation and rollback. Retain the prior
P2 manufactured acceptance record unchanged. These tests are synthetic and
do not establish anatomical, realistic no-slip duct, moving-wall or clinical
accuracy.

Also compare a unit-square no-slip duct against its converged analytical
Fourier-series flow rate, using constant pressure traction on the end faces
and zero wall velocity. On 2/3/4 subdivisions require outlet-flow error to
decrease on each refinement and be below 10% on the finest grid, pressure
nodal error below 10% on that grid, and weak-divergence and net-flux checks
to pass. The initialization samples the steady analytic profile and one large
backward-Euler step approximates steady behavior; this is still a synthetic
straight duct, not an anatomical or clinical validation.
Independently reconstruct momentum including face loads and all continuity
equations with 8-point quadrature, requiring normalized momentum residual
<=1e-9 and weak divergence <=1e-10 m³/s. Check that 8/12-point volume
metrics agree within 1e-8 and 81/121-term analytical flow rates agree within
1e-7 relative. Bound each process to 120 s, 2 GiB RSS and 256 MiB output with
2 GiB disk headroom.

The 81/121-term analytical flow check was observed to fail: their relative
difference is 4.88e-7, above the predeclared 1e-7 limit. Preserve that failure.
As a separate follow-up, compare 321/481 terms to 1e-7 relative and use the
481-term value to report flow error; this cannot change the original verdict.
