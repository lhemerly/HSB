# Tetrahedral MINI transient Stokes comparison

The original equal-order, pressure-residual-stabilized P1/P1 result failed its
fixed pressure-refinement gate. Test a separate, opt-in mixed MINI formulation:
continuous P1 pressure, continuous P1 velocity enriched by one normalized
quartic bubble per tetrahedron and velocity component, with element bubbles
statically condensed and then recovered. The bubble's prior velocity is part of
the state and participates in the next consistent-mass step. Use the same
backward-Euler momentum equation, exact tetrahedral polynomial integrals, full
velocity Dirichlet boundary, one gauge and solver/transaction limits. Preserve
the default equal-order path and its failed result. A MINI element is a known
stable pairing for Stokes under appropriate mesh assumptions; the literature
does not validate this particular implementation, transient scaling, or mesh.

Before observing MINI results, reuse the same manufactured 2/3/4 subdivision
case, density, viscosity, dt, boundary, force, gauge and fixed limits: velocity
and pressure relative nodal L2 errors must strictly decrease on every grid;
finest errors <=0.30 and <=0.50. Independently assemble the *uncondensed*
velocity/pressure/bubble system with simplex polynomial integration and
compare all nodal and recovered bubble unknowns within 1e-8 absolute. Verify
weak continuity including the recovered bubble, finite conditions, mass and
clock, exact affine case, gauge, replay, boundary and cancellation rejection.
On the original setup, replay the old equal-order 2-grid result exactly.
Record all outcomes and gates, use 120 s, 2 GiB RSS and 256 MiB output per
process with 2 GiB free space. This is an exploratory experiment on previously
seen synthetic data, not validation of convection, anatomical geometries,
scalability, GPU, clinical accuracy or general stability.

For the fixed audit, require maximum absolute weak nodal divergence including
bubble contributions <=1e-10 m³/s; the reported MINI cell-divergence value is
an analytical upper bound, not an attained maximum. Compare all uncondensed
unknowns to <=1e-8 absolute, as stated above.

Before running an additional audit, replay a second step on the N=2 case with
unchanged boundary and forcing. Include the first step's recovered bubbles in
the uncondensed reference mass terms; require all second-step unknowns to agree
within 1e-8 and weak nodal divergence <=1e-10 m³/s. This checks state handling
rather than changing the original one-step scientific comparison.
