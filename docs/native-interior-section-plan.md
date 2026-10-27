# Native P1 interior-section observations

Add a reusable CPU section primitive to `hemo-fields` for SI P1 nodal
velocity and pressure on an admitted tetrahedral mesh. The caller supplies a
plane, unit normal, strict positive distance tolerance, an explicit bounded
set of intersected cell IDs, and a cancellation callback. For each selected
tetrahedron, intersect its six edges with the plane, reject vertices within
the tolerance or non-crossing cells, and form a triangle or convex quad.
Reject duplicate or invalid cell IDs and nonmanifold shared section edges;
bound the number of selected cells. Keep a borrow of the original mesh so
field identity is explicit.

Compute exact P1 surface area, signed flow along the caller's normal, mean
supplied pressure, and exact P1 pressure-flow power. A paired comparison
computes velocity relative L2 and mean-free pressure relative L2 with exact P1
quadratic integration and centered pressure, rejecting zero or nonfinite
reference norms. Inputs and outputs are SI. Empty, nonfinite, overflow,
cancelled or ambiguous cases return an error atomically.

The explicit cell list is a caller-owned selection: this primitive will not
find cells, clip a disk, certify a complete or connected section, create a
closed subdomain, prove nonintersection of nonadjacent tetrahedra, or infer
anatomical labels, units or time. Returning an observation is not solver or
clinical validation. Keep it separate from existing port APIs and production
simulation coupling.

Test a single cut tetrahedron and an independently known rectangular section
over a tetrahedral grid. Exercise triangle and quadrilateral cuts, exact
constant and affine pressure/velocity integrals and pressure power, paired
quadratic norms and gauge shift, normal reversal, section edge counts,
duplicate/out-of-range/noncrossing/tangent cells, malformed input, overflow,
resource limits and cancellation. Check Rust formatting, focused tests and
clippy with the existing supported toolchain. The existing public-case
research scripts and failed periodicity gates remain unchanged; native
integration against that case requires a separate provenance-controlled test.
