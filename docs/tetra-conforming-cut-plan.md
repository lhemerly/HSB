# Conforming planar cut of a tetrahedral mesh

Build two new tetrahedral domains from one plane, retaining the input mesh and
explicit source correspondence. Reject a plane within the requested tolerance
of any input vertex. Use global original-edge identities and canonical edge
intersections; triangulate every clipped face by a fan rooted at its least
global vertex key, so both incident cells select the same diagonal. Cone each
crossed convex piece's boundary triangles to its interior vertex. Copy uncut
cells. Record each output cell's source cell and each output vertex's original
vertex, edge interpolation or source-cell barycentric weights, plus explicit
cap boundary-face IDs. Admit both results with the existing tetrahedral mesh
validator. Check each split cell's volume and all four P1 moment integrals
against the existing split-cell calculation; fail atomically on mismatch,
degeneracy, invalid topology, cancellation or resource limits.

Synthetic acceptance requires one-versus-three and two-versus-two cuts,
adjacent cells with reversed local order, matching cap triangulations on the
two domains, conservation of volume and affine fields, parent and vertex
correspondence, deterministic output, and rejection of touching planes,
insufficient limits and cancellation. Test both supported Rust toolchains and
run geometry-crate tests. These are software and geometric checks; they do not
establish nonintersection of nonadjacent source cells, anatomical labels,
clinical validity or acceptance on the unavailable public coronary input.
