# Seed-selected connected planar section

For an explicitly supplied plane and crossing seed cell, select the connected
component of plane-crossing cells joined through intersected tetrahedral faces.
Require every vertex of the selected cap to lie strictly within a caller-supplied
disk around the plane origin. Reject a selected component that touches a mesh
vertex within the plane tolerance or escapes the disk; never truncate it through
the interior of a face. Plane contacts on unrelated, unselected components may
remain untouched.

Split only selected cells. Build a graph of the resulting cell pieces connected
through their original shared faces, leaving each selected cap impermeable. If
the two sides of a selected cap remain connected through another path, reject
the nonseparating cut. Return every resulting connected domain, including
unaffected components, with source-cell, vertex and boundary-face provenance,
and explicit paired cap-face indices. Re-admit every output mesh, check cap
pairing and orientation, all per-cell volume/P1 moments, cap area, and the
partition of original boundary areas. Require explicit limits on input face
records, output domains, total vertices and total cells; retain transactional
failure and cooperative cancellation.

Use a synthetic U-shaped connected voxel-tetrahedral mesh where the same plane
crosses two disconnected sections. A seed in one arm must cut only that arm,
retain the other as connected source cells, preserve original boundary area and
P1 integrals, and return matched caps. Test opposite seed, disk rejection,
touching selected vertices, unselected vertex contact, nonseparating topology,
limits, cancellation, determinism and field transfer. Re-run relevant Rust
tests and independent synthetic geometry checks. This does not establish
anatomical identification or validate the unavailable coronary data.
