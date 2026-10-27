# Native-field integration on candidate coronary sections

Use the two previously audited cut planes and the already observed public
development-case mesh and three full-volume witnesses at source steps 10020,
10520 and 11020. This is an exploratory section-level test, not a replacement
for the failed full-volume cycle-closure gate, not independent validation, and
not a closed coronary-domain construction. Preserve unverified unit and time
flags and do not load reserved evaluation assets.

Intersect the tetrahedra with each fixed plane using their original mesh edges.
For every intersecting tetrahedron, build its convex three- or four-vertex
section polygon with exact linear edge interpolation. Keep polygons wholly
inside the specified local disk, and reject any polygon that intersects the
disk but is not wholly inside. Triangulate each polygon and use original
tetrahedral P1 interpolation for velocity and pressure. Require manifold
internal section edges, exact edge-identity agreement with the prior selected
boundary loop, and section area within `1e-9` relative of the independently
audited loop area. These checks do not rule out nonadjacent tetrahedron overlap.

For each witness integrate velocity dot the supplied downstream path normal,
and surface-mean pressure. Integrate squared P1 velocity and mean-free pressure
exactly on section triangles. Report endpoint velocity and mean-free pressure
relative L2 with the same <=1% limits as the earlier full-volume comparison;
zero or nonfinite denominators fail. Also compare each signed cut flux to the
sum of the source-labeled LAD+LCX or RCA outlet fluxes at the same step, with
absolute discrepancy normalized by the maximum of the cut-flow magnitude and
sum of outlet absolute flows, requiring <=1% at each witness. Those source
labels and normals are not independently confirmed anatomical territories;
matching these gates is necessary evidence only, not anatomical identity,
subdomain mass conservation, reference admission or clinical accuracy.

Independently rebuild every selected polygon from the saved cell and mesh-edge
identities, interpolate fields and integrate with a different triangulation
and exact P1 quadratic formulas. Recheck the selected loop topology and
input/source hashes, all reported quantities and gates. Test exact affine
fields, normal reversal, a quadrilateral section, disk crossing and malformed
or zero-norm data. Retain failed cases and outputs; use one BLAS thread, <=2 GiB
and <=180 s per process, <=16 MiB retained and >=8 MiB free workspace.
