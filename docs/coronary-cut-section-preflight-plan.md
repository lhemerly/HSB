# Coronary cut-section geometry preflight

Investigate candidate inlet cross-sections for the already admitted public
`0066_H_CORO_H` development volume. A [public comparison](https://github.com/Andrew-Keenlyside/zvCFD/blob/442e01d2e065a37c477b354ddb973c97afaa6347/benchmarks/simvascular/vmrcase.py)
describes candidate LAD and RCA path-plane locations of 1.80 and 0.95 source
coordinate units along their respective saved paths, with selection radii 0.45
and 0.38. Use those values as a fixed lead, not an independently verified
anatomical definition or validation of that comparison. Source units and
absolute timestamps remain unverified.

Read the two project path files from the already acquired ZIP. Reconstruct each
path point by cumulative polyline arc length and linearly interpolate the cut
center; use its symmetric +/-0.05 arc-length chord as unit normal, preserving
the cited geometric definition. Intersect each infinite plane with *all* faces
of the admitted tetrahedral volume boundary. Use original mesh edges to join
triangle-plane segments; reject vertices coincident with the plane, degenerate
segments, ambiguous triangle intersections, and any graph vertex with degree
other than two. Enumerate every disjoint closed loop and compute area, perimeter,
face labels, and minimum/maximum distance from the cut center in the plane.
Retain a candidate only if exactly one loop intersects or encloses the selection
disk and that loop lies entirely within the disk; reject otherwise. Report all
loops and selection results, rather than silently choosing a favorable one.

Independently reconstruct cut frames and section segment endpoints, loop
topology and area using a separately implemented scalar triangle-edge and
projected shoelace calculation. Compare all selected loop edges and metrics at
`1e-9` source-coordinate tolerance. Add synthetic tests for one and multiple
loops, partial disk intersection, coplanar vertices, broken adjacency and
orientation reversal. Verify source hashes and the earlier volume/boundary
admission. Preserve failing results, source snapshots and resource use.
Use <=2 GiB, <=180 s per process, <=16 MiB retained and one BLAS thread.

This preflight does not clip tetrahedra, construct a closed subdomain or new
inlet surface, validate actual branch identity, reassign failed periodicity
gates, certify physical units or timestamps, or open reserved evaluation cases.
