# Bounded native selection for disk-contained plane sections

Extend the native interior-section workflow with an explicit disk selector.
Given an admitted tetrahedral mesh, plane origin and unit normal in SI, radius
and positive geometric tolerance, scan all cells up to a caller-supplied limit.
For each strictly crossing tetrahedron construct its convex plane polygon.
Select it only if every vertex is safely inside the disk; skip it only if the
whole polygon is safely outside. Reject a polygon intersecting, straddling or
touching the disk rim. A plane-near vertex whose tetrahedron's projected
bounding box could reach the disk is ambiguous and must also be rejected.
Nonfinite geometry, invalid parameters, resource excess or cancellation fail
atomically. An empty selection is allowed; `InteriorSection::new` still rejects
an empty section.

The selector does not cut polygons at the disk edge or establish anatomical
identity, a connected loop, mesh nonintersection or a closed subdomain.
Document that disk completeness is relative to the admitted tetrahedra and
the strict tolerance; the existing section topology and caller's boundary-loop
audit remain separate checks.

Test full containment, complete exclusion, rim straddling, a disk enclosed by
a polygon, reversed normal, plane-near vertices inside and outside the disk,
invalid parameters, scan and selection limits, and mid-scan cancellation.
On the already observed public case, compare both selected cell sets exactly
against the saved 1,497 and 2,083 cells from the prior independent Python
cut reconstruction. Use the same fixed centers, normals, assumed 0.01 length
scale and source-coordinate radius, with `1e-10` source-coordinate tolerance.
Compare native section polygon and edge counts, areas and all three field
observations with the earlier native replay; any discrepancy fails the replay.
The old scientific endpoint gates, source-unit and timestamp uncertainty, and
unopened evaluation assets remain unchanged. Use <=5 GiB RSS and <=300 s per
real-case process, <=32 MiB retained output, >=8 MiB workspace, offline builds,
and one BLAS thread. This is not a GPU, patient, clinical or full solver test.
