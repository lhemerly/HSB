# Bounded tetrahedral-to-voxel center mapping

Create an isolated geometry component mapping an admitted SI tetrahedral mesh to
an explicitly specified axis-aligned uniform Cartesian lattice. The origin is a
cell corner, cell centers are origin plus `(i+0.5)*spacing`, and storage is
x-fastest, y, z. A voxel is fluid when its center is contained by at least one
source tetrahedron under a caller-specified dimensionless barycentric tolerance.
Retain one deterministic source cell and its barycentric coordinates for each
fluid center, allowing bounded interpolation of caller-supplied finite nodal
fields. The mapping borrows the exact immutable mesh. It must not infer a unit
conversion, pressure boundary, moving wall or clinical anatomy.

Enumerate candidate centers with conservative expanded tetrahedron bounding
boxes; use the admitted cell's P1 basis gradients for barycentrics. If multiple
cells contain a center only on a shared/tolerance boundary, choose the smallest
source cell index and report ambiguity. Reject two strict interior claims at a
center as evidence of overlap; this is a sampled check, not certification of
nonadjacent nonintersection. Bound voxels, tetrahedra and candidate tests, use
checked arithmetic, validate finite coordinates, tolerance and cell sizes,
reject an empty mask, honor cancellation, and never mutate source data. Report
volume estimates and outer-face fluid counts. Fluid cells on opposite periodic
faces may wrap in the current solver; do not call them physical ports.

Predeclare verification: exact synthetic tetrahedron/cube masks against an
independent barycentric calculation, field interpolation on affine data,
shared-face deterministic ownership, translations, reordered tetrahedra,
invalid/overflowing inputs, resource limits, overlap at a sampled center, and
cancellation. Exercise the returned mask in a bounded actual CPU voxel solver
trial where meaningful; use a stationary zero-flow state and do not claim
clinical flow. Build and test Rust 1.88/default and strict Clippy.

As a development-only geometry study, rasterize the already acquired public
0066_H_CORO_H volume on 24³, 36³ and 48³ grids with one solid-cell collar and
a *declared, unverified* 0.01 m/source-unit scale. Report cell volume estimates,
retained center count, 6-neighbour components, periodic-face occupancy, candidate
work, CPU resources and hashes; audit selected points with independently computed
barycentric solves. Do not inspect or change reserved evaluation cases. The
resolution-limited binary mask can lose narrow branches, alter topology and
close the source caps; it is not an anatomical flow benchmark. Source time and
physical units remain unverified, and prior closure/pressure failures remain.

For the public geometry study, cap the single native process at 180 seconds and
6 GiB address space, 50 million center tests per grid and 100 MiB written output.
Record failed grid mappings and process failures instead of retrying with looser
limits. Source data remain read-only; save output in an exclusive new directory.

The independent public-geometry audit will select six fluid and six solid
centers per grid using a fixed seed and independently search all tetrahedra in
bounded chunks with expanded axis-aligned boxes and separate linear solves.
Recompute the saved fluid barycentrics and source-unit field interpolation,
check all saved mask/owner/field shapes and artifact hashes, and enumerate all
6-neighbour mask components. This sampled audit cannot prove every solid center
or the validity of unobserved branches; report its limited coverage explicitly.

Post-study connectivity addendum: after observing fragmentation under 6-neighbour
connectivity, independently report 18-neighbour connectivity as well, matching
the nonzero D3Q19 streaming offsets when both endpoint cells are fluid. This
additional analysis does not alter the completed mapping, claim anatomical
continuity, validate diagonal links through voxel corners, or relax any gate.
