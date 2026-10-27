# Voxel resolution and fluid-link geometry: fixed study plan

The binary voxel solver streams across a D3Q19 link whenever both endpoint
centers are fluid, without checking the segment between them. Add a read-only,
bounded geometric audit of these links against the exact source boundary. Visit
each undirected, non-wrapping link once using nine canonical offsets; retain
explicit periodic-wrap observations instead of tracing a misleading long
segment. Distinguish no detected surface hit, possible near-parallel overlap,
endpoint contact and other surface intersection. Do not interpret a clear query
as an exact-predicate or physiological guarantee. Bound surface size, hit count,
link count, per-link and cumulative traversal work; check cancellation and leave
the solver and input mesh unchanged.

Verify a convex cube against analytic expectations, a pair of separated boxes
whose adjacent fluid centers have a gap, a boundary-point endpoint, periodic
wraps, resource limits and cancellation. Independently enumerate each link and
compare crossing outcomes against an analytic box oracle on all synthetic links.
Check canonical offsets against solver directions and verify source arrays remain
unchanged. Run focused tests and strict Clippy on Rust 1.88/default.

Run a geometry-only resolution study on the already observed public coronary
mesh, 48³, 72³, 96³ and 144³, with the same one-voxel collar and unverified
0.01 m/source-unit scale. Reuse exact source node IDs to transfer labels; verify
all source hashes and every face key. For every resolution report fluid count,
volume error, components from all in-grid D3Q19 fluid links, components using
only clear non-wrapping links, surface-intersecting/uncertain/periodic counts,
counts and absence of each original port label, work, time, resources and hashes.
The clear graph is a conservative numerical diagnostic, not proof of physical
connectivity; do not modify the solver mask or infer physiological boundaries.

Predeclare independent checks: fixed-seed sample clear and non-clear fluid links
and boundary links from every grid against vectorized all-triangle intersection;
recompute graph enumeration and components from saved compact link records. Audit
at least 12 fluid links and 12 boundary links per grid where those classes exist,
including every available non-clear class, with all source faces. Preserve audit
limits and report sample sizes, differences and missing classes. Replay 48³
boundary result against the existing frozen mask and counts. Record an incomplete
or failed run, preserving outputs; do not loosen limits in response.

Cap each grid run at 180 seconds, 6 GiB address space, 100 MiB per output file,
50 million center candidates, 250,000 source faces, 2 million boundary links,
2 million fluid links, 100,000 work per query, 150 million work per trace and
64 hits per query. Use a fresh output directory, preserve source hashes and
measure peak RSS and wall time. No independent patient, temporal, flow, 3D
accuracy, clinical or new GPU performance claim is made. Retain raw data locally.
