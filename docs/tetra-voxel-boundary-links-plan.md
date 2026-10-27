# Trace voxel boundary links to labeled tetrahedral surfaces

Build a bounded, read-only mapping from the existing tetrahedral center mask's
fluid-to-solid D3Q19 neighbor links to the source mesh's explicitly labeled
boundary triangles. This is geometric provenance only: it does not implement
inlet/outlet pressure, velocity, flux, moving-wall or physiological conditions.

Add a bounded finite-segment surface query that returns face IDs and segment
fractions, preserves coincident hits and reports possible coplanarity instead of
silently choosing a label. Bound surface size, per-query and cumulative traversal
work, hit counts and link counts; reject invalid input and honor cancellation.
For each link, classify only an unambiguous single geometric crossing with a
consistent caller-provided label. Record unresolved/no-hit, near-endpoint,
conflicting-label, coplanar and multiple-crossing outcomes separately. Do not
convert unresolved links into walls or ports. Expose direction as the vector from
fluid center toward its solid neighbor; solver pull directions require an
explicit opposite-direction conversion. Reject or explicitly record periodic
outer-grid cases; never mistake a wrap for an anatomical port.

Verify against a labeled tetrahedral cube with planar inlet/outlet and wall:
axis links, diagonal links, coincident same-label triangles, conflicting labels,
multiple crossings, no-hit/coplanar, near endpoints, resource limits and
cancellation. Independently compare every synthetic link against brute-force
segment/triangle calculations. Keep all earlier mask/solver paths unchanged.

On the already observed public 0066_H_CORO_H development geometry, preserve the
source label partition and verify every boundary triangle by sorted node IDs
before use. Trace the finest 48³ mask, report counts per port and unresolved
class, and flag absent ports. Use the same unverified 0.01 m/source-coordinate
scale. Preserve source hashes and resource records. Validate a fixed sample of
classified links with an independent brute-force surface calculation. No port
assignment is accepted as a physical boundary condition and no physiological,
unit, periodicity, solver or clinical accuracy is inferred. No reserved case is
opened. Run focused Rust 1.88/default tests and strict Clippy and workspace check.
