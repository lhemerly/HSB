# Voxel links to labeled source boundaries

`hemo_geom::voxel_links` traces each fluid-center-to-solid-neighbor D3Q19 link
against the boundary triangles of the exact admitted tetrahedral mesh. The caller
provides labels in boundary-face order. Successful crossings retain the source
face, label and fractional link position. Different labels at the same crossing,
multiple distinct crossings, possible near-parallel overlap, endpoint hits,
missing hits, unspecified labels and links leaving the grid remain explicit
unresolved classes. No unresolved link is silently turned into a wall or port.
The link direction points from fluid toward the neighbor; for the solver's pull
stream it is the **opposite** of the population direction.

The finite-segment surface query retains coincident triangle hits and uses a
bounded BVH traversal. Tolerances are floating-point relative tolerances, not
exact predicates; near-parallel cases are conservatively marked uncertain. Face
count, links, hits, and per-query and total traversal work have limits. Surface
compaction and BVH construction are bounded by admitted mesh size and the face
limit but are not interruptible; cancellation is checked before and after them
and during traversal. This is a geometric map only. It does not implement a
pressure, velocity or flow boundary, prove that a voxel link lies inside the
anatomy throughout, or certify source mesh topology.

## Public coronary development case

The fixed [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-voxel-boundary-links-plan.md) uses the already observed
`0066_H_CORO_H` mesh with the same unverified 0.01 metres per source-coordinate
unit assumption as the earlier [voxel map](tetra-voxel-map.md). Every labeled
boundary face was matched by its exact sorted source node IDs, and the resulting
48³ mask matches the earlier mask byte for byte. No new evaluation case was
opened. Physical units, field timestamps and the failed source cycle-closure
checks remain unresolved.

| Resolved source label | Links |
| --- | ---: |
| Wall | 7,909 |
| 2 | 669 |
| 3 | 601 |
| 4, 7 | 2 each |
| 8 | 4 |
| 10, 14, 17, 23 | 1 each |
| Multiple source crossings, unresolved | 7 |

There are **9,198 links**, and **17 of 26 source port labels** have no resolved
links at this grid spacing: `5, 6, 9, 11, 12, 13, 15, 16, 18, 19, 20, 21,
22, 24, 25, 26, 27`. No endpoint, missing, parallel, conflicting-label or
outer-grid links occurred in this run. An absent label means no classified link
was found, not that the corresponding vessel or port is absent. Even represented
labels do not establish adequate cross-sectional sampling, connectivity or a
usable physical boundary. The earlier 48³ mask has 72 D3Q19-connected fluid
components. These results expose significant resolution and topology gaps before
any anatomical flow experiment can be trusted.

The [study record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/tetra-voxel-links-study.json) pins source and output
hashes and reports 680,025 traversal-work units. The final native CPU run took
3.52 s and reached approximately 782 MiB peak RSS under a 6 GiB address-space
limit and a 180 s limit. After a more conservative BVH padding correction, the
mask and link records matched the first run byte for byte. The independent
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/tetra-voxel-links-audit.json) enumerated all 9,198 links and
checked 22 selected links by testing all 221,382 source triangles: six walls,
one for each represented port, and all seven multiple crossings. The maximum
sampled fraction difference was `3.56e-15`. It does not independently verify
every triangle intersection or establish a physical or clinical validation.
Raw runs, the initially audited attempt, source snapshots, the final binary and
both audits are retained under `data/coronary-healthy-validation/` in the
`tetra-voxel-links-*` directories. The raw data is local and excluded from Git.

The synthetic cube test compares every link against independent analytic plane
intersections, checks all D3Q19 offsets, and exercises conflicting labels,
endpoint, parallel, absent, outer-grid, hidden multiple-crossing, resource-limit
and cancellation behavior. A separate test checks the inverse solver-direction
convention. Focused tests pass on Rust 1.88 and 1.95, strict geometry Clippy
passes on both, the research example passes Rust 1.88 strict Clippy, and the
Rust 1.88 workspace check passes. The mask solver still treats openings as
closed; an actual anatomical boundary condition, connectivity-preserving
resolution strategy and independent flow validation remain future work.
