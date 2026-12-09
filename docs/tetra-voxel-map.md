# Tetrahedral-to-voxel center mapping

`hemo_geom::voxel_map` maps an admitted tetrahedral volume onto an explicitly
specified axis-aligned Cartesian grid. The grid origin is a cell corner; the
map tests cell centers in x-fastest order, records a binary fluid mask and a
source tetrahedron plus barycentric coordinates for each fluid center, and can
interpolate supplied finite nodal fields. It uses a caller-selected barycentric
tolerance and bounded voxel, tetrahedron and candidate-test limits. Source mesh
and fields remain unchanged.

A center shared by multiple tetrahedra uses the lowest source-cell index and is
counted as ambiguous. Two strict interior claims are rejected at that center.
This is a sampled overlap check, not proof that nonadjacent mesh cells do not
intersect. The returned outer-face fluid counts help identify possible periodic
wraps in the voxel solver; they are not inlet/outlet labels. Center sampling can
miss thin structures and does not conserve exact surface or port geometry.

Synthetic tests compare every voxel of a cube against independent tetrahedral
matrix solves, check affine field interpolation, shared-face ownership, source
cell reordering and translation, overlapping tetrahedra, limits and cancellation.
A separate test passes the mapped closed cube into the actual CPU voxel solver
for two stationary steps. That verifies the interface only; it is not a flow
benchmark. Both Rust 1.88 and 1.95 targeted tests and strict Clippy passed, as
did a workspace check.

## Public development geometry

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-voxel-map-plan.md) also maps the already acquired
`0066_H_CORO_H` development mesh and its saved step-10020 fields. The conversion
uses **0.01 metres per source coordinate unit as an unverified assumption**;
pressure and velocity values remain in their source units. The same assumption
is used for the tetrahedral and voxel volumes, so the relative volume comparison
does not establish physical units.

| Grid | Fluid centers | Volume difference | 6-neighbour components | D3Q19 18-neighbour components | Largest 18-neighbour component |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24³ | 313 | +2.19% | 19 | 18 | 93.93% of fluid centers |
| 36³ | 1,148 | +1.54% | 54 | 42 | 94.95% |
| 48³ | 2,803 | +0.107% | 112 | 72 | 95.54% |

The 18-neighbour count was added after observing the 6-neighbour fragmentation;
it reflects the D3Q19 nonzero link offsets when both endpoint cells are fluid.
Neither count certifies that a diagonal link is anatomically appropriate, and
components should not be equated with individual vessels. The fine-grid volume
agreement does not establish branch connectivity. All six outer lattice faces
have zero fluid centers. The source openings are closed by the binary mask: the
current solver has no mapped anatomical inlet or outlet condition.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/tetra-voxel-reference-audit-v3.json) searches
all source tetrahedra for six fluid and six solid centers per grid, checks their
owners, barycentrics and source-unit field interpolation, and enumerates both
connectivity definitions. Across sampled fluid centers, maximum barycentric
disagreement was `4.45e-16` and maximum field-component difference was
`1.46e-11` in source units. This is a 36-center audit, not verification of all
solid centers or anatomical branches. The [study record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/tetra-voxel-reference-study-v2.json)
contains all grid counts, bounds, binary hashes and resource measurements; the
single native process took 4.51 s including mesh import and peaked at about
806 MiB RSS. It ran on CPU, with no new GPU performance claim.

The first audit attempt compared barycentric coordinates in project-mesh vertex
order against result-mesh vertex order and failed, even though the interpolated
fields agreed. The corrected audit reads the preserved result connectivity in
its own order; a subsequent attempt also stopped on an existing output directory.
A strict Clippy check then required an equivalent bitwise cancellation-poll
expression; the final source was rebuilt and all 12 mask, owner, barycentric
and field arrays [replayed bit for bit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/tetra-voxel-reference-replay.json).
Raw study and audit artifacts are retained under
`data/coronary-healthy-validation/tetra-voxel-study-v1`, `-v2`, and the audit
directories. Source hashes cover selected files, not the full dependency closure.

This mapping does not make the public case a periodic reference: its
[cycle-closure gates remain failed](coronary-cycle-closure.md). Nor does it
resolve the direct solver's separate pressure-refinement failure, supply moving
walls or anatomical pressure ports, or establish clinical accuracy.
