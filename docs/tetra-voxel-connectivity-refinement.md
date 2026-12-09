# Voxel resolution and fluid-link geometry

`hemo_geom::voxel_links::trace_fluid_links` checks each nonzero D3Q19
fluid-to-fluid link against the source tetrahedral boundary, visiting each
opposite-direction pair once. It distinguishes links with no detected hit,
source-boundary hits, endpoint contacts, possible near-parallel overlap and
periodic grid wraps. A detected hit may be tangency or crossing. A link without a
detected hit is only clear under the chosen floating-point tolerance; the
source mesh and query are not exact topology certificates. Wraps are reported
without tracing an artificial segment through the domain. The solver and mask
are not modified. Resource limits and cancellation follow the existing boundary
link tracer; surface compaction and BVH construction remain non-interruptible.

On a synthetic pair of boxes separated by a gap, independent analytic checks on
every link confirm that adjacent fluid centers can be connected by a solver link
that intersects the source boundary. Other tests cover a cube, endpoint and
coplanar contacts, periodic wrap, work and link limits, cancellation and the
solver's direction pairs. Focused tests pass on Rust 1.88 and 1.95, strict
geometry Clippy passes on both, the example passes 1.88 strict Clippy, and the
1.88 workspace check passes.

## Public development geometry

The [predeclared study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-voxel-connectivity-refinement-plan.md) uses the
same admitted `0066_H_CORO_H` mesh and exact face-label node IDs as the prior
48³ [boundary study](tetra-voxel-boundary-links.md). The assumed 0.01 m per
source-coordinate unit and the source timestamps remain unverified. The 48³
mask and boundary classification counts reproduce the previous results exactly.
All grids have a solid outer-cell collar; no periodic-wrap link was found.

| Grid | Fluid centers | Port labels with resolved links | Fluid links with source-boundary hits | All-link components | Clear-link components |
| --- | ---: | ---: | ---: | ---: | ---: |
| 48³ | 2,803 | 9 / 26 | 10 | 72 | 76 |
| 72³ | 9,890 | 11 / 26 | 26 | 100 | 107 |
| 96³ | 23,892 | 18 / 26 | 28 | 68 | 69 |
| 144³ | 82,356 | 25 / 26 | 32 | 6 | 6 |

The all-link graph includes every in-grid fluid-to-fluid D3Q19 link. The
clear-link graph removes links with detected hits or uncertain classification;
its component count is a conservative numerical diagnostic, not established
anatomical connectivity. At 144³ the largest clear component contains 82,306
centers, leaving 50 outside it; label **19** has no resolved link. Many other
port labels have only a handful of links. Port labels present at one grid can
be absent on the next: resolution changes sampling rather than monotonically
preserving every branch. Close total volume agreement does not certify branch
connectivity or adequate port representation. Boundary traces also contain
respectively 7, 7, 5 and 2 multiple-crossing links, retained as unresolved.
No endpoint or near-parallel fluid-link classification occurred in this case.

The [study record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/tetra-voxel-connectivity-study.json) contains all
per-port counts, volume comparisons, limits, work, timing and source/output
hashes. Each CPU grid process completed in 3.8–4.6 s and peaked at about 782 MiB
RSS, under a 6 GiB address-space and 180 s limit. These are geometry-preparation
timings, not flow-solver or GPU benchmarks. The first launch stopped before
running a grid because `/usr/bin/time` was unavailable; the later run used
`wait4` process accounting under the original limits. That failed launch is
preserved locally.

The independent [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/tetra-voxel-connectivity-audit.json) reconstructs
all fluid and boundary link enumerations and both component graphs directly
from the saved masks and link records. It also checks 25 selected links per
grid against all 221,382 source triangles, including six detected fluid hits
and a multiple-crossing boundary link per grid. The largest sampled boundary
fraction discrepancy is `1.12e-14`; the audit does not inspect every surface
intersection. Source snapshots, exact executables, binary masks and link records,
run logs and audits are under `data/coronary-healthy-validation/` in the
`tetra-voxel-connectivity-*` directories, which remain local and Git-ignored.
Source hashes do not cover the complete dependency closure.

These observations do not implement anatomical pressure or flux conditions,
repair mask topology, validate flow accuracy or establish clinical suitability.
The already recorded source cycle-closure and direct-solver pressure failures
remain open. A connectivity-preserving geometry treatment and a separately
verified boundary-condition implementation are still needed.
