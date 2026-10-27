# Voxel port connectivity diagnostic

`hemo_geom::voxel_port_graph` checks which classified source-port links touch
which clear-link voxel components. It helps distinguish a port that has at
least one sampled link from a port that is connected to another port through
the sampled fluid graph. This is geometry diagnostics, not an anatomical
boundary condition or a flow solution.

The graph accepts a binary mask, grid dimensions, a complete set of classified
fluid-to-fluid links, a complete set of classified boundary links and explicit
port IDs. It joins only `Clear` in-grid links; boundary hits, endpoint and
parallel cases, and periodic wraps do not join components. It associates only
unambiguous labeled port links with components and counts both links and
distinct touching centers. Every declared port remains in the output even if
no link touches it. The output also retains per-component unresolved boundary
counts and per-voxel component identities; solid voxels have no identity.

The checker validates mask and direction shapes, target types, wrap classes,
unique and complete records, crossing metadata and declared port IDs. It has
cancellation checks and explicit voxel/link admission limits, plus hard limits
of ten million voxels and total links and 100,000 declared ports. A mismatch
returns an error instead of silently constructing a partial graph. These checks
cannot prove the supplied segment classifications or face labels are correct;
the caller must bind them to the exact mask and source mesh. A clear link means
no boundary hit was detected under the original floating-point tolerance, not
an exact anatomical connectivity certificate. The graph neither modifies the
solver mask nor checks the adequacy of a port cross-section.

## Previously observed public geometry

The [fixed plan](voxel-port-connectivity-plan.md) reuses all four saved grids
from the [resolution study](tetra-voxel-connectivity-refinement.md). It retains
the source-unit assumption and its unresolved physical units, timestamps and
cycle-closure problems. The independent breadth-first [audit](evidence/voxel-port-connectivity-audit.json)
matched every fluid-voxel component ID and every port association against the
Rust union-find result, and verified the archived input/output hashes. It relies
on the earlier sampled-intersection audit rather than rechecking all source
triangles.

| Grid | Resolved port labels | Labels on largest component | Resolved labels on other components | Absent labels | Unresolved boundary links |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 48³ | 9 | 2 | 7 | 17 | 7 |
| 72³ | 11 | 2 | 9 | 15 | 7 |
| 96³ | 18 | 4 | 14 | 8 | 5 |
| 144³ | 25 | 20 | 5 | 1 | 2 |

At 144³ the largest component contains 82,306 of 82,356 fluid centers. The
other resolved port labels are 13, 17, 21, 22 and 24, each on a separate
component of respectively 5, 11, 15, 11 and 8 centers; label 19 is absent.
No resolved label touches more than one component in these four saved grids.
The large component still has two unresolved boundary links. Having 20 labels
on the same numerically clear component does not establish a valid physical
port condition, sufficient cross-sectional resolution or correct source
anatomy. Conversely, excluded uncertain links do not prove physical separation.

The [reports](evidence/voxel-port-connectivity-reports.json) contain all
component memberships and per-port counts, and the [run record](evidence/voxel-port-connectivity-run.json)
contains hashes and timings. The four native CPU analyses took 5.93 s in total;
the largest took 3.97 s with 134,084 KiB peak RSS. The independent audit took
0.76 s and 199,608 KiB peak RSS. Full per-voxel maps, executable, logs and source
snapshots are retained locally under `data/coronary-healthy-validation/voxel-port-connectivity-v3`
and `voxel-port-connectivity-audit-v3`; selected source hashes do not cover the
full dependency closure. The earlier v1 and v2 attempts are also retained. A
port-count admission bound and then a Rust 1.95 Clippy correction were added;
all eight v3 numerical output files match v2 bit for bit.

The synthetic tests exercise separate components, an excluded interior link,
a port split between components, absent ports, unresolved boundary links,
periodic wraps, malformed and incomplete records, limits and cancellation.
The focused tests pass on Rust 1.88 and 1.95; strict geometry Clippy passes on
both, the example passes Rust 1.88 strict Clippy, and the Rust 1.88 workspace
check passes. The report and local data remain uncommitted and have not been
uploaded to the earlier private checkpoint.

To repeat, first restore the exact earlier archived `tetra-voxel-connectivity-v2`
and `tetra-voxel-connectivity-audit-v2` inputs and ensure the runner's fixed
output paths do not already exist; it refuses to overwrite them:

```sh
cargo +1.88.0 build --release -p hemo-fields --example voxel_port_connectivity --locked --offline
python scripts/run_voxel_port_connectivity.py
OPENBLAS_NUM_THREADS=1 timeout 120s python scripts/audit_voxel_port_connectivity.py
cargo +1.88.0 test -p hemo-geom --test voxel_port_graph --locked --offline
```

Connectivity-preserving geometry treatment, physical port boundaries, accurate
3D pressure, independent anatomical validation, FSI and clinical validity remain
open. The original Beltrami pressure-refinement failure is unchanged.
