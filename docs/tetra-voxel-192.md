# 192³ voxel connectivity follow-up

On the already observed public coronary development mesh, the 192³ sampled
clear-link graph has **one fluid component containing all 26 source port
labels**. The previous 144³ graph had 25 represented labels, with 20 on its
largest component and five on separate components. This is a geometric
resolution comparison, not a validated anatomical flow or boundary condition.

| Quantity | 144³ | 192³ |
| --- | ---: | ---: |
| Fluid centers | 82,356 | 197,376 |
| Clear-link components | 6 | 1 |
| Resolved port labels | 25 / 26 | 26 / 26 |
| Resolved labels on largest component | 20 | 26 |
| Source-connected port pairs retained | 190 / 325 | 325 / 325 |
| Fluid links hitting the source boundary | 32 | 59 |
| Unresolved boundary links | 2 | 9 |

The 192³ result was selected after observing the lower-grid findings, so it is
not held-out evidence and does not prove that a still finer grid preserves the
same connectivity. Clear means no surface hit was found under the selected
floating-point tolerance, not an exact-predicate certificate. The all-link and
clear-link graphs both contain one component, despite 59 links with source
boundary hits. A hit can include tangency and is not automatically a transverse
crossing. The current solver's ordinary binary-mask streaming does not use the
clear-link graph automatically; the separate stationary barrier remains opt-in.
The anatomical openings are still closed by the mask.

Many ports remain poorly sampled: for example, label 16 has seven boundary
links touching one fluid center, label 22 has five links touching one center,
and label 12 has four links touching two centers. Nine boundary links have
multiple source crossings and remain unresolved. The voxel volume is 0.0341%
above the source volume under the shared **unverified** coordinate-scale
assumption; close volume agreement does not validate branch widths, port areas,
velocity or pressure. Source timestamps and cycle closure also remain unresolved.

The [fixed plan](tetra-voxel-192-plan.md) preserved the source mesh, labels,
grid construction, query tolerance and classifications from the previous
study, with a larger grid-cell admission limit. The independent
[audit](evidence/tetra-voxel-192-audit.json) enumerated all 1,681,406
fluid-to-fluid and 189,956 boundary records, reconstructed both component graphs
and every port association, and checked 25 selected links against all 221,382
source triangles. It also searched all source tetrahedra for six sampled fluid
centers and six sampled solid centers adjacent to fluid. All 12 classifications
agreed; the largest sampled boundary-fraction difference was `3.56e-14`.
This is sampled intersection and mask evidence, not exhaustive geometric
verification. Sampled boundary links covered the two major ports, six walls
and one multiple-crossing link; they did not independently sample every port.

The [grid record](evidence/tetra-voxel-192-grid.json) and
[port-component report](evidence/tetra-voxel-192-graph.json) contain per-class
and per-port counts. The [run record](evidence/tetra-voxel-192-run.json)
contains exact input, output, selected source and binary hashes. The trace took
5.27 s and 946,316 KiB peak RSS; the graph analysis took 9.41 s and 321,048 KiB;
the independent audit took 5.98 s and 616,452 KiB. All met the stated local
resource limits. These are single CPU process measurements and do not estimate
the cost of a 192³ flow solve. Full masks, classified links, per-voxel graph,
executables, source snapshots and logs remain local under
`data/coronary-healthy-validation/tetra-voxel-192-v1` and
`tetra-voxel-192-audit-v3`. Selected source hashes do not cover the full
dependency closure.

The first audit stopped on a variable-name collision between a file hash and
grid spacing before the sampled-center check. That failed attempt remains in
`tetra-voxel-192-audit-v1`; a corrected audit and a provenance-strengthened
final audit are retained separately. The simulation and trace inputs did not
change. Nine focused geometry and graph tests pass on Rust 1.88 and 1.95, and
both study examples pass strict Clippy on those toolchains.

To reproduce, restore the exact earlier archived mesh, labels, topology and
voxel audits, and use fresh output directories: the scripts refuse to overwrite
their fixed paths.

```sh
cargo +1.88.0 build --release -p hemo-fields --example tetra_voxel_192 --example voxel_port_192 --locked --offline
python scripts/run_tetra_voxel_192.py
OPENBLAS_NUM_THREADS=1 timeout 180s python scripts/audit_tetra_voxel_192.py
cargo +1.88.0 test -p hemo-geom --test voxel_port_graph --test voxel_links --locked --offline
```

A better-sampled and independently validated port treatment, appropriate
handling of source-boundary links, 3D pressure accuracy, anatomical validation,
fluid–structure interaction and clinical validity remain open. This study
remains local and has not been added to the earlier private GitHub checkpoint.
