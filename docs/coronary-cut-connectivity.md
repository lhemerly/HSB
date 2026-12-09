# Connectivity after excluding coronary cut cells

The new `tetra_exclusion_graph::analyze_excluding` computes shared-face
components after removing explicitly selected whole tetrahedra. It reports
original port labels, lost boundary faces, active-to-excluded interface faces
and a spanning forest. The existing `tetra_port_graph::analyze` API and its
behavior are retained. The new operation does not clip tetrahedra or create an
exact planar boundary.

On the already observed public case, excluding the **3,580** tetrahedra crossed
by the two candidate sections produced the three predeclared face-connected
groups, with no labeled port faces removed:

| Group by source outlet labels | Active tetrahedra | Original port labels |
| --- | ---: | --- |
| LAD/LCX-named | 1,154,156 | 4–20 |
| Aortic inlet/outlet | 1,740,344 | 2–3 |
| RCA-named | 933,733 | 21–27 |

The three active groups and excluded cells account for all 3,831,813 original
tetrahedra. The operation identifies **2,482** shared faces between an active
cell and an excluded cell. Those faces form the boundary of a removed cell
layer, not the inlet planes. The port groupings are source-label topology, not
independent anatomical identification, and the result is not a closed exact
coronary flow domain.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cut-connectivity-audit.json) checked
all 3,828,230 spanning-forest edges, exhaustively grouped 7,552,935 original
shared faces, verified every active-to-excluded interface and all 221,382
external faces, and reconstructed port membership and lost-face counts. The
predeclared three-group hypothesis passed. This is a topology check on the same
development mesh; nonadjacent geometric nonintersection is not certified.

The debug native process took 100.94 s and 859,072 KiB peak child RSS, including
input and mesh admission; its graph operation took 24.30 s. The independent
audit took 8.49 s and 1,002,416 KiB peak RSS. **97 `hemo-geom` tests** passed
on each of Rust 1.95 and 1.88, and clippy passed with warnings denied on both.
The example also passed clippy on both toolchains. These are local CPU checks,
not a GPU or full-system benchmark.

The [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cut-connectivity-run.json),
[archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cut-connectivity-archive.json) and
[verified archive](../data/coronary-cut-connectivity-v1.tar.gz) preserve the
component map, interface faces, witnesses, exact executable, selected source
snapshots and logs. An earlier successful run preceded a module-declaration
formatting correction; the final rerun reproduced its three binary topology
outputs byte for byte. The archive's selected snapshots do not contain the
full dependency closure.

No pressure or velocity fields were decoded in this connectivity run. Source
units, timestamps, the original failed periodicity gates and clinical validity
remain unresolved. Constructing a conforming clipped volume and inlet caps is
still required before treating the separated regions as simulation domains.
