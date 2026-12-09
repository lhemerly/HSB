# Candidate coronary inlet sections

Both candidate path planes intersect one complete boundary loop within their
specified selection disks in the admitted `0066_H_CORO_H` mesh. This passes
the [geometry preflight](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coronary-cut-section-preflight-plan.md); it does not
yet create or validate a coronary flow subdomain.

The fixed planes and selection radii follow a [public comparison's published
case setup](https://github.com/Andrew-Keenlyside/zvCFD/blob/442e01d2e065a37c477b354ddb973c97afaa6347/benchmarks/simvascular/vmrcase.py).
The path coordinates come from the acquired project, and the sections are
reconstructed independently on our admitted tetrahedral boundary.

| Path | Arc distance, source units | Disk radius, source units | All plane loops | Selected loop segments | Selected area, source units² |
| --- | ---: | ---: | ---: | ---: | ---: |
| LAD | 1.80 | 0.45 | 5 | 104 | 0.190732 |
| RCA | 0.95 | 0.38 | 4 | 116 | 0.091074 |

Both selected loops use only source wall-labeled faces. Their vertices lie at
most 0.335 and 0.211 source units, respectively, from their plane centers. The
other loops lie outside the corresponding selection disks; the complete
infinite planes also intersect other parts of the mesh, including inlet or
aortic-outlet faces. A cut must therefore use the intended local disk and
cannot blindly remove an entire plane.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cut-section-audit.json) parsed the
path XML separately and reconstructed all triangle intersections and closed
loops with a scalar algorithm. It checked all loop edges, labels, projected
areas, perimeters and disk-selection criteria. The largest point discrepancy
was `1.98e-12` source units and the largest area discrepancy `8.17e-13` source
units². Three synthetic tests cover a closed section, normal reversal, multiple
and partially contained loops, plane-coincident vertices and an open boundary.
The forward run took 1.50 s and 88,464 KiB peak RSS; the audit took 2.62 s and
83,296 KiB.

The [result](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cut-section-result.json),
[archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cut-section-archive.json), and
[verified archive](../data/coronary-healthy-validation/cycle-cut-section.tar.gz)
preserve all loops and selected source snapshots. Large frozen input assets
remain in the earlier private backups; the snapshots do not contain the full
dependency closure. The boundary admission did not certify nonadjacent cell
nonintersection, and a degree-two section graph alone does not rule out
geometric self-intersection.

No tetrahedra have been clipped, no inlet caps or closed coronary volumes have
been constructed, and no anatomical identity is independently established.
The earlier full-volume cycle-closure gates remain failed. Source physical
units and absolute timestamps are still unverified, and no patient or clinical
validity follows from these geometric checks.
