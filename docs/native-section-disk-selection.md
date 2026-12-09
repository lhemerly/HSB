# Native disk-contained section selection

`hemo_fields::section_selection::select_disk_cells` scans an admitted
tetrahedral mesh for plane-section polygons wholly inside a caller-specified
disk. It returns mesh cell IDs in ascending order, which can be passed to
`InteriorSection::new`. It rejects polygons that touch or cross the disk rim,
and plane-near vertices whose projected cell could reach the disk. Scan and
selection sizes are bounded, and cancellation returns no partial selection.

The selector found exactly the same cell sets as the earlier independent
reconstruction of the two public-case cuts: **1,497 LAD cells and 2,083 RCA
cells**. The native sections also matched the prior replay's polygon and edge
counts, area and all three field observations. The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/native-section-disk-selection-audit.json)
checks the complete selected sets and tetrahedral vertex identities against
the preserved reference archive and admitted geometry.

The full debug replay, including reading and admitting 3,831,813 tetrahedra,
took 87.30 s with 891,096 KiB peak child RSS. The two selector scans themselves
took 1.26 s and 1.29 s on that run. These are local CPU measurements, not GPU
or full-system performance results. The [archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/native-section-disk-selection-archive.json)
pins the executable, selected sources and logs; **54 `hemo-fields` tests** and
clippy with warnings denied passed on Rust 1.95 and 1.88. The
[verified archive](../data/native-section-disk-selection-v1.tar.gz) contains
the exact executable and all 22 verified members.

Disk selection is relative to the admitted tetrahedra and chosen tolerance. It
does not clip a polygon at the rim or establish a single connected section,
anatomical identity, nonintersection of nonadjacent mesh cells, or a closed
coronary subdomain. The public-case conversion factors remain unverified
assumptions; its velocity and pressure periodicity gates remain failed. No
patient, clinical or GPU validation follows.
