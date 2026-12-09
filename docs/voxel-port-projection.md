# Surface projection and port resolution

The reusable [projection diagnostic](../crates/hemo-coupling/src/voxel_port_projection.rs)
reports source triangle area, absolute area-vector projections, and admitted
pressure-node counts by axis. It also reports a descriptive grid-area proxy:
axis node count times spacing squared, divided by the source projected area
where that area is nonzero. The proxy is **not** the pressure solver's flux
quadrature, a physical coverage measurement, or an acceptance criterion.
Projected areas can include overlapping projections on nonplanar surfaces.
The computation does not alter mapping admission or solver state.

On the previously observed 192³ public development case, source area divided by
grid spacing squared ranges from about 1.67 to 5.65 for ports 4–27. The two
larger ports, 2 and 3, have approximately 2,032 and 1,818 grid squares of source
surface area. These quantities indicate relative geometric scale, not an
independent convergence test. In the larger ports, the admitted-node proxy
captures only selected axis components: port 2 has axis counts [785, 0, 5] and
port 3 has [9, 0, 843]. For example, their dominant-axis proxy-to-projection
ratios are approximately 0.443 and 0.518, respectively. This suggests that the
one-axis admission policy samples oblique ports unevenly; it does not by itself
show a particular boundary formulation would be accurate or that these ratios
are errors in the simulated flow. The mapping still withholds a pressure domain
because 21 ports fail its illustrative minimum, and no anatomical pressure run
was made.

The source mesh and label identities, all 221,382 face vectors, and all 1,694
admitted nodes were independently checked against the archived inputs and mapping
result. The analysis uses the earlier **unverified** 0.01 m per source-unit
assumption. The earlier link-intersection audit remains sampled and does not
certify every surface intersection. The run took approximately 0.6 seconds for
input preparation and the diagnostic, with a separately measured diagnostic
process wall time of 0.024 seconds and 91 MiB peak RSS; the independent audit
used approximately 672 MiB peak RSS. These observations do not establish a
performance target or model validity.

The first independent audit failed because it compared signed outward vectors
to vectors derived from arbitrary face vertex winding. The corrected audit
requires agreement up to **one sign per face**, not independent component signs,
and was rerun as a separate v2 study. That first failure and its provenance
limits are [preserved](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-port-projection-early-audit-failure.json).
The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-port-projection-run.json), [per-port report](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-port-projection-report.json),
and [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-port-projection-audit.json) retain the
results and hashes. Future work needs an analytically verified oblique boundary
formulation, grid refinement with adequately resolved smaller ports, and a
separate physical reference; this diagnostic alone supplies none of those.
