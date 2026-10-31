# Charted nonmatching FSI interfaces

`CoplanarMortar::build_charted` constructs one consistent P1 surface operator
from explicit `ChartPatch` pairs. A chart supplies the selected fluid and solid
boundary faces and a two-dimensional coordinate per volume-mesh vertex. Only
coordinates at selected face vertices are read. A caller may use multiple charts
with different coordinates at seam vertices; no face may occur in more than one
chart. All charts contribute to one fluid surface mass solve, including at
shared vertices.

Within each chart, the builder clips the two triangulations in parameter space,
checks each side's complete coverage and rejects overlapping chart triangles.
Quadrature weights use each fluid triangle's physical area and its affine chart
Jacobian. Fluid and solid barycentric rows define the projection and its
transpose, so a constant field and net force are preserved and the transferred
forces are work-conjugate to the projected motion. The reported overlap area is
the **fluid-side physical area**; the solid-side physical area can differ.

The mapping is an approximation when the two faceted surfaces do not coincide.
The constructor checks the physical gap at every overlap triangle vertex and
checks opposing face normals against caller-supplied limits. Nonzero separation
can produce a physical moment difference even when net force and virtual work
are preserved. The FSI solver must continue to check gap and normal limits as
its geometry moves. A checksum on a joint run checkpoint does not authenticate
these data.

An optional [rigid-mode correction](rigid-mortar-correction.md) preserves
reference rotations and moments while retaining the transpose work relation.
It alters the projection and does not generally preserve moments after
deformation.

The caller supplies the chart: this API does not parameterize anatomical
surfaces or infer correspondence. Per-chart coverage checks do not establish
physical manifoldness, global self-intersection freedom, or correspondence
across chart seams. There is no certificate that the stated tolerance is
appropriate for a particular physical model. The overlap pair budget covers
within-chart checks, the combined sample count is capped, and the geometry
admission uses the mortar work limit. Construction and vector operations remain
outside the transfer-work limit. The faces are still straight-sided, not curved
finite elements.

Synthetic tests use independently triangulated approximations of a curved
surface. A moving FSI solve advances two steps; a closed-circulation run also
restarts and reproduces the uninterrupted checkpoint. On its 1 mm fixture the
initial physical mesh gap is about 1.11 micrometres and the admitted bound is
2 micrometres. This demonstrates the bounded algorithm under that explicit
approximation; it does not establish anatomical accuracy, a converged cardiac
cycle, or clinical validity.

For the synthetic quadratic surface, halving the two surface mesh spacings
reduces their maximum reference gap by a factor of four. An independent dense
surface-mass reconstruction checks the sampled projection, transpose forces,
gap and normal measurements. The [validation record](../../validation/charted-mortar-v1/run.json)
pins the tests, audit and source snapshots. This two-level geometry check does
not establish convergence of the coupled flow or solid solution.
