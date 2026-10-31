# Faceted FSI mortar interfaces

`CoplanarMortar::build_faceted` assembles a single consistent surface-mass
operator over explicitly supplied `SurfacePatch` pairs. Each pair identifies
fluid and solid boundary faces on one reference plane; the two selections must
cover the same region with opposing normals. The existing coplanar intersection,
coverage, overlap, distance and quadrature checks apply independently to each
pair. Fluid and solid face indices may appear only once across the full
selection. Patches may meet along edges and share vertices: the mass solve is
global, so their values are coupled at those vertices. The transpose operator
transfers forces using the same projection.

Each reference plane must be represented by one patch pair; combine disconnected
regions on the same plane in that pair. This restriction prevents independent
coverage checks from accepting duplicate coplanar area. The caller's overlap
pair-check limit covers all within-patch candidate checks and one reference-plane
comparison per patch pair. The existing quadrature-sample cap applies to the
combined operator. Cancellation is checked during construction. The transfer
work limit still excludes construction, mass setup and vector operations.

The assembled interface can be passed to the existing moving mortar FSI,
circulation and joint-checkpoint APIs. A synthetic two-plane corner with
different fluid and solid triangulations checks affine reproduction, the weak
projection residual, total force, moment and virtual work, followed by moving
FSI and circulation restart tests. It is not evidence of anatomical accuracy or
full-cycle convergence. This is a faceted approximation. For independently
tessellated noncoplanar faces, the separate [charted interface](charted-mortar.md)
requires an explicit correspondence and checks the physical gap. The builder does not certify global self-intersection or
manifoldness of the physical interface; callers must supply valid geometry.
During a moving solve, the existing current-gap and opposing-normal checks
remain mandatory.

In the 1 mm circulation fixture, the final two-step interface gap is
approximately 1.77e-10 m under a 1e-8 m admission limit. An independent dense
reconstruction of the other synthetic fixture checks projection and transpose
forces using its saved geometry and quadrature. The [validation record](../../validation/faceted-mortar-v1/run.json)
pins the tests, source snapshots and audit; neither fixture validates patient
geometry or physiology.
