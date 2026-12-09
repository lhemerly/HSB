# Numerical contracts and validation

All quantities are SI internally. Clinical adapters convert mmHg using 133.322387415 Pa/mmHg and bpm using 1/60 Hz. `uom` enforces arithmetic dimensions; hydraulic resistance and compliance wrap validated Pa s/m³ and m³/Pa values with typed operations.

## Core

Newtonian and Carreau–Yasuda viscosity are implemented. Parameters are checked before evaluation. Stress is `-p I + mu (grad u + grad u^T)`; WSS is the tangential component of traction. TAWSS and OSI integrate supplied vector samples with the trapezoidal rule on their actual times. OSI is undefined (`None`) for an identically zero shear history. The sample spacing must resolve sign changes and extrema; the routine cannot recover unsampled physics.

Boundary calibration uses MAP, measured or explicitly estimated CO, stroke volume, pulse pressure and normalized Murray weights. For outlet fractions `w_i`, `R_i = R_total / w_i` and `C_i = C_total * w_i`. Thus parallel resistance and summed compliance recover their system totals. Cuff readings alone do not determine CO; no implicit CO is invented in the core interface.

## 0D

The RCR equations are:

```text
P_in = P_c + R_p Q_in
Q_out = (P_c - P_venous) / R_d
dP_c/dt = (Q_in - Q_out) / C
```

These make the proximal resistor, capacitor node and distal resistor explicit. The specification's combined pressure equation does not encode the capacitor node separately and is not used as a replacement for these relations.

Closed circuits represent volume in each compliant compartment. Vascular pressure uses a constant compliance; chamber pressure uses time-varying elastance times stressed volume. Every resistive or nonideal valve edge transfers equal and opposite flow between its endpoint states, conserving total blood volume. Valves use a separate finite reverse resistance. Activation is a configurable periodic sine-squared contraction pulse. This is a configurable model family, not a patient-calibrated four-chamber preset.

The integrator uses RK4 step doubling, scaled local error, a fifth-order Richardson correction, bounded time steps and a step budget. It lands exactly on requested output times. Stiff circuits may require very small steps or fail the budget; an implicit BDF backend is not currently implemented (the specification allows adaptive RK4 as an alternative). Parallel cases use Rayon and retain per-case success/failure in input order.

Tests compare a constant-inflow RCR against its exponential solution, a two-compartment system against its analytic equilibration, and check total volume conservation, reverse valve flow, elastance periodicity, adaptive rejection and work limits. An additional synthetic eight-compartment/four-chamber loop runs for 20 cardiac cycles and checks positive compartment volumes, conservation, systemic/pulmonary pulsation and forward circulation. Patient-based physiological validation remains pending.

## 1D

The vessel kernel handles a uniform elastic vessel with momentum correction alpha=1, square-root pressure law, and laminar Poiseuille friction:

```text
P = P_ref + K (sqrt(A/A_ref) - 1)
c² = K/(2 rho) sqrt(A/A_ref)
F(A,Q) = [Q, Q²/A + K A sqrt(A/A_ref)/(3 rho)]
S(A,Q) = [0, -8 pi mu Q/(rho A)]
```

`K` has units of pressure and represents the combined wall parameters. It is not Young's modulus alone. The conservative MacCormack predictor/corrector is second order on smooth solutions. Step size is limited by characteristic speed and friction. Boundary states use the outgoing invariant `u ± 4c`, supplemented with prescribed pressure or flow. A closed boundary has exactly zero numerical mass flux. The transmissive boundary uses zero-gradient extrapolation, which is approximate absorption.

An explicit `ElasticWall` now supplies Young's modulus, thickness and Poisson ratio to `Tube::from_wall`; the thin-wall circular-section conversion is `K = E h / ((1 - nu²) r0)`. The [intervention contract](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/interventions.md) gives the source relation and modeling assumptions. Tests check the resulting pressure response and wave-speed scaling, including geometry and material updates obtained from a stent revision. A network can join piecewise uniform sections with different geometry and material; the revised-anatomy example exercises that assembly explicitly. Continuous spatial coefficient variation is not implemented.

Invalid area, supercritical boundary conditions, nonconverging boundary solves and exhausted work budgets return errors. An advance is transactional. There is no positivity clipping to conceal a failed step and no shock limiter; discontinuous or highly nonlinear inputs can therefore fail. Characteristic network junctions and terminal RCR coupling now use the shared kernel with synchronized capacitor integration; see the [network contract](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/networks.md) for orientation, conservation, limits and tests. The separate [cardiac coupling module](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coupling.md) now connects chamber/vascular volumes and 1D arteries through shared boundary-flux stages. Its integration into twin workers, patient calibration and neural 3D exchange remain pending.

Tests check the tube-law derivative against PWV, equilibrium preservation, small-pulse translation and grid convergence, driven boundaries, rollback on failure, and volume conservation during closed-end wave reflection. All are synthetic numerical tests. No clinical error bound or 3D prediction accuracy is inferred from them.

## Geometry

Triangle validation checks finite coordinates, index range, nondegeneracy and isolated vertices. Half-edge construction checks oriented edge uniqueness, boundary loops and connected vertex fans. BVH queries use triangle Voronoi regions for closest points and ray intersections for containment of closed surfaces. A borrowed balanced k-d tree provides nearest, k-nearest and bounded radius queries with deterministic ties. Self-intersection detection and general watertight repair are not currently implemented. Centerline graphs have explicit branch endpoints, arc-length interpolation, discrete curvature and Frenet/transported normals.

Automatic centerlines use normalized 3D Delaunay tetrahedra and the interior dual Voronoi graph. Circumcenters are solved from tetrahedron edge equations; near-flat cells are excluded, and near-coincident cospherical centers are merged at the declared tolerance. Every radius is the nearest distance to the supplied triangle wall. Temporary caps affect containment only. The radius metric uses Simpson quadrature for the edge integral of `1/r`; minimum clearance is separately certified by bounded subdivision and the distance function's 1-Lipschitz property. Dijkstra paths to explicit terminals form a branch tree. Resampling measures new radii and retains original corners if a new chord cannot preserve containment. This finite-edge graph method is distinct from VMTK's fast marching on Voronoi sheets; numerical parity is not claimed. Synthetic cylinder, stenosis, bend, coarse cospherical tube, translation/repeatability and segmented bifurcation tests cover the numerical contracts. A pinned public aortic surface also has a [cross-algorithm comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/centerline-validation.md); VMTK reference output is not clinical ground truth.

Volume coordinates use a full affine with voxel centers as samples. Seeded threshold segmentation selects connected components under explicitly chosen 6- or 26-neighbor connectivity. Marching tetrahedra uses six tetrahedra per cube and one consistent body diagonal. Shared edge identities and endpoint snapping within 1e-12 of an edge prevent numerical cracks near exact isovalues. Normals point from high to low scalar values in world coordinates, including under reflected/sheared affines. Optional outside padding creates artificial field-of-view closure; it is not observed anatomy. Every returned surface passes half-edge validation. Synthetic sphere tests check area/volume convergence; a branching mask tests connectivity and affine volume scaling.

Plane clipping snaps vertices only within the explicit plane tolerance, preserves shared intersection vertices and returns a new mesh. Planar caps use Spade's constrained Delaunay triangulation and dual-face parity to preserve concavities, holes and separate islands. Numerically degenerate projection faces undergo a bounded flip of an unconstrained interior edge, without moving vertices or changing contour constraints; those repaired faces are an exception to the original CDT. The largest coplanar contour determines outward orientation. Tests verify closed-volume fractions, oblique cuts, unchanged inputs, retained original vessel ports and the central hole of a cut torus. These tests do not establish global nonintersection or anatomical accuracy. See [geometry contracts](geometry.md) for limits and error behavior.

## Reference implementation context

- [SimVascular reduced-order modeling documentation](https://simvascular.github.io/documentation/rom_simulation.html): prior-art context for 0D/1D circulation models and calibration. This code is an independent implementation, not a port validated against svZeroDSolver.
- [uom documentation](https://docs.rs/uom/0.38.0/uom/): dimensionally typed arithmetic used at module boundaries.


## SI volumetric postprocessing

The isolated [physical field module](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/volume-fields.md) evaluates P1 velocity
gradients, constitutive viscosity, outward boundary flow and fluid-on-wall
tangential traction on supplied tetrahedral meshes. Optional pressure is supplied
explicitly and cancels analytically from shear. Face-based TAWSS/OSI reuse the
core time quadrature and require the same immutable mesh across frames. Analytic
spatial refinement and an independent dense-solve comparison verify numerical
properties; experimental source-unit model outputs remain unconnected.
