# SI tetrahedral fields and wall-shear postprocessing

`hemo-fields` computes physical quantities from **supplied SI nodal fields** on
an immutable tetrahedral mesh. It depends only on `hemo-core` and `hemo-geom`.
There is no model, HTTP, storage or GPU dependency. This implements the spatial
connection between velocity fields and the existing stress/shear primitives;
it does not predict velocity, infer pressure or complete the 3D neural solver.

The separate [boundary observation module](volume-ports.md) adds exhaustive face
roles, stable port identities, signed flow, area-mean pressure and exact P1
pressure-power integration for future circulation coupling. It requires supplied
SI velocity and pressure and preserves mesh/partition identity.

## Geometry and physical interfaces

`hemo_geom::volume::TetrahedralMesh::new` accepts positions in metres, indexed
tetrahedra, `VolumeLimits` and a cancellation callback. Vertex and cell order
remain unchanged. Admission checks finite/distinct coordinates, element indices,
use of every vertex, nondegenerate cells, face incidence at most two, opposite-side
shared-face neighbors and a closed two-manifold external boundary. Distinct
disconnected components are allowed. A boundary with disconnected fans at one
vertex is rejected.

Coordinates use the existing geometry convention: finite metres within ±1e6.
The default limits are 250,000 vertices, 1,500,000 cells and 6,000,000 temporary
face records. A cell is rejected when its absolute determinant, after dividing
all edges by its longest edge, is at most `1e-12`. Derived volumes, gradients
and face normals must remain in the numerical range. These are element-count
and numerical bounds, not a complete process-memory quota.

Admission does not certify nonintersection of nonadjacent tetrahedra, overall
geometric embedding, CFD-quality boundary layers or anatomical validity. Those
properties need separate evidence before physiological use. It also does not
mesh a surface into a volume or identify inlet, outlet and wall patches.

The mesh stores P1 basis gradients, cell volumes and external faces with their
owning cell, area and normal pointing **outward from the fluid**. Boundary-face
indices follow lexicographically sorted unoriented vertex triplets; the returned
triangle vertices are wound outward. `boundary_surface()` returns a compact
`TriangleMesh` whose triangle order matches those faces, together with an exact
surface-vertex → original-volume-vertex map. It does not guess correspondence
using nearest points.

`VolumeFields::evaluate` takes that mesh, `&[[Velocity; 3]]`, optional
`&[Pressure]`, an explicit Newtonian or Carreau–Yasuda `ViscosityModel`, allocation
limits and a cancellation callback. Unit-bearing inputs use the core SI types.
The mesh is borrowed, preserving its identity and preventing modification while
fields exist. The output contains explicitly labelled SI arrays:

* Per-cell velocity gradients, divergence, shear rate and evaluated viscosity.
* Per-boundary-face centroid velocity, outward volume flow, optional supplied
  pressure and tangential fluid-on-exterior traction.
* Integrated volume/divergence, net external flow and the discrete divergence
  theorem residual. A small residual checks discrete flux consistency; it does
  not prove incompressibility or the Navier–Stokes momentum equations.

Default field limits are 1,500,000 cells and 1,000,000 boundary faces. Cancellation
is checked before work, during element/face traversal and before returning.
Geometry sorting, surface-manifold admission and individual bounded operations
are synchronous sections. Invalid input, cancellation or numerical overflow
returns an error without a partial result.

## Spatial discretization and sign convention

With edge columns `E = [x1-x0, x2-x0, x3-x0]` and velocity-difference columns
`U = [u1-u0, u2-u0, u3-u0]`, the P1 gradient is `G = U E^-1`. The native code
precomputes geometric basis gradients and applies velocity differences at
runtime. The independent validator uses dense NumPy linear solves.

The symmetric strain is `D = (G + G^T)/2`; the scalar shear rate is
`sqrt(2 D:D)`. The chosen constitutive model is evaluated at that rate. The
boundary traction uses the owning cell's one-sided P1 gradient. For an outward
fluid normal `n`, the reported fluid-on-exterior tangential traction is
`-(I - n n^T) mu (G + G^T) n`. On a selected wall this is the force per area
exerted by fluid on the wall. This is the negative of the existing core helper's
`sigma n` tangential traction for the same outward normal. The
[wall-shear literature's fluid-on-wall definition](https://arxiv.org/abs/2109.04797)
is consistent with that explicit convention.

Isotropic pressure cancels analytically from tangential traction. The computation
therefore excludes it before projection, avoiding cancellation between very
large pressure terms. If nodal pressures are supplied, their face-centroid
averages are reported separately. Pressure is never reconstructed from velocity.

The triangular volume-flow integral is area times the arithmetic mean of the
three nodal velocities dotted with the outward normal. This is exact for the P1
interpolant. Interior face contributions cancel, giving the discrete divergence
theorem for the admitted element complex. Compensated sums reduce accumulation
error in global diagnostics.

`wall_patch(face_indices)` requires explicit, unique external face IDs and
retains the mesh identity. It returns face-based WSS; inlet/outlet tractions are
not automatically classified as wall shear. There is no vertex smoothing,
projection of supplied velocity onto a no-slip constraint, or model-error
correction. The quality of the velocity gradient, near-wall mesh and boundary
labels controls the meaning of the result.

For the experimental P2 fluid solver, `hemo_coupling::tetra_p2_wall_shear`
provides a separate observation path under the `p2-surface-traction` feature.
It samples the quadratic velocity gradient at three barycentric points on each
explicitly selected boundary face of the current mesh. It projects the
symmetric Newtonian Cauchy stress into the tangent plane, with the same
fluid-on-exterior sign used above. Pressure cancels before projection. This is
distinct from the vector-Laplacian natural traction used by the default P2
formulation. The optional symmetric-gradient formulation uses Cauchy traction,
but its pointwise stress is still distinct from the discrete constraint
reaction; neither should be substituted for the other.

Owned frames can be compared across moving meshes when the complete ordered
cell connectivity, selected face order and outward face-vertex order match.
The caller must establish that those vertex identities describe the same
material points; connectivity alone cannot establish correspondence after
remeshing. Temporal TAWSS, sampled peak and OSI are calculated independently
at each barycentric point using trapezoidal integration of sampled magnitudes
and world-frame vectors. In particular, OSI includes the effect of rotation of
the wall in world coordinates; it is not a co-rotating measure. The API does
not produce an area-averaged history, infer unobserved peaks, classify wall
faces or validate no-slip. It bounds the face-sample work and accepts
cancellation, while mesh-connectivity comparisons and caller-owned frame
storage also consume resources.

A 1 ms synthetic coupled P2/FSI/circulation fixture records the initial and
deformed endpoint values on eight interface faces. An independent reconstruction
checks all 24 sample gradients, tractions and two-sample temporal quantities;
the maximum traction discrepancy is 1.11e-16 Pa. See the [pinned run](../../validation/tetra-p2-wall-shear-v1/run.json)
and [independent audit](../../validation/tetra-p2-wall-shear-v1/audit.json).
Those two endpoints do not resolve a cardiac cycle or establish physiological
WSS, spatial convergence, clinical accuracy or a validated 3D solver.

`tetra_p2_fsi_circulation::run_observed` can collect an observation from each
accepted endpoint along with the completed run. Pressure probes and rejected
candidates are not observed. The returned list is discarded on an observer
error, cancellation or later run failure; caller-owned side effects cannot be
rolled back. The existing step limit bounds the number of observations, but
their allocation and calculation are caller-controlled and are not included in
the FSI work budgets.

The same synthetic fixture now saves the initial frame and every accepted
endpoint, including the moving mesh and P2 nodal velocity. Over 10 ms, an
independent reconstruction checked all 24 samples per frame for 10, 20 and
40 steps. Its maximum shear reconstruction discrepancy was 1.12e-15 Pa. The
maximum successive differences in sampled TAWSS were 0.0261 and 0.0132 Pa;
these are temporal differences, not exact errors. The observed runs' final
states and step records match the earlier unobserved runs exactly. The
[source-pinned run](../../validation/tetra-p2-wall-history-v1/run.json) and
[independent history audit](../../validation/tetra-p2-wall-history-v1/audit.json)
retain the frames and comparisons. This interval is still only 1.25% of the
synthetic cycle, on the same uncalibrated coarse mesh; the limitations above
continue to apply.

## Temporal shear metrics

`wall_shear_metrics` accepts typed times, references to `VolumeFields` frames,
explicit wall faces, a maximum face-sample work budget and cancellation. Every
frame must borrow the **same mesh object**. Equal counts or coordinates from a
separately constructed mesh are insufficient: this prevents silent mixing of
revisions or face identities.

The function reuses the core trapezoidal quadrature on actual time intervals,
separately integrating sampled shear magnitudes and sampled vectors. It returns
TAWSS, OSI and the maximum sampled WSS magnitude for each selected face. OSI is
`None` for zero integrated shear magnitude. The sample spacing must resolve
oscillation and extrema; these metrics do not infer a cardiac phase, an unseen
peak, periodicity or closure of a cardiac cycle.

Memory is proportional to the selected faces plus one face's temporal history,
not a copy of the full time-by-face tensor. The caller owns the input frames.
The face-sample budget bounds work, and cancellation returns no partial metrics.

## Reproduction and acceptance scope

The self-contained tests cover all 24 tetrahedron vertex permutations, outward
normals and compact correspondence, internal-face removal, disconnected volume
components, malformed topology, resource bounds and cancellation. Physical tests
cover exact affine gradients, flux conservation, Couette shear direction and
pressure independence, rigid rotation, Carreau–Yasuda viscosity, spatial rotation
covariance, planar Poiseuille convergence, nonuniform temporal windows, shear
reversal, zero-shear OSI and rejection of mismatched meshes or invalid fields.

```sh
cargo test --release --locked -p hemo-fields -p hemo-geom --test physics --test volume
cargo run --release --locked -p hemo-fields --example volume_fields -- \
  NEW_FIELDS.json 48
data/surrogate-3d-validation/environment/reference/bin/python scripts/validate_volume_fields.py \
  --input NEW_FIELDS.json --output NEW_COMPARISON.json
```

The optional bulk grid size is in 2–48. The independent checker uses the existing
pinned NumPy reference environment; standard Rust tests need no Python, external
assets or GPU. The example writes authored SI synthetic geometry, velocities,
pressures, all small-case gradients and face arrays, temporal results and
refinement observations. It creates the requested output exclusively.

For planar Poiseuille flow, `u_x = 0.25*(1-(y/0.002)^2)` m/s, viscosity is
0.004 Pa·s, the channel is 0.004 m high and the extruded width is 0.004 m.
Only the two y faces are walls; the z faces represent symmetry planes. Analytic
wall shear is 1 Pa and flow is `2.666666666666667e-6` m³/s. The P1 wall gradient
converges with first order and integrated volume flow with second order. The
three reversal frames are prescribed samples for temporal quadrature, not a
solution of unsteady momentum equations.

The [experimental SEGNN adapter](surrogate-3d.md) still has an unresolved
source-unit contract. Its arrays are not connected to this SI interface, the
twins, REST/MCP or scientific retention. This module does not establish a new
trained WSS model, physiological pressure, clinical validation, complete 3D
coupling or end-to-end latency acceptance.

## Verified source snapshot

The [check record](evidence/volume-fields-checks.json) pins **251 source,
contract, fixture and script files**, twelve successful commands and three
numerical/resource artifacts. **318 workspace release tests pass** on Rust 1.95
with default features and Rust 1.88 with CPU-only features. Clippy with warnings
denied passes on both, formatting and the MSRV GPU build check pass, and all
four opt-in RX 6600 XT regressions pass. Fifteen tests were added for volume
geometry and physical/temporal fields. Production dependency inspection confirms
that this module has no model, transport or storage dependency.

The [native workflow](evidence/volume-fields-workflow.json) preserves all small
manufactured-case inputs and outputs. The [independent NumPy check](evidence/volume-fields-independent.json)
passes 48 comparisons, including dense gradient solves, every boundary flux and
traction, temporal metrics and analytic refinement behavior. No reference model,
patient input or reused CFD sample is counted as independent accuracy evidence.

| Cross-channel subdivisions | Maximum wall-shear error | Outlet flow error |
| --- | --- | --- |
| 4 | 0.25 Pa | 1.6666667e-7 m³/s |
| 8 | 0.125 Pa | 4.1666667e-8 m³/s |
| 16 | 0.0625 Pa | 1.0416667e-8 m³/s |
| 32 | 0.03125 Pa | 2.6041667e-9 m³/s |

A separate 48×48×48 synthetic grid contains 117,649 vertices, 663,552 tetrahedra
and 27,648 boundary triangles. Observed geometry construction including grid
generation took **269 ms**; field postprocessing took **36.9 ms**. The whole
example process, including small cases, integration, serialization and cleanup,
took **538 ms** and used **160,508 KiB peak resident memory**; see the
[resource record](evidence/volume-fields-resources.json). These are single CPU
wall-time observations, not a benchmark distribution or full neural/API latency
acceptance. The large-grid divergence-theorem residual is about -3.37e-24 m³/s.

The collector preserved nine completed checks when `/usr/bin/time` was found to
be unavailable before workflow launch. It resumed only the remaining commands
using Python's `resource.getrusage`; source and prior log hashes were checked
before resuming. The original failure, resumption and measurement wrapper are
recorded explicitly. The source changes from the preceding delivered module are
the new geometry/fields code, its tests/example/checker, the geometry module
export and the lockfile's new workspace-crate entry. Existing numerical,
surrogate, API and retention implementations are unchanged.
