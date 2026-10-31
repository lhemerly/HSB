# Preparing the svMultiPhysics pipe for Heart

The [external FSI review](external-fsi-comparison.md) identified a pinned
upstream hexahedral fluid/solid pipe. The preparation scripts now subdivide
that **specific** input into tetrahedra and preserve its named boundaries.
They do not run either FSI solver or establish physical units or material
equivalence.

For each hexahedron, the converter adds a cell center and one shared center
per quadrilateral face. It joins the cell center to four triangles around each
face center, yielding 24 tetrahedra. Face centers are computed in a consistent
coordinate order across the two domains. The converter rejects inconsistent
face cycles, degenerate cells, nonpositive hexahedral Gauss-point Jacobians,
unmatched surface tags, and differences between integrated hexahedron and
tetrahedron volume larger than `1e-10` relative. It writes the original-to-new
vertex parent lists and outward-oriented boundary triangle IDs; it does not
interpolate or export the reference pressure or velocity fields.

The checked [conversion receipt](evidence/svmultiphysics-pipe-tetra-receipt.json)
and [independent audit](evidence/svmultiphysics-pipe-tetra-audit.json) report:

| Domain | Input hexes | Output points | Output tetrahedra | Boundary triangles |
| --- | ---: | ---: | ---: | ---: |
| Fluid | 1,600 | 8,509 | 38,400 | 1,920 |
| Solid | 320 | 2,288 | 7,680 | 2,688 |

The two tagged interfaces contain the same 1,280 triangles and 656 vertices.
The audit reconstructs tetrahedron faces and parent positions independently,
checks all seven surface tags against the upstream quadrilaterals, and checks
outward orientation. Both generated meshes passed Heart's native volume
admission ([fluid](evidence/svmultiphysics-pipe-fluid-admission.json),
[solid](evidence/svmultiphysics-pipe-solid-admission.json)). The native
`SurfaceMotion` constructor also accepted all matched faces and reproduced a
linear test field with zero observed component error. Its transpose transfer
preserved total force and virtual work for one synthetic dimensionless field,
with zero observed discrepancy in that test
([report](evidence/svmultiphysics-pipe-interface.json)). Three deliberately
corrupted geometry or tag inputs were rejected; a separate rerun reproduced
both meshes, parent maps, tags and receipt byte-for-byte.

The admission and interface probes used a **placeholder** scale of one metre
per source coordinate unit because the native API requires SI coordinates.
This does not establish the case's physical units. Admission checks topology,
not nonadjacent cell intersections or general mesh quality. The subdivision
changes the finite-element space and can change curved or warped element
geometry and interpolation, so matching total volume and interface topology
does not prove numerical equivalence to the hexahedral calculation.

The converted fluid mesh also passes [native P2 model admission](evidence/svmultiphysics-pipe-p2-admission.json)
with 56,377 velocity nodes. An [independent element-pattern count](evidence/svmultiphysics-pipe-p2-pattern.json)
finds 16,267,756 sparse entries, above the default budgets; the probe explicitly
raises those budgets. A separate [fixed-wall fluid probe](svmultiphysics-pipe-fluid-probe.md)
also completes one pressure-driven step. Neither result establishes FSI accuracy.

To reproduce with Python, NumPy, Rust 1.88 and network access:

```sh
python3 scripts/fetch_svmultiphysics_pipe.py /tmp/heart-sv-pipe-source
python3 scripts/prepare_svmultiphysics_pipe_tetra.py /tmp/heart-sv-pipe-source /tmp/heart-sv-pipe-tetra
python3 scripts/audit_svmultiphysics_pipe_tetra.py /tmp/heart-sv-pipe-source /tmp/heart-sv-pipe-tetra /tmp/heart-sv-pipe-tetra/audit.json
cargo run -p hemo-fields --example svmultiphysics_pipe_interface --features hemo-coupling/surface-traction --locked -- /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json /tmp/heart-sv-pipe-tetra/native-interface.json
```

Both output directories must not already exist. The fetcher verifies sizes and
SHA-256 values from the pinned upstream LFS pointers and may leave a partial
directory on network failure. Direct pinned downloads were verified in this
workspace, while the Python fetcher's real network path could not be exercised
here because Python DNS access was blocked; its size and hash checks have
offline tests. The exact acquired files and checks are retained locally in
`validation/external-fsi-svmultiphysics-v1` relative to the workspace root.

The [finite-strain static solid](hyperelastic.md) passes an
[affine patch on this geometry](svmultiphysics-solid-patch.md), and its
[standalone dynamic state](hyperelastic-dynamics.md) passes one manufactured
step. Its constitutive stress and tangent action also pass a [selected
source-equation comparison](svmultiphysics-material-parity.md) with the pinned
upstream material law. Finite-strain dynamics now has a [standalone matching-interface FSI
path](hyperelastic-matching-fsi.md) tested on a separate synthetic case. Next,
establish the source unit convention and gauge, match the pipe boundary laws,
and compare both solvers over the same time window. The upstream pipe FSI has
not yet been run here; this is not an independent FSI accuracy result.
A [bounded coupled-probe plan](svmultiphysics-pipe-fsi-probe-plan.md) records
the first attempt on these converted meshes and its remaining differences.
Its [setup preflight](evidence/svmultiphysics-pipe-fsi-preflight.json) admits
both meshes, 1,280 interface faces and 96 axial solid constraints; this does
not establish that the coupled step converges. The [first coupled trial](evidence/svmultiphysics-pipe-fsi-first-attempt.json) did
not converge: after its first fixed-point update, the second structural trial
failed the declared energy acceptance check. That trial accepted no FSI step.
An [instrumented repeat](evidence/svmultiphysics-pipe-fsi-energy-diagnostic.json)
reproduced that failure: the second energy residual was about `1,288` against
an allowed `279` in the probe's numerical energy unit. Kinetic energy rose
from about `317` to `211,244` between the two structural trials. These two
trials suggest sensitivity to the fixed-point update but do not prove its cause.
A later [extended multisecant trial](svmultiphysics-pipe-fsi-warm-80-plan.md#observed-result)
accepted one coupled step and passed an independent solid/interface audit.
Its source units, numerical refinement and agreement with the upstream solver
remain unverified.
