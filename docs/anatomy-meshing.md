# Mesh an imported anatomy with an existing mesher

`hemo-sim mesh-anatomy` replaces the separate development surface conversion,
native TetGen invocation and volume conversion with one Rust command. It uses
a trusted, separately installed TetGen executable; no mesher is linked or
bundled. The operator remains responsible for that installation and its terms.

```sh
hemo-sim mesh-anatomy \
  --anatomy-report /private/anatomy/anatomy.json \
  --surface /private/anatomy/surface.vtp \
  --mesher /path/to/tetgen \
  --output /private/new-mesh

hemo-sim prepare-anatomy-solid \
  --anatomy-report /private/new-mesh/anatomy.json \
  --surface /private/new-mesh/source-surface.vtp \
  --mesh /private/new-mesh/mesh.vtu \
  --setup /private/reviewed-setup.json --output /private/new-model
```

The input report must have the imported-labelmap schema, DICOM BIPED LPS metre
coordinates, the exact surface hash and a declared closed surface. The parser
also requires an actually closed, positive-volume surface. These are data and
geometry checks, not independent anatomical review. Direct CLI reports remain
caller assertions; the [exam API](exam-anatomy-api.md) generates owned reports.

The command retains the original physical surface and preserves its source
vertices and facets after any coordinate conditioning. It requests `-pYq1.4/5C`: surface-preserving tetrahedralization,
radius-edge target 1.4, minimum-dihedral target five degrees and the native
consistency check. There is no fixed added-point count cap. Quality targets are requests, not
guarantees. There is no surface repair, smoothing, invented hole point or region
inference. A fully enclosed cavity needing an explicit mesher hole specification
is unsupported by this command; an output that fills it fails exact-boundary
matching. Additional profiles and hole specifications require explicit contracts.

## Verified image-grid conditioning

`--conditioning auto` is the default. If the anatomy report supplies the mask
origin, dimensions and voxel axes, Rust verifies that every surface vertex is
on the declared half-voxel lattice within `1e-9` voxel coordinates and `1e-12` m
reconstruction error. Duplicate lattice positions, out-of-grid vertices, incomplete
metadata, singular affines and non-lattice surfaces reject before launching the
mesher. Reports with no grid metadata retain direct physical-coordinate meshing.
`--conditioning image-grid` requires verified grid metadata;
`--conditioning physical` explicitly uses the original metre coordinates.

The conditioned native PLC has integer half-voxel coordinates and the same facet
connectivity. Reflected grids use a reflected lattice axis to keep the world
mapping orientation positive. Native nodes map back through the affine; every
original source node must be found once, independent of native row order or IDs,
and receives its original Float64 coordinate values exactly. Physical topology,
relative determinant, boundary correspondence and volume checks then run normally.
There is no surface repair, smoothing, resampling or new Python runtime dependency.

Image-grid conditioning changes the Delaunay/refinement metric for anisotropic
or skewed grids. Native quality requests apply in that metric; they do not certify
physical element quality or solver convergence. `meshing.json` records the method,
transform, observed errors, native input hash and restored node hash. The output
VTU and top-level coordinate declaration remain in metres. Conditioned jobs also
retain `physical-surface.smesh` and `restored.node`; raw native node coordinates
are lattice coordinates. Private API artifact allowlists remain unchanged.

Linux execution uses `setpriv`/`prlimit`, a parent-death kill signal, no stdin,
a cleared environment, one OpenMP thread, 90 native CPU seconds, 120 native wall
seconds, 2 GiB native address space and 100 MB per native file. Conversion has no fixed vertex or tetrahedron count ceiling. The strict anatomy
manifold contract, checked sizes, representable indices, input/output byte budgets
and existing `1e-12` relative-determinant floor still apply. Admission
has a separate 120-second cancellation budget. These limits do not certify mesh
quality for a particular numerical solver.

Before writing `mesh.vtu`, every original source vertex must remain bit-identical
on the volume boundary (zero signs normalized). Unchanged facets match by vertex
identity. Added boundary vertices are admitted only when the resulting triangles
form an oriented planar partition of each original facet: points stay in the
parent triangle, interior edges pair oppositely, parent edges cover once without
gaps or overlaps, and area agrees within `1e-9` relative error. Plane tolerance is
`1e-9` times the longest parent edge plus coordinate roundoff allowance. A spatial
lookup proposes a parent; these checks must independently verify it. No coordinate
snapping or approximate replacement of original vertices occurs. Positive volume
agreement remains within `1e-8` relative error. A native zero exit code alone
cannot pass. Interface ranges bind to all verified descendant boundary triangles
for [pressure selection](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/label-interface-pressure.md). The receipt records source
and volume facet counts, refined parents, added boundary points and observed errors.

The new private directory retains `anatomy.json`, `source-surface.vtp`,
`surface.smesh`, native output tables/logs and `meshing.json`. Success is reported
as `meshed_unvalidated` with a mesh hash and correspondence details. Native or
admission failure leaves a failed receipt and diagnostics. Existing destinations
are refused. The resulting mesh still needs explicit materials, supports, loads,
anatomical review and numerical/medical validation before predictive use.

## Verification scope

The native tetrahedron control checks real TetGen output, exact boundary mapping,
VTU import and private file modes. Negative CLI controls reject mismatched source
hashes, failed/empty native output and a successful native process that changes
anatomy coordinates. The original conversion checks remain in the thin developer
example, which calls the same shared Rust interchange implementation.

The [historical public-human receipt](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/anatomy-meshing.json) records the
SC-N-03 expert-contour control in physical-coordinate mode. Native meshing completes in 4.47 seconds. Its admitted
33,349 vertices, 117,008 tetrahedra and all 56,100 boundary facets produce a VTU
byte-identical to the earlier manual workflow; subsequent explicit pressure-case
preparation is also byte-identical. The separate geometry auditor passes all
geometric checks. Its older 5,000-vertex/25,000-cell preview-size gate still fails
and is retained; that historical run used the former 100,000/500,000 anatomy
profile. Current source removes those count caps. The case's earlier native/API solver checks remain separate evidence;
the solver is not rerun merely because an identical mesh was regenerated.

The [v22 package control](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/linux-preview-anatomy-meshing-control.json)
also executes the command through a relocated Linux archive and reproduces the
same mesh and prepared case. The source/file receipt checks 3,188 files against
the published source tree before and after building. Native TetGen remains an
external installation. The earlier v21 archive predates this command.

The [owned meshing API](exam-meshing-api.md) now runs this command as a bounded
background job and connects its result to workbench model preparation. Automatic
segmentation and independently justified physiological setup remain open. The
v22 archive predates that API/workbench integration; the verified v23 archive
includes it, with [separate package evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/linux-preview-owned-meshing-protocol.json).

## Automatic CT reconstruction control in current source

The [current aggregate receipt](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/reconstruction-boundary-subdivision.json)
records the original CTACardio left-ventricle mesh: 86,215 vertices, 352,713
positive tetrahedra and 114,320 boundary triangles. All 57,158 source coordinates
remain exact; four added boundary points subdivide eight source facets. Relative
volume error is about `1.01e-14`. The separate owned API control uses the retained
one-voxel correction, so its mesh has 86,217 vertices and 352,577 tetrahedra. It
passes all seven artifact hashes after restart and foreign-owner denial. These
are CPU router/library controls; a network listener and GPU were not observed.

The direct physical-coordinate myocardium trial remains failed with a native
overlapping-segments diagnostic. The [current image-grid control](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/image-grid-anatomy-meshing.json)
avoids that failure without repairing the physical surface: all 129,568 source
vertices and 259,132 facets remain exact in the admitted 189,190-vertex,
760,708-tetrahedron mesh. A separate corrected-reconstruction API control admits
189,596 vertices and 763,223 tetrahedra, with all seven artifact hashes passing
after restart. Independent physical geometry checks pass; the historical
5,000/25,000 preview-size check stays explicitly failed. Reliable meshing across
all regions and datasets is still pending. The v23 archive predates these changes.

The corrected CT mesh also completes owned model preparation and eight artifact
hash checks after restart. The generated 18.5 MB case contains geometry-sized
face lists and uses the 100 MB geometry budget, separate from the 16 MB caller
setup budget. The original-prediction CLI model runs static svMultiPhysics/PETSc
with arbitrary E=100,000 Pa, nu=0.3, 1 Pa pressure on 100,223 label-46 facets and
all 158,909 other facets clamped. Its independent force/reaction/energy, constraint,
strain and deformed-element checks pass under the unchanged balance protocol.
This artificial support/load control does not establish physiological behavior.

The separate exact-interface auditor reaches its source-area summary check after
matching pressure face coordinates and sign, then fails: independent area differs
from the recorded summary by `1.49e-12` relative against a `1e-12` relative gate.
That historical failed diagnostic and original summary are retained. The
[current corrected-CT API control](automatic-ct-simulation-api.md) regenerates the
assessment with compensated Float64 area sums and passes the unchanged exact
interface audit. It also runs the same owned model through native execution and
independent force/energy checks. Anatomical validation, spatial convergence and
GPU execution remain open.
