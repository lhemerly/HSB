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

The command preserves every source coordinate and facet when writing the native
PLC. It requests `-pYq1.4/5C`: surface-preserving tetrahedralization,
radius-edge target 1.4, minimum-dihedral target five degrees and the native
consistency check. There is no fixed added-point count cap. Quality targets are requests, not
guarantees. There is no surface repair, smoothing, invented hole point or region
inference. A fully enclosed cavity needing an explicit mesher hole specification
is unsupported by this command; an output that fills it fails exact-boundary
matching. Additional profiles and hole specifications require explicit contracts.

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
for [pressure selection](label-interface-pressure.md). The receipt records source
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

The [public-human receipt](evidence/anatomy-meshing.json) records the SC-N-03
expert-contour control. Native meshing completes in 4.47 seconds. Its admitted
33,349 vertices, 117,008 tetrahedra and all 56,100 boundary facets produce a VTU
byte-identical to the earlier manual workflow; subsequent explicit pressure-case
preparation is also byte-identical. The separate geometry auditor passes all
geometric checks. Its older 5,000-vertex/25,000-cell preview-size gate still fails
and is retained; that historical run used the former 100,000/500,000 anatomy
profile. Current source removes those count caps. The case's earlier native/API solver checks remain separate evidence;
the solver is not rerun merely because an identical mesh was regenerated.

The [v22 package control](evidence/linux-preview-anatomy-meshing-control.json)
also executes the command through a relocated Linux archive and reproduces the
same mesh and prepared case. The source/file receipt checks 3,188 files against
the published source tree before and after building. Native TetGen remains an
external installation. The earlier v21 archive predates this command.

The [owned meshing API](exam-meshing-api.md) now runs this command as a bounded
background job and connects its result to workbench model preparation. Automatic
segmentation and independently justified physiological setup remain open. The
v22 archive predates that API/workbench integration; the verified v23 archive
includes it, with [separate package evidence](evidence/linux-preview-owned-meshing-protocol.json).

## Automatic CT reconstruction control in current source

The [current aggregate receipt](evidence/reconstruction-boundary-subdivision.json)
records the original CTACardio left-ventricle mesh: 86,215 vertices, 352,713
positive tetrahedra and 114,320 boundary triangles. All 57,158 source coordinates
remain exact; four added boundary points subdivide eight source facets. Relative
volume error is about `1.01e-14`. The separate owned API control uses the retained
one-voxel correction, so its mesh has 86,217 vertices and 352,577 tetrahedra. It
passes all seven artifact hashes after restart and foreign-owner denial. These
are CPU router/library controls; a network listener and GPU were not observed.

The 129,568-vertex CT myocardium now passes the removed parser cap, but native
TetGen boundary recovery exits with an overlapping-segments diagnostic. Its
root cause is not independently established; no repaired geometry or accepted
volume mesh is claimed. Therefore reliable automatic meshing across regions is
still pending. The v23 archive predates these changes.
