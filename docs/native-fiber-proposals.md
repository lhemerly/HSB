# Rule-based myocardial fiber proposals

A research prototype reuses the external [lifeX fiber generator](https://lifex.gitlab.io/fibers.html)
2.0.0 on the unchanged public SC-N-03 MRI-derived wall mesh. It produces a
spatial direction proposal that the existing uploaded-mesh API can simulate.
Automatic generation, anatomical landmark review and fiber correction are not yet
exposed by that API. The core preparation and mechanics remain Rust plus
svMultiPhysics; Python/NumPy provide independent development audits.

## Observed controls

The [published-example preflight](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/native-fiber-preflight-acceptance.json)
passes an analytical zero-angle slab, its proper rotated counterpart and the
published idealized LV: 1,816, 1,816 and 74,488 tetrahedra. The independent audit
checks unit orthogonal frames, exact source-cell correspondence, slab directions
and affine harmonic fields. PVTU export is explicit and lifeX's Cartesian fallback
for NaN fibers is disabled. `FI_PROVIDER=shm` resolves the observed default MPI
transport initialization failure using the supported shared-memory provider.

The [MRI proposal](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/native-fiber-mr-proposal.json) retains all 33,349
original vertices and 117,008 tetrahedra with unchanged source positions and
connectivity. Source label-2 interfaces propose endocardium; background interfaces
outside the acquisition-plane base propose epicardium. The existing artificial
cap proposes the base, and a cut-end surrogate proposes the apex. These are
reviewable assumptions, not identified anatomical landmarks. All 3,782
unclassified facets remain natural boundaries. LV BT angles are alpha +60/-60
and beta -20/+20 degrees from endocardium to epicardium.

P1 nodal `f0` is averaged at each tetrahedron centroid, explicitly normalized and
reordered into source cells. `HEART_LDRB_FIBER` stores the resulting LPS unit
vectors; `HEART_FIBER_CENTROID_NORM` stores pre-normalization vector lengths.
The latter is a cancellation diagnostic, not a calibrated confidence score:
56 cells fall below 0.25 and 1,031 below 0.5. Their field/mesh context needs review.
No nearest-point registration or hidden fallback is used.

The [actual owned API control](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/native-proposed-fiber-mr-api.json) uploads
400 original DICOMs, selects the 20-image phase and supplied expert-contour raster,
prepares the annotated mesh and runs the
[explicit four-step setup](../examples/native-solid/mr-myocardium-proposed-fiber-ramp-setup.json)
through the relocated v26 runner. All four steps meet declared nonlinear stopping,
source-cell and pressure-interface checks, independent active/passive force,
inertia, reaction, Newmark kinematics and positive-Jacobian gates. Both saved
motion frames and all eight model/nine run artifact downloads pass after restart.
The native solve takes 94.38 seconds; the complete API test takes 143.66 seconds.
This verifies spatial-field integration; it does not establish anatomical fibers,
physiological deformations or a full spatial-fiber cardiac cycle.

## Reusing the development audit

Install lifeX separately from its [official record](https://zenodo.org/records/13941186).
The receipt retains publisher checksums, local hashes and distribution notices;
the runtime and publisher meshes are not bundled. The published download terms
and extracted generic core notices differ, so this milestone treats the binary
as an external private research installation.

Use a tagged ASCII Gmsh tetrahedral source and a one-rank PVTU piece exported by
lifeX. Preserve mesh units, tags, apex, angles and complete native parameter log.
In Python with NumPy, audit the published slab using:

```python
import sys
from pathlib import Path
sys.path.insert(0, "scripts")
from native_fiber_reference import audit
report = audit(Path("slab_cubic.msh"), Path("fibers_slab_cubic_000000.0.vtu"),
               scale=0.001, expected_axis=[1, 0, 0], slab=True)
assert report["passed"]
```

`include_field=True` additionally returns source points, source cells, ordered
unit directions and pre-normalization centroid norms. The independent reader
admits the observed large single-block exports under explicit finite audit
budgets; production parser limits are unchanged. MRI apex coordinates, tagged
meshes, vector fields and patient geometry remain in private validation storage.
The image-specific tagging/export controller is still a prototype rather than a
shipped producer command.

[Focused verification](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/native-fiber-integration-verification.json) records
28 API regressions, Clippy/format, two existing reference regressions, four current
fiber audits and actual native/restart controls. Integrating a bounded external
producer into owned jobs, preserving editable field lineage and resolving
anatomical assumptions are the next feature work. Patient microstructure,
measured-motion comparison, tissue calibration, GPU and medical validation remain
open.
