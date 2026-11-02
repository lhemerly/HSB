# Automatic CT to a static research simulation

The backend connects an owned CT reconstruction and immutable correction to
myocardium selection, volume meshing, explicit model preparation, native execution
and private result downloads. The visualizer remains a separate client project.
The worked setup is a static numerical control with artificial supports and
material values; it does not predict a beating patient's heart.

Configure the [CT reconstruction worker](exam-reconstruction-api.md),
[meshing runtime](exam-meshing-api.md) and [native static-solid runtime](exam-solid-api.md).
They reuse separately installed TotalSegmentator, TetGen and svMultiPhysics/PETSc.
The runtime-configured Rust adapter handles meshing, original-coordinate
restoration, boundary labels, model admission, jobs and artifact ownership.

After [uploading the DICOM exam](exam-api.md), use these existing routes in order.
Use bearer authentication and each operation's required exam-policy acknowledgment.
IDs and source hashes come from the returned resources; do not construct them.

| Step | Request | Completion |
| --- | --- | --- |
| Reconstruct | `POST /v1/exams/{exam}/reconstructions` with selected `series_id` and `profile: "ct_whole_heart"` | Poll the returned reconstruction until `ready`; inspect individual part status. |
| Correct, when needed | `POST .../reconstructions/{reconstruction}/corrections` with `options` and aligned `labelmap` | Keep the original revision and poll the new revision. See the [correction contract](exam-reconstruction-api.md). |
| Select myocardium | `POST .../reconstructions/{revision}/anatomy` with `{"label":44}` | Poll `GET /v1/exams/{exam}` until its selected anatomy is `ready`. |
| Review | `PUT .../anatomy/{anatomy}/review` with the required review checks | Review is bound to that exact anatomy revision; caller attestation is distinct from independent anatomical validation. |
| Mesh | `POST .../meshes` with `{"anatomy_id":"..."}` | Poll the returned mesh until `ready`; inspect correspondence and conditioning in `meshing.json`. |
| Prepare | `POST .../solid-models` multipart `options={"anatomy_id":"...","mesh_id":"..."}` and `setup` | Poll the returned model until `ready`. The generated mesh is consumed directly. |
| Execute | `POST .../solid-models/{model}/runs` with explicit backend and resource profile | Poll the returned run until terminal. `completed_unvalidated` records native completion. |
| Download | `GET` the resource's allowlisted `/artifacts/{artifact}` routes | Verify returned artifact sizes and hashes; ownership applies after restart too. |

The [example setup](../examples/native-solid/ct-myocardium-unit-load-setup.json)
declares E=100,000 Pa, nu=0.3, 1 Pa internal pressure on the supplied LV blood-pool
interface (label 46), and zero displacement on all remaining surfaces. These
values and supports are arbitrary research assumptions. The setup intentionally
requires matching label-interface provenance; it cannot be applied to arbitrary
unclassified meshes by guessing boundary names.

For the worked CPU control, the execution request is:

```json
{
  "linear_backend": "petsc-gamg",
  "resource_profile": "anatomy",
  "acknowledge_research_only": true
}
```

Inspect `execution.json`, `displacement.json` and the two native VTU frames.
The frames are massless static pseudo-steps, not physical-time heart contraction.
Independent pressure-interface and force/reaction/energy audits are separate
from the API's completion status. Physiological materials, supports, loading,
fibers, dynamics, convergence, anatomical validation and clinical-use validation
remain separate work. Device support must be verified before claiming GPU use.

Area summaries use compensated Float64 summation. Surface coordinates,
connectivity, labels and review requirements retain their existing contracts;
older immutable records and failed diagnostics remain available as recorded.

## Observed public CT control

The [aggregate evidence](evidence/automatic-ct-native-api.json) starts with the
previously verified original CT upload, pretrained prediction and immutable
one-voxel correction. Inference is not rerun in this continuation control. Fresh
myocardium selection uses the corrected-label geometry; volume meshing
admits 189,596 vertices and 763,223 tetrahedra. The same owned model then completes
svMultiPhysics/PETSc through the API. All 67 source, anatomy, mesh, model and result
artifacts pass size/hash and foreign-owner checks after reopening without native
execution configured. This exercises the router/store library; no live network
listener or browser appearance is claimed.

The independent exact-interface audit passes on all 100,223 pressure facets, and
the unchanged balance protocol passes force, reaction, energy, constraints,
small-strain and deformed-element checks in both static pseudo-steps. Interface
area agrees to about `1.23e-16` relative after compensated summation, under the
original `1e-12` gate. Earlier immutable records retain their original summaries
and failed diagnostics. Spatial convergence, broader anatomy coverage and
physiological or clinical validation remain open. The v23 archive predates this
source feature and was not rebuilt.


The [v24 local archive](linux-preview.md#current-local-archive-v24) now includes
this API, the explicit setup example and optional model adapters. The
[relocated packaged-runner control](evidence/linux-preview-v24-ct-native-api.json)
repeats meshing, model preparation, native execution, both independent audits and
67 restart downloads using its actual `hemo-sim` binary. Native 3D and pretrained
model environments/weights remain external; no live listener or GPU is claimed.
