# Owned exam meshing jobs

The exam API can now generate a matching tetrahedral volume from an imported,
caller-reviewed anatomy. The workbench's **Generate mesh from anatomy** control
starts the same job. A ready generated mesh can feed model preparation directly;
the user does not need to download and reupload it. Segmentation and justified
material/support/load choices remain explicit inputs. This is a research workflow
with no physiological or medical acceptance.

## Host setup

Install a trusted TetGen separately and build the current `hemo-sim` alongside
`hemo-api`. Create an operator-owned JSON configuration:

```json
{
  "runner": "/path/to/hemo-sim",
  "mesher": "/path/to/tetgen"
}
```

Set `HEMO_EXAM_MESH_CONFIG` to that file when starting `hemo-api` or the Linux
preview's `./heart workbench`. It accepts no solver settings or shell fragments
from HTTP callers. Meshing configuration is independent of
`HEMO_EXAM_NATIVE_CONFIG`: generating a mesh requires no svMultiPhysics, MPI or
PETSc installation. The separate 3D configuration remains necessary for model
preparation and native simulation. `/v1/capabilities` reports
`exams.native_meshing_jobs` independently of `native_static_solid_jobs`.

## Requests and retained assets

| Request | Behavior |
| --- | --- |
| `POST /v1/exams/{id}/meshes` | JSON `{"anatomy_id":"UUID"}`; requires the current exam-policy acknowledgment. Returns 202 and an owned status URL. |
| `GET /v1/exams/{id}/meshes/{mesh_id}` | Read status, source/runtime hashes, summary and retained artifact inventory. |
| `DELETE /v1/exams/{id}/meshes/{mesh_id}/job` | Request cancellation; wait for a terminal state before another exam job or deletion. |
| `DELETE /v1/exams/{id}/meshes/{mesh_id}` | Delete the generated mesh and its snapshots/diagnostics. Existing model copies remain retained. |
| `GET /v1/exams/{id}/meshes/{mesh_id}/artifacts/{artifact}` | Retrieve one allowlisted owned artifact with retained size/hash checks. |

Jobs use `processing`, `ready`, `failed`, `cancel_requested` and `cancelled`.
The exam's `meshes` list supports response-loss reconciliation and reopening a
study. There are at most four retained mesh jobs per exam, and one active exam
operation at a time. Only the authenticated owner can read, cancel or delete
them; foreign and missing assets return 404.

`anatomy.json`, `review.json` and `surface.vtp` snapshot the exact source revision.
Ready jobs expose `mesh.vtu`, `meshing.json`, `mesher.log` and `driver.log`.
Failed/cancelled jobs expose available diagnostics and source snapshots, with no
`mesh.vtu` result. Executable hashes are checked before and after execution.
API cancellation kills the runner; its parent-death guard also stops the nested
mesher. Interrupted jobs become failed during storage recovery. Ready artifacts
remain readable after restarting without native execution configured.

The API uses an outer 280-second wall, 260-second CPU, 3 GiB address-space and
100 MB per-file limit. The host's artifact-byte quota also bounds the job
directory. The [CLI](anatomy-meshing.md) retains its own native and admission
resource limits, strict manifold checks and verified original-coordinate/boundary
partition correspondence. Vertex, tetrahedron and added-point count caps are
removed; representable indices and storage/process budgets remain. It does
not repair surfaces, infer hole points or guarantee a requested quality target.

Current runners use [verified image-grid conditioning](anatomy-meshing.md#verified-image-grid-conditioning)
when the owned anatomy report provides grid metadata. The original physical
surface and coordinates remain the correspondence reference. No request or
runtime-config field changes are required. The
[public CT myocardium control](evidence/image-grid-anatomy-meshing.json) passes
763,223-tetrahedron meshing and all seven artifact hashes after restart. The
caller review is a research-control attestation, not independent anatomical
validation. The v23 runner predates this conditioning path.

To prepare a model, send the existing multipart solid-model request with
`options={"anatomy_id":"UUID","mesh_id":"UUID"}` and `setup`. Omit the `mesh`
field. Alternatively, retain the existing uploaded `mesh` plus `setup` path and
omit `mesh_id`. Both sources together, or neither, are rejected. A generated mesh
must be ready, owned by the same exam and bound to the selected current anatomy.
The model retains its own mesh and review copies, `source_mesh_id` and hashes.
Deleting the original mesh or replacing anatomy does not invalidate that model.

Retention policy `private-exams-v5` includes generated-mesh snapshots and native
diagnostics. They stay private until mesh/model/exam deletion as applicable and
never enter the scientific publication repository. A caller review remains an
attestation; it does not establish independent anatomical or clinical validation.

## Observed integration

The actual client module completes a synthetic upload/anatomy → server mesh →
model → native run → verified artifacts flow through the real Axum router and
store over stdio. It also checks deletion of the mesh while preserving the model.
The public SC-N-03 human cine case completes the owned API path using generated
meshing, the existing explicitly assumed unit-load case and native svMultiPhysics.
It retains source/timing/interface snapshots and passes restart recovery and
model preservation after mesh deletion. The [feature receipt](evidence/exam-meshing-api.json)
records unchanged independent force/energy and 20,640-facet pressure-binding
checks. Both native result files match the earlier supplied-mesh unit-load
control byte for byte. The nested-process cancellation test, legacy-record
recovery, owner/review gates and OpenAPI's 70-operation inventory also pass.
Package observations remain separate. These tests do not establish a network listener or
browser rendering, automatic segmentation, physiological setup or medical accuracy.

The [v23 package protocol](evidence/linux-preview-owned-meshing-protocol.json)
also runs the client and API library from the published source through a relocated
packaged `hemo-sim`, with external TetGen/svMultiPhysics. Its generated-mesh/model
flow and native static trial pass, including independent discrete balance. The
packaged API executable's metadata and contract match separately; no server
listener or browser acceptance is inferred from the library/stdio protocol.
