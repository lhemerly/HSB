# Blender correction and native geometry reimport

Use the local research MCP service to export a preview GLB and save the JSON response from `inspect_dicom_job` as `job.json`. The handoff checks the SHA-256 of the exact GLB against the preview hash in the job receipt. It converts glTF Y-up metres to Blender Z-up metres at scene scale 1. The source model and source receipt stay separate from each exported revision.

```sh
B=/path/to/blender
M=/path/to/hemo-mcp
S=scripts/blender
"$B" -b --factory-startup --disable-autoexec --python-exit-code 1 \
  --python "$S/heart_handoff.py" -- prepare --source preview.glb \
  --provenance job.json --out handoff
```

Open `handoff/editable.blend`. Review the segmentation against its registered source. Save changes to a separate `edited.blend`. Apply geometry modifiers, finish triangulation and check each face material. The myocardial outer boundary uses `epi`, the cavity boundary uses `lv_endo` and the reviewed basal truncation uses `base`. Check normals relative to the wall tissue on both surfaces. A whole myocardium segmentation and an independently closed blood-pool segmentation do not supply those boundaries by themselves. Leave cases with unresolved anatomy at preview.

Record the reviewer, evidence used to identify those boundaries, and actual edit in a local `review.json`. Use `sha256sum` on the original GLB, the saved job receipt and the edited Blender file. For the face totals, run the following in Blender's Python Console on the edited scene after assigning materials to all faces.

```python
from collections import Counter
dict(Counter(ob.data.materials[f.material_index].name for ob in bpy.context.scene.objects if ob.type == 'MESH' for f in ob.data.polygons))
```

The review file has this structure. Substitute actual hash values and integer counts.

```json
{
  "schema": "heart-blender-review-v1",
  "source_sha256": "<original GLB SHA-256>",
  "source_provenance_sha256": "<job.json SHA-256>",
  "edited_blend_sha256": "<edited.blend SHA-256>",
  "reviewer": "<reviewer identifier>",
  "semantic_basis": "<evidence for the reviewed surfaces>",
  "correction": "<what changed>",
  "boundary_face_counts": {"epi": 0, "lv_endo": 0, "base": 0}
}
```

Run the native reimport with the same local MCP storage and owner as the downstream meshing job.

```sh
export HEMO_DATA_DIRECTORY=/path/to/local/mcp-store
export HEMO_OWNER_ID="your-owner-uuid"
"$B" -b --factory-startup --disable-autoexec --python-exit-code 1 \
  --python "$S/heart_handoff.py" -- reimport --source preview.glb \
  --provenance job.json --handoff handoff/handoff.json --review review.json \
  --blend edited.blend --mcp "$M" --out revision-01
```

The revision directory contains `corrected.glb`, the native topology, orientation, scale and tag diagnostics in `validation.json`, and the hash chain in `correction.json`. Check the status in the correction receipt. Only `geometry_validated` has a persisted model ID for meshing. Each subsequent revision uses a fresh directory. Review statements are local attestations. The application verifies their binding to particular files and checks the mesh numerically. Expert review supplies the anatomical interpretation.

## Reproduce the synthetic winding correction

```sh
scripts/blender/check_synthetic_lv.sh "$B" "$M" /tmp/heart-lv-new-run
```

This constructs the analytic myocardium used in the native `make_lv_shell` tests, introduces one reversed apical facet and restores that specific facet in Blender. It checks that the native importer rejects the original, accepts the corrected export, preserves the reviewed face totals and preserves the SI bounds. The script writes the original GLB, the edited Blender scene, before/after native reports and correction provenance in the new directory. Physics and meshing run separately on `revision/corrected.glb`.

## Render a six-second turntable

```sh
"$B" -b --factory-startup --disable-autoexec -t 3 --python-exit-code 1 \
  --python "$S/render_heart_preview.py" -- preview.glb surface-preview.mp4
```

The renderer needs local FFmpeg with H.264 and drawtext support. It colours separate objects for presentation and prints the input and movie SHA-256 values. This clip depicts static geometry from different viewpoints.
