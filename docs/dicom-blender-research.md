# Local DICOM and Blender research workflow

Launch `hemo-mcp --stdio` with a private `HEMO_DATA_DIRECTORY` and `HEMO_OWNER_ID`. Request `initialize`, send `notifications/initialized`, then discover the input and output schemas with `tools/list`. The job client in `scripts/dicom_replay/replay.py` exercises these same calls.

## Image and label inputs

Place classic, native uncompressed single-frame grayscale CT or MR Part 10 files in one directory with the extension `.dcm`. Select one series with `series_uid` when the directory contains several. Inconsistent frames of reference, cardiac phases, orientations, spacings and repeated planes require resolution before reconstruction. The ingest receipt contains ordered grid axes in patient LPS metres and a sorted list of instance SHA-256 hashes. Changes in slice content invalidate that registration.

For existing labels, provide an attached three-dimensional uint8 NRRD and a UTF-8 JSON manifest. Voxel order is x fastest. Accepted encodings are raw and gzip. Specify LPS or RAS, the full origin and three direction vectors. Units default to millimetres, or use explicit matching units on all spatial axes. A registered label map must match the source dimensions and voxel coordinates. Background is zero. Provide one distinct name for every observed foreground value.

```json
{
  "schema": "heart-registered-labelmap-v1",
  "series_uid": "<selected DICOM SeriesInstanceUID>",
  "source_sha256": ["<one lowercase SHA-256 hex digest per instance>"],
  "labelmap_sha256": "<digest of the entire NRRD file>",
  "labels": {"1": "reviewed_structure"},
  "review_status": "reviewed",
  "provenance": "<who reviewed this label map, source and review receipt>"
}
```

A prediction retains `predicted_unvalidated` status until an actual review occurs. `start_dicom_reconstruction` verifies the registration and produces independent voxel-boundary meshes per label. Interfaces shared by two labels occur on both surfaces. This preserves what the source labels describe for editing. A mechanical wall requires its own reviewed, consistently oriented boundary.

The optional CPU adapter in `integrations/task253/dicom_worker.py` needs a locally installed Task253 weights directory, TotalSegmentator 1.5.7, nnunet-customized 1.2, PyTorch and SimpleITK. Configure their paths in `HEMO_SEGMENTATION_MODEL`, `HEMO_SEGMENTATION_WORKER` and `HEMO_SEGMENTATION_PYTHON`. The Rust server supplies the selected directory and series UID, isolates the worker network, enforces limits, rechecks its source and validates the returned NRRD. The adapter checks the three weight-file digests before and after inference. The adapter carries forward the pinned prediction code from the pre-refactor repository. It accepts only CT for this model. A zero-foreground result has diagnostic code `heart_not_detected`.

## Corrected geometry and physics

Export a `preview_ready` asset and follow the [Blender handoff instructions](../scripts/blender/README.md). Preserve the original GLB and its receipt, edited Blender scene, source-specific boundary review, corrected GLB and native validation report. The reimport reports `needs_repair` for unresolved geometry. Do not infer a basal truncation from a closed chamber mesh.

After reimport validates the correction, use `check_meshing_readiness` and `mesh_heart_volume`. Call `check_corrected_simulation_readiness` with the resulting volume ID, correction directory, handoff and review receipts, source and source provenance, and edited Blender file. It verifies hashes, the native model identity, matching reviewed face counts, geometry and the linked TetGen volume. A successful `simulation_ready` receipt applies to that revision and volume. The native physics harness checks this receipt before generating fibers and submitting mechanics. Research boundary conditions, constitutive parameters, pressure and activation must be specified for each experiment.

## Reproduce the two synthetic checks

```bash
cargo build --offline --locked -p hemo-mcp
python3 scripts/dicom_replay/replay.py --server target/debug/hemo-mcp \
  --mode analytic --out /tmp/heart-analytic-new
scripts/blender/check_synthetic_lv.sh "$BLENDER_BIN" target/debug/hemo-mcp /tmp/heart-lv-new
python3 scripts/native_heart_replay/harness.py /tmp/heart-lv-new \
  --server target/debug/hemo-mcp --out /tmp/heart-physics-new
```

The first check generates five CT slices and compares a 36-voxel cuboid with its analytic reference. It also rejects a shifted label affine. The physics harness uses the separately defined synthetic LV. Set `HEMO_TETGEN_BIN` and `HEMO_SVMULTIPHYSICS_BIN` to genuine local native executables, and any required `HEMO_SVMP_RUNTIME_PREFIX` and `HEMO_SVMP_LIBRARY_DIRS`. To compile a standalone CLI from the SimVascular TetGen 1.5 sources, set `TETGEN_SOURCE` and run `scripts/native_heart_replay/prepare-tetgen.sh EXISTING_OUTPUT_DIRECTORY`.

The fixture represents a stress-free, truncated myocardial wall. Its basal ring is fixed. A 100 Pa LV pressure and a 200 Pa active second Piola fiber stress ramp over 2 and 4 ms respectively. The neo-Hookean/ST91 solid has Young’s modulus 80 kPa, Poisson ratio 0.40 and density 1,050 kg/m³. The harness verifies four 1 ms steps, the saved frames and all final exported surface coordinates, triangle winding and boundary labels against the native displacement field. This verifies the integration under synthetic assumptions. Anatomical accuracy, parameter calibration and clinical validity require independent evidence.
