# Tetrahedral VTU import and public coronary field workflow

The isolated IO module now reads supplied tetrahedral volumes and explicitly
selected nodal fields. A native research workflow connects those inputs to the
existing SI gradient, traction and port-observation interfaces. The pinned public
coronary reference passes exact mesh/array correspondence and independent
numerical checks. **It is an imported-CFD workflow, not a trained 3D solver.**
Case-specific unit provenance and physical timestamp mapping remain unresolved.

## Native contract

[`hemo_io::vtu::read_tetrahedral`](../crates/hemo-io/src/vtu.rs) accepts a byte
buffer, named point-array selections with expected component counts, admission
limits and cancellation. It performs no filesystem or network access. It reads
one self-contained `UnstructuredGrid` piece containing only linear VTK tetrahedra
(cell type 10). Mixed cells, external pieces, DTDs, duplicate requested names,
missing/duplicate selected arrays, inconsistent dimensions, nonfinite values and
invalid connectivity are rejected.

The shared [VTK XML codec](../crates/hemo-io/src/vtk_xml.rs) supports ASCII,
inline base64 and raw/base64 appended arrays, either byte order, UInt32/UInt64
headers and bounded zlib blocks. The existing VTP parser uses the same codec.
Integer values outside the exact f64 range, including `2^53 + 1`, are rejected
before conversion. This avoids silently rounding source IDs.

`TetrahedralSource` preserves point order, cell order and selected field order.
Coordinates and fields remain in source units. It does not weld points, infer
units, convert a pressure reference, infer wall labels, or decode and certify
unrequested attributes. `into_si(metres_per_source_unit, ...)` requires a positive
finite caller declaration and performs full `TetrahedralMesh` geometric and
topological admission. Selected fields retain their source units and unchanged
point correspondence after that conversion. This raw research type is separate
from the SI surface `MeshParser` and is not an additional REST/MCP mesh format.

| Default bound | Value |
| --- | ---: |
| Input bytes | 500,000,000 |
| Cumulative decoded f64 scalar storage | 500,000,000 bytes |
| Points | 250,000 |
| Tetrahedra | 1,500,000 |
| Selected point arrays | 256 |
| Components per selected array | 1–16 |
| Selected name length | 256 bytes |

The decoded-storage budget includes topology arrays. It is not a process RSS
ceiling: the input, XML representation, decompression buffers, transformed
geometry and admission structures can coexist. Cancellation is checked between
decode stages/selected arrays and during geometric admission; it does not
interrupt an individual codec operation. Owned admitted source positions, cells
and field values are wiped on drop. This is not a guarantee that all temporary,
allocator or operating-system copies are erased.

[`vtu_import`](../crates/hemo-io/examples/vtu_import.rs) is an opt-in example that
exports selected arrays and topology as little-endian binary files. Its strict
`hemo-vtu-import-v1` request declares the selected fields and optional coordinate
scale. It uses fixed generated output filenames and refuses existing output
directories. The module itself never writes files.

[`volume_reference`](../crates/hemo-fields/examples/volume_reference.rs) declares
coordinate, velocity and pressure scales, Newtonian viscosity, snapshot field
names and an exhaustive labelled boundary-face list. Each supplied vertex
triplet must match the admitted mesh exactly. The existing `BoundaryPartition`
validates each port as a connected disk. The example then calls `VolumeFields`
and `BoundaryPartition::observe` for each snapshot. It preserves the supplied
pressure reference and reports gradients, traction, signed flow, mean pressure
and pressure power. The example uses IO through a **dev dependency**; the
`hemo-fields` library still depends only on core and geometry.

## Pinned public reference

The assets are the VMR case `0140_H_CORO_KD` preserved in the preceding
[coronary preflight](direct-phase-operator.md#structured-coronary-reference-for-the-next-stage).
The original project/result ZIPs remain immutable. Their local SHA-256 values are
`9ed57201cd4b5531285cc0d1e7a8e15ef7d2d7895cba9edb889f46ccf8551d52`
and `85f41b28f9e2821ea7cb75c40f01a24275ec8e83d55440a9e577d6ed636f4807`.
VMR's research-and-development copyright notice remains in the extracted
reference and private archive. This is not the open retained-case service.

[`prepare_coronary_reference.py`](../scripts/prepare_coronary_reference.py)
independently decodes the pinned raw-appended zlib arrays with Python's standard
library and NumPy. It verifies:

- **106,315 points and 583,400 linear tetrahedra.** Project and result coordinates
  agree exactly by global node ID; cells agree by global element ID and node IDs.
- **41,974 exterior faces.** The named wall and eight ports are disjoint and cover
  the entire exterior. Every surface coordinate and owning global element ID
  agrees with the volume. The wall contains 39,543 faces.
- **61 selected arrays:** global node IDs and pressure, velocity and publisher
  WSS for all 20 suffixes `04000` through `04950` in steps of 50. All values are
  finite. Other source attributes are not included in this acceptance scope.

The native import agrees exactly with all selected arrays and all mesh points
and cells. Its explicit SI geometric admission also succeeds. The declared
conversion is 0.01 metres per source coordinate, 0.01 m/s per source velocity,
0.1 Pa per source pressure and 0.004 Pa·s Newtonian viscosity. These are a **CGS
hypothesis**, supported by the case's density 1.06/viscosity 0.04 and the
[archived official solver unit table](https://github.com/SimVascular/simvascular.github.io-archive/blob/219b765ba8121f49ba49cc99b5c77f01c597be4f/docsFlowSolver.html).
That general table is not case-specific unit metadata. Every native research
record therefore keeps `physical_units_verified: false` and
`timestamps_verified: false`. No TAWSS/OSI cycle is manufactured from the suffixes.

The pinned catalog also links this case to the [associated study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6511338/).
Its density and WSS conventions strengthen the CGS interpretation, but its
reported simulations use deformable walls. It does not certify this exact
rigid-wall result file. The inspected [postprocessor source](https://github.com/SimVascular/svSolver/blob/47de08e103078587264ad56089a387435a46d3c0/Code/FlowSolvers/ThreeDSolver/svPost/post_solver.cxx)
names combined arrays using restart step numbers. With the supplied step size,
this supports a 0.03015 source-time interval between stored suffixes; the exact
run's unit declaration and restart origin remain unverified.

## Numerical evidence and limits

The [import comparison](evidence/vtu-reference-import.json) checks every selected
scalar and all topology/coordinates against the independent decoder. The
[physical comparison](evidence/vtu-reference-physical.json) contains **762
independent comparisons**: all first-frame gradients on 583,400 cells and
tractions on 41,974 exterior faces, plus volume, divergence, signed flow, mean
pressure and pressure power across all 20 snapshots and eight ports.

This verifies the arithmetic under the declared conversion. It does not prove
the supplied CFD solution is exact, the anatomical model is clinically valid,
or a learned operator predicts it. In the initial run, the maximum relative port
flow imbalance (absolute net flow divided by total inward flow) is about **0.1493%**, despite a discrete divergence-theorem
residual below 1.6e-21 m³/s under the declared scales. Some local P1 divergence
values are large. Neither the supplied field nor boundary values are repaired.

On the first snapshot, native cellwise wall-traction magnitudes differ by about
**10.965%** in an area-weighted relative L2 comparison with the magnitude of the
publisher's nodal WSS vector averaged to each wall face. These are different
discretizations; sign conventions and unit provenance are not certified. This
descriptive comparison is retained separately and is not an equivalence test.

An initial release observation took 0.669 seconds to decode/admit the field
workflow and a median 66.7 ms per snapshot for field/port calculations on the
full volume. This is CPU postprocessing of supplied CFD fields, not inference or
the complete scan-to-result latency. The user's approximately 85 ms bypass
acceptance remains scoped to the ordinary geometric bypass operation.

The [source-pinned regression record](evidence/vtu-reference-checks.json) pins
292 source files and 18 successful commands. All 351 workspace tests pass on each
of Rust 1.99 and Rust 1.88, together with formatting, workspace Clippy and GPU
crate Clippy. Fourteen invalid-input/overwrite guards pass. Sixty-five binary
outputs repeat byte-for-byte, and numerical reports repeat exactly except for
wall times. The new IO suite includes ten tests, including a 16-combination
encoding/header/compression matrix and independent `vtkio` interoperability.
The collector initially stopped at a pre-existing preflight build-log filename;
its recovery verifies the completed source/command/log hashes and resumes only
the remaining commands. Both collector versions and the failure log are retained. The existing GPU model implementation is unchanged; no new GPU hardware
performance claim is made for this CPU import/postprocessing addition.

## Reproduce

Restore the preceding private phase-operator release for the two original VMR
archives, then use the existing reference Python environment. Output directories
and comparison report paths must not already exist. No new vendor dependency is
needed.

```bash
HEART_REFERENCE_PYTHON=data/surrogate-3d-validation/environment/reference/bin/python
"$HEART_REFERENCE_PYTHON" scripts/prepare_coronary_reference.py data/coronary-rerun/reference
"$HEART_REFERENCE_PYTHON" scripts/validate_coronary_reference.py prepare-fields \
  data/coronary-rerun/reference data/coronary-rerun/fields-request.json
cargo +1.99.0 build --release --locked -p hemo-io --example vtu_import
cargo +1.99.0 build --release --locked -p hemo-fields --example volume_reference
target/release/examples/vtu_import data/coronary-rerun/reference/result.vtu \
  data/coronary-rerun/reference/native-request.json data/coronary-rerun/import
target/release/examples/volume_reference data/coronary-rerun/reference/result.vtu \
  data/coronary-rerun/fields-request.json data/coronary-rerun/fields
"$HEART_REFERENCE_PYTHON" scripts/validate_coronary_reference.py import data/coronary-rerun/reference \
  data/coronary-rerun/import data/coronary-rerun/import-comparison.json
"$HEART_REFERENCE_PYTHON" scripts/validate_coronary_reference.py fields data/coronary-rerun/reference \
  data/coronary-rerun/fields data/coronary-rerun/physical-comparison.json
```

Further work remains: establish case-specific physical unit/time provenance,
produce usable boundary-conditioned 3D model weights, validate general anatomy
and intervention changes, and connect conservative 3D feedback to circulation,
twins and physiological APIs. Importing reference results does not complete
those requirements.
