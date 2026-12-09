# In-memory clinical and geometry IO

`hemo-io` depends only on core types and geometry within the workspace. `MeshParser`, `DicomSeriesParser` and `VisualizationExporter` are replaceable synchronous ports. Network workers can invoke them without coupling parsers to HTTP, sessions, solvers or the retained dataset. They perform no filesystem or network access.

## Surface mesh inputs

All mesh inputs return a validated `TriangleMesh` in metres. STL, PLY and VTP require an explicit metres/millimetres option. glTF/GLB uses metres as specified by its format. Exactly coincident vertices are welded and unused vertices removed; nearby samples are never silently moved. Manifold validation and repair remain the responsibility of the geometry/twin construction stage.

| Format | Implemented encodings and geometry | Explicit limits |
|---|---|---|
| STL | ASCII, little-endian binary, binary files whose header starts with `solid`, multiple ASCII solids | Triangle/vertex limits; declared binary size must match payload |
| PLY | ASCII, little/big-endian binary; standard 8/16/32-bit integers and 32/64-bit floats; additional numeric properties skipped | Header ≤1 MB, ≤32 element kinds, ≤64 properties per element, ≤4096 values per list |
| VTP | Serial PolyData, polygons and triangle strips, multiple pieces; ASCII, inline base64, raw/base64 appended arrays; UInt32/64 headers; either byte order; bounded zlib blocks | External pieces and DTDs rejected; non-surface cells and other compression codecs explicitly unsupported |
| glTF/GLB 2.0 | Embedded data URIs and GLB buffers, interleaved and sparse accessors, active-scene transforms, triangle lists/strips/fans, reflection winding correction | No external resources, required extensions, animation, skinning or morphing; standard Float32 positions; bounded counts and node depth |

PLY/VTP concave planar polygons use ear clipping after checks for self-crossing edges, repeated vertices and planarity. The operation has a cumulative work budget. Non-planar polygons return an explicit error instead of producing an arbitrary fan.

The VTP layout follows the [VTK XML format](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html). In base64-appended files, offsets count encoded file positions, not decoded bytes. Both separately padded compression headers and ordinary contiguous base64 are accepted. glTF traversal and accessor layout follow the [glTF 2.0 specification](https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html).

## Tetrahedral research inputs

The separate [`vtu::read_tetrahedral`](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/vtu-reference.md) interface reads one serial
linear-tetrahedron `UnstructuredGrid` piece and explicitly selected nodal arrays.
It shares the VTP numeric codec, preserves vertex/cell order and performs no
welding. Source coordinates and field values remain unscaled; `into_si` requires
an explicit coordinate conversion and performs the geometry module's complete
tetrahedral admission. Fields retain source units until the caller converts
them. It does not infer physical time, pressure reference or anatomical labels.

Defaults are 500 MB input and cumulative decoded scalar storage, 250,000 points,
1,500,000 cells and 256 selected arrays with at most 16 components each. External
pieces, non-tetrahedral cells, mismatched selections, nonfinite values and lossy
64-bit integer conversions are rejected. Unselected attributes are not decoded
or certified. This research interface is not part of the REST/MCP surface mesh
format enum. The [public coronary workflow](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/vtu-reference.md) documents the exact
full-volume reference checks and the remaining physical interpretation limits.

## DICOM volumes

`NativeDicomParser` consumes a collection of DICOM Part 10 byte buffers and produces a non-serializable `VoxelVolume` containing dimensions, the voxel-to-patient affine in metres, modality-rescaled voxel values, CT/MR modality, grayscale polarity and whether all instances use the BIPED patient-coordinate convention. The name refers to the native Rust implementation; it also supports the compressed encodings below.

Supported paths:

- Explicit VR little endian, implicit VR little endian, retired explicit VR big endian, and bounded deflated explicit VR little endian datasets.
- Monochrome 8/16/32-bit integer pixels, signed/unsigned stored-bit interpretation and high-bit alignment.
- DICOM RLE Lossless, including byte-plane reassembly and bounded PackBits expansion.
- JPEG baseline, extended and lossless transfer-syntax routing through `jpeg-decoder`; dimensions and pixel format are checked before image decoding. Baseline JPEG has an executed encoder/decoder fixture; 12/16-bit lossless routing still needs independent encoded fixtures.
- Classic slice stacks, legacy uniformly spaced multiframe images, and enhanced shared/per-frame functional groups for geometry and linear modality rescale.
- Encapsulated frames selected by a validated Basic Offset Table. With an empty table, one frame may span all fragments; multiframe input requires one fragment per frame. Ambiguous fragmentation returns an unsupported error.

The parser checks the classic Temporal Position Identifier and enhanced per-frame Temporal Position Index for consistent values and presence across a stack, then discards those identifiers. A mismatch rejects the stack; a stack without these markers remains acceptable and its phase is unknown. Other temporal, cardiac, respiratory, spectral and acquisition dimensions are not comprehensively interpreted, so matching identifiers do not prove common physiological phase. See the [temporal guard and evidence](dicom-temporal-guard-plan.md).

The parser compares series/reference UIDs and dimensions transiently, then discards them. It sorts planes by physical position, checks consistent orientation and in-plane spacing, preserves regular gantry tilt in the affine, and rejects duplicate or irregularly spaced planes. Slice thickness is not substituted for slice-to-slice distance in a legacy multiframe stack. A single plane needs explicit spacing or thickness. These conventions follow the [DICOM Image Plane Module](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.7.6.2.html).

JPEG 2000/JPEG-LS, extended-offset-only ambiguous multiframe layouts, color images, nonlinear modality LUTs and nonuniform-volume resampling are not implemented. Unsupported transfer syntaxes fail explicitly. `VoxelVolume::scalar_grid()` exposes a validated borrowed view for the geometry module's seeded threshold segmentation and surface extraction, preserving the full affine without copying intensities or forwarding metadata. The reader itself does not perform segmentation. See [geometry contracts](geometry.md); clinical anatomical accuracy remains unvalidated.

Original patient tags, dates, filenames and arbitrary source metadata are never returned in the volume object or error messages. Voxel values are modality-rescaled intensities, not display-windowed values; there is no photometric inversion. The voxel allocation is wiped on drop. This does not claim complete process-memory erasure or non-pageable allocation.

## Clinical inputs

`parse_clinical_json` accepts cuff pressure, heart rate, optional LVEF and optional cardiac output. Cardiac output requires measured/estimated provenance. Unknown JSON fields are rejected. Cuff pressure and LVEF alone do not create an implicit cardiac output estimate.

`parse_signal_csv` accepts exactly `time_s` and one of `velocity_m_s`, `pressure_pa`, `pressure_mmhg`, `flow_m3_s`, or `flow_ml_s`. It converts to SI, requires finite samples with strictly increasing relative times starting at zero, and preserves the caller's periodic/nonperiodic choice. Doppler-to-flow conversion requires an area and explicit mean-to-measured velocity ratio.

## Visualization exports

The exporter produces self-contained glTF JSON, binary GLB, or VTP with zlib-compressed appended arrays. Optional outer gzip supplies a separate content-encoding value. Pressure, velocity, WSS vector, TAWSS and OSI arrays are checked against the vertex count. glTF custom attributes include unit-bearing names and explicit unit metadata; VTP names similarly encode SI units. GLB/glTF positions are Float32; VTP positions are Float64. Vertex ordering is preserved in the exported payload.

These are live-session scientific visualization exports. They are **not** the more restrictive public dataset records. The `hemo-dataset` projection still controls retained individual cases; raw geometry or image data cannot enter that repository through the IO API.

## Resource contract and evidence

Default limits are 500,000,000 input bytes, 500,000,000 decoded data bytes, five million vertices, ten million triangles, 100 million voxels and one million waveform samples. DICOM byte/voxel limits apply to the whole submitted series. The generic `BoundedBuffer` rejects a chunk before growing beyond its input limit. Transport-level multipart/connection enforcement remains pending in `hemo-api`.

These are bounded input/data/operation limits, not an exact process RSS ceiling: decoded arrays, indexing structures, codec working memory and output construction can coexist. An API must bound concurrent work and choose smaller per-request limits where appropriate. No parser spools to disk. Page locking is not yet implemented.

Tests cover format variants, units, topology reconstruction, concave polygons, node transforms, sparse accessors, physical DICOM ordering, rescale, regular tilt, compressed pixels, truncation, integer overflows, decompression-size rejection, and deterministic byte mutations. Independent `gltf`, `vtkio`, and `dicom-object`/`dicom-pixeldata` readers check selected outputs and native pixel interpretation. Large multiblock VTP has an internal round-trip test; the independent VTK check currently uses a one-block fixture. These are synthetic interoperability and software tests, not clinical validation or an exhaustive fuzzing campaign.

The independent VTK test dependency currently brings old `nom`/`quick-xml` versions that emit future-compatibility notices. They are dev dependencies and are absent from the production IO dependency path.
