# Centerline extraction: numerical and anatomical evidence

The implemented extractor constructs a 3D Delaunay/Voronoi graph from the surface and traces inverse-radius paths between explicit terminals. It is a native Rust geometry module, independent of file formats, solvers, sessions and dataset storage. It is not a trained model, an anatomical labeler, or a clinical validation result.

## Automated numerical checks

The geometry suite checks:

- Empty circumspheres and reciprocal shared-face adjacency for a deterministic nonuniform 3D point cloud, using independent circumcenter/distance calculations.
- A straight cylinder's axial path, polygonal-wall radius, arc length, port endpoints and exclusion of artificial caps from radius measurements.
- The radius minimum of a smooth stenosis and path/radius accuracy in a curved tube.
- One shared trunk and two outlet branches from a segmented synthetic Y-shaped volume, including endpoint correspondence, wall radii, containment and valid frames.
- A coarse cospherical two-ring tube with a single medial Voronoi vertex.
- Repeatability, translation invariance, finite-precision oblique port projection, invalid terminal selection and resource limits.

These are synthetic numerical checks. A radius is nearest-triangle wall clearance; it is not a noncircular area measurement. The original mesh is never changed. Full vessel-loop preservation, anatomical labeling, global mesh self-intersection repair and clinical accuracy remain outside this evidence.

## Public aortic fixture

The opt-in comparison uses the [VMTK test-data repository](https://github.com/vmtk/vmtk-test-data/tree/01f8e7d8dbe093a389147100177c0e3eab4e63ae), pinned to commit `01f8e7d8dbe093a389147100177c0e3eab4e63ae`. Its README identifies the surface as Vascular Model Repository project `0159_H_AO_H`, model `Models/O690801_2007_aorta.vtp`, and the reference paths as VMTK output computed using SimVascular's terminal selection. The source is a public anatomical model, not a synthetic fixture. Its reference centerlines are algorithm output, not independent clinical ground truth.

The data is used under its [research-and-development terms](https://github.com/vmtk/vmtk-test-data/blob/01f8e7d8dbe093a389147100177c0e3eab4e63ae/input/vmr-README-COPYRIGHT.txt). The complete notice accompanies local copies in `data/reference/vmr-0159/`. Attribution: [Vascular Model Repository](https://www.vascularmodel.com/); N. M. Wilson, A. K. Ortiz and A. B. Johnson, *The Vascular Model Repository: A Public Resource of Medical Imaging Data and Blood Flow Simulation Results*, J. Med. Devices 7(4), 040923, [doi:10.1115/1.4025983](https://doi.org/10.1115/1.4025983). These inputs and derived anatomy are not published to this project's scientific case repository.

| Pinned source file | SHA-256 |
|---|---|
| `vmr-0159-aorta-surface.vtp` | `35d02bddf49c573a3caa670103f60e20c8c91bf5e7a246b1a1ad8fa6af971be3` |
| `vmr-0159-aorta-centerline.vtp` | `b634308ba43ddcaec832cfec27b66ea5c71e8e27bbef4f31df5496f3903dbadd` |
| `vmr-README-COPYRIGHT.txt` | `cdee83acc36c86d5a07a40a7fdc056ecdd4c008b3d43dc5a9a5edc60b9fe538c` |

Preparation removes only the five closing cap groups (`ModelFaceID` 5–9), after checking their planarity. Every wall triangle and its coordinates are preserved; there is no remeshing, decimation or jitter. The resulting wall has 21,921 used vertices and 43,553 triangles. Removing unused cap-interior vertices is part of the standard mesh parser's compaction. Cap planarity errors range from approximately 0.7 to 20 nanometres under the declared coordinate scale, so this fixture explicitly uses a 100-nanometre capping tolerance. Port centroids are projected to the actual cap surface within this tolerance.

The conversion factor is explicitly `0.01` metres per source coordinate unit, following the [SimVascular default centimetre convention](https://github.com/SimVascular/svMorph#unit-system-cm-vs-mm). This individual VTP file has no unit metadata; the conversion is an interpretation, not a verified case-specific unit tag. Absolute distances below depend on it. Radius-normalized distances do not.

One observed release run on an Intel Core i7-8700K, Linux x86_64, Rust 1.95.0 produced:

| Measurement | Observed result |
|---|---:|
| Finite Delaunay tetrahedra | 157,689 |
| Interior Voronoi vertices / edges | 82,307 / 142,682 |
| Branches / requested outlets reached | 7 / 4 |
| Extraction elapsed time, including capping and tracing | 9.822 s |
| Whole Rust example process wall / user CPU | 9.893 s / 9.852 s |
| Child peak resident memory | 82,300 KiB |
| Extracted samples → reference polylines, mean / 95th percentile | 0.191 / 0.737 mm |
| Reference samples → extracted polylines, mean / 95th percentile | 0.129 / 0.585 mm |
| Reference → extracted, 95th percentile divided by local reference radius | 8.63% |

Distances use point-to-segment projection, not nearest sampled vertices. Shared reference trunks appear in multiple reference paths, so sample weighting follows the supplied reference file. Endpoint conventions and the graph-versus-sheet discretization contribute to differences. This is a descriptive comparison on one model, without a preregistered clinical threshold or a general error guarantee. The timing is a single CPU observation, not a GPU benchmark or a latency distribution.

## Reproduce and inspect

```sh
cargo build --release -p hemo-io --example extract_centerlines --locked
python3 scripts/validate_centerline_reference.py --download
```

The script requires Python 3 and NumPy. It downloads only absent pinned files when `--download` is present, verifies SHA-256 before use, retains the copyright file, prepares the wall, selects the inlet nearest the supplied reference source, runs the Rust extractor and computes the geometric comparison. It does not install dependencies. Data and outputs remain under ignored `data/reference/vmr-0159/`; ordinary Cargo tests require no network or anatomical download.

The local outputs are `aorta-wall-metres.vtp`, `extracted-centerlines.json`, `extraction.stdout.txt`, `extraction.stderr.txt` and `comparison.json`. The latter includes input/prepared/output/binary hashes, all runtime source hashes, CPU/resource observations, algorithm diagnostics and limitations. The example's JSON contains live anatomical coordinates and must not be passed to the de-identified dataset repository.

Frozen identifiers for the observed run:

- Prepared wall: `b1664dab7d16128f1d89f3b7e9f9d9c7f41589917c6df3b79fc805c2c1c05f8f`.
- Canonical extracted graph: `9ade60baff6ae7fbeae9e88ec4b8af4ce1060d2dd7659c30d4b81ef608edfa24`.
- Complete extraction JSON, including run timing: `5b954f0d1db16cb3c39eb35ac5ba2b025296061f42caca073277f0197abeadc6`.
- Release example binary: `2b1ee69b7c0bb834ccb7161f5c8dacf5c1c69adc91b07f8b4c28b2e1c83de66d`.

The method follows the general [Voronoi/radius-metric centerline approach](https://vmtk.github.io/tutorials/Centerlines.html) but uses its own finite-edge Dijkstra path implementation. It is not a port of VMTK's fast-marching solver and has no claim of exact VMTK parity.

The MCP integration pass subsequently added bounded dual-edge recovery across flat tetrahedra, after reproducing an uploaded-STL stent refresh disconnect. Its [repeat of this pinned aortic fixture](evidence/centerline-mcp.json) reproduced the exact canonical graph hash and geometric comparisons above. This particular aorta has no flat tetrahedra, so it is a regression check of the ordinary extraction path; the uploaded stent fixture and analytic/negative-predicate tests exercise recovery. The repeated aorta is reused data, not a new independent accuracy sample. Current predicates and limits are described in [geometry.md](geometry.md) and [mcp.md](mcp.md).
