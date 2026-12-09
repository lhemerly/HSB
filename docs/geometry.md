# Geometry module contracts

`hemo-geom` depends on physical core types and native Rust geometry/math libraries. It does not depend on file formats, storage, solvers, session state, HTTP or GPU runtimes. All positions, radii, plane tolerances and voxel axes use metres. Algorithms borrow their sources and return validated new objects; failed operations do not mutate the source.

`CenterlineIndex` builds a BVH over finite polyline segments. It returns the nearest projections on two distinct branches, with deterministic distance/ID/arc tie ordering, and projects physical anchors onto a named branch. Queries use segment interiors rather than only sampled nodes; analytic parallel-line and long-segment tests check distance, arc coordinate and branch identity. The intervention module uses this for geometric ownership and annotation remapping, not anatomical labeling.

## Scalar volume to surface

`GridGeometry` validates dimensions, finite coordinates and a nonsingular voxel affine. Its origin is the center of voxel `[0,0,0]`; three axis vectors encode physical displacement per index increment. Regular shear/gantry tilt, anisotropic spacing, rotation and reflection are retained. `ScalarGrid` borrows finite `f32` intensities with x as the fastest index. `hemo-io::dicom::VoxelVolume::scalar_grid()` is the metadata-free bridge from a decoded CT/MR stack.

`VolumeSegmenter` is the segmentation interface. The current `SeededThreshold` implementation requires explicit lower/upper intensity bounds, at least one seed, 6-face or 26-neighbor connectivity, and a selected-voxel limit. Bounds are inclusive. Each seed must lie within the grid and intensity interval. Multiple seeds select the union of their components, including disconnected components if requested. A seed does not make an intensity threshold clinically specific: adjacent tissue with overlapping intensities can join the same component. No vessel names, artery/vein classification, trained segmentation or patient accuracy claim is inferred.

`BinaryMask` owns a byte per voxel and wipes that allocation on drop; its borrowed `grid()` exposes 0/1 values without a float copy. `SurfaceExtractor` is the mesh extraction interface. `MarchingTetrahedra` linearly interpolates an explicit isovalue; high values are inside. A default mask isovalue of 0.5 is meaningful for a binary mask, not an implicit CT/MR intensity threshold.

```rust,ignore
use hemo_geom::segmentation::*;

let grid = volume.scalar_grid()?;
let mask = SeededThreshold.segment(grid, &ThresholdOptions {
    lower: requested_lower,
    upper: requested_upper,
    seeds: requested_voxel_seeds,
    connectivity: Connectivity::Faces6,
    max_selected_voxels: 10_000_000,
})?;
let surface = MarchingTetrahedra.extract(mask.grid(), IsoOptions::default())?;
```

`IsoOptions::outside_padding` optionally adds a virtual one-voxel collar of the specified outside value. The default mask option is `Some(0.0)`. It closes objects crossing the image extent, with artificial end surfaces determined by interpolation into the collar. These end surfaces must not be interpreted as observed lumen walls or used uncritically for terminal radius estimates. `None` preserves open image boundaries. All-high/all-low grids without a crossing return an error. Singular, degenerate or nonmanifold level sets return an error instead of a partial or silently repaired mesh. Extraction has no learned anatomical prior or smoothing step.

## Spatial queries and surface operations

`SurfaceIndex` borrows an immutable triangle surface for BVH nearest-point/ray queries. Containment requires the corresponding closed `HalfEdgeMesh`. `PointIndex` similarly borrows immutable points for balanced k-d tree queries. Equal-distance results sort by original index. `nearest_k` returns at most the available number of points; `within_radius` includes the radius boundary and fails if the caller's result bound is exceeded.

`cap_boundaries` closes all planar openings using constrained Delaunay triangulation. Coplanar contours are handled together so concavities, holes and separate filled islands are preserved. Inputs must have noncrossing contours and consistent orientation. The cap preserves original vertex positions and adds only faces. Slight nonplanarity within `SurfaceOptions::tolerance_m` is allowed for projection; greater nonplanarity is rejected. A bounded sliver repair flips only unconstrained edges where projection roundoff would create a degenerate face. The final mesh must pass half-edge validation.

`clip_surface` keeps the nonpositive side of `ClipPlane` and returns new geometry. The plane normal is normalized on construction. Points within the explicit tolerance are projected onto the plane; crossings share one identity per original edge. Setting `cap = true` caps boundaries on the cut plane, while original ports away from that plane stay open. Removing the entire surface is an error. A capped clip of a closed surface must remain closed. `connected_components` reports face-connected components without modifying geometry.

These operations validate local manifold topology. They do not detect all global surface self-intersections, perform general hole repair, update centerlines, or change a flow network. Resection/occlusion integration remains a separate intervention/state task.

## Automatic surface centerlines

`CenterlineExtractor` is the standard interface, implemented by `VoronoiCenterlines`. It accepts one connected validated surface, `CenterlineRequest` and `CenterlineOptions`. Terminals are explicit open-boundary indices or interior points. `CenterlineRequest::from_inlet_boundary` connects a selected inlet to all other open ports. This selects geometry endpoints; it does not infer physiological direction, identify the LAD, classify arteries or preserve vascular loops.

The implementation normalizes the surface's full set of unique coordinates and computes a genuine three-dimensional Delaunay tetrahedralization with `simple_delaunay_lib`. It constructs the dual Voronoi vertices at finite tetrahedron circumcenters and edges across shared faces. Near-coincident centers from cospherical tetrahedra are merged at an explicit relative tolerance. There is no jitter, decimation, PCA skeleton or centerline fallback. Flat tetrahedra and exterior/insufficient-clearance centers are excluded and counted. Flat cells can obscure dual adjacency at cocircular cross-sections. A bounded recovery step considers the valid dual vertices bordering connected flat-cell components, requiring three non-collinear shared surface sites, equidistant endpoint spheres and an empty-sphere check against all surface sites through the k-d index. Squared-distance differences are affine along the edge; these endpoint checks retain the same Voronoi support along it, within the explicit merge tolerance. Recovered edges must pass the ordinary containment/clearance checks. This does not connect arbitrary nearby graph components. Diagnostics count recovered edges and recovery work.

Open ports are temporarily capped for containment. Radius uses exact nearest-triangle distance to the original supplied wall, excluding newly added caps. A port's area-weighted centroid is projected to the triangulated cap within the requested planarity tolerance to accommodate finite-precision input coordinates. Nonconvex ports whose centroids lie outside the cap are rejected. For already closed input, any cap faces supplied by the caller are part of the wall; use interior seeds sufficiently far from artificial ends or remove the caps explicitly first. Radius is wall clearance, not a measurement of noncircular cross-sectional area.

Interior Voronoi edges must not cross the closed surface. A bounded adaptive check uses the 1-Lipschitz property of wall distance to certify minimum clearance along each edge; ambiguous edges are excluded. Edge costs approximate the integral of `1/radius` with endpoint/midpoint Simpson quadrature. Local seed connectors attach the terminals. Dijkstra paths from the source to the requested targets form a shared predecessor tree, split into branches at junctions. Outlets cannot act as shortcuts to other outlets. Requested arc resampling retains original path corners when a replacement chord cannot be certified inside the lumen. The output preserves source/target correspondence, shared junction IDs and freshly measured radii; the original mesh remains unchanged.

`CenterlineExtraction` contains the branch graph, terminal-node mapping, the interior Voronoi diagram and diagnostic counts. Voronoi diagnostics exclude artificial seed connectors. A single Voronoi vertex is valid for a cospherical coarse tube. No interior nodes, inaccessible terminals, collapsed branches, invalid ports or exhausted budgets return errors. Graph topology, manifoldness and clearance tests are software/numerical evidence; they do not establish clinical correctness. See [centerline validation](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/centerline-validation.md).

## Bounds and evidence

- At most 100 million scalar voxels; overflow and invalid affines fail before traversal. At most 10,000 explicit segmentation seeds. The selected-voxel bound is checked before each insertion.
- Extraction defaults to at most 100 million cells, 5 million vertices and 10 million faces. A virtual collar counts toward the cell limit. Caller limits can reduce these ceilings.
- Point indices contain at most 5 million finite points. Radius-query result allocation is explicitly bounded.
- Surface operations allow at most 5 million vertices and 10 million faces. Clip construction counts source plus intersection vertices before unused vertices are compacted. A capping call processes at most 4,096 boundary vertices across its contours, bounding triangulation and sliver-repair work.
- Centerline defaults are 50,000 surface vertices, 500,000 live tetrahedra, a 2-billion size-based insertion score, 1 million candidate Voronoi edges, 10 million flat-cell recovery work units and 1 million output samples. Hard ceilings are 100,000 points, 2 million tetrahedra, 4 million candidate edges, 64 million recovery work units and 1 million output samples. Tetrahedron limits are checked between 64-point insertion batches; backend transient allocations can exceed the returned-cell ceiling. The insertion score is not a guaranteed instruction bound or wall timeout. Terminal count is limited to 257 including the source, with 1–256 candidate neighbors per terminal. Each edge's adaptive clearance check is limited to 4,096 subdivisions. Geometry operations are bounded but not cooperatively cancellable; API concurrency admission is enforced by the adapters.
- These are element/work ceilings, not a total process-RSS promise. Source volumes, masks, traversal stacks, edge maps, half-edge topology and temporary output copies can coexist. Adapters bound concurrent work, without guaranteeing total process RSS.

Geometry tests compare k-d queries with exhaustive search, check intensity/component selection, sphere area/volume convergence, exact-isovalue topology, reflected/sheared affine volume scaling, branching-lumen connectivity, closed cut volumes, concave caps, torus holes, open-port preservation and resource failures. The IO suite adds a synthetic tilted CT stack through decoding, segmentation, surface extraction, capping/clipping and GLB export/re-ingestion, checking physical size and topology. This is a reproducible synthetic fixture, not a real patient or independent clinical validation set. No data from these operations is automatically published to the scientific dataset.

## Closed-solid CSG, spline tubes and embedding

`csg`, `spline` and `embedding` add checked f64 mesh booleans, adaptively tessellated cubic Bézier tubes and bounded geometric intersection validation. The boolean backend is isolated behind `MeshBoolean`; no IO, solver, GPU or transport dependency enters geometry. The [bypass geometry contract](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/bypass-geometry.md) describes numerical/resource limits, source-support semantics and integration evidence.

## Tagged lumen surfaces

`LumenSurface` retains a closed containment mesh with physical-wall, original-port and cut-plane face roles. Immutable clipping transfers roles through explicit source-face indices. Separate physical-wall and display views keep artificial caps out of clearance measurements while allowing sealed cut surfaces to render. Connected cut faces form boundary patches across intersecting planes; original ports retain their identities. `refit_lumen` validates prescribed graph paths in this representation. Geometry remains independent of interventions, solvers, IO and transports; terminal/cap and flow-topology correspondence belongs to the [resection geometry layer](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/resection-geometry.md).

[Expansion after resection](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/post-resection-expansion.md) now uses immutable wall-coordinate updates and tagged-lumen Voronoi refresh. Artificial closure vertices stay fixed; containment and physical-wall clearance remain separate, including disconnected components and nonplanar cut patches.

The separate [tagged-lumen bypass geometry](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/lumen-bypass.md) preserves original ports and cut caps, supports disconnected remnants and reports component joins. Its [revision, flow, retention and REST/MCP integration](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/post-resection-bypass.md) is now implemented.

## Tetrahedral volume geometry

The [SI volumetric field contract](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/volume-fields.md) describes the immutable
`TetrahedralMesh`, element/face admission, P1 basis gradients, outward boundary
normals and exact compact surface correspondence. It supports supplied volume
elements and disconnected components, without constructing a volume mesh from a
surface or certifying nonadjacent-cell embedding.
