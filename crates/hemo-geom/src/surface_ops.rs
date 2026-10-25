//! Immutable plane clipping and constrained Delaunay boundary capping.
use crate::{HalfEdgeMesh, Point3, TriangleMesh, Vector3};
use hemo_core::{Error, Result};
use spade::{ConstrainedDelaunayTriangulation, HasPosition, Point2, Triangulation};
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone, Copy)]
pub struct SurfaceOptions {
    pub tolerance_m: f64,
    pub max_vertices: usize,
    pub max_triangles: usize,
    pub max_boundary_vertices: usize,
}
impl Default for SurfaceOptions {
    fn default() -> Self {
        Self {
            tolerance_m: 1e-9,
            max_vertices: 5_000_000,
            max_triangles: 10_000_000,
            max_boundary_vertices: 4096,
        }
    }
}
impl SurfaceOptions {
    fn validate(self) -> Result<()> {
        if !self.tolerance_m.is_finite() || self.tolerance_m <= 0.0 || self.tolerance_m > 1.0 {
            return Err(Error::InvalidInput("invalid surface tolerance"));
        }
        Ok(())
    }
    fn vertices(self, count: usize) -> Result<()> {
        if count > self.max_vertices.min(5_000_000) {
            return Err(Error::ResourceLimit("surface vertex count"));
        }
        Ok(())
    }
    fn triangles(self, count: usize) -> Result<()> {
        if count > self.max_triangles.min(10_000_000) {
            return Err(Error::ResourceLimit("surface triangle count"));
        }
        Ok(())
    }
}

/// Keep the nonpositive side of the plane. Normal magnitude has no effect.
#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct ClipPlane {
    point_m: Point3<f64>,
    normal: Vector3<f64>,
}
impl ClipPlane {
    pub fn new(point_m: Point3<f64>, normal: Vector3<f64>) -> Result<Self> {
        if point_m.iter().any(|v| !v.is_finite() || v.abs() > 1e6)
            || normal.iter().any(|v| !v.is_finite() || v.abs() > 1e6)
        {
            return Err(Error::InvalidInput("invalid clip plane"));
        }
        let normal = normal
            .try_normalize(1e-30)
            .ok_or(Error::InvalidInput("zero clip plane normal"))?;
        Ok(Self { point_m, normal })
    }
    pub fn point_m(&self) -> Point3<f64> {
        self.point_m
    }
    pub fn normal(&self) -> Vector3<f64> {
        self.normal
    }
    pub fn signed_distance_m(&self, p: Point3<f64>) -> f64 {
        (p - self.point_m).dot(&self.normal)
    }
}

#[derive(Debug, Clone, Copy)]
struct Frame {
    origin: Point3<f64>,
    normal: Vector3<f64>,
    u: Vector3<f64>,
    v: Vector3<f64>,
}
impl Frame {
    fn for_cap(vertices: &[Point3<f64>], ring: &[u32]) -> Result<Self> {
        let origin = vertices[ring[0] as usize];
        let mut normal = Vector3::zeros();
        // Reverse the existing boundary edge orientation to make twins.
        for i in 1..ring.len() - 1 {
            normal -= (vertices[ring[i] as usize] - origin)
                .cross(&(vertices[ring[i + 1] as usize] - origin));
        }
        let normal = normal
            .try_normalize(1e-30)
            .ok_or(Error::InvalidInput("degenerate cap boundary"))?;
        let a = (0..3)
            .min_by(|&a, &b| normal[a].abs().total_cmp(&normal[b].abs()))
            .expect("three axes");
        let mut axis = Vector3::zeros();
        axis[a] = 1.0;
        let u = normal.cross(&axis).normalize();
        let v = normal.cross(&u);
        Ok(Self {
            origin,
            normal,
            u,
            v,
        })
    }
    fn distance(&self, p: Point3<f64>) -> f64 {
        (p - self.origin).dot(&self.normal)
    }
    fn project(&self, p: Point3<f64>, scale: f64) -> Point2<f64> {
        let p = (p - self.origin) / scale;
        Point2::new(p.dot(&self.u), p.dot(&self.v))
    }
}

#[derive(Clone, Copy)]
struct Vertex2 {
    position: Point2<f64>,
    original: u32,
}
impl HasPosition for Vertex2 {
    type Scalar = f64;
    fn position(&self) -> Point2<f64> {
        self.position
    }
}

/// A constrained triangulation over all coplanar contours. Even/odd containment
/// preserves holes (for example, a clipped torus) and separate filled islands.
fn triangulate(vertices: &[Point3<f64>], rings: &[&[u32]], frame: Frame) -> Result<Vec<[u32; 3]>> {
    let scale = rings
        .iter()
        .flat_map(|r| r.iter())
        .map(|&i| (vertices[i as usize] - frame.origin).norm())
        .fold(0.0, f64::max);
    if scale <= 0.0 {
        return Err(Error::InvalidInput("degenerate cap extent"));
    }
    let mut cdt = ConstrainedDelaunayTriangulation::<Vertex2>::new();
    let mut handles = Vec::new();
    for ring in rings {
        let mut ring_handles = Vec::new();
        for &original in *ring {
            let position = frame.project(vertices[original as usize], scale);
            let previous = cdt.num_vertices();
            let handle = cdt
                .insert(Vertex2 { position, original })
                .map_err(|_| Error::Numerical("cap triangulation coordinate range"))?;
            if cdt.num_vertices() == previous {
                return Err(Error::InvalidInput("touching or repeated cap vertices"));
            }
            ring_handles.push(handle);
        }
        handles.push(ring_handles);
    }
    for ring in &handles {
        for i in 0..ring.len() {
            // A constraint passing through a nonadjacent vertex is a touching
            // polygon and cannot preserve the given boundary topology.
            if cdt
                .try_add_constraint(ring[i], ring[(i + 1) % ring.len()])
                .len()
                != 1
            {
                return Err(Error::InvalidInput("crossing or touching cap contours"));
            }
        }
    }
    // Traverse the dual graph from the unbounded face, toggling parity across
    // contour constraints. This avoids unreliable centroid tests on slivers.
    let mut adjacency = vec![Vec::new(); cdt.num_all_faces()];
    for edge in cdt.undirected_edges() {
        let directed = edge.as_directed();
        let (a, b) = (
            directed.face().fix().index(),
            directed.rev().face().fix().index(),
        );
        adjacency[a].push((b, edge.is_constraint_edge()));
        adjacency[b].push((a, edge.is_constraint_edge()));
    }
    let mut parity = vec![None; adjacency.len()];
    let outer = cdt.outer_face().fix().index();
    parity[outer] = Some(false);
    let mut stack = vec![outer];
    while let Some(a) = stack.pop() {
        let inside = parity[a].expect("visited face");
        for &(b, constraint) in &adjacency[a] {
            let next = inside ^ constraint;
            if let Some(existing) = parity[b] {
                if next != existing {
                    return Err(Error::InvalidInput("inconsistent cap contours"));
                }
            } else {
                parity[b] = Some(next);
                stack.push(b);
            }
        }
    }
    let mut triangles = Vec::new();
    for face in cdt.inner_faces() {
        if parity[face.fix().index()] == Some(true) {
            triangles.push(face.vertices().map(|v| v.data().original));
        }
    }
    if triangles.is_empty() {
        return Err(Error::InvalidInput("cap has no interior"));
    }
    remove_projection_slivers(vertices, rings, frame.normal, &mut triangles)?;
    Ok(triangles)
}

fn edge_key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// Projection can turn a numerically collinear boundary triple into a very thin
/// CDT face. Flip its unconstrained interior edge, retaining every boundary
/// vertex. Only such degenerate projection faces depart from the original CDT.
fn remove_projection_slivers(
    vertices: &[Point3<f64>],
    rings: &[&[u32]],
    normal: Vector3<f64>,
    triangles: &mut [[u32; 3]],
) -> Result<()> {
    let constraints: HashSet<_> = rings
        .iter()
        .flat_map(|r| (0..r.len()).map(|i| edge_key(r[i], r[(i + 1) % r.len()])))
        .collect();
    let valid = |t: [u32; 3]| {
        let [a, b, c] = t.map(|i| vertices[i as usize]);
        (b - a).cross(&(c - a)).dot(&normal) > 1e-12 * (b - a).norm() * (c - a).norm()
    };
    // Each successful flip removes at least one bad face and creates no new one.
    for _ in 0..triangles.len() {
        let Some(bad) = triangles.iter().position(|&t| !valid(t)) else {
            return Ok(());
        };
        let mut adjacency: HashMap<_, Vec<usize>> = HashMap::new();
        for (i, t) in triangles.iter().enumerate() {
            for k in 0..3 {
                adjacency
                    .entry(edge_key(t[k], t[(k + 1) % 3]))
                    .or_default()
                    .push(i);
            }
        }
        let old = triangles[bad];
        let mut repaired = false;
        for k in 0..3 {
            let (a, b, c) = (old[k], old[(k + 1) % 3], old[(k + 2) % 3]);
            if constraints.contains(&edge_key(a, b)) {
                continue;
            }
            let neighbors = &adjacency[&edge_key(a, b)];
            if neighbors.len() != 2 {
                continue;
            }
            let other = *neighbors.iter().find(|&&i| i != bad).expect("two faces");
            let d = *triangles[other]
                .iter()
                .find(|&&v| v != a && v != b)
                .ok_or(Error::Numerical("duplicate cap face"))?;
            let (first, second) = ([c, d, b], [d, c, a]);
            if !adjacency.contains_key(&edge_key(c, d)) && valid(first) && valid(second) {
                triangles[bad] = first;
                triangles[other] = second;
                repaired = true;
                break;
            }
        }
        if !repaired {
            return Err(Error::Numerical("unresolvable degenerate cap face"));
        }
    }
    if triangles.iter().all(|&t| valid(t)) {
        Ok(())
    } else {
        Err(Error::Numerical("cap sliver repair budget"))
    }
}

/// Cap every planar opening on a copy. Non-planar boundaries, crossing contours
/// and orientation conflicts are errors. No input vertex moves. Global surface
/// self-intersection detection is not performed by this operation.
pub fn cap_boundaries(surface: &HalfEdgeMesh, options: SurfaceOptions) -> Result<HalfEdgeMesh> {
    cap_selected(
        surface,
        &(0..surface.boundary_loops().len()).collect::<Vec<_>>(),
        options,
    )
}

fn cap_selected(
    surface: &HalfEdgeMesh,
    selected: &[usize],
    options: SurfaceOptions,
) -> Result<HalfEdgeMesh> {
    options.validate()?;
    let mesh = surface.mesh();
    options.vertices(mesh.vertices().len())?;
    options.triangles(mesh.triangles().len())?;
    let count: usize = selected
        .iter()
        .map(|&i| surface.boundary_loops()[i].len())
        .sum();
    // Bounds both triangulation and the face/contour containment work.
    if count > options.max_boundary_vertices.min(4096) {
        return Err(Error::ResourceLimit("cap boundary vertex count"));
    }
    let mut groups: Vec<(Frame, Vec<&[u32]>)> = Vec::new();
    for &i in selected {
        let ring = surface.boundary_loops()[i].as_slice();
        let frame = Frame::for_cap(mesh.vertices(), ring)?;
        if ring
            .iter()
            .any(|&v| frame.distance(mesh.vertices()[v as usize]).abs() > options.tolerance_m)
        {
            return Err(Error::Unsupported("non-planar cap boundary"));
        }
        if let Some((_, rings)) = groups.iter_mut().find(|(f, _)| {
            frame.normal.dot(&f.normal).abs() > 1.0 - 1e-10
                && ring
                    .iter()
                    .all(|&v| f.distance(mesh.vertices()[v as usize]).abs() <= options.tolerance_m)
        }) {
            rings.push(ring);
        } else {
            groups.push((frame, vec![ring]));
        }
    }
    let mut triangles = mesh.triangles().to_vec();
    for (_, rings) in groups {
        // A hole may have the lowest vertex ID. Orient from the largest contour,
        // which must be an outer boundary, rather than the first encountered one.
        let area = |ring: &&[u32]| {
            let origin = mesh.vertices()[ring[0] as usize];
            (1..ring.len() - 1)
                .map(|i| {
                    (mesh.vertices()[ring[i] as usize] - origin)
                        .cross(&(mesh.vertices()[ring[i + 1] as usize] - origin))
                })
                .sum::<Vector3<f64>>()
                .norm()
        };
        let outer = rings
            .iter()
            .max_by(|a, b| area(a).total_cmp(&area(b)))
            .expect("nonempty cap group");
        let frame = Frame::for_cap(mesh.vertices(), outer)?;
        let caps = triangulate(mesh.vertices(), &rings, frame)?;
        options.triangles(triangles.len() + caps.len())?;
        triangles.extend(caps);
    }
    let capped = HalfEdgeMesh::new(TriangleMesh::new(mesh.vertices().to_vec(), triangles)?)?;
    if capped.boundary_loops().len() != surface.boundary_loops().len() - selected.len() {
        return Err(Error::Numerical(
            "capping did not close the selected boundaries",
        ));
    }
    Ok(capped)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub enum ClipFaceSource {
    Original(usize),
    Cap,
}
pub struct SurfaceClip {
    pub surface: HalfEdgeMesh,
    /// Per-output-face source index, or a newly triangulated cut cap.
    pub sources: Vec<ClipFaceSource>,
}

struct ClipBuilder {
    vertices: Vec<Point3<f64>>,
    triangles: Vec<[u32; 3]>,
    sources: Vec<ClipFaceSource>,
    distance: Vec<f64>,
    intersections: HashMap<(u32, u32), u32>,
    options: SurfaceOptions,
    plane: ClipPlane,
}
impl ClipBuilder {
    fn intersection(&mut self, a: u32, b: u32) -> Result<u32> {
        if self.distance[a as usize] == 0.0 {
            return Ok(a);
        }
        if self.distance[b as usize] == 0.0 {
            return Ok(b);
        }
        let key = (a.min(b), a.max(b));
        if let Some(&i) = self.intersections.get(&key) {
            return Ok(i);
        }
        self.options.vertices(self.vertices.len() + 1)?;
        let (a, b) = (key.0 as usize, key.1 as usize);
        let fraction = self.distance[a] / (self.distance[a] - self.distance[b]);
        let p = self.vertices[a] + (self.vertices[b] - self.vertices[a]) * fraction;
        // Remove accumulated roundoff in the plane equation.
        let p = p - self.plane.normal * self.plane.signed_distance_m(p);
        let id = self.vertices.len() as u32;
        self.vertices.push(p);
        self.intersections.insert(key, id);
        Ok(id)
    }
    fn face(&mut self, face: [u32; 3], source: usize) -> Result<()> {
        let mut polygon = Vec::with_capacity(4);
        for i in 0..3 {
            let (a, b) = (face[i], face[(i + 1) % 3]);
            let (a_inside, b_inside) = (
                self.distance[a as usize] <= 0.0,
                self.distance[b as usize] <= 0.0,
            );
            if a_inside {
                polygon.push(a);
            }
            if a_inside != b_inside {
                polygon.push(self.intersection(a, b)?);
            }
        }
        polygon.dedup();
        if polygon.len() > 1 && polygon[0] == *polygon.last().expect("nonempty polygon") {
            polygon.pop();
        }
        for i in 1..polygon.len().saturating_sub(1) {
            let t = [polygon[0], polygon[i], polygon[i + 1]];
            let [a, b, c] = t.map(|i| self.vertices[i as usize]);
            if (b - a).cross(&(c - a)).norm() <= 1e-12 * (b - a).norm() * (c - a).norm() {
                continue;
            }
            self.options.triangles(self.triangles.len() + 1)?;
            self.triangles.push(t);
            self.sources.push(ClipFaceSource::Original(source));
        }
        Ok(())
    }
    fn finish(self) -> Result<SurfaceClip> {
        if self.triangles.is_empty() {
            return Err(Error::InvalidInput("clip removes the entire surface"));
        }
        let mut remap = vec![u32::MAX; self.vertices.len()];
        let mut vertices = Vec::new();
        let mut triangles = self.triangles;
        for t in &mut triangles {
            for index in t {
                let old = *index as usize;
                if remap[old] == u32::MAX {
                    remap[old] = vertices.len() as u32;
                    vertices.push(self.vertices[old]);
                }
                *index = remap[old];
            }
        }
        Ok(SurfaceClip {
            surface: HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles)?)?,
            sources: self.sources,
        })
    }
}

/// Clip without changing the source. Vertices within tolerance of the plane are
/// snapped to it. Optional capping closes only openings on the cut plane;
/// pre-existing vessel ports elsewhere remain open. Empty/degenerate or
/// nonmanifold results return errors instead of partial geometry.
pub fn clip_surface(
    surface: &HalfEdgeMesh,
    plane: ClipPlane,
    cap: bool,
    options: SurfaceOptions,
) -> Result<HalfEdgeMesh> {
    Ok(clip_surface_with_sources(surface, plane, cap, options)?.surface)
}

/// The same immutable clipping operation with exact face ancestry. Original
/// faces can split into several triangles; their vertices may be snapped by
/// at most the configured plane tolerance. Cap faces have no original parent.
pub fn clip_surface_with_sources(
    surface: &HalfEdgeMesh,
    plane: ClipPlane,
    cap: bool,
    options: SurfaceOptions,
) -> Result<SurfaceClip> {
    options.validate()?;
    options.vertices(surface.mesh().vertices().len())?;
    options.triangles(surface.mesh().triangles().len())?;
    let mut vertices = surface.mesh().vertices().to_vec();
    let mut distance = Vec::with_capacity(vertices.len());
    for p in &mut vertices {
        let d = plane.signed_distance_m(*p);
        if d.abs() <= options.tolerance_m {
            *p -= plane.normal * d;
            distance.push(0.0);
        } else {
            distance.push(d);
        }
    }
    let mut builder = ClipBuilder {
        vertices,
        triangles: Vec::new(),
        sources: Vec::new(),
        distance,
        intersections: HashMap::new(),
        options,
        plane,
    };
    for (source, &face) in surface.mesh().triangles().iter().enumerate() {
        builder.face(face, source)?;
    }
    let result = builder.finish()?;
    let clipped = &result.surface;
    if !cap {
        return Ok(result);
    }
    let selected: Vec<_> = clipped
        .boundary_loops()
        .iter()
        .enumerate()
        .filter_map(|(i, r)| {
            r.iter()
                .all(|&v| {
                    plane
                        .signed_distance_m(clipped.mesh().vertices()[v as usize])
                        .abs()
                        <= options.tolerance_m
                })
                .then_some(i)
        })
        .collect();
    let capped = cap_selected(clipped, &selected, options)?;
    if surface.is_closed() && !capped.is_closed() {
        return Err(Error::Numerical(
            "closed surface clip has an uncapped boundary",
        ));
    }
    let mut sources = result.sources;
    sources.resize(capped.mesh().triangles().len(), ClipFaceSource::Cap);
    Ok(SurfaceClip {
        surface: capped,
        sources,
    })
}

/// Count face-connected components; useful for detecting unintended isolated
/// anatomy after segmentation or clipping. Does not modify the surface.
pub fn connected_components(surface: &HalfEdgeMesh) -> Vec<Vec<usize>> {
    let mut unseen: HashSet<_> = (0..surface.mesh().triangles().len()).collect();
    let mut components = Vec::new();
    for start in 0..surface.mesh().triangles().len() {
        if !unseen.remove(&start) {
            continue;
        }
        let mut faces = Vec::new();
        let mut stack = vec![start];
        while let Some(face) = stack.pop() {
            faces.push(face);
            for edge in &surface.half_edges()[3 * face..3 * face + 3] {
                if let Some(twin) = edge.twin {
                    let other = surface.half_edges()[twin].face;
                    if unseen.remove(&other) {
                        stack.push(other);
                    }
                }
            }
        }
        faces.sort_unstable();
        components.push(faces);
    }
    components
}
