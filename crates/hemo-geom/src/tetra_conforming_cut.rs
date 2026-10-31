//! Bounded, conforming planar cut of an admitted tetrahedral mesh.
//!
//! Output admission checks face topology, but does not establish that the
//! original mesh has no nonadjacent intersections or has physiological labels.
use std::collections::{BTreeMap, BTreeSet};

use hemo_core::{Error, Result};

use crate::{
    Point3,
    tetra_plane_split::{CutPoint, PieceMoments, SplitOptions, split_cell},
    volume::{TetrahedralMesh, VolumeLimits},
};

#[derive(Debug, Clone, Copy)]
pub struct CutLimits {
    pub maximum_input_cells: usize,
    pub maximum_input_vertices: usize,
    pub output: VolumeLimits,
}

impl Default for CutLimits {
    fn default() -> Self {
        Self {
            maximum_input_cells: 1_500_000,
            maximum_input_vertices: 250_000,
            output: VolumeLimits::default(),
        }
    }
}

/// Exact P1 interpolation provenance in the original mesh.
#[derive(Debug, Clone, Copy)]
pub enum VertexSource {
    Original(u32),
    Edge { vertices: [u32; 2], fraction: f64 },
    CellInterior { cell: u32, weights: [f64; 4] },
}

/// Correspondence for each output boundary face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BoundarySource {
    OriginalFace(u32),
    CutCap,
}

#[derive(Debug)]
pub struct CutDomain<'a> {
    source_mesh: &'a TetrahedralMesh,
    mesh: TetrahedralMesh,
    /// One entry per output vertex.
    vertex_sources: Vec<VertexSource>,
    /// One original cell ID per output tetrahedron.
    source_cells: Vec<u32>,
    /// One entry per output boundary face; original indices refer to the input
    /// mesh's `boundary_faces()` and permit caller-owned labels to be carried.
    boundary_sources: Vec<BoundarySource>,
    /// Indices into `mesh.boundary_faces()` for the new planar cap.
    cap_faces: Vec<u32>,
}

impl<'a> CutDomain<'a> {
    /// The exact source mesh whose vertex and cell indices are in the provenance.
    pub fn source_mesh(&self) -> &'a TetrahedralMesh {
        self.source_mesh
    }
    pub fn mesh(&self) -> &TetrahedralMesh {
        &self.mesh
    }
    pub fn vertex_sources(&self) -> &[VertexSource] {
        &self.vertex_sources
    }
    pub fn source_cells(&self) -> &[u32] {
        &self.source_cells
    }
    pub fn boundary_sources(&self) -> &[BoundarySource] {
        &self.boundary_sources
    }
    pub fn cap_faces(&self) -> &[u32] {
        &self.cap_faces
    }
}

#[derive(Debug)]
pub struct ConformingCut<'a> {
    pub positive: CutDomain<'a>,
    pub negative: CutDomain<'a>,
}

#[derive(Debug, Clone, Copy)]
pub struct SelectedCutLimits {
    pub mesh: CutLimits,
    pub maximum_face_records: usize,
    pub maximum_domains: usize,
    pub maximum_total_output_cells: usize,
    pub maximum_total_output_vertices: usize,
}

#[derive(Debug, Clone, Copy)]
pub struct SelectedCutPlane {
    pub origin_m: [f64; 3],
    pub normal: [f64; 3],
    pub disk_radius_m: f64,
}

impl Default for SelectedCutLimits {
    fn default() -> Self {
        Self {
            mesh: CutLimits::default(),
            maximum_face_records: 6_000_000,
            maximum_domains: 64,
            maximum_total_output_cells: 2_000_000,
            maximum_total_output_vertices: 500_000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CapFaceRef {
    pub domain: usize,
    pub boundary_face: u32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CapPair {
    /// The domain locally on the positive side has an outward -normal cap.
    pub positive: CapFaceRef,
    pub negative: CapFaceRef,
}

#[derive(Debug)]
pub struct SelectedCut<'a> {
    domains: Vec<CutDomain<'a>>,
    selected_cells: Vec<u32>,
    cap_pairs: Vec<CapPair>,
}

impl<'a> SelectedCut<'a> {
    pub fn domains(&self) -> &[CutDomain<'a>] {
        &self.domains
    }
    pub fn selected_cells(&self) -> &[u32] {
        &self.selected_cells
    }
    pub fn cap_pairs(&self) -> &[CapPair] {
        &self.cap_pairs
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Original(u32),
    Edge([u32; 2]),
    Interior(u32),
}

struct Builder {
    ids: BTreeMap<Key, u32>,
    vertices: Vec<Point3<f64>>,
    sources: Vec<VertexSource>,
    cells: Vec<[u32; 4]>,
    parents: Vec<u32>,
    caps: BTreeSet<[u32; 3]>,
    limits: VolumeLimits,
}

impl Builder {
    fn new(limits: VolumeLimits) -> Self {
        Self {
            ids: BTreeMap::new(),
            vertices: Vec::new(),
            sources: Vec::new(),
            cells: Vec::new(),
            parents: Vec::new(),
            caps: BTreeSet::new(),
            limits,
        }
    }

    fn vertex(&mut self, key: Key, point: Point3<f64>, source: VertexSource) -> Result<u32> {
        if let Some(&id) = self.ids.get(&key) {
            if self.vertices[id as usize] != point {
                return Err(Error::Numerical("inconsistent shared cut vertex"));
            }
            return Ok(id);
        }
        if self.vertices.len() >= self.limits.maximum_vertices
            || self.vertices.len() >= u32::MAX as usize
        {
            return Err(Error::ResourceLimit("cut output vertices"));
        }
        let id = self.vertices.len() as u32;
        self.vertices.push(point);
        self.sources.push(source);
        self.ids.insert(key, id);
        Ok(id)
    }

    fn cell(&mut self, cell: [u32; 4], parent: u32) -> Result<()> {
        if self.cells.len() >= self.limits.maximum_cells
            || self.cells.len() >= u32::MAX as usize
            || self
                .cells
                .len()
                .checked_add(1)
                .and_then(|n| n.checked_mul(4))
                .is_none_or(|n| n > self.limits.maximum_face_records)
        {
            return Err(Error::ResourceLimit("cut output cells"));
        }
        self.cells.push(cell);
        self.parents.push(parent);
        Ok(())
    }

    fn finish<'a>(
        self,
        input: &'a TetrahedralMesh,
        original_faces: &BTreeMap<[u32; 3], (u32, u32)>,
        require_cap: bool,
        cancelled: &impl Fn() -> bool,
    ) -> Result<CutDomain<'a>> {
        let mesh = TetrahedralMesh::new(self.vertices, self.cells, self.limits, cancelled)?;
        if mesh.boundary_faces().len() > u32::MAX as usize {
            return Err(Error::ResourceLimit("cut boundary face indices"));
        }
        let mut cap_faces = Vec::new();
        let mut boundary_sources = Vec::with_capacity(mesh.boundary_faces().len());
        for (i, face) in mesh.boundary_faces().iter().enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let mut key = face.vertices();
            key.sort_unstable();
            if self.caps.contains(&key) {
                cap_faces.push(i as u32);
                boundary_sources.push(BoundarySource::CutCap);
                continue;
            }
            let mut origins = BTreeSet::new();
            for vertex in key {
                match self.sources[vertex as usize] {
                    VertexSource::Original(id) => {
                        origins.insert(id);
                    }
                    VertexSource::Edge { vertices, .. } => {
                        origins.extend(vertices);
                    }
                    VertexSource::CellInterior { .. } => {
                        return Err(Error::Numerical("unexpected cut boundary interior vertex"));
                    }
                }
            }
            if origins.len() != 3 {
                return Err(Error::Numerical("unmatched cut boundary face"));
            }
            let mut source = [0; 3];
            for (i, value) in origins.into_iter().enumerate() {
                source[i] = value;
            }
            let &(source_face, owner) = original_faces
                .get(&source)
                .ok_or(Error::Numerical("unmatched cut boundary face"))?;
            if self.parents[face.cell() as usize] != owner {
                return Err(Error::Numerical("cut boundary owner mismatch"));
            }
            boundary_sources.push(BoundarySource::OriginalFace(source_face));
        }
        if cap_faces.len() != self.caps.len() || (require_cap && cap_faces.is_empty()) {
            return Err(Error::Numerical("cut cap is not an output boundary"));
        }
        Ok(CutDomain {
            source_mesh: input,
            mesh,
            vertex_sources: self.sources,
            source_cells: self.parents,
            boundary_sources,
            cap_faces,
        })
    }
}

fn original_boundary_map(
    mesh: &TetrahedralMesh,
    cancelled: &impl Fn() -> bool,
) -> Result<BTreeMap<[u32; 3], (u32, u32)>> {
    if mesh.boundary_faces().len() > u32::MAX as usize {
        return Err(Error::ResourceLimit("source boundary face indices"));
    }
    let mut result = BTreeMap::new();
    for (i, face) in mesh.boundary_faces().iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let mut vertices = face.vertices();
        vertices.sort_unstable();
        result.insert(vertices, (i as u32, face.cell()));
    }
    Ok(result)
}

fn edge(a: u32, b: u32) -> Key {
    if a < b {
        Key::Edge([a, b])
    } else {
        Key::Edge([b, a])
    }
}

fn bary(key: Key, ids: [u32; 4], cuts: &BTreeMap<[u32; 2], CutPoint>) -> Result<[f64; 4]> {
    let mut result = [0.; 4];
    match key {
        Key::Original(id) => {
            let i = ids
                .iter()
                .position(|&v| v == id)
                .ok_or(Error::Numerical("cut vertex correspondence"))?;
            result[i] = 1.;
        }
        Key::Edge(e) => {
            let cut = cuts.get(&e).ok_or(Error::Numerical("missing cut edge"))?;
            let a = ids
                .iter()
                .position(|&v| v == e[0])
                .ok_or(Error::Numerical("cut edge correspondence"))?;
            let b = ids
                .iter()
                .position(|&v| v == e[1])
                .ok_or(Error::Numerical("cut edge correspondence"))?;
            result[a] = 1. - cut.fraction;
            result[b] = cut.fraction;
        }
        Key::Interior(_) => return Err(Error::Numerical("unexpected interior key")),
    }
    Ok(result)
}

fn add_vertex(
    builder: &mut Builder,
    mesh: &TetrahedralMesh,
    key: Key,
    cuts: &BTreeMap<[u32; 2], CutPoint>,
) -> Result<u32> {
    match key {
        Key::Original(id) => builder.vertex(
            key,
            mesh.vertices_m()[id as usize],
            VertexSource::Original(id),
        ),
        Key::Edge(e) => {
            let c = cuts.get(&e).ok_or(Error::Numerical("missing cut edge"))?;
            builder.vertex(
                key,
                Point3::from(c.position_m),
                VertexSource::Edge {
                    vertices: e,
                    fraction: c.fraction,
                },
            )
        }
        Key::Interior(_) => Err(Error::Numerical("unexpected interior vertex")),
    }
}

// A fan from the smallest global key chooses the same diagonal on either
// side of a shared face, even when the polygon winding is reversed.
fn triangles(mut polygon: Vec<Key>) -> Result<Vec<[Key; 3]>> {
    if !(3..=4).contains(&polygon.len()) {
        return Err(Error::Numerical("cut face polygon"));
    }
    let first = polygon
        .iter()
        .enumerate()
        .min_by_key(|(_, k)| *k)
        .unwrap()
        .0;
    polygon.rotate_left(first);
    Ok((1..polygon.len() - 1)
        .map(|i| [polygon[0], polygon[i], polygon[i + 1]])
        .collect())
}

type PieceFaces = Vec<(Vec<Key>, bool)>;

fn clipped_faces(ids: [u32; 4], pos: [bool; 4], cap: Vec<Key>) -> (PieceFaces, PieceFaces) {
    let mut pf = vec![(cap.clone(), true)];
    let mut nf = vec![(cap, true)];
    for face in [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]] {
        for (want, output) in [(true, &mut pf), (false, &mut nf)] {
            let mut polygon = Vec::with_capacity(4);
            for k in 0..3 {
                let prev = face[(k + 2) % 3];
                let curr = face[k];
                if pos[prev] != pos[curr] {
                    polygon.push(edge(ids[prev], ids[curr]));
                }
                if pos[curr] == want {
                    polygon.push(Key::Original(ids[curr]));
                }
            }
            if polygon.len() >= 3 {
                output.push((polygon, false));
            }
        }
    }
    (pf, nf)
}

struct PieceInput<'a> {
    mesh: &'a TetrahedralMesh,
    cell: u32,
    ids: [u32; 4],
    cuts: &'a BTreeMap<[u32; 2], CutPoint>,
    tolerance: f64,
}

fn piece(
    builder: &mut Builder,
    input: &PieceInput<'_>,
    faces: &[(Vec<Key>, bool)],
    expected: PieceMoments,
) -> Result<()> {
    let PieceInput {
        mesh,
        cell,
        ids,
        cuts,
        tolerance,
    } = *input;
    let keys: BTreeSet<_> = faces
        .iter()
        .flat_map(|(face, _)| face.iter().copied())
        .collect();
    if keys.len() < 4 {
        return Err(Error::Numerical("cut piece vertices"));
    }
    let mut center_weights = [0.; 4];
    for &key in &keys {
        let b = bary(key, ids, cuts)?;
        for i in 0..4 {
            center_weights[i] += b[i] / keys.len() as f64;
        }
    }
    let p = ids.map(|i| mesh.vertices_m()[i as usize]);
    let center = Point3::from((0..4).fold(crate::Vector3::zeros(), |v, i| {
        v + p[i].coords * center_weights[i]
    }));
    let center_id = builder.vertex(
        Key::Interior(cell),
        center,
        VertexSource::CellInterior {
            cell,
            weights: center_weights,
        },
    )?;
    let mut volume = 0.;
    let mut weights = [0.; 4];
    for (face, is_cap) in faces {
        for triangle in triangles(face.clone())? {
            let mut out = [0; 3];
            let mut b = [[0.; 4]; 3];
            for i in 0..3 {
                out[i] = add_vertex(builder, mesh, triangle[i], cuts)?;
                b[i] = bary(triangle[i], ids, cuts)?;
            }
            let q = out.map(|v| builder.vertices[v as usize]);
            let v = (q[0] - center)
                .dot(&(q[1] - center).cross(&(q[2] - center)))
                .abs()
                / 6.;
            if !v.is_finite() || v <= 0. {
                return Err(Error::Numerical("degenerate cut output cell"));
            }
            volume += v;
            for i in 0..4 {
                weights[i] += v * (center_weights[i] + b[0][i] + b[1][i] + b[2][i]) / 4.;
            }
            if *is_cap {
                let mut cap = out;
                cap.sort_unstable();
                if !builder.caps.insert(cap) {
                    return Err(Error::Numerical("duplicate cut cap face"));
                }
            }
            builder.cell([center_id, out[0], out[1], out[2]], cell)?;
        }
    }
    if !volume.is_finite()
        || (volume - expected.volume_m3).abs() > tolerance
        || (0..4).any(|i| {
            !weights[i].is_finite() || (weights[i] - expected.p1_weights_m3[i]).abs() > tolerance
        })
    {
        return Err(Error::Numerical("cut output moment conservation"));
    }
    Ok(())
}

/// Cut the entire admitted mesh with a single plane. Vertices on or near the
/// plane are rejected rather than assigned ambiguously. Both results are
/// created transactionally; the input is unchanged on failure.
pub fn cut_mesh<'a>(
    mesh: &'a TetrahedralMesh,
    origin_m: [f64; 3],
    normal: [f64; 3],
    options: SplitOptions,
    limits: CutLimits,
    cancelled: impl Fn() -> bool,
) -> Result<ConformingCut<'a>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if limits.maximum_input_cells == 0
        || limits.maximum_input_vertices == 0
        || limits.output.maximum_cells == 0
        || limits.output.maximum_vertices == 0
        || limits.output.maximum_face_records == 0
        || !limits.output.minimum_relative_determinant.is_finite()
        || !(0.0..1.0).contains(&limits.output.minimum_relative_determinant)
        || limits.output.minimum_relative_determinant == 0.0
    {
        return Err(Error::InvalidInput("cut mesh limits"));
    }
    if mesh.cells().len() > limits.maximum_input_cells
        || mesh.vertices_m().len() > limits.maximum_input_vertices
    {
        return Err(Error::ResourceLimit("cut input size"));
    }
    if origin_m.iter().chain(normal.iter()).any(|v| !v.is_finite())
        || (normal.iter().map(|v| v * v).sum::<f64>() - 1.).abs() > 1e-12
        || !options.plane_tolerance_m.is_finite()
        || options.plane_tolerance_m <= 0.
        || !options.relative_conservation_tolerance.is_finite()
        || !(1e-14..=1e-6).contains(&options.relative_conservation_tolerance)
    {
        return Err(Error::InvalidInput("cut plane parameters"));
    }
    let mut signs = Vec::with_capacity(mesh.vertices_m().len());
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let s = (0..3)
            .map(|j| (p[j] - origin_m[j]) * normal[j])
            .sum::<f64>();
        if !s.is_finite() || s.abs() <= options.plane_tolerance_m {
            return Err(Error::InvalidInput("cut plane touches vertex"));
        }
        signs.push(s > 0.);
    }
    let mut positive = Builder::new(limits.output);
    let mut negative = Builder::new(limits.output);
    let mut crossings = 0usize;
    let mut expected_cap_area = 0.;
    for (cell, &ids) in mesh.cells().iter().enumerate() {
        if cell % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let pos = ids.map(|i| signs[i as usize]);
        if pos.iter().all(|&v| v) || pos.iter().all(|&v| !v) {
            let builder = if pos[0] { &mut positive } else { &mut negative };
            let mut out = [0; 4];
            for i in 0..4 {
                out[i] = builder.vertex(
                    Key::Original(ids[i]),
                    mesh.vertices_m()[ids[i] as usize],
                    VertexSource::Original(ids[i]),
                )?;
            }
            builder.cell(out, cell as u32)?;
            continue;
        }
        crossings += 1;
        let split = split_cell(mesh, cell as u32, origin_m, normal, options, &cancelled)?;
        expected_cap_area += split.cap_area_m2;
        let cuts: BTreeMap<_, _> = split.cap.iter().map(|&c| (c.edge, c)).collect();
        let cap: Vec<_> = split.cap.iter().map(|c| Key::Edge(c.edge)).collect();
        let (pf, nf) = clipped_faces(ids, pos, cap);
        let tolerance =
            mesh.cell_geometry()[cell].volume_m3() * options.relative_conservation_tolerance;
        if !tolerance.is_finite() || tolerance <= 0. {
            return Err(Error::Numerical("cut tolerance"));
        }
        let input = PieceInput {
            mesh,
            cell: cell as u32,
            ids,
            cuts: &cuts,
            tolerance,
        };
        piece(&mut positive, &input, &pf, split.positive)?;
        piece(&mut negative, &input, &nf, split.negative)?;
    }
    if crossings == 0 {
        return Err(Error::InvalidInput("plane does not cut mesh"));
    }
    let original_faces = original_boundary_map(mesh, &cancelled)?;
    let positive = positive.finish(mesh, &original_faces, true, &cancelled)?;
    let negative = negative.finish(mesh, &original_faces, true, &cancelled)?;
    let mut areas = vec![0.; mesh.boundary_faces().len()];
    let mut caps = [BTreeSet::new(), BTreeSet::new()];
    let mut cap_areas = [0.; 2];
    for (side, domain) in [&positive, &negative].into_iter().enumerate() {
        for (i, (face, source)) in domain
            .mesh
            .boundary_faces()
            .iter()
            .zip(&domain.boundary_sources)
            .enumerate()
        {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            match source {
                BoundarySource::OriginalFace(id) => areas[*id as usize] += face.area_m2(),
                BoundarySource::CutCap => {
                    cap_areas[side] += face.area_m2();
                    let mut edges = [[0; 2]; 3];
                    for (j, id) in face.vertices().into_iter().enumerate() {
                        let VertexSource::Edge { vertices, .. } =
                            domain.vertex_sources[id as usize]
                        else {
                            return Err(Error::Numerical("cut cap vertex correspondence"));
                        };
                        edges[j] = vertices;
                    }
                    edges.sort_unstable();
                    if !caps[side].insert(edges) {
                        return Err(Error::Numerical("duplicate cut cap"));
                    }
                    let dot: f64 = face
                        .outward_normal()
                        .iter()
                        .zip(normal)
                        .map(|(a, b)| a * b)
                        .sum();
                    let expected = if side == 0 { -1. } else { 1. };
                    if !dot.is_finite() || (dot - expected).abs() > 1e-9 {
                        return Err(Error::Numerical("cut cap orientation"));
                    }
                }
            }
        }
    }
    if caps[0] != caps[1] {
        return Err(Error::Numerical("cut cap triangulation mismatch"));
    }
    if !expected_cap_area.is_finite()
        || expected_cap_area <= 0.
        || cap_areas.iter().any(|a| {
            !a.is_finite()
                || (*a - expected_cap_area).abs()
                    > expected_cap_area * options.relative_conservation_tolerance
        })
    {
        return Err(Error::Numerical("cut cap area conservation"));
    }
    for (actual, original) in areas.iter().zip(mesh.boundary_faces()) {
        if !actual.is_finite()
            || (actual - original.area_m2()).abs()
                > original.area_m2() * options.relative_conservation_tolerance
        {
            return Err(Error::Numerical("cut boundary area conservation"));
        }
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(ConformingCut { positive, negative })
}

#[derive(Clone, Copy)]
struct SharedFace {
    vertices: [u32; 3],
    cells: [usize; 2],
}

struct UnionFind {
    parent: Vec<usize>,
    size: Vec<usize>,
}
impl UnionFind {
    fn new(count: usize) -> Self {
        Self {
            parent: (0..count).collect(),
            size: vec![1; count],
        }
    }
    fn root(&mut self, mut node: usize) -> usize {
        while self.parent[node] != node {
            self.parent[node] = self.parent[self.parent[node]];
            node = self.parent[node];
        }
        node
    }
    fn join(&mut self, a: usize, b: usize) {
        let (mut a, mut b) = (self.root(a), self.root(b));
        if a != b {
            if self.size[a] < self.size[b] {
                std::mem::swap(&mut a, &mut b);
            }
            self.parent[b] = a;
            self.size[a] += self.size[b];
        }
    }
}

/// Split only the plane-intersection component containing `seed_cell`.
/// The full selected section must fit strictly inside the disk centered at
/// `origin_m`; a section that would be truncated is rejected. Other plane
/// intersections are left uncut. All face-connected output domains are returned,
/// including unaffected ones. A nonseparating section is rejected.
///
/// Input topology must already be admitted. This does not identify anatomical
/// sections or prove absence of nonadjacent geometric intersections. Sorting
/// the bounded face records is not interruptible; cancellation is checked
/// immediately before and after and throughout the remaining work.
pub fn cut_selected<'a>(
    mesh: &'a TetrahedralMesh,
    plane: SelectedCutPlane,
    seed_cell: u32,
    options: SplitOptions,
    limits: SelectedCutLimits,
    cancelled: impl Fn() -> bool,
) -> Result<SelectedCut<'a>> {
    let SelectedCutPlane {
        origin_m,
        normal,
        disk_radius_m,
    } = plane;
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if limits.mesh.maximum_input_cells == 0
        || limits.mesh.maximum_input_vertices == 0
        || limits.mesh.output.maximum_cells == 0
        || limits.mesh.output.maximum_vertices == 0
        || limits.mesh.output.maximum_face_records == 0
        || limits.maximum_face_records == 0
        || limits.maximum_domains == 0
        || limits.maximum_total_output_cells == 0
        || limits.maximum_total_output_vertices == 0
        || !limits.mesh.output.minimum_relative_determinant.is_finite()
        || !(0.0..1.0).contains(&limits.mesh.output.minimum_relative_determinant)
        || limits.mesh.output.minimum_relative_determinant == 0.0
    {
        return Err(Error::InvalidInput("selected cut limits"));
    }
    let count = mesh.cells().len();
    let face_count = count
        .checked_mul(4)
        .ok_or(Error::ResourceLimit("selected cut faces"))?;
    let nodes = count
        .checked_mul(2)
        .ok_or(Error::ResourceLimit("selected cut graph"))?;
    if count > limits.mesh.maximum_input_cells
        || count > 5_000_000
        || mesh.vertices_m().len() > limits.mesh.maximum_input_vertices
        || face_count > limits.maximum_face_records
        || face_count > 20_000_000
    {
        return Err(Error::ResourceLimit("selected cut input size"));
    }
    if seed_cell as usize >= count
        || origin_m.iter().chain(normal.iter()).any(|v| !v.is_finite())
        || (normal.iter().map(|v| v * v).sum::<f64>() - 1.).abs() > 1e-12
        || !options.plane_tolerance_m.is_finite()
        || options.plane_tolerance_m <= 0.
        || !options.relative_conservation_tolerance.is_finite()
        || !(1e-14..=1e-6).contains(&options.relative_conservation_tolerance)
        || !disk_radius_m.is_finite()
        || disk_radius_m <= options.plane_tolerance_m
    {
        return Err(Error::InvalidInput("selected cut parameters"));
    }
    let mut side = Vec::with_capacity(mesh.vertices_m().len());
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let s = (0..3)
            .map(|j| (p[j] - origin_m[j]) * normal[j])
            .sum::<f64>();
        if !s.is_finite() {
            return Err(Error::Numerical("selected cut plane range"));
        }
        side.push(if s.abs() <= options.plane_tolerance_m {
            0_i8
        } else if s > 0. {
            1
        } else {
            -1
        });
    }
    let crossing = |ids: [u32; 4]| {
        ids.iter().any(|&i| side[i as usize] > 0) && ids.iter().any(|&i| side[i as usize] < 0)
    };
    if !crossing(mesh.cells()[seed_cell as usize]) {
        return Err(Error::InvalidInput("selected cut seed must cross plane"));
    }
    let mut faces = Vec::with_capacity(face_count);
    for (cell, ids) in mesh.cells().iter().enumerate() {
        if cell % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for omitted in 0..4 {
            let mut v = [0; 3];
            let mut k = 0;
            for (i, &id) in ids.iter().enumerate() {
                if i != omitted {
                    v[k] = id;
                    k += 1;
                }
            }
            v.sort_unstable();
            faces.push((v, cell));
        }
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    faces.sort_unstable_by_key(|f| f.0);
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let mut neighbors = Vec::new();
    let mut crossing_graph = UnionFind::new(count);
    let mut i = 0;
    while i < faces.len() {
        if i % 4096 < 2 && cancelled() {
            return Err(Error::Cancelled);
        }
        let mut j = i + 1;
        while j < faces.len() && faces[j].0 == faces[i].0 {
            j += 1;
        }
        if j - i > 2 {
            return Err(Error::InvalidInput("selected cut nonmanifold face"));
        }
        if j - i == 2 {
            let v = faces[i].0;
            let pair = [faces[i].1, faces[i + 1].1];
            let mixed = v.iter().any(|&id| side[id as usize] > 0)
                && v.iter().any(|&id| side[id as usize] < 0);
            if mixed {
                crossing_graph.join(pair[0], pair[1]);
            }
            neighbors.push(SharedFace {
                vertices: v,
                cells: pair,
            });
        }
        i = j;
    }
    drop(faces);
    let selected_root = crossing_graph.root(seed_cell as usize);
    let mut selected = vec![false; count];
    let mut selected_cells = Vec::new();
    for (i, &ids) in mesh.cells().iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if crossing(ids) && crossing_graph.root(i) == selected_root {
            if ids.iter().any(|&id| side[id as usize] == 0) {
                return Err(Error::InvalidInput("selected cut touches vertex"));
            }
            selected[i] = true;
            selected_cells.push(i as u32);
        }
    }
    drop(crossing_graph);
    let mut graph = UnionFind::new(nodes);
    for (i, &is_selected) in selected.iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if !is_selected {
            graph.join(2 * i, 2 * i + 1);
        }
    }
    for (i, face) in neighbors.iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let [a, b] = face.cells;
        if !selected[a] && !selected[b] {
            graph.join(2 * a, 2 * b);
            continue;
        }
        let has_pos = face.vertices.iter().any(|&v| side[v as usize] > 0);
        let has_neg = face.vertices.iter().any(|&v| side[v as usize] < 0);
        if face.vertices.iter().any(|&v| side[v as usize] == 0) {
            return Err(Error::InvalidInput(
                "selected cut touches shared face vertex",
            ));
        }
        if has_pos && has_neg {
            if !selected[a] || !selected[b] {
                return Err(Error::Numerical("incomplete selected cut component"));
            }
            graph.join(2 * a, 2 * b);
            graph.join(2 * a + 1, 2 * b + 1);
        } else if has_pos {
            graph.join(2 * a + 1, 2 * b + 1);
        } else if has_neg {
            graph.join(2 * a, 2 * b);
        } else {
            return Err(Error::Numerical("ambiguous selected cut face"));
        }
    }
    drop(neighbors);
    for &cell in &selected_cells {
        let i = cell as usize;
        if graph.root(2 * i) == graph.root(2 * i + 1) {
            return Err(Error::InvalidInput("selected cut is nonseparating"));
        }
    }
    let mut root_ids = BTreeMap::new();
    let mut node_domains = Vec::with_capacity(nodes);
    for i in 0..nodes {
        if i % 8192 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let key = graph.root(i);
        let next = root_ids.len();
        let id = *root_ids.entry(key).or_insert(next);
        if id >= limits.maximum_domains {
            return Err(Error::ResourceLimit("selected cut domains"));
        }
        node_domains.push(id);
    }
    drop(graph);
    let mut builders: Vec<_> = (0..root_ids.len())
        .map(|_| Builder::new(limits.mesh.output))
        .collect();
    let mut total_vertices = 0usize;
    let mut total_cells = 0usize;
    let mut cap_area = 0.;
    for (cell, &ids) in mesh.cells().iter().enumerate() {
        if cell % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let neg = node_domains[2 * cell];
        let pos = node_domains[2 * cell + 1];
        if !selected[cell] {
            if neg != pos {
                return Err(Error::Numerical("uncut cell domain mismatch"));
            }
            let builder = &mut builders[neg];
            let before = builder.vertices.len();
            let mut out = [0; 4];
            for i in 0..4 {
                out[i] = builder.vertex(
                    Key::Original(ids[i]),
                    mesh.vertices_m()[ids[i] as usize],
                    VertexSource::Original(ids[i]),
                )?;
            }
            builder.cell(out, cell as u32)?;
            total_vertices = total_vertices
                .checked_add(builder.vertices.len() - before)
                .ok_or(Error::ResourceLimit("selected cut output size"))?;
            total_cells = total_cells
                .checked_add(1)
                .ok_or(Error::ResourceLimit("selected cut output size"))?;
        } else {
            let split = split_cell(mesh, cell as u32, origin_m, normal, options, &cancelled)?;
            for point in &split.cap {
                let d = (point.position_m[0] - origin_m[0])
                    .hypot(point.position_m[1] - origin_m[1])
                    .hypot(point.position_m[2] - origin_m[2]);
                if !d.is_finite() || d + options.plane_tolerance_m >= disk_radius_m {
                    return Err(Error::InvalidInput("selected cut extends outside disk"));
                }
            }
            cap_area += split.cap_area_m2;
            let cuts: BTreeMap<_, _> = split.cap.iter().map(|&c| (c.edge, c)).collect();
            let cap: Vec<_> = split.cap.iter().map(|c| Key::Edge(c.edge)).collect();
            let (pf, nf) = clipped_faces(ids, ids.map(|v| side[v as usize] > 0), cap);
            let tolerance =
                mesh.cell_geometry()[cell].volume_m3() * options.relative_conservation_tolerance;
            if !tolerance.is_finite() || tolerance <= 0. {
                return Err(Error::Numerical("selected cut tolerance"));
            }
            let data = PieceInput {
                mesh,
                cell: cell as u32,
                ids,
                cuts: &cuts,
                tolerance,
            };
            for (which, faces, expected) in [(pos, &pf, split.positive), (neg, &nf, split.negative)]
            {
                let builder = &mut builders[which];
                let before_v = builder.vertices.len();
                let before_c = builder.cells.len();
                piece(builder, &data, faces, expected)?;
                total_vertices = total_vertices
                    .checked_add(builder.vertices.len() - before_v)
                    .ok_or(Error::ResourceLimit("selected cut output size"))?;
                total_cells = total_cells
                    .checked_add(builder.cells.len() - before_c)
                    .ok_or(Error::ResourceLimit("selected cut output size"))?;
            }
        }
        if total_vertices > limits.maximum_total_output_vertices
            || total_cells > limits.maximum_total_output_cells
        {
            return Err(Error::ResourceLimit("selected cut total output size"));
        }
    }
    let original_faces = original_boundary_map(mesh, &cancelled)?;
    let mut domains = Vec::with_capacity(builders.len());
    for builder in builders {
        domains.push(builder.finish(mesh, &original_faces, false, &cancelled)?);
    }
    let mut areas = vec![0.; mesh.boundary_faces().len()];
    let mut cap_map: BTreeMap<[[u32; 2]; 3], [Option<CapFaceRef>; 2]> = BTreeMap::new();
    let mut cap_areas = [0.; 2];
    for (domain_id, domain) in domains.iter().enumerate() {
        for (i, (face, source)) in domain
            .mesh
            .boundary_faces()
            .iter()
            .zip(&domain.boundary_sources)
            .enumerate()
        {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            match source {
                BoundarySource::OriginalFace(id) => areas[*id as usize] += face.area_m2(),
                BoundarySource::CutCap => {
                    let dot: f64 = face
                        .outward_normal()
                        .iter()
                        .zip(normal)
                        .map(|(a, b)| a * b)
                        .sum();
                    let which = if (dot + 1.).abs() <= 1e-9 {
                        0
                    } else if (dot - 1.).abs() <= 1e-9 {
                        1
                    } else {
                        return Err(Error::Numerical("selected cut cap orientation"));
                    };
                    let mut edges = [[0; 2]; 3];
                    for (k, id) in face.vertices().into_iter().enumerate() {
                        let VertexSource::Edge { vertices, .. } =
                            domain.vertex_sources[id as usize]
                        else {
                            return Err(Error::Numerical("selected cut cap correspondence"));
                        };
                        edges[k] = vertices;
                    }
                    edges.sort_unstable();
                    let slot = &mut cap_map.entry(edges).or_insert([None, None])[which];
                    if slot.is_some() {
                        return Err(Error::Numerical("duplicate selected cut cap"));
                    }
                    *slot = Some(CapFaceRef {
                        domain: domain_id,
                        boundary_face: i as u32,
                    });
                    cap_areas[which] += face.area_m2();
                }
            }
        }
    }
    if !cap_area.is_finite()
        || cap_area <= 0.
        || cap_areas.iter().any(|a| {
            !a.is_finite()
                || (*a - cap_area).abs() > cap_area * options.relative_conservation_tolerance
        })
    {
        return Err(Error::Numerical("selected cut cap area"));
    }
    for (area, face) in areas.iter().zip(mesh.boundary_faces()) {
        if !area.is_finite()
            || (*area - face.area_m2()).abs()
                > face.area_m2() * options.relative_conservation_tolerance
        {
            return Err(Error::Numerical("selected cut boundary area"));
        }
    }
    let mut cap_pairs = Vec::with_capacity(cap_map.len());
    for [positive, negative] in cap_map.into_values() {
        let (Some(positive), Some(negative)) = (positive, negative) else {
            return Err(Error::Numerical("unpaired selected cut cap"));
        };
        if positive.domain == negative.domain {
            return Err(Error::Numerical("selected cut cap domain"));
        }
        cap_pairs.push(CapPair { positive, negative });
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(SelectedCut {
        domains,
        selected_cells,
        cap_pairs,
    })
}
