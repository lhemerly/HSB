//! Immutable SI tetrahedral geometry and outward boundary correspondence.
//! Default admission checks element/face topology and the closed boundary manifold.
//! Explicit solid-face-complex admission permits singular boundary edges/vertices;
//! callers must separately constrain each face-connected body before mechanics.
//! It does not certify nonintersection of nonadjacent cells or CFD mesh quality.
use crate::{HalfEdgeMesh, Point3, TriangleMesh};
use hemo_core::{Error, Result};
use zeroize::Zeroize;

#[derive(Debug, Clone, Copy)]
pub struct VolumeLimits {
    pub maximum_vertices: usize,
    pub maximum_cells: usize,
    pub maximum_face_records: usize,
    /// Reject |det(edge matrix / longest edge)| at or below this threshold.
    pub minimum_relative_determinant: f64,
}
impl Default for VolumeLimits {
    fn default() -> Self {
        Self {
            maximum_vertices: 250_000,
            maximum_cells: 1_500_000,
            maximum_face_records: 6_000_000,
            minimum_relative_determinant: 1e-12,
        }
    }
}
impl VolumeLimits {
    /// No caller-imposed mesh count caps. Index representation, checked size
    /// arithmetic, determinant and topology checks still apply. The caller must
    /// provide process/storage budgets when handling untrusted input.
    pub fn unbounded() -> Self {
        Self {
            maximum_vertices: usize::MAX,
            maximum_cells: usize::MAX,
            maximum_face_records: usize::MAX,
            ..Self::default()
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct CellGeometry {
    volume_m3: f64,
    basis_gradients_per_meter: [[f64; 3]; 4],
}
impl CellGeometry {
    pub fn volume_m3(&self) -> f64 {
        self.volume_m3
    }
    pub fn basis_gradients_per_meter(&self) -> &[[f64; 3]; 4] {
        &self.basis_gradients_per_meter
    }
}

/// Order follows the lexicographically sorted, unoriented vertex triplets.
/// Vertices themselves are wound outward from the owning tetrahedron.
#[derive(Debug, Clone, Copy)]
pub struct BoundaryFace {
    vertices: [u32; 3],
    cell: u32,
    outward_normal: [f64; 3],
    area_m2: f64,
}
impl BoundaryFace {
    pub fn vertices(&self) -> [u32; 3] {
        self.vertices
    }
    pub fn cell(&self) -> u32 {
        self.cell
    }
    pub fn outward_normal(&self) -> [f64; 3] {
        self.outward_normal
    }
    pub fn area_m2(&self) -> f64 {
        self.area_m2
    }
}

#[derive(Debug)]
pub struct BoundarySurface {
    pub mesh: TriangleMesh,
    /// Compact surface vertex -> unchanged volume vertex index.
    pub volume_vertex_indices: Vec<u32>,
}

#[derive(Debug)]
pub struct TetrahedralMesh {
    vertices_m: Vec<Point3<f64>>,
    cells: Vec<[u32; 4]>,
    geometry: Vec<CellGeometry>,
    boundary: Vec<BoundaryFace>,
}

#[derive(Clone, Copy)]
struct FaceRecord {
    vertices: [u32; 3],
    cell: u32,
    opposite: u32,
}

fn check_cancelled(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

impl TetrahedralMesh {
    /// Coordinates are metres, without implicit scaling. Cell/vertex order is
    /// retained. Distinct disconnected components are allowed (e.g. resection).
    pub fn new(
        vertices_m: Vec<Point3<f64>>,
        cells: Vec<[u32; 4]>,
        limits: VolumeLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        Self::admit(vertices_m, cells, limits, cancelled, true)
    }

    /// Admit an oriented tetrahedral face complex for solid mechanics only.
    /// All element/face checks remain, but exterior edges/vertices may be
    /// nonmanifold. No cells, vertices or shared degrees of freedom are changed.
    /// This does not admit a fluid boundary, establish contact/intersection
    /// validity, or remove mechanisms. Mechanics callers must check constraints
    /// on every face-connected body, including bodies touching only at edges.
    pub fn new_solid_face_complex(
        vertices_m: Vec<Point3<f64>>,
        cells: Vec<[u32; 4]>,
        limits: VolumeLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        Self::admit(vertices_m, cells, limits, cancelled, false)
    }

    fn admit(
        vertices_m: Vec<Point3<f64>>,
        cells: Vec<[u32; 4]>,
        limits: VolumeLimits,
        cancelled: impl Fn() -> bool,
        require_manifold: bool,
    ) -> Result<Self> {
        check_cancelled(&cancelled)?;
        if limits.maximum_vertices == 0
            || limits.maximum_cells == 0
            || limits.maximum_face_records == 0
            || !limits.minimum_relative_determinant.is_finite()
            || !(0.0..1.0).contains(&limits.minimum_relative_determinant)
            || limits.minimum_relative_determinant == 0.0
        {
            return Err(Error::InvalidInput("tetrahedral admission limits"));
        }
        if vertices_m.len() > limits.maximum_vertices
            || vertices_m.len() > u32::MAX as usize
            || cells.len() > limits.maximum_cells
            || cells.len() > u32::MAX as usize
            || cells
                .len()
                .checked_mul(4)
                .is_none_or(|n| n > limits.maximum_face_records)
        {
            return Err(Error::ResourceLimit("tetrahedral mesh size"));
        }
        if vertices_m.len() < 4
            || cells.is_empty()
            || vertices_m
                .iter()
                .any(|p| p.iter().any(|v| !v.is_finite() || v.abs() > 1e6))
        {
            return Err(Error::InvalidInput(
                "finite tetrahedral coordinates in metres required",
            ));
        }
        let mut positions: Vec<_> = vertices_m
            .iter()
            .map(|p| [p.x, p.y, p.z].map(|v| if v == 0.0 { 0 } else { v.to_bits() }))
            .collect();
        positions.sort_unstable();
        if positions.windows(2).any(|w| w[0] == w[1]) {
            return Err(Error::InvalidInput("coincident tetrahedral vertices"));
        }
        drop(positions);
        let mut used = vec![false; vertices_m.len()];
        let mut geometry = Vec::with_capacity(cells.len());
        let mut faces = Vec::with_capacity(4 * cells.len());
        for (cell, ids) in cells.iter().enumerate() {
            if cell % 4096 == 0 {
                check_cancelled(&cancelled)?;
            }
            if ids.iter().any(|&i| i as usize >= vertices_m.len()) {
                return Err(Error::InvalidInput("tetrahedral vertex index"));
            }
            let mut sorted = *ids;
            sorted.sort_unstable();
            if sorted.windows(2).any(|w| w[0] == w[1]) {
                return Err(Error::InvalidInput("repeated tetrahedral vertex"));
            }
            let p = ids.map(|i| vertices_m[i as usize]);
            let mut longest = 0.0_f64;
            for a in 0..4 {
                for b in a + 1..4 {
                    longest = longest.max((p[a] - p[b]).norm());
                }
            }
            if longest <= 0.0 || !longest.is_finite() {
                return Err(Error::InvalidInput("tetrahedral coordinate range"));
            }
            let e = [p[1] - p[0], p[2] - p[0], p[3] - p[0]].map(|v| v / longest);
            let determinant = e[0].dot(&e[1].cross(&e[2]));
            if determinant.abs() <= limits.minimum_relative_determinant {
                return Err(Error::InvalidInput("degenerate tetrahedral element"));
            }
            let g = [e[1].cross(&e[2]), e[2].cross(&e[0]), e[0].cross(&e[1])]
                .map(|v| v / determinant / longest);
            let gradients = [-(g[0] + g[1] + g[2]), g[0], g[1], g[2]].map(|v| [v.x, v.y, v.z]);
            let volume = determinant.abs() * longest.powi(3) / 6.0;
            if !volume.is_finite()
                || volume <= 0.0
                || gradients.iter().flatten().any(|v| !v.is_finite())
            {
                return Err(Error::Numerical("tetrahedral element numerical range"));
            }
            geometry.push(CellGeometry {
                volume_m3: volume,
                basis_gradients_per_meter: gradients,
            });
            for &i in ids {
                used[i as usize] = true;
            }
            for omitted in 0..4 {
                let mut vertices = [0; 3];
                let mut j = 0;
                for (i, &vertex) in ids.iter().enumerate() {
                    if i != omitted {
                        vertices[j] = vertex;
                        j += 1;
                    }
                }
                vertices.sort_unstable();
                faces.push(FaceRecord {
                    vertices,
                    cell: cell as u32,
                    opposite: ids[omitted],
                });
            }
        }
        if used.contains(&false) {
            return Err(Error::InvalidInput("unused tetrahedral vertex"));
        }
        faces.sort_unstable_by_key(|f| f.vertices);
        check_cancelled(&cancelled)?;
        let mut boundary = Vec::new();
        let mut start = 0;
        while start < faces.len() {
            if start % 4096 < 2 {
                check_cancelled(&cancelled)?;
            }
            let mut end = start + 1;
            while end < faces.len() && faces[end].vertices == faces[start].vertices {
                end += 1;
            }
            let a = faces[start];
            let p = a.vertices.map(|i| vertices_m[i as usize]);
            let cross = (p[1] - p[0]).cross(&(p[2] - p[0]));
            let norm = cross.norm();
            if !norm.is_finite() || norm <= 0.0 {
                return Err(Error::Numerical("tetrahedral face numerical range"));
            }
            let normal = cross / norm;
            let side = |opposite| normal.dot(&(vertices_m[opposite as usize] - p[0]));
            match end - start {
                1 => {
                    let mut vertices = a.vertices;
                    let outward = if side(a.opposite) > 0.0 {
                        vertices.swap(1, 2);
                        -normal
                    } else {
                        normal
                    };
                    boundary.push(BoundaryFace {
                        vertices,
                        cell: a.cell,
                        outward_normal: [outward.x, outward.y, outward.z],
                        area_m2: norm / 2.0,
                    });
                }
                2 => {
                    if (side(a.opposite) > 0.0) == (side(faces[start + 1].opposite) > 0.0) {
                        return Err(Error::InvalidInput("duplicate or same-side tetrahedra"));
                    }
                }
                _ => return Err(Error::InvalidInput("nonmanifold tetrahedral face")),
            }
            start = end;
        }
        drop(faces);
        let result = Self {
            vertices_m,
            cells,
            geometry,
            boundary,
        };
        if require_manifold {
            let surface = result.boundary_surface()?;
            if !HalfEdgeMesh::new(surface.mesh)?.is_closed() {
                return Err(Error::InvalidInput("tetrahedral boundary is not closed"));
            }
        }
        check_cancelled(&cancelled)?;
        Ok(result)
    }

    pub fn vertices_m(&self) -> &[Point3<f64>] {
        &self.vertices_m
    }
    pub fn cells(&self) -> &[[u32; 4]] {
        &self.cells
    }
    pub fn cell_geometry(&self) -> &[CellGeometry] {
        &self.geometry
    }
    pub fn boundary_faces(&self) -> &[BoundaryFace] {
        &self.boundary
    }

    /// Triangles retain boundary-face order; vertices are compacted in original
    /// volume-index order. No nearest-point correspondence is guessed.
    pub fn boundary_surface(&self) -> Result<BoundarySurface> {
        let mut indices: Vec<_> = self.boundary.iter().flat_map(|f| f.vertices).collect();
        indices.sort_unstable();
        indices.dedup();
        let mut inverse = vec![u32::MAX; self.vertices_m.len()];
        for (i, &v) in indices.iter().enumerate() {
            inverse[v as usize] = i as u32;
        }
        let vertices = indices
            .iter()
            .map(|&v| self.vertices_m[v as usize])
            .collect();
        let triangles = self
            .boundary
            .iter()
            .map(|f| f.vertices.map(|v| inverse[v as usize]))
            .collect();
        Ok(BoundarySurface {
            mesh: TriangleMesh::new(vertices, triangles)?,
            volume_vertex_indices: indices,
        })
    }
}

impl Drop for TetrahedralMesh {
    fn drop(&mut self) {
        for p in &mut self.vertices_m {
            p.coords.as_mut_slice().zeroize();
        }
        self.cells.zeroize();
        for g in &mut self.geometry {
            g.volume_m3.zeroize();
            g.basis_gradients_per_meter.zeroize();
        }
        for f in &mut self.boundary {
            f.vertices.zeroize();
            f.cell.zeroize();
            f.outward_normal.zeroize();
            f.area_m2.zeroize();
        }
    }
}
