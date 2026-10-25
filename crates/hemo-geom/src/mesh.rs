use crate::{Point3, Vector3};
use hemo_core::{Error, Result};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use zeroize::Zeroize;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(try_from = "MeshInput")]
pub struct TriangleMesh {
    vertices: Vec<Point3<f64>>,
    triangles: Vec<[u32; 3]>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct MeshInput {
    vertices: Vec<Point3<f64>>,
    triangles: Vec<[u32; 3]>,
}
impl TryFrom<MeshInput> for TriangleMesh {
    type Error = Error;
    fn try_from(input: MeshInput) -> Result<Self> {
        Self::new(input.vertices, input.triangles)
    }
}

impl TriangleMesh {
    pub fn new(vertices: Vec<Point3<f64>>, triangles: Vec<[u32; 3]>) -> Result<Self> {
        if vertices.len() < 3 || triangles.is_empty() {
            return Err(Error::InvalidInput("mesh requires vertices and triangles"));
        }
        if vertices.len() > 5_000_000 || triangles.len() > 10_000_000 {
            return Err(Error::ResourceLimit("mesh element count"));
        }
        if vertices
            .iter()
            .any(|p| p.coords.iter().any(|v| !v.is_finite() || v.abs() > 1e6))
        {
            return Err(Error::InvalidInput(
                "mesh coordinates must be finite metres within numerical range",
            ));
        }
        let mut used = vec![false; vertices.len()];
        for &[a, b, c] in &triangles {
            if [a, b, c].iter().any(|&i| i as usize >= vertices.len()) || a == b || a == c || b == c
            {
                return Err(Error::InvalidInput("invalid triangle indices"));
            }
            let ab = vertices[b as usize] - vertices[a as usize];
            let ac = vertices[c as usize] - vertices[a as usize];
            if ab.cross(&ac).norm() <= 1e-12 * ab.norm() * ac.norm() {
                return Err(Error::InvalidInput("degenerate triangle"));
            }
            for i in [a, b, c] {
                used[i as usize] = true;
            }
        }
        if used.contains(&false) {
            return Err(Error::InvalidInput("mesh contains isolated vertices"));
        }
        Ok(Self {
            vertices,
            triangles,
        })
    }
    pub fn vertices(&self) -> &[Point3<f64>] {
        &self.vertices
    }
    pub fn triangles(&self) -> &[[u32; 3]] {
        &self.triangles
    }
    pub fn with_vertices(&self, vertices: Vec<Point3<f64>>) -> Result<Self> {
        if vertices.len() != self.vertices.len() {
            return Err(Error::InvalidInput(
                "deformation must preserve vertex count",
            ));
        }
        Self::new(vertices, self.triangles.clone())
    }
    pub fn triangle_points(&self, face: usize) -> Option<[Point3<f64>; 3]> {
        self.triangles
            .get(face)
            .map(|t| t.map(|i| self.vertices[i as usize]))
    }
    pub fn surface_area_m2(&self) -> f64 {
        self.triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| self.vertices[i as usize]);
                (b - a).cross(&(c - a)).norm() / 2.0
            })
            .sum()
    }
    pub fn vertex_normals(&self) -> Result<Vec<Vector3<f64>>> {
        let mut normals = vec![Vector3::zeros(); self.vertices.len()];
        for &triangle in &self.triangles {
            let [a, b, c] = triangle.map(|i| self.vertices[i as usize]);
            let normal = (b - a).cross(&(c - a));
            for i in triangle {
                normals[i as usize] += normal;
            }
        }
        for normal in &mut normals {
            *normal = normal
                .try_normalize(1e-30)
                .ok_or(Error::InvalidInput("undefined vertex normal"))?;
        }
        Ok(normals)
    }
}

impl Drop for TriangleMesh {
    fn drop(&mut self) {
        for p in &mut self.vertices {
            p.coords.as_mut_slice().zeroize();
        }
        self.triangles.zeroize();
    }
}

#[derive(Debug, Clone, Copy)]
pub struct HalfEdge {
    pub origin: u32,
    pub next: usize,
    pub twin: Option<usize>,
    pub face: usize,
}

/// An oriented two-manifold surface, optionally with boundary loops.
#[derive(Debug, Clone)]
pub struct HalfEdgeMesh {
    mesh: TriangleMesh,
    edges: Vec<HalfEdge>,
    boundary_loops: Vec<Vec<u32>>,
}

impl HalfEdgeMesh {
    pub fn new(mesh: TriangleMesh) -> Result<Self> {
        let mut edges = Vec::with_capacity(3 * mesh.triangles.len());
        let mut directed = HashMap::new();
        let mut incident = vec![Vec::new(); mesh.vertices.len()];
        for (face, triangle) in mesh.triangles.iter().enumerate() {
            for k in 0..3 {
                let a = triangle[k];
                let b = triangle[(k + 1) % 3];
                let index = edges.len();
                if directed.insert((a, b), index).is_some() {
                    return Err(Error::InvalidInput(
                        "duplicate directed edge: inconsistent winding or nonmanifold surface",
                    ));
                }
                edges.push(HalfEdge {
                    origin: a,
                    next: 3 * face + (k + 1) % 3,
                    twin: None,
                    face,
                });
                incident[a as usize].push(face);
            }
        }
        for (&(a, b), &index) in &directed {
            edges[index].twin = directed.get(&(b, a)).copied();
        }
        let mut boundary_out = HashMap::new();
        let mut boundary_in = HashSet::new();
        let mut face_neighbors_at_vertex: Vec<HashMap<usize, Vec<usize>>> =
            vec![HashMap::new(); mesh.vertices.len()];
        for edge in &edges {
            let dest = edges[edge.next].origin;
            if let Some(twin) = edge.twin {
                for v in [edge.origin, dest] {
                    face_neighbors_at_vertex[v as usize]
                        .entry(edge.face)
                        .or_default()
                        .push(edges[twin].face);
                }
            } else if boundary_out.insert(edge.origin, dest).is_some() || !boundary_in.insert(dest)
            {
                return Err(Error::InvalidInput("nonmanifold boundary vertex"));
            }
        }
        // Edge manifoldness alone permits two disconnected fans touching at a
        // vertex. Verify every vertex link is one connected fan.
        for (v, faces) in incident.iter().enumerate() {
            let mut seen = HashSet::new();
            let mut queue = vec![faces[0]];
            while let Some(face) = queue.pop() {
                if !seen.insert(face) {
                    continue;
                }
                if let Some(neighbors) = face_neighbors_at_vertex[v].get(&face) {
                    queue.extend(neighbors);
                }
            }
            if seen.len() != faces.len() {
                return Err(Error::InvalidInput("disconnected vertex fan"));
            }
        }
        let mut boundary_loops = Vec::new();
        while let Some(&start) = boundary_out.keys().min() {
            let mut ring = Vec::new();
            let mut current = start;
            loop {
                ring.push(current);
                current = boundary_out
                    .remove(&current)
                    .ok_or(Error::InvalidInput("unclosed mesh boundary"))?;
                if current == start {
                    break;
                }
            }
            boundary_loops.push(ring);
        }
        Ok(Self {
            mesh,
            edges,
            boundary_loops,
        })
    }
    pub fn mesh(&self) -> &TriangleMesh {
        &self.mesh
    }
    /// Replace coordinates while preserving already validated connectivity.
    /// Triangle geometry is revalidated; index topology cannot change.
    pub fn with_vertices(&self, vertices: Vec<Point3<f64>>) -> Result<Self> {
        Ok(Self {
            mesh: self.mesh.with_vertices(vertices)?,
            edges: self.edges.clone(),
            boundary_loops: self.boundary_loops.clone(),
        })
    }
    pub fn half_edges(&self) -> &[HalfEdge] {
        &self.edges
    }
    pub fn boundary_loops(&self) -> &[Vec<u32>] {
        &self.boundary_loops
    }
    pub fn is_closed(&self) -> bool {
        self.boundary_loops.is_empty()
    }
    pub fn signed_volume_m3(&self) -> Result<f64> {
        if !self.is_closed() {
            return Err(Error::InvalidInput("volume requires a closed mesh"));
        }
        // Translate to a local origin to reduce cancellation on offset meshes.
        let origin = self.mesh.vertices[0];
        Ok(self
            .mesh
            .triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| self.mesh.vertices[i as usize] - origin);
                a.dot(&b.cross(&c)) / 6.0
            })
            .sum())
    }
}
