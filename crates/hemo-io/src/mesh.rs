use crate::{
    Limits,
    util::{malformed, product},
};
use hemo_core::{Error, Result};
use hemo_geom::{Point3, TriangleMesh, Vector3};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum MeshFormat {
    Stl,
    Ply,
    Vtp,
    Gltf,
    Glb,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GeometryUnits {
    Metres,
    Millimetres,
}
impl GeometryUnits {
    pub(crate) fn scale(self) -> f64 {
        match self {
            Self::Metres => 1.0,
            Self::Millimetres => 0.001,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct ParseOptions {
    pub units: GeometryUnits,
    pub limits: Limits,
}

pub trait MeshParser: Send + Sync {
    fn parse(
        &self,
        format: MeshFormat,
        bytes: &[u8],
        options: ParseOptions,
    ) -> Result<TriangleMesh>;
}
pub struct BufferMeshParser;
impl MeshParser for BufferMeshParser {
    fn parse(
        &self,
        format: MeshFormat,
        bytes: &[u8],
        options: ParseOptions,
    ) -> Result<TriangleMesh> {
        options.limits.check_input(bytes)?;
        let mut builder = MeshBuilder::new(options);
        match format {
            MeshFormat::Stl => crate::stl::parse(bytes, &mut builder)?,
            MeshFormat::Ply => crate::ply::parse(bytes, &mut builder)?,
            MeshFormat::Vtp => crate::vtp::parse(bytes, &mut builder)?,
            MeshFormat::Gltf | MeshFormat::Glb => {
                if options.units != GeometryUnits::Metres {
                    return Err(Error::InvalidInput(
                        "glTF coordinates are defined in metres",
                    ));
                }
                crate::gltf::parse(bytes, format, &mut builder)?;
            }
        }
        builder.finish()
    }
}

pub(crate) struct MeshBuilder {
    pub vertices: Vec<Point3<f64>>,
    pub triangles: Vec<[u32; 3]>,
    pub options: ParseOptions,
    polygon_work: usize,
}
impl MeshBuilder {
    pub fn new(options: ParseOptions) -> Self {
        Self {
            vertices: Vec::new(),
            triangles: Vec::new(),
            options,
            polygon_work: 0,
        }
    }
    pub fn check_vertices(&self, extra: usize) -> Result<()> {
        let n = self
            .vertices
            .len()
            .checked_add(extra)
            .ok_or(Error::ResourceLimit("vertex count"))?;
        if n > self.options.limits.vertices || n > u32::MAX as usize {
            return Err(Error::ResourceLimit("vertex count"));
        }
        let bytes = product(n, 24, self.options.limits.decoded_bytes)?;
        if self.triangles.len().saturating_mul(12)
            > self.options.limits.decoded_bytes.saturating_sub(bytes)
        {
            return Err(Error::ResourceLimit("decoded mesh size"));
        }
        Ok(())
    }
    pub fn vertex(&mut self, p: Point3<f64>) -> Result<u32> {
        self.check_vertices(1)?;
        if p.iter().any(|v| !v.is_finite()) {
            return Err(malformed());
        }
        let index = u32::try_from(self.vertices.len())
            .map_err(|_| Error::ResourceLimit("vertex index representation"))?;
        self.vertices.push(p * self.options.units.scale());
        Ok(index)
    }
    pub fn triangle(&mut self, triangle: [u32; 3]) -> Result<()> {
        if self.triangles.len() >= self.options.limits.triangles {
            return Err(Error::ResourceLimit("triangle count"));
        }
        let bytes = product(
            self.triangles.len() + 1,
            12,
            self.options.limits.decoded_bytes,
        )?;
        if self.vertices.len().saturating_mul(24)
            > self.options.limits.decoded_bytes.saturating_sub(bytes)
        {
            return Err(Error::ResourceLimit("decoded mesh size"));
        }
        if triangle.iter().any(|&i| i as usize >= self.vertices.len()) {
            return Err(malformed());
        }
        self.triangles.push(triangle);
        Ok(())
    }
    /// Ear clipping on the dominant plane, including concave polygons. Reject
    /// non-planar, repeated, self-crossing or degenerate polygons.
    pub fn polygon(&mut self, indices: &[u32]) -> Result<()> {
        if indices.len() < 3 || indices.len() > 4096 {
            return Err(Error::ResourceLimit("polygon vertex count"));
        }
        let mut unique = std::collections::HashSet::new();
        if indices
            .iter()
            .any(|&i| i as usize >= self.vertices.len() || !unique.insert(i))
        {
            return Err(malformed());
        }
        if indices.len() == 3 {
            return self.triangle([indices[0], indices[1], indices[2]]);
        }
        self.polygon_work = self
            .polygon_work
            .saturating_add(indices.len().saturating_mul(indices.len()));
        if self.polygon_work > 50_000_000 {
            return Err(Error::ResourceLimit("polygon triangulation work"));
        }
        let points: Vec<_> = indices.iter().map(|&i| self.vertices[i as usize]).collect();
        let origin = points[0];
        let mut normal = Vector3::zeros();
        for i in 1..points.len() - 1 {
            normal += (points[i] - origin).cross(&(points[i + 1] - origin));
        }
        let normal = normal.try_normalize(1e-30).ok_or_else(malformed)?;
        let scale = points
            .iter()
            .map(|p| (*p - origin).norm())
            .fold(0.0, f64::max);
        if points
            .iter()
            .any(|p| (*p - origin).dot(&normal).abs() > scale * 1e-6)
        {
            return Err(Error::Unsupported("non-planar polygon"));
        }
        let axis = (0..3)
            .max_by(|&a, &b| normal[a].abs().total_cmp(&normal[b].abs()))
            .ok_or_else(malformed)?;
        let p: Vec<_> = points
            .iter()
            .map(|p| [p[(axis + 1) % 3], p[(axis + 2) % 3]])
            .collect();
        let cross = |a: usize, b: usize, c: usize| {
            (p[b][0] - p[a][0]) * (p[c][1] - p[a][1]) - (p[b][1] - p[a][1]) * (p[c][0] - p[a][0])
        };
        let sign = normal[axis].signum();
        let eps = scale.powi(2) * 1e-12;
        // Non-adjacent edges may not intersect (strictly or by touching).
        for i in 0..p.len() {
            for j in i + 1..p.len() {
                let a = i;
                let b = (i + 1) % p.len();
                let c = j;
                let d = (j + 1) % p.len();
                if a == c || a == d || b == c || b == d {
                    continue;
                }
                if cross(a, b, c) * cross(a, b, d) <= 0.0 && cross(c, d, a) * cross(c, d, b) <= 0.0
                {
                    let overlap = (0..2).all(|k| {
                        p[a][k].min(p[b][k]) <= p[c][k].max(p[d][k])
                            && p[c][k].min(p[d][k]) <= p[a][k].max(p[b][k])
                    });
                    if overlap {
                        return Err(malformed());
                    }
                }
            }
        }
        let mut ring: Vec<_> = (0..indices.len()).collect();
        while ring.len() > 3 {
            let ear = (0..ring.len())
                .find(|&i| {
                    let a = ring[(i + ring.len() - 1) % ring.len()];
                    let b = ring[i];
                    let c = ring[(i + 1) % ring.len()];
                    sign * cross(a, b, c) > eps
                        && !ring.iter().any(|&q| {
                            q != a
                                && q != b
                                && q != c
                                && sign * cross(a, b, q) >= -eps
                                && sign * cross(b, c, q) >= -eps
                                && sign * cross(c, a, q) >= -eps
                        })
                })
                .ok_or_else(malformed)?;
            self.triangle([
                indices[ring[(ear + ring.len() - 1) % ring.len()]],
                indices[ring[ear]],
                indices[ring[(ear + 1) % ring.len()]],
            ])?;
            ring.remove(ear);
        }
        self.triangle([indices[ring[0]], indices[ring[1]], indices[ring[2]]])
    }
    fn finish(self) -> Result<TriangleMesh> {
        // STL and multi-primitive glTF often repeat identical coordinates.
        // Exact welding restores topology without moving any sample.
        let mut lookup = std::collections::HashMap::new();
        let mut vertices = Vec::new();
        let mut triangles = Vec::with_capacity(self.triangles.len());
        for face in self.triangles {
            let mut mapped = [0; 3];
            for (i, old) in face.into_iter().enumerate() {
                let p = self.vertices[old as usize];
                let key = [p.x, p.y, p.z].map(|v| if v == 0.0 { 0 } else { v.to_bits() });
                mapped[i] = *lookup.entry(key).or_insert_with(|| {
                    let id = vertices.len() as u32;
                    vertices.push(p);
                    id
                });
            }
            triangles.push(mapped);
        }
        TriangleMesh::new(vertices, triangles)
    }
}
