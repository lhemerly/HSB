//! SI P1 observations on a caller-selected plane section of a volume mesh.
//! The caller must establish selection completeness and anatomical meaning.
use std::collections::{BTreeMap, BTreeSet};

use hemo_core::{Error, Pressure, Result, Velocity};
use hemo_geom::volume::TetrahedralMesh;

use super::{Sum, dot};

type Edge = [u32; 2];

#[derive(Debug, Clone, Copy)]
pub struct SectionLimits {
    pub maximum_cells: usize,
}

impl Default for SectionLimits {
    fn default() -> Self {
        Self {
            maximum_cells: 100_000,
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct CutVertex {
    edge: Edge,
    fraction: f64,
    point: [f64; 3],
}

#[derive(Debug)]
struct Polygon {
    vertices: Vec<CutVertex>,
}

/// Tied to the exact mesh and caller-selected cells. This does not prove the
/// selection is complete, connected, anatomical, or a closed fluid domain.
#[derive(Debug)]
pub struct InteriorSection<'a> {
    mesh: &'a TetrahedralMesh,
    normal: [f64; 3],
    polygons: Vec<Polygon>,
    area_m2: f64,
    boundary_edges: usize,
    internal_edges: usize,
}

#[derive(Debug, Clone, Copy)]
pub struct SectionObservation {
    pub area_m2: f64,
    /// Positive in the supplied normal direction; not automatically outward.
    pub signed_flow_m3_s: f64,
    pub mean_pressure_pa: f64,
    /// Exact integral of P1 pressure times P1 normal velocity, in watts.
    pub signed_pressure_power_w: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct SectionComparison {
    pub velocity_relative_l2: f64,
    /// Each pressure field has its own section mean removed.
    pub mean_free_pressure_relative_l2: f64,
}

fn check(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn triangle_area(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> Result<f64> {
    let v = cross(sub(b, a), sub(c, a));
    let area = 0.5 * dot(v, v).sqrt();
    if !area.is_finite() || area <= 0.0 {
        return Err(Error::Numerical("invalid section triangle"));
    }
    Ok(area)
}

fn quadratic(area: f64, v: [f64; 3]) -> f64 {
    area / 12.0 * (v.iter().map(|x| x * x).sum::<f64>() + v.iter().sum::<f64>().powi(2))
}

impl<'a> InteriorSection<'a> {
    pub fn new(
        mesh: &'a TetrahedralMesh,
        selected_cells: &[u32],
        origin_m: [f64; 3],
        normal: [f64; 3],
        tolerance_m: f64,
        limits: SectionLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        check(&cancelled)?;
        if selected_cells.is_empty()
            || limits.maximum_cells == 0
            || !tolerance_m.is_finite()
            || tolerance_m <= 0.0
            || origin_m.iter().chain(normal.iter()).any(|x| !x.is_finite())
            || (dot(normal, normal) - 1.0).abs() > 1e-12
        {
            return Err(Error::InvalidInput("interior section parameters"));
        }
        if selected_cells.len() > limits.maximum_cells {
            return Err(Error::ResourceLimit("interior section cells"));
        }
        let axis_index = (0..3)
            .min_by(|&a, &b| normal[a].abs().total_cmp(&normal[b].abs()))
            .unwrap();
        let mut axis = [0.0; 3];
        axis[axis_index] = 1.0;
        let mut u = cross(normal, axis);
        let len = dot(u, u).sqrt();
        for x in &mut u {
            *x /= len;
        }
        let v = cross(normal, u);
        let mut seen = BTreeSet::new();
        let mut topology = BTreeMap::<(Edge, Edge), u8>::new();
        let mut polygons = Vec::with_capacity(selected_cells.len());
        let mut total_area = Sum::default();
        for (index, &cell) in selected_cells.iter().enumerate() {
            if index % 1024 == 0 {
                check(&cancelled)?;
            }
            if !seen.insert(cell) {
                return Err(Error::InvalidInput("duplicate section cell"));
            }
            let ids = *mesh
                .cells()
                .get(cell as usize)
                .ok_or(Error::InvalidInput("section cell index"))?;
            let mut signed = [0.0; 4];
            for i in 0..4 {
                let p = mesh.vertices_m()[ids[i] as usize];
                signed[i] = dot(sub([p.x, p.y, p.z], origin_m), normal);
                if !signed[i].is_finite() || signed[i].abs() <= tolerance_m {
                    return Err(Error::InvalidInput("section plane touches a cell vertex"));
                }
            }
            let mut vertices = Vec::with_capacity(4);
            for i in 0..4 {
                for j in i + 1..4 {
                    if (signed[i] < 0.0) == (signed[j] < 0.0) {
                        continue;
                    }
                    let (a, b, sa, sb) = if ids[i] < ids[j] {
                        (ids[i], ids[j], signed[i], signed[j])
                    } else {
                        (ids[j], ids[i], signed[j], signed[i])
                    };
                    let fraction = sa / (sa - sb);
                    let p = mesh.vertices_m()[a as usize];
                    let q = mesh.vertices_m()[b as usize];
                    let p = [p.x, p.y, p.z];
                    let q = [q.x, q.y, q.z];
                    let point = std::array::from_fn(|k| p[k] + fraction * (q[k] - p[k]));
                    if !fraction.is_finite()
                        || fraction <= 0.0
                        || fraction >= 1.0
                        || point.iter().any(|x| !x.is_finite())
                    {
                        return Err(Error::Numerical("section edge intersection"));
                    }
                    vertices.push(CutVertex {
                        edge: [a, b],
                        fraction,
                        point,
                    });
                }
            }
            if !(3..=4).contains(&vertices.len()) {
                return Err(Error::InvalidInput("section cell does not cross plane"));
            }
            let centroid: [f64; 3] = std::array::from_fn(|k| {
                vertices.iter().map(|p| p.point[k]).sum::<f64>() / vertices.len() as f64
            });
            vertices.sort_by(|a, b| {
                let a = sub(a.point, centroid);
                let b = sub(b.point, centroid);
                dot(a, v)
                    .atan2(dot(a, u))
                    .total_cmp(&dot(b, v).atan2(dot(b, u)))
            });
            for i in 0..vertices.len() {
                let a = vertices[i].edge;
                let b = vertices[(i + 1) % vertices.len()].edge;
                let key = if a < b { (a, b) } else { (b, a) };
                let count = topology.entry(key).or_default();
                *count += 1;
                if *count > 2 {
                    return Err(Error::InvalidInput("nonmanifold section edge"));
                }
            }
            for i in 1..vertices.len() - 1 {
                total_area.add(triangle_area(
                    vertices[0].point,
                    vertices[i].point,
                    vertices[i + 1].point,
                )?);
            }
            polygons.push(Polygon { vertices });
        }
        check(&cancelled)?;
        let area_m2 = total_area.value();
        if !area_m2.is_finite() || area_m2 <= 0.0 {
            return Err(Error::Numerical("section area"));
        }
        Ok(Self {
            mesh,
            normal,
            polygons,
            area_m2,
            boundary_edges: topology.values().filter(|&&n| n == 1).count(),
            internal_edges: topology.values().filter(|&&n| n == 2).count(),
        })
    }

    pub fn mesh(&self) -> &'a TetrahedralMesh {
        self.mesh
    }
    pub fn area_m2(&self) -> f64 {
        self.area_m2
    }
    pub fn boundary_edges(&self) -> usize {
        self.boundary_edges
    }
    pub fn internal_edges(&self) -> usize {
        self.internal_edges
    }
    pub fn polygon_count(&self) -> usize {
        self.polygons.len()
    }

    fn validate(
        &self,
        velocity: &[[Velocity; 3]],
        pressure: &[Pressure],
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        if velocity.len() != self.mesh.vertices_m().len() || pressure.len() != velocity.len() {
            return Err(Error::InvalidInput("interior section fields"));
        }
        for (index, (u, p)) in velocity.iter().zip(pressure).enumerate() {
            if index % 4096 == 0 {
                check(cancelled)?;
            }
            if u.iter().any(|x| !x.value.is_finite()) || !p.value.is_finite() {
                return Err(Error::InvalidInput("interior section fields"));
            }
        }
        check(cancelled)?;
        Ok(())
    }

    fn interpolate(
        &self,
        vertex: CutVertex,
        velocity: &[[Velocity; 3]],
        pressure: &[Pressure],
    ) -> ([f64; 3], f64) {
        let a = vertex.edge[0] as usize;
        let b = vertex.edge[1] as usize;
        let t = vertex.fraction;
        (
            std::array::from_fn(|k| {
                velocity[a][k].value + t * (velocity[b][k].value - velocity[a][k].value)
            }),
            pressure[a].value + t * (pressure[b].value - pressure[a].value),
        )
    }

    pub fn observe(
        &self,
        velocity: &[[Velocity; 3]],
        pressure: &[Pressure],
        cancelled: impl Fn() -> bool,
    ) -> Result<SectionObservation> {
        check(&cancelled)?;
        self.validate(velocity, pressure, &cancelled)?;
        let (mut flow, mut p, mut power) = (Sum::default(), Sum::default(), Sum::default());
        let pressure_reference = pressure[self.polygons[0].vertices[0].edge[0] as usize].value;
        for (index, poly) in self.polygons.iter().enumerate() {
            if index % 1024 == 0 {
                check(&cancelled)?;
            }
            for i in 1..poly.vertices.len() - 1 {
                let verts = [poly.vertices[0], poly.vertices[i], poly.vertices[i + 1]];
                let area = triangle_area(verts[0].point, verts[1].point, verts[2].point)?;
                let values = verts.map(|x| self.interpolate(x, velocity, pressure));
                let un = values.map(|x| dot(x.0, self.normal));
                let pn = values.map(|x| x.1);
                let su = un.iter().sum::<f64>();
                let sp = pn.iter().sum::<f64>();
                flow.add(area * su / 3.0);
                p.add(area * pn.iter().map(|x| x - pressure_reference).sum::<f64>() / 3.0);
                power.add(area / 12.0 * (su * sp + (0..3).map(|j| un[j] * pn[j]).sum::<f64>()));
            }
        }
        check(&cancelled)?;
        let result = SectionObservation {
            area_m2: self.area_m2,
            signed_flow_m3_s: flow.value(),
            mean_pressure_pa: pressure_reference + p.value() / self.area_m2,
            signed_pressure_power_w: power.value(),
        };
        if [
            result.signed_flow_m3_s,
            result.mean_pressure_pa,
            result.signed_pressure_power_w,
        ]
        .iter()
        .any(|x| !x.is_finite())
        {
            return Err(Error::Numerical("section observation overflow"));
        }
        Ok(result)
    }

    pub fn compare(
        &self,
        u0: &[[Velocity; 3]],
        p0: &[Pressure],
        u1: &[[Velocity; 3]],
        p1: &[Pressure],
        cancelled: impl Fn() -> bool,
    ) -> Result<SectionComparison> {
        let a = self.observe(u0, p0, &cancelled)?;
        let b = self.observe(u1, p1, &cancelled)?;
        let (mut vb, mut vd, mut pb, mut pd) = (
            Sum::default(),
            Sum::default(),
            Sum::default(),
            Sum::default(),
        );
        for (index, poly) in self.polygons.iter().enumerate() {
            if index % 1024 == 0 {
                check(&cancelled)?;
            }
            for i in 1..poly.vertices.len() - 1 {
                let verts = [poly.vertices[0], poly.vertices[i], poly.vertices[i + 1]];
                let area = triangle_area(verts[0].point, verts[1].point, verts[2].point)?;
                let x = verts.map(|v| self.interpolate(v, u0, p0));
                let y = verts.map(|v| self.interpolate(v, u1, p1));
                for k in 0..3 {
                    vb.add(quadratic(area, x.map(|q| q.0[k])));
                    vd.add(quadratic(
                        area,
                        std::array::from_fn(|j| y[j].0[k] - x[j].0[k]),
                    ));
                }
                pb.add(quadratic(area, x.map(|q| q.1 - a.mean_pressure_pa)));
                pd.add(quadratic(
                    area,
                    std::array::from_fn(|j| {
                        (y[j].1 - b.mean_pressure_pa) - (x[j].1 - a.mean_pressure_pa)
                    }),
                ));
            }
        }
        check(&cancelled)?;
        let values = [vb.value(), vd.value(), pb.value(), pd.value()];
        if values.iter().any(|x| !x.is_finite() || *x < 0.0) || values[0] == 0.0 || values[2] == 0.0
        {
            return Err(Error::Numerical("section comparison zero or invalid norm"));
        }
        let result = SectionComparison {
            velocity_relative_l2: (values[1] / values[0]).sqrt(),
            mean_free_pressure_relative_l2: (values[3] / values[2]).sqrt(),
        };
        if !result.velocity_relative_l2.is_finite()
            || !result.mean_free_pressure_relative_l2.is_finite()
        {
            return Err(Error::Numerical("section comparison overflow"));
        }
        Ok(result)
    }
}
