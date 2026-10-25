use crate::ExpansionField;
use hemo_core::{Error, Result};
use hemo_geom::{HalfEdgeMesh, Point3};
use rayon::prelude::*;
use serde::Serialize;
use std::time::Instant;
use zeroize::Zeroizing;

/// Explicit per-vertex influence in [0,1]. Zero preserves the original f64
/// coordinate exactly, including on the GPU readback path.
pub struct VertexWeights(Zeroizing<Vec<f64>>);
impl VertexWeights {
    pub fn new(weights: Vec<f64>) -> Result<Self> {
        if weights.is_empty() || weights.len() > 5_000_000 {
            return Err(Error::ResourceLimit("intervention vertex weights"));
        }
        if weights
            .iter()
            .any(|w| !w.is_finite() || !(0.0..=1.0).contains(w))
        {
            return Err(Error::InvalidInput(
                "intervention weights must lie in [0,1]",
            ));
        }
        Ok(Self(Zeroizing::new(weights)))
    }
    pub fn uniform(count: usize) -> Result<Self> {
        if count == 0 || count > 5_000_000 {
            return Err(Error::ResourceLimit("intervention vertex weights"));
        }
        Self::new(vec![1.0; count])
    }
    pub fn values(&self) -> &[f64] {
        &self.0
    }
}

#[derive(Debug, Clone, Copy)]
pub struct DeformationOptions {
    /// Fraction of the full projected displacement retained. A geometric
    /// permanent-expansion parameter, not a pressure/plasticity prediction.
    pub retained_fraction: f64,
    pub tolerance_m: f64,
    /// Bounds the full projection before applying either influence factor.
    pub maximum_displacement_m: f64,
    pub maximum_iterations: u32,
    /// Upper bound on CPU capsule evaluations, including validation; failure
    /// precedes dispatch. GPU validation uses the same conservative budget.
    pub maximum_work: u64,
}
impl Default for DeformationOptions {
    fn default() -> Self {
        Self {
            retained_fraction: 1.0,
            tolerance_m: 1e-6,
            maximum_displacement_m: 0.02,
            maximum_iterations: 16,
            maximum_work: 2_000_000_000,
        }
    }
}
impl DeformationOptions {
    pub(crate) fn validate(
        self,
        count: usize,
        field: &ExpansionField,
        weights: &VertexWeights,
    ) -> Result<()> {
        if !self.retained_fraction.is_finite()
            || !(0.0..=1.0).contains(&self.retained_fraction)
            || !self.tolerance_m.is_finite()
            || self.tolerance_m <= 0.0
            || !self.maximum_displacement_m.is_finite()
            || self.maximum_displacement_m <= 0.0
            || !(1..=64).contains(&self.maximum_iterations)
        {
            return Err(Error::InvalidInput("invalid deformation controls"));
        }
        if count != weights.values().len() {
            return Err(Error::InvalidInput(
                "intervention weight count differs from mesh",
            ));
        }
        let work = (count as u64)
            .saturating_mul(field.capsules().len() as u64)
            .saturating_mul(self.maximum_iterations as u64 + 4);
        if work > self.maximum_work {
            return Err(Error::ResourceLimit("deformation work"));
        }
        Ok(())
    }
}
#[derive(Debug, Clone, Serialize)]
pub struct DeformationStats {
    pub vertices: usize,
    pub moved_vertices: usize,
    pub maximum_displacement_m: f64,
    /// Wall duration of this operation, excluding GPU adapter/pipeline setup.
    pub elapsed_seconds: f64,
    /// Actual GPU timestamp span when supported; never a CPU timer substitute.
    pub gpu_compute_seconds: Option<f64>,
    /// GPU vertices explicitly recomputed with the f64 CPU projector because
    /// a hard-union minimum was ambiguous at f32 precision. Zero on CPU runs.
    pub cpu_refined_vertices: usize,
}
pub struct Deformation {
    pub surface: HalfEdgeMesh,
    pub stats: DeformationStats,
}
pub trait MeshDeformer: Send + Sync {
    fn deform(
        &self,
        surface: &HalfEdgeMesh,
        field: &ExpansionField,
        weights: &VertexWeights,
        options: DeformationOptions,
    ) -> Result<Deformation>;
}
pub struct CpuDeformer;
impl MeshDeformer for CpuDeformer {
    fn deform(
        &self,
        surface: &HalfEdgeMesh,
        field: &ExpansionField,
        weights: &VertexWeights,
        options: DeformationOptions,
    ) -> Result<Deformation> {
        let started = Instant::now();
        options.validate(surface.mesh().vertices().len(), field, weights)?;
        let vertices = surface
            .mesh()
            .vertices()
            .par_iter()
            .zip(weights.values())
            .map(|(&p, &w)| project(p, w, field, options))
            .collect::<Result<Vec<_>>>()?;
        finish(surface, vertices, options, started, None)
    }
}

pub(crate) fn project(
    p: Point3<f64>,
    weight: f64,
    field: &ExpansionField,
    options: DeformationOptions,
) -> Result<Point3<f64>> {
    let gain = weight * options.retained_fraction;
    if gain == 0.0 || field.outside_bounds(p) {
        return Ok(p);
    }
    let initial = field.sample_unchecked(p);
    if initial.distance_m >= -options.tolerance_m {
        return Ok(p);
    }
    let mut current = p;
    for _ in 0..options.maximum_iterations {
        let sample = field.sample_unchecked(current);
        if sample.distance_m.abs() <= options.tolerance_m {
            return Ok(p + (current - p) * gain);
        }
        let gradient_squared = sample.gradient.norm_squared();
        if gradient_squared < 1e-16 {
            return Err(Error::Numerical("undefined expansion gradient"));
        }
        current -= sample.gradient * (sample.distance_m / gradient_squared);
        if current.iter().any(|v| !v.is_finite() || v.abs() > 1e6) {
            return Err(Error::Numerical("nonfinite deformation"));
        }
        if (current - p).norm() > options.maximum_displacement_m {
            return Err(Error::InvalidInput("expansion exceeds displacement limit"));
        }
    }
    if field.sample_unchecked(current).distance_m.abs() <= options.tolerance_m {
        Ok(p + (current - p) * gain)
    } else {
        Err(Error::Numerical("expansion projection did not converge"))
    }
}

pub(crate) fn finish(
    original: &HalfEdgeMesh,
    vertices: Vec<Point3<f64>>,
    options: DeformationOptions,
    started: Instant,
    gpu_compute_seconds: Option<f64>,
) -> Result<Deformation> {
    if vertices.len() != original.mesh().vertices().len() {
        return Err(Error::InvalidInput("deformation vertex count"));
    }
    let mut moved = 0;
    let mut maximum: f64 = 0.0;
    for (a, b) in original.mesh().vertices().iter().zip(&vertices) {
        let d = (b - a).norm();
        if !d.is_finite() || d > options.maximum_displacement_m + options.tolerance_m {
            return Err(Error::Numerical("deformation displacement validation"));
        }
        moved += usize::from(d > 0.0);
        maximum = maximum.max(d);
    }
    // Coordinate changes must not reverse any face. Reusing connectivity proves
    // local manifold topology, not absence of global self intersections.
    for face in original.mesh().triangles() {
        let [a, b, c] = face.map(|i| original.mesh().vertices()[i as usize]);
        let [x, y, z] = face.map(|i| vertices[i as usize]);
        let before = (b - a).cross(&(c - a));
        let after = (y - x).cross(&(z - x));
        if before.dot(&after) <= 1e-12 * before.norm() * after.norm() {
            return Err(Error::Numerical(
                "deformation degenerates or reverses a face",
            ));
        }
    }
    let surface = original.with_vertices(vertices)?;
    Ok(Deformation {
        stats: DeformationStats {
            vertices: surface.mesh().vertices().len(),
            moved_vertices: moved,
            maximum_displacement_m: maximum,
            elapsed_seconds: started.elapsed().as_secs_f64(),
            gpu_compute_seconds,
            cpu_refined_vertices: 0,
        },
        surface,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_geom::TriangleMesh;
    #[test]
    fn rejects_reversed_faces_and_undefined_gradient() {
        let surface = HalfEdgeMesh::new(
            TriangleMesh::new(
                vec![
                    Point3::new(0.001, 0.0, 0.0),
                    Point3::new(0.0, 0.001, 0.0),
                    Point3::new(-0.001, 0.0, 0.0),
                ],
                vec![[0, 1, 2]],
            )
            .unwrap(),
        )
        .unwrap();
        let mut reversed = surface.mesh().vertices().to_vec();
        reversed.swap(0, 1);
        assert!(finish(&surface, reversed, Default::default(), Instant::now(), None).is_err());
        let field = ExpansionField::new(
            vec![
                crate::Capsule::new(
                    Point3::new(0.0, 0.0, -0.01),
                    Point3::new(0.0, 0.0, 0.01),
                    0.002,
                )
                .unwrap(),
            ],
            0.0,
        )
        .unwrap();
        assert!(project(Point3::origin(), 1.0, &field, Default::default()).is_err());
    }
}
