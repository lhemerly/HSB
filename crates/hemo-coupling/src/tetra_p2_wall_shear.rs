//! Physical P2 wall-shear samples on a selected current boundary.
//! This postprocessor does not use the solver's vector-Laplacian traction or
//! infer wall labels, no-slip, clinical validity, or correspondence after remeshing.
use hemo_core::uom::si::{dynamic_viscosity::pascal_second, pressure::pascal};
use hemo_core::{DynamicViscosity, Error, Pressure, Result, metrics};
use hemo_solver_3d::tetra_p2::State;

use crate::surface_traction::fluid_samples;

/// One physical sample. The barycentric coordinate is in the selected face's
/// outward vertex order. Traction is fluid on exterior, in world coordinates.
#[derive(Debug, Clone, Copy)]
pub struct WallShearSample {
    pub face: usize,
    pub barycentric: [f64; 3],
    pub position_m: [f64; 3],
    pub area_weight_m2: f64,
    pub velocity_gradient_per_second: [[f64; 3]; 3],
    pub fluid_on_wall_tangential_traction_pa: [f64; 3],
}

/// Owned observation of one state, retaining connectivity for temporal checks.
#[derive(Debug)]
pub struct WallShearFrame {
    time_s: f64,
    vertex_count: usize,
    cells: Vec<[u32; 4]>,
    face_vertices: Vec<[u32; 3]>,
    samples: Vec<WallShearSample>,
}
impl WallShearFrame {
    /// Evaluate the symmetric Newtonian Cauchy stress at three triangle
    /// quadrature points per selected face of the state's current mesh.
    /// Pressure cancels from tangential traction and is omitted before projection.
    pub fn evaluate(
        state: &State<'_, '_>,
        faces: &[usize],
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        let mesh = state.model().mesh();
        let points = fluid_samples(mesh, faces, &cancelled)?;
        let mut result = Vec::with_capacity(points.len());
        let mut face_vertices = Vec::with_capacity(faces.len());
        for &face in faces {
            face_vertices.push(mesh.boundary_faces()[face].vertices());
        }
        for (i, point) in points.iter().enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let face = mesh.boundary_faces()[point.face];
            let cell = face.cell() as usize;
            let mut lambda = [0.; 4];
            for (vertex, weight) in face.vertices().iter().zip(point.barycentric) {
                let local = mesh.cells()[cell]
                    .iter()
                    .position(|v| v == vertex)
                    .ok_or(Error::InvalidInput("wall face cell"))?;
                lambda[local] = weight;
            }
            let (gradient, _) = state.gradient_and_pressure_at_barycentric(cell, lambda)?;
            let stress = metrics::cauchy_stress(
                Pressure::new::<pascal>(0.),
                DynamicViscosity::new::<pascal_second>(state.model().dynamic_viscosity_pa_s()),
                gradient,
            )?;
            let traction = metrics::wall_shear_stress(stress, face.outward_normal())?.map(|x| -x);
            result.push(WallShearSample {
                face: point.face,
                barycentric: point.barycentric,
                position_m: point.position_m,
                area_weight_m2: point.area_weight_m2,
                velocity_gradient_per_second: gradient,
                fluid_on_wall_tangential_traction_pa: traction,
            });
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Self {
            time_s: state.time_s(),
            vertex_count: mesh.vertices_m().len(),
            cells: mesh.cells().to_vec(),
            face_vertices,
            samples: result,
        })
    }
    pub fn time_s(&self) -> f64 {
        self.time_s
    }
    pub fn samples(&self) -> &[WallShearSample] {
        &self.samples
    }
}

/// Temporal statistics at one material-coordinate sample, in the world frame.
#[derive(Debug, Clone, Copy)]
pub struct WallShearHistory {
    pub face: usize,
    pub barycentric: [f64; 3],
    pub metrics: metrics::ShearMetrics,
}

/// Trapezoidal statistics at corresponding barycentric points. Mesh coordinates
/// may move, but the complete ordered connectivity and selected face order must
/// match. The caller must ensure node identities describe material correspondence;
/// equal connectivity alone cannot establish it. OSI compares world-frame vectors
/// and therefore includes changes caused by wall rotation.
pub fn wall_shear_history(
    frames: &[&WallShearFrame],
    maximum_sample_work: usize,
    cancelled: impl Fn() -> bool,
) -> Result<Vec<WallShearHistory>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if frames.len() < 2 {
        return Err(Error::InvalidInput(
            "at least two wall shear frames required",
        ));
    }
    let first = frames[0];
    let work = first
        .samples
        .len()
        .checked_mul(frames.len())
        .ok_or(Error::ResourceLimit("wall shear sample work"))?;
    if work > maximum_sample_work {
        return Err(Error::ResourceLimit("wall shear sample work"));
    }
    for frame in frames {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if frame.vertex_count != first.vertex_count
            || frame.cells != first.cells
            || frame.face_vertices != first.face_vertices
            || frame.samples.len() != first.samples.len()
            || frame
                .samples
                .iter()
                .zip(&first.samples)
                .any(|(a, b)| a.face != b.face || a.barycentric != b.barycentric)
        {
            return Err(Error::InvalidInput(
                "wall shear frame topology or selection",
            ));
        }
    }
    let times: Vec<_> = frames.iter().map(|frame| frame.time_s).collect();
    if times.iter().any(|t| !t.is_finite()) || times.windows(2).any(|t| t[1] <= t[0]) {
        return Err(Error::InvalidInput("wall shear frame times"));
    }
    let mut result = Vec::with_capacity(first.samples.len());
    let mut values = Vec::with_capacity(frames.len());
    for (i, sample) in first.samples.iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        values.clear();
        for (j, frame) in frames.iter().enumerate() {
            if j % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            values.push(frame.samples[i].fluid_on_wall_tangential_traction_pa);
        }
        result.push(WallShearHistory {
            face: sample.face,
            barycentric: sample.barycentric,
            metrics: metrics::shear_metrics(&times, &values)?,
        });
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(result)
}
