//! Physical postprocessing of SI nodal fields on immutable tetrahedral meshes.
//! No surrogate, transport or storage dependency. No implicit unit conversion,
//! pressure inference, smoothing, or no-slip correction of supplied velocities.
pub mod conservative_flux;
pub mod cut_transfer;
pub mod disk_conforming_section;
pub mod flow_conditions;
pub mod interior_section;
pub mod moving_flux;
pub mod ports;
pub mod rt_face_velocity;
pub mod section_selection;

use hemo_core::uom::si::{frequency::hertz, pressure::pascal};
use hemo_core::{
    Error, Frequency, Pressure, Result, Time, Velocity, blood::ViscosityModel, metrics,
};
use hemo_geom::volume::TetrahedralMesh;

#[derive(Debug, Clone, Copy)]
pub struct FieldLimits {
    pub maximum_cells: usize,
    pub maximum_boundary_faces: usize,
}
impl Default for FieldLimits {
    fn default() -> Self {
        Self {
            maximum_cells: 1_500_000,
            maximum_boundary_faces: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct CellField {
    /// Row i, column j is du_i/dx_j for the P1 interpolant.
    pub velocity_gradient_per_second: [[f64; 3]; 3],
    pub divergence_per_second: f64,
    /// sqrt(2 D:D), D=(grad u + grad u^T)/2.
    pub shear_rate_per_second: f64,
    pub viscosity_pa_s: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct BoundaryField {
    pub centroid_velocity_m_s: [f64; 3],
    /// Exact triangular integral of the P1 interpolated velocity dotted with
    /// the outward fluid normal. Negative means net inflow.
    pub outward_flow_m3_s: f64,
    /// Supplied nodal pressure averaged at the face centroid; never inferred.
    pub centroid_pressure_pa: Option<f64>,
    /// Supplied nodal pressures in the boundary face's `vertices()` order.
    pub vertex_pressure_pa: Option<[f64; 3]>,
    /// Tangential fluid-on-exterior traction: -(I - nn^T) mu(grad u+grad u^T)n.
    /// This is WSS only on faces explicitly selected as a lumen wall.
    pub fluid_on_exterior_tangential_traction_pa: [f64; 3],
}

#[derive(Debug, Clone, Copy)]
pub struct FieldDiagnostics {
    pub volume_m3: f64,
    pub integrated_divergence_m3_s: f64,
    pub net_outward_flow_m3_s: f64,
    /// Discrete divergence theorem residual, not an incompressibility tolerance.
    pub divergence_theorem_residual_m3_s: f64,
    pub maximum_absolute_divergence_per_second: f64,
}

/// Borrowing the mesh keeps vertex, cell and face identity explicit and fixed.
#[derive(Debug)]
pub struct VolumeFields<'a> {
    mesh: &'a TetrahedralMesh,
    cells: Vec<CellField>,
    boundary: Vec<BoundaryField>,
    diagnostics: FieldDiagnostics,
}

impl<'a> VolumeFields<'a> {
    pub fn evaluate(
        mesh: &'a TetrahedralMesh,
        velocity: &[[Velocity; 3]],
        pressure: Option<&[Pressure]>,
        viscosity: ViscosityModel,
        limits: FieldLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        let check = || {
            if cancelled() {
                Err(Error::Cancelled)
            } else {
                Ok(())
            }
        };
        check()?;
        if mesh.cells().len() > limits.maximum_cells
            || mesh.boundary_faces().len() > limits.maximum_boundary_faces
        {
            return Err(Error::ResourceLimit("volumetric field allocation"));
        }
        if velocity.len() != mesh.vertices_m().len()
            || velocity.iter().flatten().any(|v| !v.value.is_finite())
            || pressure.is_some_and(|p| {
                p.len() != velocity.len() || p.iter().any(|p| !p.value.is_finite())
            })
        {
            return Err(Error::InvalidInput("SI nodal field dimensions or values"));
        }
        viscosity.validate()?;
        let mut cells = Vec::with_capacity(mesh.cells().len());
        let mut volume = Sum::default();
        let mut divergence = Sum::default();
        let mut max_divergence = 0.0_f64;
        for (index, (ids, geometry)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
            if index % 4096 == 0 {
                check()?;
            }
            let mut gradient = [[0.0; 3]; 3];
            let u0 = velocity[ids[0] as usize];
            for i in 1..4 {
                let u = velocity[ids[i] as usize];
                for (row, components) in gradient.iter_mut().enumerate() {
                    for (entry, basis) in components
                        .iter_mut()
                        .zip(geometry.basis_gradients_per_meter()[i])
                    {
                        *entry += (u[row] - u0[row]).value * basis;
                    }
                }
            }
            if gradient.iter().flatten().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("velocity gradient overflow"));
            }
            let mut shear_rate = 0.0_f64;
            for (i, row) in gradient.iter().enumerate() {
                for (j, value) in row.iter().enumerate() {
                    shear_rate = shear_rate
                        .hypot((0.5 * value + 0.5 * gradient[j][i]) * std::f64::consts::SQRT_2);
                }
            }
            if !shear_rate.is_finite() {
                return Err(Error::Numerical("shear rate overflow"));
            }
            let mu = viscosity
                .evaluate(Frequency::new::<hertz>(shear_rate))?
                .value;
            if !mu.is_finite() || mu <= 0.0 {
                return Err(Error::Numerical("constitutive viscosity"));
            }
            let div = gradient[0][0] + gradient[1][1] + gradient[2][2];
            volume.add(geometry.volume_m3());
            divergence.add(geometry.volume_m3() * div);
            max_divergence = max_divergence.max(div.abs());
            cells.push(CellField {
                velocity_gradient_per_second: gradient,
                divergence_per_second: div,
                shear_rate_per_second: shear_rate,
                viscosity_pa_s: mu,
            });
        }
        let mut boundary = Vec::with_capacity(mesh.boundary_faces().len());
        let mut flow = Sum::default();
        for (index, face) in mesh.boundary_faces().iter().enumerate() {
            if index % 4096 == 0 {
                check()?;
            }
            let ids = face.vertices();
            let centroid_velocity = std::array::from_fn(|axis| {
                ids.iter()
                    .map(|&i| velocity[i as usize][axis].value / 3.0)
                    .sum()
            });
            let centroid_pressure =
                pressure.map(|p| ids.iter().map(|&i| p[i as usize].value / 3.0).sum::<f64>());
            let n = face.outward_normal();
            let outward_flow = face.area_m2() * dot(centroid_velocity, n);
            let cell = cells[face.cell() as usize];
            // Isotropic pressure cancels analytically. Avoid loss of precision
            // from subtracting large pressure tractions to extract small shear.
            let stress = metrics::cauchy_stress(
                Pressure::new::<pascal>(0.0),
                hemo_core::DynamicViscosity::new::<
                    hemo_core::uom::si::dynamic_viscosity::pascal_second,
                >(cell.viscosity_pa_s),
                cell.velocity_gradient_per_second,
            )?;
            let shear = metrics::wall_shear_stress(stress, n)?.map(|v| -v);
            if centroid_velocity.iter().any(|v| !v.is_finite())
                || !outward_flow.is_finite()
                || centroid_pressure.is_some_and(|p| !p.is_finite())
            {
                return Err(Error::Numerical("boundary field overflow"));
            }
            flow.add(outward_flow);
            boundary.push(BoundaryField {
                centroid_velocity_m_s: centroid_velocity,
                outward_flow_m3_s: outward_flow,
                centroid_pressure_pa: centroid_pressure,
                vertex_pressure_pa: pressure.map(|p| ids.map(|i| p[i as usize].value)),
                fluid_on_exterior_tangential_traction_pa: shear,
            });
        }
        let (volume, divergence, flow) = (volume.value(), divergence.value(), flow.value());
        let residual = flow - divergence;
        if [volume, divergence, flow, residual, max_divergence]
            .iter()
            .any(|v| !v.is_finite())
        {
            return Err(Error::Numerical("integrated field overflow"));
        }
        check()?;
        Ok(Self {
            mesh,
            cells,
            boundary,
            diagnostics: FieldDiagnostics {
                volume_m3: volume,
                integrated_divergence_m3_s: divergence,
                net_outward_flow_m3_s: flow,
                divergence_theorem_residual_m3_s: residual,
                maximum_absolute_divergence_per_second: max_divergence,
            },
        })
    }
    pub fn mesh(&self) -> &'a TetrahedralMesh {
        self.mesh
    }
    pub fn cells(&self) -> &[CellField] {
        &self.cells
    }
    pub fn boundary(&self) -> &[BoundaryField] {
        &self.boundary
    }
    pub fn diagnostics(&self) -> FieldDiagnostics {
        self.diagnostics
    }

    /// Caller supplies wall face identities; inlet/outlet faces are never
    /// inferred from geometry or mixed into wall statistics automatically.
    pub fn wall_patch(&self, face_indices: &[u32]) -> Result<WallPatch<'a>> {
        if face_indices.is_empty() || face_indices.len() > self.boundary.len() {
            return Err(Error::InvalidInput("wall face selection"));
        }
        let mut seen = vec![false; self.boundary.len()];
        let mut samples = Vec::with_capacity(face_indices.len());
        for &index in face_indices {
            let i = index as usize;
            if i >= seen.len() || seen[i] {
                return Err(Error::InvalidInput("duplicate or invalid wall face"));
            }
            seen[i] = true;
            let face = self.mesh.boundary_faces()[i];
            samples.push(WallFace {
                boundary_face: index,
                area_m2: face.area_m2(),
                wall_shear_pa: self.boundary[i].fluid_on_exterior_tangential_traction_pa,
            });
        }
        Ok(WallPatch {
            mesh: self.mesh,
            faces: samples,
        })
    }
}

#[derive(Debug, Clone, Copy)]
pub struct WallFace {
    pub boundary_face: u32,
    pub area_m2: f64,
    /// Fluid-on-wall traction, using the outward-from-fluid normal convention.
    pub wall_shear_pa: [f64; 3],
}
#[derive(Debug)]
pub struct WallPatch<'a> {
    mesh: &'a TetrahedralMesh,
    faces: Vec<WallFace>,
}
impl<'a> WallPatch<'a> {
    pub fn mesh(&self) -> &'a TetrahedralMesh {
        self.mesh
    }
    pub fn faces(&self) -> &[WallFace] {
        &self.faces
    }
}

#[derive(Debug, Clone, Copy)]
pub struct WallFaceMetrics {
    pub boundary_face: u32,
    pub metrics: metrics::ShearMetrics,
}
#[derive(Debug)]
pub struct WallMetricField<'a> {
    mesh: &'a TetrahedralMesh,
    faces: Vec<WallFaceMetrics>,
}
impl<'a> WallMetricField<'a> {
    pub fn mesh(&self) -> &'a TetrahedralMesh {
        self.mesh
    }
    pub fn faces(&self) -> &[WallFaceMetrics] {
        &self.faces
    }
}

/// Trapezoidal integration of supplied time samples on exactly the same mesh.
/// This computes metrics of those samples, without inferring cardiac phase,
/// periodicity, closure of a cycle, or unsampled temporal extrema.
pub fn wall_shear_metrics<'a>(
    times: &[Time],
    frames: &[&VolumeFields<'a>],
    wall_faces: &[u32],
    maximum_face_samples: usize,
    cancelled: impl Fn() -> bool,
) -> Result<WallMetricField<'a>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if times.len() < 2 || times.len() != frames.len() || wall_faces.is_empty() {
        return Err(Error::InvalidInput(
            "paired temporal field samples required",
        ));
    }
    if times
        .len()
        .checked_mul(wall_faces.len())
        .is_none_or(|n| n > maximum_face_samples)
    {
        return Err(Error::ResourceLimit("temporal wall field work"));
    }
    let mesh = frames[0].mesh;
    if frames.iter().any(|f| !std::ptr::eq(f.mesh, mesh)) {
        return Err(Error::InvalidInput(
            "temporal fields must use the same immutable mesh",
        ));
    }
    let seconds: Vec<_> = times.iter().map(|t| t.value).collect();
    if seconds.iter().any(|t| !t.is_finite()) || seconds.windows(2).any(|w| w[1] <= w[0]) {
        return Err(Error::InvalidInput(
            "finite strictly ordered field times required",
        ));
    }
    let selection = frames[0].wall_patch(wall_faces)?;
    let mut faces = Vec::with_capacity(wall_faces.len());
    let mut samples = Vec::with_capacity(times.len());
    for wall in selection.faces() {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        samples.clear();
        for (i, frame) in frames.iter().enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            samples.push(
                frame.boundary[wall.boundary_face as usize]
                    .fluid_on_exterior_tangential_traction_pa,
            );
        }
        faces.push(WallFaceMetrics {
            boundary_face: wall.boundary_face,
            metrics: metrics::shear_metrics(&seconds, &samples)?,
        });
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(WallMetricField { mesh, faces })
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[derive(Default)]
struct Sum {
    sum: f64,
    correction: f64,
}
impl Sum {
    fn add(&mut self, v: f64) {
        let next = self.sum + v;
        self.correction += if self.sum.abs() >= v.abs() {
            (self.sum - next) + v
        } else {
            (v - next) + self.sum
        };
        self.sum = next;
    }
    fn value(&self) -> f64 {
        self.sum + self.correction
    }
}
