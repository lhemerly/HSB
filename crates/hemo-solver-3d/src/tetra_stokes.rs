//! Bounded CPU P1/P1 transient Stokes reference with residual stabilization.
//!
//! Optional lagged convection and mixed natural traction boundaries; no moving
//! mesh, circulation or GPU path. Dense LU is not interruptible;
//! construction has hard bounds and cancellation is checked before and after it.
pub use crate::tetra_sparse::SparseOptions;
use crate::tetra_sparse::{self, Csr};
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;
use nalgebra::{DMatrix, DVector, Matrix3, Vector3};
use std::{
    ops::{Index, IndexMut},
    ptr,
};

const MAX_VERTICES: usize = 192;
const MAX_SPARSE_VERTICES: usize = 20_000;
const MAX_CELLS: usize = 100_000;

#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub density_kg_m3: f64,
    pub dynamic_viscosity_pa_s: f64,
    /// Positive dimensionless factor in tau = factor * h^2 / viscosity,
    /// using the longest element edge. This is an explicit numerical choice.
    pub stabilization_factor: f64,
    pub maximum_cells: usize,
    pub maximum_vertices: usize,
    pub absolute_boundary_flux_tolerance_m3_s: f64,
    pub relative_boundary_flux_tolerance: f64,
    pub maximum_relative_algebraic_residual: f64,
}

/// Controls the bounded Picard iteration for the full MINI convection field.
#[derive(Debug, Clone, Copy)]
pub struct NonlinearOptions {
    pub maximum_solves: usize,
    /// Absolute tolerance for the nonlinear convection defect in newtons.
    pub absolute_defect_n: f64,
    /// Relative tolerance against summed absolute convection contributions.
    pub relative_defect: f64,
    /// Velocity update fraction in (0, 1].
    pub relaxation: f64,
}
/// Endpoint data in the model's boundary and traction-face order.
#[derive(Debug, Clone, Copy)]
pub struct NonlinearInputs<'a> {
    pub boundary_velocity: &'a [[f64; 3]],
    pub body_force: &'a [[f64; 3]],
    pub traction: &'a [[f64; 3]],
}
impl Default for NonlinearOptions {
    fn default() -> Self {
        Self {
            maximum_solves: 40,
            absolute_defect_n: 1e-10,
            relative_defect: 1e-8,
            relaxation: 1.,
        }
    }
}
impl Default for Options {
    fn default() -> Self {
        Self {
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            stabilization_factor: 0.05,
            maximum_cells: MAX_CELLS,
            maximum_vertices: MAX_VERTICES,
            absolute_boundary_flux_tolerance_m3_s: 1e-15,
            relative_boundary_flux_tolerance: 1e-10,
            maximum_relative_algebraic_residual: 1e-10,
        }
    }
}
#[derive(Debug)]
pub struct Model<'m> {
    mesh: &'m TetrahedralMesh,
    options: Options,
    boundary: Vec<usize>,
    traction_faces: Vec<usize>,
    gauge: usize,
    mini: bool,
    convection: bool,
    grad_div_pa_s: f64,
    sparse: Option<SparseOptions>,
}
enum SystemMatrix {
    Dense(DMatrix<f64>),
    Sparse(Csr),
}
impl Index<(usize, usize)> for SystemMatrix {
    type Output = f64;
    fn index(&self, index: (usize, usize)) -> &f64 {
        match self {
            Self::Dense(a) => &a[index],
            Self::Sparse(a) => &a[index],
        }
    }
}
impl IndexMut<(usize, usize)> for SystemMatrix {
    fn index_mut(&mut self, index: (usize, usize)) -> &mut f64 {
        match self {
            Self::Dense(a) => &mut a[index],
            Self::Sparse(a) => &mut a[index],
        }
    }
}
#[derive(Debug, Clone)]
pub struct State<'a, 'm> {
    model: &'a Model<'m>,
    velocity: Vec<[f64; 3]>,
    pressure: Vec<f64>,
    bubbles: Vec<[f64; 3]>,
    time_s: f64,
}
#[derive(Debug, Clone, Copy)]
pub struct Diagnostics {
    pub boundary_flux_m3_s: f64,
    pub boundary_flux_tolerance_m3_s: f64,
    pub relative_algebraic_residual: f64,
    /// Exact maximum for P1; conservative upper bound when MINI bubbles are active.
    pub maximum_cell_divergence_per_s: f64,
    pub maximum_weak_divergence_m3_s: f64,
    /// Present only for the sparse iterative backend.
    pub sparse_iterations: Option<usize>,
    /// ILU, matrix-vector and triangular-solve coefficient visits, plus the
    /// conservative dense-factorization charge if fallback was enabled.
    pub sparse_coefficient_visits: Option<usize>,
    /// Whether the sparse backend used the optional dense fallback.
    pub sparse_dense_fallback: Option<bool>,
}
#[derive(Debug)]
pub struct Trial<'a, 'm> {
    state: State<'a, 'm>,
    diagnostics: Diagnostics,
}
#[derive(Debug)]
pub struct NonlinearTrial<'a, 'm> {
    trial: Trial<'a, 'm>,
    pub solves: usize,
    pub convection_defect_n: f64,
    pub convection_scale_n: f64,
}
impl<'a, 'm> NonlinearTrial<'a, 'm> {
    pub fn state(&self) -> &State<'a, 'm> {
        self.trial.state()
    }
    pub fn diagnostics(&self) -> Diagnostics {
        self.trial.diagnostics()
    }
    pub fn commit(self) -> State<'a, 'm> {
        self.trial.commit()
    }
}
#[derive(Clone, Copy)]
struct BubbleElimination {
    diagonal: f64,
    velocity_coupling: [f64; 4],
    bubble_integral: f64,
    rhs: [f64; 3],
    block_inverse: Option<Matrix3<f64>>,
}
impl<'a, 'm> Trial<'a, 'm> {
    pub fn diagnostics(&self) -> Diagnostics {
        self.diagnostics
    }
    pub fn state(&self) -> &State<'a, 'm> {
        &self.state
    }
    pub fn commit(self) -> State<'a, 'm> {
        self.state
    }
}
impl State<'_, '_> {
    /// Vertex values of the P1 part; MINI interior bubble contributions are
    /// not represented by these nodal values.
    pub fn velocity_m_s(&self) -> &[[f64; 3]] {
        &self.velocity
    }
    pub fn pressure_pa(&self) -> &[f64] {
        &self.pressure
    }
    /// MINI bubble coefficients, one SI velocity vector per tetrahedron.
    /// Equal-order states contain zero coefficients.
    pub fn bubble_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.bubbles
    }
    /// Sample the full velocity (including the MINI bubble) within a cell.
    /// Weights follow the cell's vertex order and are normalized if their sum
    /// differs from one by at most 1e-12.
    pub fn velocity_at_barycentric(&self, cell: usize, weights: [f64; 4]) -> Result<[f64; 3]> {
        let ids = self
            .model
            .mesh
            .cells()
            .get(cell)
            .ok_or(Error::InvalidInput("tetra Stokes cell index"))?;
        if weights.iter().any(|x| !x.is_finite() || *x < 0. || *x > 1.) {
            return Err(Error::InvalidInput("tetra Stokes barycentric weights"));
        }
        let sum = weights.iter().sum::<f64>();
        if !sum.is_finite() || (sum - 1.).abs() > 1e-12 {
            return Err(Error::InvalidInput("tetra Stokes barycentric sum"));
        }
        let w = weights.map(|x| x / sum);
        let shape = 256. * w.iter().product::<f64>();
        let mut u = [0.; 3];
        for (i, &id) in ids.iter().enumerate() {
            for (k, component) in u.iter_mut().enumerate() {
                *component += w[i] * self.velocity[id as usize][k];
            }
        }
        for (component, bubble) in u.iter_mut().zip(self.bubbles[cell]) {
            *component += shape * bubble;
        }
        if u.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("tetra Stokes sampled velocity"));
        }
        Ok(u)
    }
    pub fn time_s(&self) -> f64 {
        self.time_s
    }
}
fn cancel(f: &impl Fn() -> bool) -> Result<()> {
    if f() { Err(Error::Cancelled) } else { Ok(()) }
}
fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}
// Integral / volume of lambda_0^a ... lambda_3^d on a tetrahedron.
fn simplex_moment(exponents: [u8; 4]) -> f64 {
    fn factorial(n: u8) -> f64 {
        (1..=n).fold(1., |a, x| a * f64::from(x))
    }
    6. * exponents.iter().map(|&x| factorial(x)).product::<f64>()
        / factorial(3 + exponents.iter().sum::<u8>())
}
fn basis_monomial(i: usize) -> ([u8; 4], f64) {
    if i == 4 {
        ([1; 4], 256.)
    } else {
        let mut e = [0; 4];
        e[i] = 1;
        (e, 1.)
    }
}
/// Exact Galerkin advection matrix for a frozen MINI velocity.
fn convection_matrix(
    old: [[f64; 3]; 5],
    gradients: &[[f64; 3]; 4],
    volume: f64,
    density: f64,
) -> Result<[[f64; 5]; 5]> {
    let mut out = [[0.; 5]; 5];
    for (i, row) in out.iter_mut().enumerate() {
        let (test, tf) = basis_monomial(i);
        for (j, value) in row.iter_mut().enumerate() {
            for (r, u) in old.iter().enumerate() {
                let (adv, af) = basis_monomial(r);
                for (s, gradient) in gradients.iter().enumerate() {
                    if j != 4 && j != s {
                        continue;
                    }
                    let mut exponent = [0; 4];
                    for k in 0..4 {
                        exponent[k] = test[k] + adv[k] + u8::from(j == 4 && k != s);
                    }
                    let factor = if j == 4 { 256. } else { 1. };
                    let direction = (0..3).map(|k| u[k] * gradient[k]).sum::<f64>();
                    *value +=
                        density * volume * tf * af * factor * simplex_moment(exponent) * direction;
                }
            }
            if !value.is_finite() {
                return Err(Error::Numerical("tetra convection overflow"));
            }
        }
    }
    Ok(out)
}
impl<'m> Model<'m> {
    pub fn new(
        mesh: &'m TetrahedralMesh,
        gauge_vertex: usize,
        options: Options,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        Self::construct(mesh, gauge_vertex, options, None, cancelled)
    }
    /// Build the same model with a bounded sparse GMRES/ILU(0) backend.
    /// The caller must raise `options.maximum_vertices` for larger meshes.
    pub fn new_sparse(
        mesh: &'m TetrahedralMesh,
        gauge_vertex: usize,
        options: Options,
        sparse: SparseOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        sparse.validate()?;
        Self::construct(mesh, gauge_vertex, options, Some(sparse), cancelled)
    }
    fn construct(
        mesh: &'m TetrahedralMesh,
        gauge_vertex: usize,
        options: Options,
        sparse: Option<SparseOptions>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(&cancelled)?;
        let n = mesh.vertices_m().len();
        if options.maximum_vertices == 0
            || options.maximum_vertices
                > if sparse.is_some() {
                    MAX_SPARSE_VERTICES
                } else {
                    MAX_VERTICES
                }
            || options.maximum_cells == 0
            || options.maximum_cells > MAX_CELLS
            || n > options.maximum_vertices
            || mesh.cells().len() > options.maximum_cells
        {
            return Err(Error::ResourceLimit("tetra Stokes mesh bounds"));
        }
        if gauge_vertex >= n
            || [
                options.density_kg_m3,
                options.dynamic_viscosity_pa_s,
                options.stabilization_factor,
                options.maximum_relative_algebraic_residual,
            ]
            .iter()
            .any(|v| !v.is_finite() || *v <= 0.)
            || [
                options.absolute_boundary_flux_tolerance_m3_s,
                options.relative_boundary_flux_tolerance,
            ]
            .iter()
            .any(|v| !v.is_finite() || *v < 0.)
        {
            return Err(Error::InvalidInput("tetra Stokes parameters"));
        }
        let mut parent = (0..n).collect::<Vec<_>>();
        for (i, cell) in mesh.cells().iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let a = root(&mut parent, cell[0] as usize);
            for &v in &cell[1..] {
                let b = root(&mut parent, v as usize);
                parent[b] = a;
            }
        }
        let base = root(&mut parent, 0);
        for i in 1..n {
            if root(&mut parent, i) != base {
                return Err(Error::InvalidInput("tetra Stokes disconnected mesh"));
            }
        }
        let mut fixed = vec![false; n];
        for face in mesh.boundary_faces() {
            for v in face.vertices() {
                fixed[v as usize] = true;
            }
        }
        let boundary = fixed
            .iter()
            .enumerate()
            .filter_map(|(i, &v)| v.then_some(i))
            .collect();
        cancel(&cancelled)?;
        Ok(Self {
            mesh,
            options,
            boundary,
            traction_faces: Vec::new(),
            gauge: gauge_vertex,
            mini: false,
            convection: false,
            grad_div_pa_s: 0.,
            sparse,
        })
    }
    /// Select the experimental P1-plus-quartic-bubble/P1 MINI element.
    /// Selection must precede initialization so states remain model-bound.
    pub fn with_mini(mut self) -> Self {
        self.mini = true;
        self
    }
    /// Select a single lagged-advection Oseen step using the full previous
    /// MINI velocity. This is not an implicit nonlinear convergence loop.
    pub fn with_lagged_convection(mut self) -> Result<Self> {
        if !self.mini {
            return Err(Error::InvalidInput("tetra convection requires MINI"));
        }
        self.convection = true;
        Ok(self)
    }
    /// Add gamma * integral(div u * div v), including bubble gradients.
    /// Gamma is a positive dynamic-viscosity-like coefficient in Pa s.
    pub fn with_grad_div(mut self, gamma_pa_s: f64) -> Result<Self> {
        if !self.mini || !gamma_pa_s.is_finite() || gamma_pa_s <= 0. {
            return Err(Error::InvalidInput(
                "tetra grad-div requires MINI and positive coefficient",
            ));
        }
        self.grad_div_pa_s = gamma_pa_s;
        Ok(self)
    }
    /// Select exterior faces carrying piecewise-constant natural traction.
    /// Vertices touching any other exterior face remain velocity-constrained.
    /// Pressure is then absolute and no gauge is imposed. The traction is
    /// `(mu grad u - p I + gamma div(u) I)n` for this model's
    /// vector-Laplacian viscosity and optional grad-div coefficient gamma.
    pub fn with_traction_faces(
        mut self,
        faces: &[usize],
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(&cancelled)?;
        let exterior = self.mesh.boundary_faces();
        if faces.is_empty() || faces.len() > exterior.len() {
            return Err(Error::InvalidInput("tetra traction face selection"));
        }
        let mut selected = vec![false; exterior.len()];
        for (j, &i) in faces.iter().enumerate() {
            if j % 4096 == 0 {
                cancel(&cancelled)?;
            }
            if i >= exterior.len() || selected[i] {
                return Err(Error::InvalidInput("tetra traction face selection"));
            }
            selected[i] = true;
        }
        let mut fixed = vec![false; self.mesh.vertices_m().len()];
        for (i, face) in exterior.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            if !selected[i] {
                for v in face.vertices() {
                    fixed[v as usize] = true;
                }
            }
        }
        // A constant pressure must exert nonzero force on at least one free
        // velocity basis function; otherwise the absolute pressure is unanchored.
        let mut pressure_force = vec![[0.; 3]; fixed.len()];
        let mut pressure_scale = 0.;
        for (j, &i) in faces.iter().enumerate() {
            if j % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let face = &exterior[i];
            for v in face.vertices() {
                if !fixed[v as usize] {
                    for (component, normal) in pressure_force[v as usize]
                        .iter_mut()
                        .zip(face.outward_normal())
                    {
                        let term = face.area_m2() * normal / 3.;
                        *component += term;
                        pressure_scale += term.abs();
                    }
                }
            }
        }
        if !pressure_scale.is_finite()
            || pressure_force.iter().flatten().any(|v| !v.is_finite())
            || !pressure_force
                .iter()
                .flatten()
                .any(|v| v.abs() > 1e-12 * pressure_scale)
        {
            return Err(Error::InvalidInput(
                "tetra traction does not anchor pressure",
            ));
        }
        self.boundary = fixed
            .iter()
            .enumerate()
            .filter_map(|(i, &v)| v.then_some(i))
            .collect();
        self.traction_faces = faces.to_vec();
        cancel(&cancelled)?;
        Ok(self)
    }
    /// Indices into `mesh().boundary_faces()`, in traction input order.
    pub fn traction_faces(&self) -> &[usize] {
        &self.traction_faces
    }
    /// Boundary values in each trial follow this ascending vertex-index order.
    pub fn boundary_vertices(&self) -> &[usize] {
        &self.boundary
    }
    pub fn mesh(&self) -> &'m TetrahedralMesh {
        self.mesh
    }
    /// Fluid density used by the momentum equation, in kg/m³.
    pub fn density_kg_m3(&self) -> f64 {
        self.options.density_kg_m3
    }
    /// Initialize nodal velocity with zero pressure and zero MINI bubbles.
    /// The caller is responsible for consistency with the initial boundary.
    pub fn initialize<'a>(&'a self, velocity: &[[f64; 3]], time_s: f64) -> Result<State<'a, 'm>> {
        if velocity.len() != self.mesh.vertices_m().len()
            || velocity.iter().flatten().any(|v| !v.is_finite())
            || !time_s.is_finite()
            || time_s < 0.
        {
            return Err(Error::InvalidInput("tetra Stokes initial state"));
        }
        Ok(State {
            model: self,
            velocity: velocity.to_vec(),
            pressure: vec![0.; velocity.len()],
            bubbles: vec![[0.; 3]; self.mesh.cells().len()],
            time_s,
        })
    }
    /// The endpoint body force is nodal force per unit volume in N/m³; boundary
    /// velocity is supplied in `boundary_vertices()` order. The previous state
    /// is read-only. Weak incompressibility includes the stabilization residual.
    pub fn trial<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        boundary_velocity: &[[f64; 3]],
        body_force: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        if !self.traction_faces.is_empty() {
            return Err(Error::InvalidInput("tetra traction values required"));
        }
        self.trial_impl(
            (old, old),
            dt,
            boundary_velocity,
            body_force,
            &[],
            cancelled,
        )
    }
    /// Trial with constant traction vectors (Pa) in `traction_faces()` order.
    pub fn trial_with_traction<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        boundary_velocity: &[[f64; 3]],
        body_force: &[[f64; 3]],
        traction: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        if self.traction_faces.is_empty() {
            return Err(Error::InvalidInput("tetra traction faces required"));
        }
        self.trial_impl(
            (old, old),
            dt,
            boundary_velocity,
            body_force,
            traction,
            cancelled,
        )
    }
    /// Solve a nonlinear endpoint step. `traction` must be empty for a fully
    /// velocity-prescribed model and otherwise follows `traction_faces()`.
    pub fn trial_nonlinear<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        inputs: NonlinearInputs<'_>,
        options: NonlinearOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<NonlinearTrial<'a, 'm>> {
        cancel(&cancelled)?;
        if !self.mini
            || !self.convection
            || !(1..=256).contains(&options.maximum_solves)
            || !options.absolute_defect_n.is_finite()
            || options.absolute_defect_n < 0.
            || !options.relative_defect.is_finite()
            || options.relative_defect < 0.
            || !options.relaxation.is_finite()
            || !(0. ..=1.).contains(&options.relaxation)
            || options.relaxation == 0.
            || (options.absolute_defect_n == 0. && options.relative_defect == 0.)
        {
            return Err(Error::InvalidInput("tetra nonlinear options or model"));
        }
        let mut advector = old.clone();
        for iteration in 1..=options.maximum_solves {
            cancel(&cancelled)?;
            let trial = self.trial_impl(
                (old, &advector),
                dt,
                inputs.boundary_velocity,
                inputs.body_force,
                inputs.traction,
                &cancelled,
            )?;
            let (defect, scale) = self.convection_defect(&advector, &trial.state, &cancelled)?;
            let tolerance = options.absolute_defect_n + options.relative_defect * scale;
            if !tolerance.is_finite() {
                return Err(Error::Numerical("tetra nonlinear tolerance overflow"));
            }
            if defect <= tolerance {
                cancel(&cancelled)?;
                return Ok(NonlinearTrial {
                    trial,
                    solves: iteration,
                    convection_defect_n: defect,
                    convection_scale_n: scale,
                });
            }
            for (a, b) in advector
                .velocity
                .iter_mut()
                .flatten()
                .zip(trial.state.velocity.iter().flatten())
            {
                *a += options.relaxation * (b - *a);
            }
            for (a, b) in advector
                .bubbles
                .iter_mut()
                .flatten()
                .zip(trial.state.bubbles.iter().flatten())
            {
                *a += options.relaxation * (b - *a);
            }
            if advector
                .velocity
                .iter()
                .chain(&advector.bubbles)
                .flatten()
                .any(|v| !v.is_finite())
            {
                return Err(Error::Numerical("tetra nonlinear iterate"));
            }
        }
        Err(Error::Numerical("tetra nonlinear iteration limit"))
    }
    /// Reassemble an Oseen step with a separate advecting field while keeping
    /// the time derivative based on `old`.
    pub fn trial_with_advector<'a>(
        &'a self,
        old: &State<'a, 'm>,
        advector: &State<'a, 'm>,
        dt: f64,
        inputs: NonlinearInputs<'_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        if !self.convection {
            return Err(Error::InvalidInput("tetra advector requires convection"));
        }
        self.trial_impl(
            (old, advector),
            dt,
            inputs.boundary_velocity,
            inputs.body_force,
            inputs.traction,
            cancelled,
        )
    }
    // Difference between the nonlinear and solved Oseen convection actions.
    // The MINI bubble vanishes on the boundary, so every bubble equation and
    // every unconstrained nodal equation is included.
    fn convection_defect(
        &self,
        advector: &State<'_, 'm>,
        candidate: &State<'_, 'm>,
        cancelled: &impl Fn() -> bool,
    ) -> Result<(f64, f64)> {
        let n = self.mesh.vertices_m().len();
        let mut values = vec![[0.; 3]; n];
        let mut scales = vec![[0.; 3]; n];
        let mut fixed = vec![false; n];
        for &v in &self.boundary {
            fixed[v] = true;
        }
        let mut defect = 0f64;
        let mut scale = 0f64;
        for (ci, (ids, geom)) in self
            .mesh
            .cells()
            .iter()
            .zip(self.mesh.cell_geometry())
            .enumerate()
        {
            if ci % 128 == 0 {
                cancel(cancelled)?;
            }
            let full = [
                candidate.velocity[ids[0] as usize],
                candidate.velocity[ids[1] as usize],
                candidate.velocity[ids[2] as usize],
                candidate.velocity[ids[3] as usize],
                candidate.bubbles[ci],
            ];
            let previous = [
                advector.velocity[ids[0] as usize],
                advector.velocity[ids[1] as usize],
                advector.velocity[ids[2] as usize],
                advector.velocity[ids[3] as usize],
                advector.bubbles[ci],
            ];
            let difference =
                std::array::from_fn(|i| std::array::from_fn(|k| full[i][k] - previous[i][k]));
            let difference_matrix = convection_matrix(
                difference,
                geom.basis_gradients_per_meter(),
                geom.volume_m3(),
                self.options.density_kg_m3,
            )?;
            let full_matrix = convection_matrix(
                full,
                geom.basis_gradients_per_meter(),
                geom.volume_m3(),
                self.options.density_kg_m3,
            )?;
            for i in 0..5 {
                for k in 0..3 {
                    let mut d = 0.;
                    let mut s = 0.;
                    for (j, value) in full.iter().enumerate() {
                        d += difference_matrix[i][j] * value[k];
                        s += (full_matrix[i][j] * value[k]).abs();
                    }
                    if i == 4 {
                        defect = defect.max(d.abs());
                        scale = scale.max(s);
                    } else if !fixed[ids[i] as usize] {
                        values[ids[i] as usize][k] += d;
                        scales[ids[i] as usize][k] += s;
                    }
                }
            }
        }
        for (d, s) in values.iter().flatten().zip(scales.iter().flatten()) {
            defect = defect.max(d.abs());
            scale = scale.max(*s);
        }
        if !defect.is_finite() || !scale.is_finite() {
            return Err(Error::Numerical("tetra nonlinear defect"));
        }
        Ok((defect, scale))
    }
    fn trial_impl<'a>(
        &'a self,
        (old, advector): (&State<'a, 'm>, &State<'a, 'm>),
        dt: f64,
        boundary_velocity: &[[f64; 3]],
        body_force: &[[f64; 3]],
        traction: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        cancel(&cancelled)?;
        let n = self.mesh.vertices_m().len();
        let dim = 4 * n;
        let target = old.time_s + dt;
        let valid_time = dt.is_finite() && dt > 0. && target.is_finite() && target > old.time_s;
        if !ptr::eq(old.model, self)
            || !ptr::eq(advector.model, self)
            || !valid_time
            || boundary_velocity.len() != self.boundary.len()
            || body_force.len() != n
            || traction.len() != self.traction_faces.len()
            || boundary_velocity
                .iter()
                .chain(body_force)
                .chain(traction)
                .flatten()
                .any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("tetra Stokes trial inputs"));
        }
        let mut boundary_index = vec![usize::MAX; n];
        for (i, &v) in self.boundary.iter().enumerate() {
            boundary_index[v] = i;
        }
        let mut boundary_flux = 0.;
        let mut abs_flux = 0.;
        for (i, face) in self
            .mesh
            .boundary_faces()
            .iter()
            .enumerate()
            .filter(|_| self.traction_faces.is_empty())
        {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let mut velocity = [0.; 3];
            for v in face.vertices() {
                let u = boundary_velocity[boundary_index[v as usize]];
                for k in 0..3 {
                    velocity[k] += u[k] / 3.;
                }
            }
            let q = face.area_m2()
                * (0..3)
                    .map(|k| velocity[k] * face.outward_normal()[k])
                    .sum::<f64>();
            boundary_flux += q;
            abs_flux += q.abs();
        }
        let mut flux_tolerance = self.options.absolute_boundary_flux_tolerance_m3_s
            + self.options.relative_boundary_flux_tolerance * abs_flux;
        if !boundary_flux.is_finite() || !flux_tolerance.is_finite() {
            return Err(Error::Numerical("tetra Stokes boundary flux overflow"));
        }
        if boundary_flux.abs() > flux_tolerance {
            return Err(Error::InvalidInput(
                "tetra Stokes incompatible velocity boundary",
            ));
        }
        let mut matrix = match self.sparse {
            Some(options) => SystemMatrix::Sparse(Csr::new(self.mesh, options, &cancelled)?),
            None => SystemMatrix::Dense(DMatrix::<f64>::zeros(dim, dim)),
        };
        let mut rhs = DVector::<f64>::zeros(dim);
        let rho = self.options.density_kg_m3;
        let mu = self.options.dynamic_viscosity_pa_s;
        let mut bubble_elements = Vec::with_capacity(if self.mini {
            self.mesh.cells().len()
        } else {
            0
        });
        for (ci, (ids, geom)) in self
            .mesh
            .cells()
            .iter()
            .zip(self.mesh.cell_geometry())
            .enumerate()
        {
            if ci % 128 == 0 {
                cancel(&cancelled)?;
            }
            let vol = geom.volume_m3();
            let grads = geom.basis_gradients_per_meter();
            let p = ids.map(|id| self.mesh.vertices_m()[id as usize]);
            let mut h: f64 = 0.;
            for i in 0..4 {
                for j in i + 1..4 {
                    h = h.max((p[i] - p[j]).norm());
                }
            }
            let tau = if self.mini {
                0.
            } else {
                self.options.stabilization_factor * h * h / mu
            };
            if !tau.is_finite() || (!self.mini && tau <= 0.) {
                return Err(Error::Numerical("tetra Stokes stabilization"));
            }
            let convection = if self.convection {
                let previous = [
                    advector.velocity[ids[0] as usize],
                    advector.velocity[ids[1] as usize],
                    advector.velocity[ids[2] as usize],
                    advector.velocity[ids[3] as usize],
                    advector.bubbles[ci],
                ];
                convection_matrix(previous, grads, vol, rho)?
            } else {
                [[0.; 5]; 5]
            };
            for i in 0..4 {
                let vi = ids[i] as usize;
                let pi = 3 * n + vi;
                for j in 0..4 {
                    let vj = ids[j] as usize;
                    let mass = vol * (if i == j { 2. } else { 1. }) / 20.;
                    let stiffness =
                        mu * vol * (0..3).map(|k| grads[i][k] * grads[j][k]).sum::<f64>();
                    let pressure_stabilization =
                        tau * vol * (0..3).map(|k| grads[i][k] * grads[j][k]).sum::<f64>();
                    matrix[(pi, 3 * n + vj)] += pressure_stabilization;
                    if self.grad_div_pa_s > 0. {
                        for k in 0..3 {
                            for l in 0..3 {
                                matrix[(3 * vi + k, 3 * vj + l)] +=
                                    self.grad_div_pa_s * vol * grads[i][k] * grads[j][l];
                            }
                        }
                    }
                    for k in 0..3 {
                        let row = 3 * vi + k;
                        let col = 3 * vj + k;
                        matrix[(row, col)] += rho * mass / dt + stiffness;
                        if self.convection {
                            matrix[(row, col)] += convection[i][j];
                        }
                        matrix[(row, 3 * n + vj)] -= vol * grads[i][k] / 4.;
                        matrix[(pi, col)] +=
                            vol * grads[j][k] / 4. + tau * rho * vol * grads[i][k] / (4. * dt);
                        rhs[row] += mass * (rho * old.velocity[vj][k] / dt + body_force[vj][k]);
                        rhs[pi] += tau * vol * grads[i][k] / 4.
                            * (rho * old.velocity[vj][k] / dt + body_force[vj][k]);
                    }
                }
            }
            if self.mini {
                // Exact simplex integrals for b = 256 * product(lambda_i).
                let bubble_integral = (32. / 105.) * vol;
                let bubble_mass_p1 = (8. / 105.) * vol;
                let bubble_mass = (65536. / 415800.) * vol;
                let bubble_stiffness =
                    (65536. / 15120.) * vol * grads.iter().flatten().map(|g| g * g).sum::<f64>();
                let diagonal = rho * bubble_mass / dt + mu * bubble_stiffness + convection[4][4];
                let coupling = rho * bubble_mass_p1 / dt;
                let left: [f64; 4] = std::array::from_fn(|i| coupling + convection[i][4]);
                let right: [f64; 4] = std::array::from_fn(|i| coupling + convection[4][i]);
                if !diagonal.is_finite()
                    || diagonal.abs() <= f64::MIN_POSITIVE
                    || !coupling.is_finite()
                    || left.iter().chain(&right).any(|v| !v.is_finite())
                {
                    return Err(Error::Numerical("tetra Stokes bubble diagonal"));
                }
                let mut bubble_rhs = [0.; 3];
                for (k, value) in bubble_rhs.iter_mut().enumerate() {
                    *value = rho * bubble_mass / dt * old.bubbles[ci][k];
                    for &v in ids {
                        let v = v as usize;
                        *value +=
                            bubble_mass_p1 * (rho * old.velocity[v][k] / dt + body_force[v][k]);
                    }
                }
                let block_inverse = if self.grad_div_pa_s > 0. {
                    let mut block = Matrix3::identity() * diagonal;
                    for k in 0..3 {
                        for l in 0..3 {
                            block[(k, l)] += self.grad_div_pa_s
                                * (65536. / 15120.)
                                * vol
                                * grads.iter().map(|g| g[k] * g[l]).sum::<f64>();
                        }
                    }
                    let inverse = block
                        .try_inverse()
                        .ok_or(Error::Numerical("tetra grad-div bubble block"))?;
                    let error = block * inverse - Matrix3::identity();
                    if inverse.iter().chain(error.iter()).any(|v| !v.is_finite())
                        || error.iter().any(|v| v.abs() > 1e-8)
                    {
                        return Err(Error::Numerical("tetra grad-div bubble inverse"));
                    }
                    let mut rows = Vec::with_capacity(16);
                    let mut columns = Vec::with_capacity(16);
                    for i in 0..4 {
                        let node = ids[i] as usize;
                        for k in 0..3 {
                            let mut l = Vector3::zeros();
                            l[k] = left[i];
                            let mut r = Vector3::zeros();
                            r[k] = right[i];
                            rows.push((3 * node + k, l));
                            columns.push((3 * node + k, r));
                            rhs[3 * node + k] += coupling * old.bubbles[ci][k];
                        }
                        let gradient = Vector3::from_row_slice(&grads[i]);
                        rows.push((3 * n + node, -bubble_integral * gradient));
                        columns.push((3 * n + node, bubble_integral * gradient));
                    }
                    let eliminated_rhs = inverse * Vector3::from_row_slice(&bubble_rhs);
                    for (row, l) in &rows {
                        rhs[*row] -= l.dot(&eliminated_rhs);
                        for (col, r) in &columns {
                            matrix[(*row, *col)] -= l.dot(&(inverse * r));
                        }
                    }
                    Some(inverse)
                } else {
                    for k in 0..3 {
                        for i in 0..4 {
                            let vi = ids[i] as usize;
                            let row = 3 * vi + k;
                            let pi = 3 * n + vi;
                            let left_pressure = -bubble_integral * grads[i][k];
                            rhs[row] +=
                                coupling * old.bubbles[ci][k] - left[i] * bubble_rhs[k] / diagonal;
                            rhs[pi] -= left_pressure * bubble_rhs[k] / diagonal;
                            for j in 0..4 {
                                let vj = ids[j] as usize;
                                let right_pressure = bubble_integral * grads[j][k];
                                matrix[(row, 3 * vj + k)] -= left[i] * right[j] / diagonal;
                                matrix[(row, 3 * n + vj)] -= left[i] * right_pressure / diagonal;
                                matrix[(pi, 3 * vj + k)] -= left_pressure * right[j] / diagonal;
                                matrix[(pi, 3 * n + vj)] -=
                                    left_pressure * right_pressure / diagonal;
                            }
                        }
                    }
                    None
                };
                bubble_elements.push(BubbleElimination {
                    diagonal,
                    velocity_coupling: right,
                    bubble_integral,
                    rhs: bubble_rhs,
                    block_inverse,
                });
            }
        }
        for (i, (&index, value)) in self.traction_faces.iter().zip(traction).enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let face = &self.mesh.boundary_faces()[index];
            for vertex in face.vertices() {
                for k in 0..3 {
                    rhs[3 * vertex as usize + k] += face.area_m2() * value[k] / 3.;
                }
            }
        }
        let mut constraints = Vec::with_capacity(3 * self.boundary.len() + 1);
        for (i, &v) in self.boundary.iter().enumerate() {
            for (k, &value) in boundary_velocity[i].iter().enumerate() {
                constraints.push((3 * v + k, value));
            }
        }
        if self.traction_faces.is_empty() {
            constraints.push((3 * n + self.gauge, 0.));
        }
        if let SystemMatrix::Sparse(sparse) = &mut matrix {
            sparse.apply_constraints(rhs.as_mut_slice(), &constraints, &cancelled)?;
        } else {
            for (dof, value) in constraints {
                for row in 0..dim {
                    if row != dof {
                        rhs[row] -= matrix[(row, dof)] * value;
                        matrix[(row, dof)] = 0.;
                    }
                }
                for col in 0..dim {
                    matrix[(dof, col)] = 0.;
                }
                matrix[(dof, dof)] = 1.;
                rhs[dof] = value;
            }
        }
        if let SystemMatrix::Sparse(sparse) = &mut matrix {
            sparse.scale_rows(rhs.as_mut_slice(), &cancelled)?;
        } else {
            for i in 0..dim {
                let scale = (0..dim).map(|j| matrix[(i, j)].abs()).fold(0f64, f64::max);
                if !scale.is_finite() || scale <= 0. || !rhs[i].is_finite() {
                    return Err(Error::Numerical("tetra Stokes matrix row"));
                }
                for j in 0..dim {
                    matrix[(i, j)] /= scale;
                }
                rhs[i] /= scale;
            }
        }
        cancel(&cancelled)?;
        let (x, sparse_diagnostics) = match &matrix {
            SystemMatrix::Dense(dense) => (
                dense
                    .clone()
                    .lu()
                    .solve(&rhs)
                    .ok_or(Error::Numerical("tetra Stokes singular solve"))?,
                None,
            ),
            SystemMatrix::Sparse(sparse) => {
                let result = tetra_sparse::solve(
                    sparse,
                    rhs.as_slice(),
                    self.sparse.expect("sparse options"),
                    &cancelled,
                )?;
                (
                    DVector::from_vec(result.values),
                    Some((
                        result.iterations,
                        result.coefficient_visits,
                        result.dense_fallback,
                    )),
                )
            }
        };
        cancel(&cancelled)?;
        if x.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("tetra Stokes nonfinite solution"));
        }
        let residual = if let SystemMatrix::Sparse(sparse) = &matrix {
            sparse.residual(x.as_slice(), rhs.as_slice(), &cancelled)?
        } else {
            let mut max_residual: f64 = 0.;
            let mut scale: f64 = 0.;
            for i in 0..dim {
                let mut sum = 0.;
                let mut size = rhs[i].abs();
                for j in 0..dim {
                    let xij = matrix[(i, j)] * x[j];
                    sum += xij;
                    size += xij.abs();
                }
                max_residual = max_residual.max((sum - rhs[i]).abs());
                scale = scale.max(size);
            }
            if scale == 0. {
                max_residual
            } else {
                max_residual / scale
            }
        };
        if !residual.is_finite() || residual > self.options.maximum_relative_algebraic_residual {
            return Err(Error::Numerical("tetra Stokes algebraic residual"));
        }
        let velocity = (0..n)
            .map(|i| [x[3 * i], x[3 * i + 1], x[3 * i + 2]])
            .collect::<Vec<_>>();
        let pressure = (0..n).map(|i| x[3 * n + i]).collect::<Vec<_>>();
        if !self.traction_faces.is_empty() {
            boundary_flux = 0.;
            abs_flux = 0.;
            for (i, face) in self.mesh.boundary_faces().iter().enumerate() {
                if i % 4096 == 0 {
                    cancel(&cancelled)?;
                }
                let q = face.area_m2()
                    * face
                        .vertices()
                        .iter()
                        .map(|&v| {
                            (0..3)
                                .map(|k| velocity[v as usize][k] * face.outward_normal()[k] / 3.)
                                .sum::<f64>()
                        })
                        .sum::<f64>();
                boundary_flux += q;
                abs_flux += q.abs();
            }
            flux_tolerance = self.options.absolute_boundary_flux_tolerance_m3_s
                + self.options.relative_boundary_flux_tolerance * abs_flux;
            if !boundary_flux.is_finite() || !flux_tolerance.is_finite() {
                return Err(Error::Numerical("tetra Stokes boundary flux overflow"));
            }
            if boundary_flux.abs() > flux_tolerance {
                return Err(Error::Numerical("tetra Stokes solved boundary flux"));
            }
        }
        let mut bubbles = vec![[0.; 3]; self.mesh.cells().len()];
        if self.mini {
            for (ci, ((ids, geom), local)) in self
                .mesh
                .cells()
                .iter()
                .zip(self.mesh.cell_geometry())
                .zip(&bubble_elements)
                .enumerate()
            {
                if ci % 4096 == 0 {
                    cancel(&cancelled)?;
                }
                let mut residual = [0.; 3];
                for (k, component) in residual.iter_mut().enumerate() {
                    let mut value = local.rhs[k];
                    for (j, &id) in ids.iter().enumerate() {
                        value -= local.velocity_coupling[j] * velocity[id as usize][k]
                            + local.bubble_integral
                                * geom.basis_gradients_per_meter()[j][k]
                                * pressure[id as usize];
                    }
                    *component = value;
                }
                if let Some(inverse) = local.block_inverse {
                    let value = inverse * Vector3::from_row_slice(&residual);
                    bubbles[ci] = [value[0], value[1], value[2]];
                } else {
                    bubbles[ci] = residual.map(|x| x / local.diagonal);
                }
                if bubbles[ci].iter().any(|v| !v.is_finite()) {
                    return Err(Error::Numerical("tetra Stokes bubble recovery"));
                }
            }
        }
        let mut weak = vec![0.; n];
        let mut max_div: f64 = 0.;
        for (ci, (ids, geom)) in self
            .mesh
            .cells()
            .iter()
            .zip(self.mesh.cell_geometry())
            .enumerate()
        {
            if ci % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let mut div = 0.;
            for j in 0..4 {
                for (u, gradient) in velocity[ids[j] as usize]
                    .iter()
                    .zip(geom.basis_gradients_per_meter()[j])
                {
                    div += u * gradient;
                }
            }
            if !div.is_finite() {
                return Err(Error::Numerical("tetra Stokes divergence"));
            }
            let bound = if self.mini {
                div.abs()
                    + (256. / 27.)
                        * geom
                            .basis_gradients_per_meter()
                            .iter()
                            .map(|g| (0..3).map(|k| bubbles[ci][k] * g[k]).sum::<f64>().abs())
                            .sum::<f64>()
            } else {
                div.abs()
            };
            if !bound.is_finite() {
                return Err(Error::Numerical("tetra Stokes divergence bound"));
            }
            max_div = max_div.max(bound);
            for (i, v) in ids.iter().enumerate() {
                let bubble = (0..3)
                    .map(|k| bubbles[ci][k] * geom.basis_gradients_per_meter()[i][k])
                    .sum::<f64>();
                weak[*v as usize] += geom.volume_m3() * (div / 4. - (32. / 105.) * bubble);
            }
        }
        if weak.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("tetra Stokes weak divergence"));
        }
        cancel(&cancelled)?;
        Ok(Trial {
            state: State {
                model: self,
                velocity,
                pressure,
                bubbles,
                time_s: target,
            },
            diagnostics: Diagnostics {
                boundary_flux_m3_s: boundary_flux,
                boundary_flux_tolerance_m3_s: flux_tolerance,
                relative_algebraic_residual: residual,
                maximum_cell_divergence_per_s: max_div,
                maximum_weak_divergence_m3_s: weak.iter().fold(0f64, |a, v| a.max(v.abs())),
                sparse_iterations: sparse_diagnostics.map(|d| d.0),
                sparse_coefficient_visits: sparse_diagnostics.map(|d| d.1),
                sparse_dense_fallback: sparse_diagnostics.map(|d| d.2),
            },
        })
    }
}
