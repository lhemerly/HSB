//! Experimental bounded quadratic-velocity / linear-pressure tetrahedral flow.
pub mod checkpoint;
pub mod pressure_estimate;
use crate::tetra_sparse::{self, Csr};
use crate::tetra_stokes::{NonlinearOptions, SparseOptions};
use hemo_core::{Error, Result};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use std::{collections::BTreeMap, ptr};

const EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

// Degree-six triangular quadrature for the kinetic traction; weights sum to one.
fn kinetic_face_quadrature() -> [([f64; 6], f64); 16] {
    const P: [f64; 4] = [
        0.06943184420297371,
        0.33000947820757187,
        0.6699905217924281,
        0.9305681557970262,
    ];
    const W: [f64; 4] = [
        0.17392742256872692,
        0.32607257743127307,
        0.32607257743127307,
        0.17392742256872692,
    ];
    std::array::from_fn(|i| {
        let r = P[i / 4];
        let s = P[i % 4];
        let l = [1. - r, r * (1. - s), r * s];
        let phi = [
            l[0] * (2. * l[0] - 1.),
            l[1] * (2. * l[1] - 1.),
            l[2] * (2. * l[2] - 1.),
            4. * l[0] * l[1],
            4. * l[0] * l[2],
            4. * l[1] * l[2],
        ];
        (phi, 2. * r * W[i / 4] * W[i % 4])
    })
}

// Coefficient and right-hand-side shift for the scalar boundary residual
// `-|u_stage|^2 / 2`; rho, normal and shape functions are applied by the caller.
fn kinetic_pressure_linearization(
    guess: [f64; 3],
    old: [f64; 3],
    theta: f64,
    newton: bool,
) -> (f64, f64) {
    let dot = guess.iter().zip(old).map(|(a, b)| a * b).sum::<f64>();
    let speed2 = guess.iter().map(|x| x * x).sum::<f64>();
    if newton {
        (1., -0.5 * speed2 + (1. - theta) * dot)
    } else {
        (0.5, 0.5 * (1. - theta) * dot)
    }
}

// Linearize F(r) = beta*rho*max(-r.n, 0)*r about the ALE-relative
// stage-velocity guess. The returned offset is J*r_guess - F(r_guess).
fn backflow_linearization(
    relative: [f64; 3],
    normal: [f64; 3],
    beta_rho: f64,
    newton: bool,
) -> ([[f64; 3]; 3], [f64; 3]) {
    let normal_speed = relative.iter().zip(normal).map(|(a, b)| a * b).sum::<f64>();
    let gamma = beta_rho * (-normal_speed).max(0.);
    let mut jacobian = [[0.; 3]; 3];
    for k in 0..3 {
        jacobian[k][k] = gamma;
        if newton && normal_speed < 0. {
            for axis in 0..3 {
                jacobian[k][axis] -= beta_rho * relative[k] * normal[axis];
            }
        }
    }
    let offset = if newton {
        relative.map(|v| gamma * v)
    } else {
        [0.; 3]
    };
    (jacobian, offset)
}

/// Viscous weak form and its corresponding natural traction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ViscousForm {
    /// `mu grad(u):grad(v)`, with traction `(mu grad(u) - p I)n`.
    VectorLaplacian,
    /// `mu (grad(u)+grad(u)^T):grad(v)`, with Cauchy traction
    /// `(mu (grad(u)+grad(u)^T) - p I)n`.
    SymmetricGradient,
}

#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub density_kg_m3: f64,
    pub dynamic_viscosity_pa_s: f64,
    pub viscous_form: ViscousForm,
    pub maximum_velocity_nodes: usize,
    pub maximum_cells: usize,
    pub absolute_boundary_flux_tolerance_m3_s: f64,
    pub relative_boundary_flux_tolerance: f64,
    pub maximum_relative_algebraic_residual: f64,
    /// Optional row-wise endpoint weak-continuity acceptance. The pressure
    /// gauge row is excluded only when no natural traction faces are present.
    pub weak_continuity: Option<WeakContinuityLimits>,
    pub sparse: SparseOptions,
}

/// Per-pressure-row limit `absolute_m3_s + relative * contribution_scale`.
/// The scale is the sum of absolute analytic P2 element contributions before
/// assembly. These numerical limits do not establish physical accuracy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WeakContinuityLimits {
    pub absolute_m3_s: f64,
    pub relative: f64,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            viscous_form: ViscousForm::VectorLaplacian,
            maximum_velocity_nodes: 40000,
            maximum_cells: 100000,
            absolute_boundary_flux_tolerance_m3_s: 1e-15,
            relative_boundary_flux_tolerance: 1e-10,
            maximum_relative_algebraic_residual: 1e-10,
            weak_continuity: None,
            sparse: SparseOptions::default(),
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub enum Mode {
    Stokes,
    Lagged,
    Nonlinear(NonlinearOptions),
    /// Full Newton linearization of convection with a bounded, optionally
    /// damped update and a full nonlinear momentum residual acceptance check.
    Newton(NonlinearOptions),
    /// Newton with bounded residual-decreasing backtracking. If a Newton
    /// direction has no accepted trial, a Picard direction may be tried using
    /// another nonlinear solve slot and the same residual-decrease rule.
    NewtonLineSearch(NonlinearOptions),
}
/// Temporal evaluation of the P2 momentum equation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TimeScheme {
    BackwardEuler,
    Midpoint,
}
/// Traction values in `Model::traction_faces()` order. Quadratic values are
/// ordered as the six nodes returned by `boundary_face_velocity_nodes` for
/// each face, and may be discontinuous across neighboring faces.
#[derive(Debug, Clone, Copy)]
pub enum BoundaryTraction<'a> {
    Constant(&'a [[f64; 3]]),
    Quadratic(&'a [[[f64; 3]; 6]]),
}
impl BoundaryTraction<'_> {
    fn valid(self, faces: usize) -> bool {
        match self {
            Self::Constant(v) => v.len() == faces && v.iter().flatten().all(|x| x.is_finite()),
            Self::Quadratic(v) => {
                v.len() == faces && v.iter().flatten().flatten().all(|x| x.is_finite())
            }
        }
    }
    fn nodal_load(self, face: usize, area: f64) -> [[f64; 3]; 6] {
        match self {
            Self::Constant(values) => {
                let mut out = [[0.; 3]; 6];
                for force in &mut out[3..] {
                    *force = values[face].map(|v| area * v / 3.);
                }
                out
            }
            Self::Quadratic(values) => {
                // Exact integral of N_i N_j divided by face area, for P2
                // barycentric triangle basis [vertices, edges 01, 02, 12].
                const M: [[f64; 6]; 6] = [
                    [6., -1., -1., 0., 0., -4.],
                    [-1., 6., -1., 0., -4., 0.],
                    [-1., -1., 6., -4., 0., 0.],
                    [0., 0., -4., 32., 16., 16.],
                    [0., -4., 0., 16., 32., 16.],
                    [-4., 0., 0., 16., 16., 32.],
                ];
                let mut out = [[0.; 3]; 6];
                for i in 0..6 {
                    for j in 0..6 {
                        for k in 0..3 {
                            out[i][k] += area / 180. * M[i][j] * values[face][j][k];
                        }
                    }
                }
                out
            }
        }
    }
}
type MotionSetup<'a> = (
    BoundaryTraction<'a>,
    Option<&'a [[f64; 3]]>,
    TimeScheme,
    bool,
);
#[derive(Debug, Clone, Copy)]
pub struct Inputs<'a> {
    pub boundary_velocity: &'a [[f64; 3]],
    pub body_force: &'a [[f64; 3]],
}
#[derive(Debug, Clone, Copy)]
pub struct AleInputs<'a> {
    pub traction: &'a [[f64; 3]],
    pub mesh_velocity: &'a [[f64; 3]],
}
#[derive(Debug, Clone, Copy)]
pub struct AleBoundaryInputs<'a> {
    pub traction: BoundaryTraction<'a>,
    pub mesh_velocity: &'a [[f64; 3]],
}
/// Optional P2/P1 linear-solver initial iterate, in the endpoint model's node
/// ordering. It is a numerical hint, not an accepted state or a boundary value.
#[derive(Clone, Copy)]
pub struct LinearGuess<'a> {
    pub velocity_m_s: &'a [[f64; 3]],
    pub pressure_pa: &'a [f64],
}
#[derive(Debug, Clone)]
struct Element {
    nodes: [usize; 10],
    vertices: [u32; 4],
}
#[derive(Clone)]
struct Quad {
    lambda: [f64; 4],
    shape: [f64; 10],
    derivative: [[f64; 4]; 10],
    weight: f64,
}
#[derive(Clone, Copy)]
struct Assembly<'s, 'a, 'm> {
    old: &'s State<'a, 'm>,
    dt: f64,
    inputs: Inputs<'s>,
    advector: Option<&'s [[f64; 3]]>,
    quadrature: &'s [Quad],
    flux: f64,
    flux_tolerance: f64,
    traction: BoundaryTraction<'s>,
    mesh_velocity: Option<&'s [[f64; 3]]>,
    theta: f64,
    steady: bool,
    newton: bool,
    linear_guess: Option<LinearGuess<'s>>,
}

fn convection_newton_extra(scale: f64, stage_gradient: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    std::array::from_fn(|k| std::array::from_fn(|axis| scale * stage_gradient[k][axis]))
}

const NEWTON_LINE_SEARCH_TRIALS: usize = 16;

fn newton_line_search<T>(
    old_norm: f64,
    initial_alpha: f64,
    mut evaluate: impl FnMut(f64) -> Result<(T, f64)>,
) -> Result<(T, usize)> {
    let mut alpha = initial_alpha;
    for rejected in 0..NEWTON_LINE_SEARCH_TRIALS {
        let (candidate, next_norm) = evaluate(alpha)?;
        if !next_norm.is_finite() {
            return Err(Error::Numerical("P2 Newton line search residual"));
        }
        if next_norm < old_norm {
            return Ok((candidate, rejected));
        }
        alpha *= 0.5;
    }
    Err(Error::Numerical("P2 Newton line search"))
}
#[derive(Debug)]
pub struct Model<'m> {
    mesh: &'m TetrahedralMesh,
    options: Options,
    gauge: usize,
    nodes: Vec<Point3<f64>>,
    edges: BTreeMap<(u32, u32), usize>,
    elements: Vec<Element>,
    pattern: Vec<Vec<usize>>,
    boundary: Vec<usize>,
    traction_faces: Vec<usize>,
    kinetic_pressure_faces: Vec<usize>,
    backflow_faces: Vec<usize>,
    backflow_coefficient: f64,
}
#[derive(Debug, Clone)]
pub struct State<'a, 'm> {
    model: &'a Model<'m>,
    velocity: Vec<[f64; 3]>,
    pressure: Vec<f64>,
    momentum_residual_n: Option<Vec<[f64; 3]>>,
    time_s: f64,
}
impl<'a, 'm> State<'a, 'm> {
    pub fn model(&self) -> &'a Model<'m> {
        self.model
    }
    pub fn velocity_m_s(&self) -> &[[f64; 3]] {
        &self.velocity
    }
    pub fn pressure_pa(&self) -> &[f64] {
        &self.pressure
    }
    /// Unconstrained momentum residual `A(u,p) - external_load`, in node
    /// order. At constrained nodes this is the force exerted on the fluid by
    /// the constraint. Initial states have no time-discrete residual. For a
    /// midpoint step this endpoint value is extrapolated from the prior
    /// endpoint and midpoint reaction; it is not a separate endpoint solve.
    pub fn momentum_residual_n(&self) -> Option<&[[f64; 3]]> {
        self.momentum_residual_n.as_deref()
    }
    pub fn time_s(&self) -> f64 {
        self.time_s
    }
    pub fn velocity_at_barycentric(&self, cell: usize, lambda: [f64; 4]) -> Result<[f64; 3]> {
        if lambda.iter().any(|x| !x.is_finite() || *x < 0. || *x > 1.)
            || (lambda.iter().sum::<f64>() - 1.).abs() > 1e-12
        {
            return Err(Error::InvalidInput("P2 barycentric weights"));
        }
        let e = self
            .model
            .elements
            .get(cell)
            .ok_or(Error::InvalidInput("P2 cell"))?;
        let (shape, _) = basis(lambda);
        let mut result = [0.; 3];
        for (i, &node) in e.nodes.iter().enumerate() {
            for (out, v) in result.iter_mut().zip(self.velocity[node]) {
                *out += shape[i] * v;
            }
        }
        if result.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("P2 sampled velocity"));
        }
        Ok(result)
    }

    /// Sample the P2 velocity gradient and P1 pressure in a cell. Gradient
    /// rows are velocity components, columns are spatial derivatives.
    pub fn gradient_and_pressure_at_barycentric(
        &self,
        cell: usize,
        lambda: [f64; 4],
    ) -> Result<([[f64; 3]; 3], f64)> {
        if lambda.iter().any(|x| !x.is_finite() || *x < 0. || *x > 1.)
            || (lambda.iter().sum::<f64>() - 1.).abs() > 1e-12
        {
            return Err(Error::InvalidInput("P2 barycentric weights"));
        }
        let e = self
            .model
            .elements
            .get(cell)
            .ok_or(Error::InvalidInput("P2 cell"))?;
        let geometry = &self.model.mesh.cell_geometry()[cell];
        let (_, derivative) = basis(lambda);
        let mut gradient = [[0.; 3]; 3];
        for (i, &node) in e.nodes.iter().enumerate() {
            for (a, &basis_derivative) in derivative[i].iter().enumerate() {
                for (component, row) in gradient.iter_mut().enumerate() {
                    for (axis, value) in row.iter_mut().enumerate() {
                        *value += self.velocity[node][component]
                            * basis_derivative
                            * geometry.basis_gradients_per_meter()[a][axis];
                    }
                }
            }
        }
        let pressure: f64 = e
            .vertices
            .iter()
            .zip(lambda)
            .map(|(&vertex, weight)| self.pressure[vertex as usize] * weight)
            .sum();
        if !pressure.is_finite() || gradient.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("P2 sampled gradient or pressure"));
        }
        Ok((gradient, pressure))
    }
}
#[derive(Debug, Clone, Copy)]
#[cfg_attr(
    feature = "p2-checkpoint-serde",
    derive(serde::Serialize, serde::Deserialize)
)]
pub struct Diagnostics {
    pub relative_algebraic_residual: f64,
    pub maximum_weak_divergence_m3_s: f64,
    pub boundary_flux_m3_s: f64,
    pub boundary_flux_tolerance_m3_s: f64,
    pub nonlinear_defect_n: f64,
    pub nonlinear_scale_n: f64,
    pub solves: usize,
    pub sparse_iterations: usize,
    /// Dense fallback solves across the nonlinear iterations of this fluid trial.
    pub dense_fallback_solves: usize,
    /// Trial Newton updates rejected by the residual line search.
    pub newton_line_search_backtracks: usize,
    /// Picard directions tried after a rejected Newton direction.
    pub newton_picard_fallbacks: usize,
    /// Charged sparse work in the last linear solve, except that stationary
    /// nonlinear solves report the sum over all Picard iterations. An enabled
    /// dense fallback includes its conservative factorization charge.
    pub sparse_work: usize,
}
/// Discrete momentum tested by the time-stage velocity on the current mesh.
/// The old kinetic energy here uses the old field mapped to that mesh.
#[derive(Debug, Clone, Copy, Default)]
#[cfg_attr(
    feature = "p2-checkpoint-serde",
    derive(serde::Serialize, serde::Deserialize)
)]
pub struct EnergyDiagnostics {
    pub old_kinetic_on_current_mesh_j: f64,
    pub new_kinetic_j: f64,
    pub backward_euler_dissipation_j: f64,
    pub viscous_power_w: f64,
    pub convection_power_w: f64,
    pub pressure_power_w: f64,
    pub body_force_power_w: f64,
    pub traction_power_w: f64,
    /// Includes constrained reactions and the free-node momentum residual.
    pub momentum_residual_power_w: f64,
    pub energy_residual_j: f64,
}
#[derive(Debug)]
pub struct Trial<'a, 'm> {
    state: State<'a, 'm>,
    diagnostics: Diagnostics,
    energy: EnergyDiagnostics,
    stage_velocity: Option<Vec<[f64; 3]>>,
    stage_pressure: Option<Vec<f64>>,
    stage_reaction: Option<Vec<[f64; 3]>>,
}

/// A stationary Stokes or Navier–Stokes solution with its uncondensed momentum residual.
/// No transient energy ledger or convergence-to-steady claim is implied.
#[derive(Debug)]
pub struct Steady<'a, 'm> {
    state: State<'a, 'm>,
    diagnostics: Diagnostics,
}
impl<'a, 'm> Steady<'a, 'm> {
    pub fn state(&self) -> &State<'a, 'm> {
        &self.state
    }
    pub fn diagnostics(&self) -> Diagnostics {
        self.diagnostics
    }
    pub fn commit(self) -> State<'a, 'm> {
        self.state
    }
}
impl<'a, 'm> Trial<'a, 'm> {
    pub fn state(&self) -> &State<'a, 'm> {
        &self.state
    }
    pub fn diagnostics(&self) -> Diagnostics {
        self.diagnostics
    }
    pub fn energy_diagnostics(&self) -> EnergyDiagnostics {
        self.energy
    }
    /// Velocity at which momentum, forces and power were evaluated.
    pub fn stage_velocity_m_s(&self) -> &[[f64; 3]] {
        self.stage_velocity
            .as_deref()
            .unwrap_or(&self.state.velocity)
    }
    pub fn stage_pressure_pa(&self) -> &[f64] {
        self.stage_pressure
            .as_deref()
            .unwrap_or(&self.state.pressure)
    }
    pub fn stage_momentum_residual_n(&self) -> &[[f64; 3]] {
        self.stage_reaction.as_deref().unwrap_or_else(|| {
            self.state
                .momentum_residual_n
                .as_deref()
                .expect("trial residual")
        })
    }
    pub fn commit(self) -> State<'a, 'm> {
        self.state
    }
}

fn basis(lambda: [f64; 4]) -> ([f64; 10], [[f64; 4]; 10]) {
    let mut shape = [0.; 10];
    let mut d = [[0.; 4]; 10];
    for i in 0..4 {
        shape[i] = lambda[i] * (2. * lambda[i] - 1.);
        d[i][i] = 4. * lambda[i] - 1.;
    }
    for (e, (i, j)) in EDGES.into_iter().enumerate() {
        shape[4 + e] = 4. * lambda[i] * lambda[j];
        d[4 + e][i] = 4. * lambda[j];
        d[4 + e][j] = 4. * lambda[i];
    }
    (shape, d)
}
fn quadrature() -> Vec<Quad> {
    let x = [
        0.06943184420297371,
        0.33000947820757187,
        0.6699905217924281,
        0.9305681557970262,
    ];
    let w = [
        0.17392742256872692,
        0.32607257743127305,
        0.32607257743127305,
        0.17392742256872692,
    ];
    let mut out = Vec::with_capacity(64);
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                let (r, s, t) = (x[i], x[j], x[k]);
                let lambda = [1. - r, r * (1. - s), r * s * (1. - t), r * s * t];
                let (shape, derivative) = basis(lambda);
                out.push(Quad {
                    lambda,
                    shape,
                    derivative,
                    weight: w[i] * w[j] * w[k] * r * r * s,
                });
            }
        }
    }
    out
}
fn key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}
fn cancel(f: &impl Fn() -> bool) -> Result<()> {
    if f() { Err(Error::Cancelled) } else { Ok(()) }
}

// Exact P1-test/P2-velocity divergence integrals. Each scale is the sum of
// absolute individual element/basis contributions before global assembly.
fn weak_continuity_rows(
    mesh: &TetrahedralMesh,
    elements: &[Element],
    velocity: &[[f64; 3]],
    cancelled: &impl Fn() -> bool,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let mut rows = vec![0.; mesh.vertices_m().len()];
    let mut scales = vec![0.; rows.len()];
    for (ci, (element, geom)) in elements.iter().zip(mesh.cell_geometry()).enumerate() {
        if ci % 128 == 0 {
            cancel(cancelled)?;
        }
        let gradients = geom.basis_gradients_per_meter();
        let volume = geom.volume_m3();
        let dot = |node: usize, gradient: usize| -> f64 {
            velocity[element.nodes[node]]
                .iter()
                .zip(gradients[gradient])
                .map(|(u, g)| u * g)
                .sum()
        };
        for row in 0..4 {
            let mut value = 0.;
            let mut scale = 0.;
            let mut add = |term: f64| {
                value += term;
                scale += term.abs();
            };
            for vertex in 0..4 {
                let moment = if row == vertex { 0.4 } else { 0.2 };
                add(volume * (moment - 0.25) * dot(vertex, vertex));
            }
            for (edge, (a, b)) in EDGES.into_iter().enumerate() {
                let ma = if row == a { 0.4 } else { 0.2 };
                let mb = if row == b { 0.4 } else { 0.2 };
                add(volume * ma * dot(4 + edge, b));
                add(volume * mb * dot(4 + edge, a));
            }
            let global = element.vertices[row] as usize;
            rows[global] += value;
            scales[global] += scale;
        }
    }
    if rows.iter().chain(&scales).any(|v| !v.is_finite()) {
        return Err(Error::Numerical("P2 weak continuity"));
    }
    Ok((rows, scales))
}

fn check_weak_continuity(
    rows: &[f64],
    scales: &[f64],
    limits: WeakContinuityLimits,
    gauge_row: Option<usize>,
) -> Result<()> {
    for (index, (&row, &scale)) in rows.iter().zip(scales).enumerate() {
        if gauge_row == Some(index) {
            continue;
        }
        let tolerance = limits.absolute_m3_s + limits.relative * scale;
        if !tolerance.is_finite() || row.abs() > tolerance {
            return Err(Error::Numerical("P2 weak continuity acceptance"));
        }
    }
    Ok(())
}

impl<'m> Model<'m> {
    pub fn new(
        mesh: &'m TetrahedralMesh,
        gauge: usize,
        options: Options,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(&cancelled)?;
        options.sparse.validate()?;
        let nv = mesh.vertices_m().len();
        if gauge >= nv
            || options.maximum_velocity_nodes == 0
            || options.maximum_velocity_nodes > 65_536
            || options.maximum_cells == 0
            || options.maximum_cells > 100000
            || mesh.cells().len() > options.maximum_cells
            || nv > options.maximum_velocity_nodes
        {
            return Err(Error::ResourceLimit("P2 mesh bounds"));
        }
        if [
            options.density_kg_m3,
            options.dynamic_viscosity_pa_s,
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
            || options.weak_continuity.is_some_and(|limits| {
                !limits.absolute_m3_s.is_finite()
                    || !limits.relative.is_finite()
                    || limits.absolute_m3_s < 0.
                    || limits.relative < 0.
                    || (limits.absolute_m3_s == 0. && limits.relative == 0.)
            })
        {
            return Err(Error::InvalidInput("P2 parameters"));
        }
        let mut parent = (0..nv).collect::<Vec<_>>();
        fn root(p: &mut [usize], mut i: usize) -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        }
        let mut nodes = mesh.vertices_m().to_vec();
        let mut edges = BTreeMap::new();
        let mut elements = Vec::with_capacity(mesh.cells().len());
        for (ci, ids) in mesh.cells().iter().enumerate() {
            if ci % 1024 == 0 {
                cancel(&cancelled)?;
            }
            let a = root(&mut parent, ids[0] as usize);
            for &v in &ids[1..] {
                let b = root(&mut parent, v as usize);
                parent[b] = a;
            }
            let mut local = [0usize; 10];
            for i in 0..4 {
                local[i] = ids[i] as usize;
            }
            for (i, (a, b)) in EDGES.into_iter().enumerate() {
                let edge = key(ids[a], ids[b]);
                let node = if let Some(&v) = edges.get(&edge) {
                    v
                } else {
                    if nodes.len() >= options.maximum_velocity_nodes {
                        return Err(Error::ResourceLimit("P2 velocity nodes"));
                    }
                    let p = mesh.vertices_m()[edge.0 as usize];
                    let q = mesh.vertices_m()[edge.1 as usize];
                    let v = nodes.len();
                    nodes.push(Point3::new(
                        p.x / 2. + q.x / 2.,
                        p.y / 2. + q.y / 2.,
                        p.z / 2. + q.z / 2.,
                    ));
                    edges.insert(edge, v);
                    v
                };
                local[4 + i] = node;
            }
            elements.push(Element {
                nodes: local,
                vertices: *ids,
            });
        }
        let base = root(&mut parent, 0);
        for i in 1..nv {
            if root(&mut parent, i) != base {
                return Err(Error::InvalidInput("P2 disconnected mesh"));
            }
        }
        let mut fixed = vec![false; nodes.len()];
        for face in mesh.boundary_faces() {
            let v = face.vertices();
            for id in v {
                fixed[id as usize] = true;
            }
            for (i, j) in [(0, 1), (0, 2), (1, 2)] {
                fixed[*edges
                    .get(&key(v[i], v[j]))
                    .ok_or(Error::InvalidInput("P2 boundary edge"))?] = true;
            }
        }
        let boundary = fixed
            .iter()
            .enumerate()
            .filter_map(|(i, &f)| f.then_some(i))
            .collect::<Vec<_>>();
        let pressure_base = 3 * nodes.len();
        let mut pattern = Vec::with_capacity(elements.len());
        for e in &elements {
            let mut dofs = Vec::with_capacity(34);
            for &v in &e.nodes {
                for k in 0..3 {
                    dofs.push(3 * v + k);
                }
            }
            for &v in &e.vertices {
                dofs.push(pressure_base + v as usize);
            }
            pattern.push(dofs);
        }
        cancel(&cancelled)?;
        Ok(Self {
            mesh,
            options,
            gauge,
            nodes,
            edges,
            elements,
            pattern,
            boundary,
            traction_faces: Vec::new(),
            kinetic_pressure_faces: Vec::new(),
            backflow_faces: Vec::new(),
            backflow_coefficient: 0.,
        })
    }
    /// Select faces carrying constant natural traction for the chosen viscous form.
    /// Nodes shared with any other exterior face remain velocity-constrained.
    /// Pressure is absolute and all continuity equations are retained.
    pub fn with_traction_faces(
        mut self,
        faces: &[usize],
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(&cancelled)?;
        if !self.kinetic_pressure_faces.is_empty() {
            return Err(Error::InvalidInput(
                "P2 set traction faces before kinetic pressure faces",
            ));
        }
        if !self.backflow_faces.is_empty() {
            return Err(Error::InvalidInput(
                "P2 set traction faces before backflow stabilization",
            ));
        }
        let exterior = self.mesh.boundary_faces();
        if faces.is_empty() || faces.len() > exterior.len() {
            return Err(Error::InvalidInput("P2 traction faces"));
        }
        let mut selected = vec![false; exterior.len()];
        for (j, &i) in faces.iter().enumerate() {
            if j % 4096 == 0 {
                cancel(&cancelled)?;
            }
            if i >= exterior.len() || selected[i] {
                return Err(Error::InvalidInput("P2 traction faces"));
            }
            selected[i] = true;
        }
        let mut fixed = vec![false; self.nodes.len()];
        for (i, face) in exterior.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            if !selected[i] {
                let v = face.vertices();
                for id in v {
                    fixed[id as usize] = true;
                }
                for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                    fixed[*self
                        .edges
                        .get(&key(v[a], v[b]))
                        .ok_or(Error::InvalidInput("P2 boundary edge"))?] = true;
                }
            }
        }
        let mut force = vec![[0.; 3]; self.nodes.len()];
        let mut scale = 0.;
        for (j, &i) in faces.iter().enumerate() {
            if j % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let face = &exterior[i];
            let v = face.vertices();
            for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                let node = *self
                    .edges
                    .get(&key(v[a], v[b]))
                    .ok_or(Error::InvalidInput("P2 boundary edge"))?;
                if !fixed[node] {
                    for (component, normal) in force[node].iter_mut().zip(face.outward_normal()) {
                        let term = face.area_m2() * normal / 3.;
                        *component += term;
                        scale += term.abs();
                    }
                }
            }
        }
        if !scale.is_finite()
            || force.iter().flatten().any(|v| !v.is_finite())
            || !force.iter().flatten().any(|v| v.abs() > 1e-12 * scale)
        {
            return Err(Error::InvalidInput("P2 traction does not anchor pressure"));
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
    /// Indices into the mesh's boundary-face array, in traction input order.
    pub fn traction_faces(&self) -> &[usize] {
        &self.traction_faces
    }
    /// Add `rho * |u_stage|^2 * n / 2` to the prescribed traction on the
    /// selected natural faces. The supplied pressure is consequently a
    /// kinetic-corrected normal traction potential, not a static pressure.
    /// Faces must be a unique subset of `traction_faces()`.
    pub fn with_kinetic_pressure_faces(
        mut self,
        faces: &[usize],
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(&cancelled)?;
        if faces.len() > self.traction_faces.len() {
            return Err(Error::InvalidInput("P2 kinetic pressure faces"));
        }
        if faces.is_empty() {
            self.kinetic_pressure_faces.clear();
            return Ok(self);
        }
        let mut allowed = vec![false; self.mesh.boundary_faces().len()];
        for (i, &face) in self.traction_faces.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            allowed[face] = true;
        }
        let mut selected = faces.to_vec();
        selected.sort_unstable();
        for (i, &face) in selected.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            if (i > 0 && selected[i - 1] == face) || face >= allowed.len() || !allowed[face] {
                return Err(Error::InvalidInput("P2 kinetic pressure faces"));
            }
        }
        self.kinetic_pressure_faces = selected;
        Ok(self)
    }
    pub fn kinetic_pressure_faces(&self) -> &[usize] {
        &self.kinetic_pressure_faces
    }
    /// Add beta*rho*max(-(u-w).n, 0)*(u-w) to the momentum residual on
    /// selected natural-traction faces. This is an opt-in ALE backflow term.
    pub fn with_backflow_stabilization(
        mut self,
        faces: &[usize],
        coefficient: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(&cancelled)?;
        if !coefficient.is_finite()
            || coefficient < 0.
            || !(coefficient * self.options.density_kg_m3).is_finite()
            || faces.len() > self.traction_faces.len()
            || (faces.is_empty() != (coefficient == 0.))
        {
            return Err(Error::InvalidInput("P2 backflow configuration"));
        }
        if faces.is_empty() {
            self.backflow_faces.clear();
            self.backflow_coefficient = 0.;
            return Ok(self);
        }
        let mut allowed = vec![false; self.mesh.boundary_faces().len()];
        for (i, &face) in self.traction_faces.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            allowed[face] = true;
        }
        let mut selected = faces.to_vec();
        selected.sort_unstable();
        for (i, &face) in selected.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            if (i > 0 && selected[i - 1] == face) || face >= allowed.len() || !allowed[face] {
                return Err(Error::InvalidInput("P2 backflow faces"));
            }
        }
        self.backflow_faces = selected;
        self.backflow_coefficient = coefficient;
        Ok(self)
    }
    pub fn backflow_faces(&self) -> &[usize] {
        &self.backflow_faces
    }
    pub fn backflow_coefficient(&self) -> f64 {
        self.backflow_coefficient
    }
    pub fn mesh(&self) -> &'m TetrahedralMesh {
        self.mesh
    }
    pub fn options(&self) -> Options {
        self.options
    }
    /// Analytic weak-continuity residual and absolute contribution scale in
    /// pressure-vertex order. All rows are returned, including any gauge row.
    pub fn weak_continuity_rows(
        &self,
        velocity: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        cancel(&cancelled)?;
        if velocity.len() != self.nodes.len() || velocity.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::InvalidInput("P2 continuity velocity"));
        }
        weak_continuity_rows(self.mesh, &self.elements, velocity, &cancelled)
    }
    pub fn gauge_vertex(&self) -> usize {
        self.gauge
    }
    pub fn density_kg_m3(&self) -> f64 {
        self.options.density_kg_m3
    }
    pub fn dynamic_viscosity_pa_s(&self) -> f64 {
        self.options.dynamic_viscosity_pa_s
    }
    /// P2 kinetic energy on this model's physical mesh.
    pub fn kinetic_energy_j(
        &self,
        state: &State<'_, 'm>,
        cancelled: impl Fn() -> bool,
    ) -> Result<f64> {
        if !ptr::eq(state.model, self) {
            return Err(Error::InvalidInput("P2 kinetic energy state"));
        }
        let quadrature = quadrature();
        let mut energy = 0.;
        for (ci, (element, geom)) in self
            .elements
            .iter()
            .zip(self.mesh.cell_geometry())
            .enumerate()
        {
            if ci % 128 == 0 {
                cancel(&cancelled)?;
            }
            for q in &quadrature {
                let mut u = [0.; 3];
                for (i, &node) in element.nodes.iter().enumerate() {
                    for (v, component) in u.iter_mut().zip(state.velocity[node]) {
                        *v += q.shape[i] * component;
                    }
                }
                energy += 0.5
                    * self.options.density_kg_m3
                    * q.weight
                    * 6.
                    * geom.volume_m3()
                    * u.iter().map(|v| v * v).sum::<f64>();
            }
        }
        if !energy.is_finite() || energy < 0. {
            return Err(Error::Numerical("P2 kinetic energy"));
        }
        cancel(&cancelled)?;
        Ok(energy)
    }
    /// Exact integral of the quadratic trace dotted with the outward normal.
    pub fn boundary_face_flux_m3_s(&self, state: &State<'_, 'm>, face: usize) -> Result<f64> {
        if !ptr::eq(state.model, self) {
            return Err(Error::InvalidInput("P2 face flux state"));
        }
        let f = self
            .mesh
            .boundary_faces()
            .get(face)
            .ok_or(Error::InvalidInput("P2 face index"))?;
        let v = f.vertices();
        let mut q = 0.;
        for (a, b) in [(0, 1), (0, 2), (1, 2)] {
            let edge = *self
                .edges
                .get(&key(v[a], v[b]))
                .ok_or(Error::InvalidInput("P2 boundary edge"))?;
            q += state.velocity[edge]
                .iter()
                .zip(f.outward_normal())
                .map(|(u, n)| u * n)
                .sum::<f64>()
                * f.area_m2()
                / 3.;
        }
        if !q.is_finite() {
            return Err(Error::Numerical("P2 face flux"));
        }
        Ok(q)
    }
    pub fn nodes_m(&self) -> &[Point3<f64>] {
        &self.nodes
    }
    /// P2 node indices in vertex-then-edge basis order for a cell.
    pub fn cell_velocity_nodes(&self, cell: usize) -> Option<[usize; 10]> {
        self.elements.get(cell).map(|element| element.nodes)
    }
    /// Face vertices followed by edges (0,1), (0,2), (1,2).
    pub fn boundary_face_velocity_nodes(&self, face: usize) -> Result<[usize; 6]> {
        let v = self
            .mesh
            .boundary_faces()
            .get(face)
            .ok_or(Error::InvalidInput("P2 face index"))?
            .vertices();
        let mut result = [v[0] as usize, v[1] as usize, v[2] as usize, 0, 0, 0];
        for (i, (a, b)) in [(0, 1), (0, 2), (1, 2)].into_iter().enumerate() {
            result[3 + i] = *self
                .edges
                .get(&key(v[a], v[b]))
                .ok_or(Error::InvalidInput("P2 face edge"))?;
        }
        Ok(result)
    }
    pub fn boundary_nodes(&self) -> &[usize] {
        &self.boundary
    }
    pub fn initialize<'a>(&'a self, velocity: &[[f64; 3]], time_s: f64) -> Result<State<'a, 'm>> {
        if velocity.len() != self.nodes.len()
            || velocity.iter().flatten().any(|x| !x.is_finite())
            || !time_s.is_finite()
            || time_s < 0.
        {
            return Err(Error::InvalidInput("P2 initial state"));
        }
        Ok(State {
            model: self,
            velocity: velocity.to_vec(),
            pressure: vec![0.; self.mesh.vertices_m().len()],
            momentum_residual_n: None,
            time_s,
        })
    }
    /// Restore an explicitly supplied P1 pressure along with a P2 velocity.
    /// In the all-velocity case the pressure at the selected gauge must be zero.
    pub fn initialize_with_pressure<'a>(
        &'a self,
        velocity: &[[f64; 3]],
        pressure: &[f64],
        time_s: f64,
    ) -> Result<State<'a, 'm>> {
        if pressure.len() != self.mesh.vertices_m().len()
            || pressure.iter().any(|p| !p.is_finite())
            || (self.traction_faces.is_empty() && pressure[self.gauge] != 0.)
        {
            return Err(Error::InvalidInput("P2 initial pressure"));
        }
        let mut state = self.initialize(velocity, time_s)?;
        state.pressure.copy_from_slice(pressure);
        Ok(state)
    }
    /// Restore a previously computed momentum residual as well as pressure
    /// and velocity. The caller is responsible for the supplied provenance.
    pub fn initialize_with_momentum_residual<'a>(
        &'a self,
        velocity: &[[f64; 3]],
        pressure: &[f64],
        residual_n: &[[f64; 3]],
        time_s: f64,
    ) -> Result<State<'a, 'm>> {
        if residual_n.len() != self.nodes.len()
            || residual_n.iter().flatten().any(|x| !x.is_finite())
        {
            return Err(Error::InvalidInput("P2 initial momentum residual"));
        }
        let mut state = self.initialize_with_pressure(velocity, pressure, time_s)?;
        state.momentum_residual_n = Some(residual_n.to_vec());
        Ok(state)
    }

    /// Solve the stationary incompressible Stokes equations, without a mass
    /// or convection term. Traction vectors follow `traction_faces()` order;
    /// use an empty slice for a fully prescribed boundary. The returned state
    /// is at time zero and includes the uncondensed steady momentum residual.
    /// This is a discrete steady solve, not evidence of transient stability or
    /// a nonlinear Navier–Stokes equilibrium.
    pub fn steady_stokes<'a>(
        &'a self,
        inputs: Inputs<'_>,
        traction: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<Steady<'a, 'm>> {
        self.steady_stokes_with_boundary_traction(
            inputs,
            BoundaryTraction::Constant(traction),
            cancelled,
        )
    }

    /// Stationary Stokes solve with constant or quadratic face traction.
    pub fn steady_stokes_with_boundary_traction<'a>(
        &'a self,
        inputs: Inputs<'_>,
        traction: BoundaryTraction<'_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Steady<'a, 'm>> {
        cancel(&cancelled)?;
        let old = self.initialize(&vec![[0.; 3]; self.nodes.len()], 0.)?;
        let trial = self.trial_impl(
            &old,
            1.,
            inputs,
            (traction, None, TimeScheme::BackwardEuler, true),
            Mode::Stokes,
            &cancelled,
        )?;
        Ok(Steady {
            state: trial.state,
            diagnostics: trial.diagnostics,
        })
    }

    /// Solve the stationary incompressible Navier–Stokes equations with a
    /// bounded Picard iteration and no transient mass term. The nonlinear
    /// defect is checked on free velocity degrees of freedom. The returned
    /// state is at time zero and contains the uncondensed nonlinear momentum
    /// residual. `diagnostics().sparse_work` sums all Picard solves.
    pub fn steady_navier_stokes<'a>(
        &'a self,
        inputs: Inputs<'_>,
        traction: &[[f64; 3]],
        options: NonlinearOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<Steady<'a, 'm>> {
        self.steady_navier_stokes_with_boundary_traction(
            inputs,
            BoundaryTraction::Constant(traction),
            options,
            cancelled,
        )
    }

    /// Stationary Navier–Stokes solve with constant or quadratic face traction.
    pub fn steady_navier_stokes_with_boundary_traction<'a>(
        &'a self,
        inputs: Inputs<'_>,
        traction: BoundaryTraction<'_>,
        options: NonlinearOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<Steady<'a, 'm>> {
        cancel(&cancelled)?;
        let old = self.initialize(&vec![[0.; 3]; self.nodes.len()], 0.)?;
        let trial = self.trial_impl(
            &old,
            1.,
            inputs,
            (traction, None, TimeScheme::BackwardEuler, true),
            Mode::Nonlinear(options),
            &cancelled,
        )?;
        Ok(Steady {
            state: trial.state,
            diagnostics: trial.diagnostics,
        })
    }
    pub fn trial<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        inputs: Inputs<'_>,
        mode: Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        if !self.traction_faces.is_empty() {
            return Err(Error::InvalidInput("P2 traction values required"));
        }
        self.trial_impl(
            old,
            dt,
            inputs,
            (
                BoundaryTraction::Constant(&[]),
                None,
                TimeScheme::BackwardEuler,
                false,
            ),
            mode,
            cancelled,
        )
    }
    /// Piecewise constant outward traction vectors, in `traction_faces()` order.
    pub fn trial_with_traction<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        inputs: Inputs<'_>,
        traction: &[[f64; 3]],
        mode: Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        self.trial_with_boundary_traction(
            old,
            dt,
            inputs,
            BoundaryTraction::Constant(traction),
            mode,
            cancelled,
        )
    }

    /// Backward-Euler step with constant or quadratic face traction.
    pub fn trial_with_boundary_traction<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        inputs: Inputs<'_>,
        traction: BoundaryTraction<'_>,
        mode: Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        if self.traction_faces.is_empty() {
            return Err(Error::InvalidInput("P2 traction faces required"));
        }
        self.trial_impl(
            old,
            dt,
            inputs,
            (traction, None, TimeScheme::BackwardEuler, false),
            mode,
            cancelled,
        )
    }
    /// ALE step on the endpoint mesh. The old field must already be mapped
    /// to corresponding endpoint P2 nodes; `mesh_velocity` is in m/s at
    /// every endpoint P2 node. The caller must validate mesh motion separately.
    pub fn trial_ale<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        inputs: Inputs<'_>,
        motion: AleInputs<'_>,
        mode: Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        self.trial_impl(
            old,
            dt,
            inputs,
            (
                BoundaryTraction::Constant(motion.traction),
                Some(motion.mesh_velocity),
                TimeScheme::BackwardEuler,
                false,
            ),
            mode,
            cancelled,
        )
    }
    /// Implicit midpoint momentum on the supplied endpoint mesh. Boundary
    /// velocity is the endpoint value; force, traction and mesh velocity are
    /// midpoint values. Continuity is imposed on the endpoint velocity.
    /// Pressure and momentum reaction are extrapolated to the endpoint from
    /// the previous endpoint and the solved midpoint values.
    pub fn trial_ale_midpoint<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        inputs: Inputs<'_>,
        motion: AleInputs<'_>,
        mode: Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        self.trial_impl(
            old,
            dt,
            inputs,
            (
                BoundaryTraction::Constant(motion.traction),
                Some(motion.mesh_velocity),
                TimeScheme::Midpoint,
                false,
            ),
            mode,
            cancelled,
        )
    }
    /// ALE backward-Euler step with constant or quadratic face traction.
    pub fn trial_ale_with_boundary_traction<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        inputs: Inputs<'_>,
        motion: AleBoundaryInputs<'_>,
        mode: Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        self.trial_impl(
            old,
            dt,
            inputs,
            (
                motion.traction,
                Some(motion.mesh_velocity),
                TimeScheme::BackwardEuler,
                false,
            ),
            mode,
            cancelled,
        )
    }
    /// ALE backward-Euler Stokes trial with an optional linear-solver hint.
    /// The hint uses this endpoint model's P2/P1 node order. The same
    /// residual, work, boundary and energy checks apply as for a cold solve.
    #[allow(clippy::too_many_arguments)]
    pub fn trial_ale_stokes_with_initial_guess<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        inputs: Inputs<'_>,
        motion: AleBoundaryInputs<'_>,
        guess: LinearGuess<'_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        self.trial_impl_with_guess(
            old,
            dt,
            inputs,
            (
                motion.traction,
                Some(motion.mesh_velocity),
                TimeScheme::BackwardEuler,
                false,
            ),
            Mode::Stokes,
            Some(guess),
            cancelled,
        )
    }
    /// ALE midpoint step with constant or quadratic midpoint face traction.
    pub fn trial_ale_midpoint_with_boundary_traction<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        inputs: Inputs<'_>,
        motion: AleBoundaryInputs<'_>,
        mode: Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        self.trial_impl(
            old,
            dt,
            inputs,
            (
                motion.traction,
                Some(motion.mesh_velocity),
                TimeScheme::Midpoint,
                false,
            ),
            mode,
            cancelled,
        )
    }
    fn trial_impl<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        inputs: Inputs<'_>,
        (traction, mesh_velocity, scheme, steady): MotionSetup<'_>,
        mode: Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        self.trial_impl_with_guess(
            old,
            dt,
            inputs,
            (traction, mesh_velocity, scheme, steady),
            mode,
            None,
            cancelled,
        )
    }
    #[allow(clippy::too_many_arguments)]
    fn trial_impl_with_guess<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt: f64,
        inputs: Inputs<'_>,
        (traction, mesh_velocity, scheme, steady): MotionSetup<'_>,
        mode: Mode,
        linear_guess: Option<LinearGuess<'_>>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'a, 'm>> {
        cancel(&cancelled)?;
        if !ptr::eq(old.model, self)
            || (scheme == TimeScheme::Midpoint && old.momentum_residual_n.is_none())
            || !dt.is_finite()
            || dt <= 0.
            || !(old.time_s + dt).is_finite()
            || old.time_s + dt <= old.time_s
            || inputs.boundary_velocity.len() != self.boundary.len()
            || inputs.body_force.len() != self.nodes.len()
            || linear_guess.is_some_and(|g| {
                g.velocity_m_s.len() != self.nodes.len()
                    || g.pressure_pa.len() != self.mesh.vertices_m().len()
                    || g.velocity_m_s
                        .iter()
                        .flatten()
                        .chain(g.pressure_pa)
                        .any(|v| !v.is_finite())
            })
            || !traction.valid(self.traction_faces.len())
            || mesh_velocity.is_some_and(|w| {
                w.len() != self.nodes.len() || w.iter().flatten().any(|v| !v.is_finite())
            })
            || inputs
                .boundary_velocity
                .iter()
                .chain(inputs.body_force)
                .flatten()
                .any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("P2 trial inputs"));
        }
        if !self.kinetic_pressure_faces.is_empty() && matches!(mode, Mode::Stokes | Mode::Lagged) {
            return Err(Error::InvalidInput(
                "P2 kinetic pressure requires nonlinear mode",
            ));
        }
        if !self.backflow_faces.is_empty() && matches!(mode, Mode::Stokes | Mode::Lagged) {
            return Err(Error::InvalidInput("P2 backflow requires nonlinear mode"));
        }
        let settings = match mode {
            Mode::Nonlinear(o) | Mode::Newton(o) | Mode::NewtonLineSearch(o) => {
                if !(1..=256).contains(&o.maximum_solves)
                    || !o.absolute_defect_n.is_finite()
                    || o.absolute_defect_n < 0.
                    || !o.relative_defect.is_finite()
                    || o.relative_defect < 0.
                    || !o.relaxation.is_finite()
                    || o.relaxation <= 0.
                    || o.relaxation > 1.
                    || (o.absolute_defect_n == 0. && o.relative_defect == 0.)
                {
                    return Err(Error::InvalidInput("P2 nonlinear options"));
                }
                Some(o)
            }
            _ => None,
        };
        let mut mapping = vec![usize::MAX; self.nodes.len()];
        for (i, &n) in self.boundary.iter().enumerate() {
            mapping[n] = i;
        }
        let mut flux = 0.;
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
            let v = face.vertices();
            let mut q = 0.;
            for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                let edge = *self
                    .edges
                    .get(&key(v[a], v[b]))
                    .ok_or(Error::InvalidInput("P2 boundary edge"))?;
                q += inputs.boundary_velocity[mapping[edge]]
                    .iter()
                    .zip(face.outward_normal())
                    .map(|(u, n)| u * n)
                    .sum::<f64>()
                    * face.area_m2()
                    / 3.;
            }
            flux += q;
            abs_flux += q.abs();
        }
        let ftol = self.options.absolute_boundary_flux_tolerance_m3_s
            + self.options.relative_boundary_flux_tolerance * abs_flux;
        if !flux.is_finite() || !ftol.is_finite() {
            return Err(Error::Numerical("P2 boundary flux"));
        }
        if flux.abs() > ftol {
            return Err(Error::InvalidInput("P2 incompatible boundary flux"));
        }
        let quadrature = quadrature();
        let theta = if scheme == TimeScheme::Midpoint {
            0.5
        } else {
            1.
        };
        let mut adv = old.velocity.clone();
        // The first mixed solve supplies a boundary- and continuity-consistent
        // Newton iterate. Subsequent line-search interpolants preserve those
        // linear constraints; the old state may not satisfy the new boundary.
        let mut newton_guess: Option<State<'a, 'm>> = None;
        let max_solves = settings.map_or(1, |o| o.maximum_solves);
        let mut steady_work = 0usize;
        let mut dense_fallback_solves = 0usize;
        let mut newton_line_search_backtracks = 0usize;
        let mut newton_picard_fallbacks = 0usize;
        let mut picard_fallback_next = false;
        for solve in 1..=max_solves {
            cancel(&cancelled)?;
            let picard_fallback = picard_fallback_next;
            picard_fallback_next = false;
            let data = Assembly {
                old,
                dt,
                inputs,
                advector: if matches!(mode, Mode::Stokes) {
                    None
                } else {
                    Some(&adv)
                },
                quadrature: &quadrature,
                flux,
                flux_tolerance: ftol,
                traction,
                mesh_velocity,
                theta,
                steady,
                newton: matches!(mode, Mode::Newton(_) | Mode::NewtonLineSearch(_))
                    && !picard_fallback,
                linear_guess,
            };
            let (state, mut diag) = self.linear_step(data, &cancelled)?;
            dense_fallback_solves += diag.dense_fallback_solves;
            diag.dense_fallback_solves = dense_fallback_solves;
            diag.newton_line_search_backtracks = newton_line_search_backtracks;
            diag.newton_picard_fallbacks = newton_picard_fallbacks;
            if steady && settings.is_some() {
                steady_work = steady_work
                    .checked_add(diag.sparse_work)
                    .ok_or(Error::ResourceLimit("P2 steady nonlinear sparse work"))?;
                diag.sparse_work = steady_work;
            }
            let stage_velocity: Vec<[f64; 3]> = state
                .velocity
                .iter()
                .zip(&old.velocity)
                .map(|(v, o)| std::array::from_fn(|k| theta * v[k] + (1. - theta) * o[k]))
                .collect();
            if let Some(o) = settings {
                let (defect, scale, nonlinear_result) =
                    if matches!(mode, Mode::Newton(_) | Mode::NewtonLineSearch(_)) {
                        let (reaction, energy) =
                            self.momentum_residual(&state, &data, true, &cancelled)?;
                        let defect = reaction
                            .iter()
                            .enumerate()
                            .filter(|(i, _)| mapping[*i] == usize::MAX)
                            .flat_map(|(_, v)| v.iter())
                            .fold(0f64, |a, v| a.max(v.abs()));
                        let (_, scale) = self.defect(
                            &stage_velocity,
                            &stage_velocity,
                            mesh_velocity,
                            &mapping,
                            &quadrature,
                            &cancelled,
                        )?;
                        (defect, scale, Some((reaction, energy)))
                    } else {
                        let (defect, scale) = self.defect(
                            &adv,
                            &stage_velocity,
                            mesh_velocity,
                            &mapping,
                            &quadrature,
                            &cancelled,
                        )?;
                        (defect, scale, None)
                    };
                let tol = o.absolute_defect_n + o.relative_defect * scale;
                if !tol.is_finite() {
                    return Err(Error::Numerical("P2 nonlinear tolerance"));
                }
                diag.nonlinear_defect_n = defect;
                diag.nonlinear_scale_n = scale;
                diag.solves = solve;
                if defect <= tol {
                    let (reaction, energy) = match nonlinear_result {
                        Some(result) => result,
                        None => self.momentum_residual(&state, &data, true, &cancelled)?,
                    };
                    return Self::finish_trial(
                        state,
                        old,
                        scheme,
                        stage_velocity,
                        reaction,
                        energy,
                        diag,
                    );
                }
                if let Some(guess) = &mut newton_guess {
                    let (old_reaction, _) =
                        self.momentum_residual(guess, &data, true, &cancelled)?;
                    let old_norm = old_reaction
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| mapping[*i] == usize::MAX)
                        .flat_map(|(_, v)| v.iter())
                        .fold(0f64, |a, v| a.max(v.abs()));
                    let result = newton_line_search(old_norm, o.relaxation, |alpha| {
                        cancel(&cancelled)?;
                        let mut candidate = guess.clone();
                        for ((v, previous), next) in candidate
                            .velocity
                            .iter_mut()
                            .zip(&guess.velocity)
                            .zip(&state.velocity)
                        {
                            for k in 0..3 {
                                v[k] = previous[k] + alpha * (next[k] - previous[k]);
                            }
                        }
                        for ((p, previous), next) in candidate
                            .pressure
                            .iter_mut()
                            .zip(&guess.pressure)
                            .zip(&state.pressure)
                        {
                            *p = previous + alpha * (next - previous);
                        }
                        let (reaction, _) =
                            self.momentum_residual(&candidate, &data, true, &cancelled)?;
                        let next_norm = reaction
                            .iter()
                            .enumerate()
                            .filter(|(i, _)| mapping[*i] == usize::MAX)
                            .flat_map(|(_, v)| v.iter())
                            .fold(0f64, |a, v| a.max(v.abs()));
                        Ok((candidate, next_norm))
                    });
                    let (accepted, rejected) = match result {
                        Ok(value) => value,
                        Err(Error::Numerical("P2 Newton line search"))
                            if !picard_fallback && solve < max_solves =>
                        {
                            // No state was advanced. The next linear solve uses
                            // the same iterate and consumes an existing solve slot.
                            newton_line_search_backtracks += NEWTON_LINE_SEARCH_TRIALS;
                            newton_picard_fallbacks += 1;
                            picard_fallback_next = true;
                            continue;
                        }
                        Err(error) => return Err(error),
                    };
                    newton_line_search_backtracks += rejected;
                    *guess = accepted;
                    for (a, (current, prior)) in
                        adv.iter_mut().zip(guess.velocity.iter().zip(&old.velocity))
                    {
                        *a = std::array::from_fn(|k| theta * current[k] + (1. - theta) * prior[k]);
                    }
                } else if matches!(mode, Mode::NewtonLineSearch(_)) {
                    newton_guess = Some(state.clone());
                    adv.clone_from(&stage_velocity);
                } else {
                    for (a, b) in adv
                        .iter_mut()
                        .flatten()
                        .zip(stage_velocity.iter().flatten())
                    {
                        *a += o.relaxation * (b - *a);
                    }
                }
                if adv.iter().flatten().any(|v| !v.is_finite()) {
                    return Err(Error::Numerical("P2 nonlinear iterate"));
                }
            } else {
                diag.solves = solve;
                let (reaction, energy) =
                    self.momentum_residual(&state, &data, false, &cancelled)?;
                return Self::finish_trial(
                    state,
                    old,
                    scheme,
                    stage_velocity,
                    reaction,
                    energy,
                    diag,
                );
            }
        }
        Err(Error::Numerical("P2 nonlinear iteration limit"))
    }

    fn finish_trial<'a>(
        mut state: State<'a, 'm>,
        old: &State<'a, 'm>,
        scheme: TimeScheme,
        stage_velocity: Vec<[f64; 3]>,
        reaction: Vec<[f64; 3]>,
        energy: EnergyDiagnostics,
        diagnostics: Diagnostics,
    ) -> Result<Trial<'a, 'm>> {
        if scheme == TimeScheme::BackwardEuler {
            state.momentum_residual_n = Some(reaction);
            return Ok(Trial {
                state,
                diagnostics,
                energy,
                stage_velocity: None,
                stage_pressure: None,
                stage_reaction: None,
            });
        }
        let stage_pressure = state.pressure.clone();
        for (value, &prior) in state.pressure.iter_mut().zip(&old.pressure) {
            *value = 2. * *value - prior;
        }
        let prior_reaction = old
            .momentum_residual_n
            .as_ref()
            .ok_or(Error::InvalidInput("P2 midpoint prior reaction"))?;
        let endpoint_reaction: Vec<[f64; 3]> = reaction
            .iter()
            .zip(prior_reaction)
            .map(|(mid, prior)| std::array::from_fn(|k| 2. * mid[k] - prior[k]))
            .collect();
        if state
            .pressure
            .iter()
            .chain(endpoint_reaction.iter().flatten())
            .any(|v| !v.is_finite())
        {
            return Err(Error::Numerical("P2 midpoint endpoint extrapolation"));
        }
        state.momentum_residual_n = Some(endpoint_reaction);
        Ok(Trial {
            state,
            diagnostics,
            energy,
            stage_velocity: Some(stage_velocity),
            stage_pressure: Some(stage_pressure),
            stage_reaction: Some(reaction),
        })
    }

    // Evaluate the uncondensed momentum equation before constraint elimination.
    // For nonlinear flow use the converged velocity as advector; for lagged
    // flow use its actual frozen advector, matching the solved equation.
    fn momentum_residual(
        &self,
        state: &State<'_, 'm>,
        data: &Assembly<'_, '_, 'm>,
        nonlinear: bool,
        cancelled: &impl Fn() -> bool,
    ) -> Result<(Vec<[f64; 3]>, EnergyDiagnostics)> {
        let mut residual = vec![[0.; 3]; self.nodes.len()];
        let mut energy = EnergyDiagnostics::default();
        let rho = self.options.density_kg_m3;
        let mu = self.options.dynamic_viscosity_pa_s;
        for (ci, (element, geom)) in self
            .elements
            .iter()
            .zip(self.mesh.cell_geometry())
            .enumerate()
        {
            if ci % 64 == 0 {
                cancel(cancelled)?;
            }
            for q in data.quadrature {
                let mut grad_basis = [[0.; 3]; 10];
                for (i, grad) in grad_basis.iter_mut().enumerate() {
                    for a in 0..4 {
                        for (k, value) in grad.iter_mut().enumerate() {
                            *value += q.derivative[i][a] * geom.basis_gradients_per_meter()[a][k];
                        }
                    }
                }
                let mut old = [0.; 3];
                let mut current = [0.; 3];
                let mut body = [0.; 3];
                let mut advector = [0.; 3];
                let mut grad_u = [[0.; 3]; 3];
                for (i, &node) in element.nodes.iter().enumerate() {
                    for k in 0..3 {
                        let stage_node = data.theta * state.velocity[node][k]
                            + (1. - data.theta) * data.old.velocity[node][k];
                        old[k] += q.shape[i] * data.old.velocity[node][k];
                        current[k] += q.shape[i] * state.velocity[node][k];
                        body[k] += q.shape[i] * data.inputs.body_force[node][k];
                        if nonlinear {
                            advector[k] += q.shape[i] * stage_node;
                        } else if let Some(a) = data.advector {
                            advector[k] += q.shape[i] * a[node][k];
                        }
                        if let Some(w) = data.mesh_velocity {
                            advector[k] -= q.shape[i] * w[node][k];
                        }
                        for axis in 0..3 {
                            grad_u[k][axis] += stage_node * grad_basis[i][axis];
                        }
                    }
                }
                let pressure: f64 = element
                    .vertices
                    .iter()
                    .zip(q.lambda)
                    .map(|(&v, w)| state.pressure[v as usize] * w)
                    .sum();
                let weight = q.weight * 6. * geom.volume_m3();
                let div_u: f64 = (0..3).map(|k| grad_u[k][k]).sum();
                energy.pressure_power_w -= weight * pressure * div_u;
                for k in 0..3 {
                    let stage = data.theta * current[k] + (1. - data.theta) * old[k];
                    let convection: f64 = grad_u[k].iter().zip(advector).map(|(g, v)| g * v).sum();
                    energy.old_kinetic_on_current_mesh_j += 0.5 * rho * weight * old[k] * old[k];
                    energy.new_kinetic_j += 0.5 * rho * weight * current[k] * current[k];
                    energy.backward_euler_dissipation_j +=
                        (data.theta - 0.5) * rho * weight * (current[k] - old[k]).powi(2);
                    energy.viscous_power_w +=
                        mu * weight * grad_u[k].iter().map(|g| g * g).sum::<f64>();
                    if self.options.viscous_form == ViscousForm::SymmetricGradient {
                        energy.viscous_power_w += mu
                            * weight
                            * (0..3)
                                .map(|axis| grad_u[k][axis] * grad_u[axis][k])
                                .sum::<f64>();
                    }
                    energy.convection_power_w += rho * weight * stage * convection;
                    energy.body_force_power_w += weight * stage * body[k];
                }
                for (i, &node) in element.nodes.iter().enumerate() {
                    for k in 0..3 {
                        let convection: f64 =
                            grad_u[k].iter().zip(advector).map(|(g, v)| g * v).sum();
                        let mut viscous: f64 = grad_basis[i]
                            .iter()
                            .zip(grad_u[k])
                            .map(|(a, b)| a * b)
                            .sum();
                        if self.options.viscous_form == ViscousForm::SymmetricGradient {
                            viscous += (0..3)
                                .map(|axis| grad_basis[i][axis] * grad_u[axis][k])
                                .sum::<f64>();
                        }
                        let inertia = if data.steady {
                            rho * convection
                        } else {
                            rho * ((current[k] - old[k]) / data.dt + convection)
                        };
                        residual[node][k] += weight
                            * (q.shape[i] * (inertia - body[k]) + mu * viscous
                                - pressure * grad_basis[i][k]);
                    }
                }
            }
        }
        for (j, &face) in self.traction_faces.iter().enumerate() {
            if j % 4096 == 0 {
                cancel(cancelled)?;
            }
            let nodes = self.boundary_face_velocity_nodes(face)?;
            let area = self.mesh.boundary_faces()[face].area_m2();
            let forces = data.traction.nodal_load(j, area);
            for (&node, force) in nodes.iter().zip(forces) {
                for (k, &component) in force.iter().enumerate() {
                    residual[node][k] -= component;
                    let stage = data.theta * state.velocity[node][k]
                        + (1. - data.theta) * data.old.velocity[node][k];
                    energy.traction_power_w += component * stage;
                }
            }
            let geometry = &self.mesh.boundary_faces()[face];
            if self.kinetic_pressure_faces.binary_search(&face).is_ok() && data.advector.is_some() {
                let normal = geometry.outward_normal();
                for (shape, weight) in kinetic_face_quadrature() {
                    let mut u = [0.; 3];
                    for (i, &node) in nodes.iter().enumerate() {
                        for (k, value) in u.iter_mut().enumerate() {
                            *value += shape[i]
                                * (data.theta * state.velocity[node][k]
                                    + (1. - data.theta) * data.old.velocity[node][k]);
                        }
                    }
                    let dynamic_pressure = 0.5 * rho * u.iter().map(|v| v * v).sum::<f64>();
                    let factor = area * weight * dynamic_pressure;
                    for (i, &node) in nodes.iter().enumerate() {
                        for (k, &component) in normal.iter().enumerate() {
                            residual[node][k] -= factor * shape[i] * component;
                        }
                    }
                    energy.traction_power_w +=
                        factor * u.iter().zip(normal).map(|(a, b)| a * b).sum::<f64>();
                }
            }
            if self.backflow_faces.binary_search(&face).is_ok() {
                let normal = geometry.outward_normal();
                for (shape, weight) in kinetic_face_quadrature() {
                    let mut u = [0.; 3];
                    let mut relative = [0.; 3];
                    for (i, &node) in nodes.iter().enumerate() {
                        for k in 0..3 {
                            let stage = data.theta * state.velocity[node][k]
                                + (1. - data.theta) * data.old.velocity[node][k];
                            let mesh = data.mesh_velocity.map_or(0., |values| values[node][k]);
                            u[k] += shape[i] * stage;
                            relative[k] += shape[i] * (stage - mesh);
                        }
                    }
                    let normal_speed = relative.iter().zip(normal).map(|(a, b)| a * b).sum::<f64>();
                    let gamma = self.backflow_coefficient * rho * (-normal_speed).max(0.);
                    let factor = area * weight * gamma;
                    for (i, &node) in nodes.iter().enumerate() {
                        for k in 0..3 {
                            residual[node][k] += factor * shape[i] * relative[k];
                        }
                    }
                    energy.traction_power_w -=
                        factor * u.iter().zip(relative).map(|(a, b)| a * b).sum::<f64>();
                }
            }
        }
        if residual.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("P2 momentum residual"));
        }
        if data.steady {
            return Ok((residual, EnergyDiagnostics::default()));
        }
        energy.momentum_residual_power_w = residual
            .iter()
            .zip(&state.velocity)
            .zip(&data.old.velocity)
            .map(|((r, u), old)| {
                r.iter()
                    .zip(u)
                    .zip(old)
                    .map(|((a, b), o)| a * (data.theta * b + (1. - data.theta) * o))
                    .sum::<f64>()
            })
            .sum();
        energy.energy_residual_j = energy.new_kinetic_j - energy.old_kinetic_on_current_mesh_j
            + energy.backward_euler_dissipation_j
            + data.dt
                * (energy.viscous_power_w + energy.convection_power_w + energy.pressure_power_w
                    - energy.body_force_power_w
                    - energy.traction_power_w
                    - energy.momentum_residual_power_w);
        if [
            energy.old_kinetic_on_current_mesh_j,
            energy.new_kinetic_j,
            energy.backward_euler_dissipation_j,
            energy.viscous_power_w,
            energy.convection_power_w,
            energy.pressure_power_w,
            energy.body_force_power_w,
            energy.traction_power_w,
            energy.momentum_residual_power_w,
            energy.energy_residual_j,
        ]
        .iter()
        .any(|v| !v.is_finite())
        {
            return Err(Error::Numerical("P2 energy diagnostics"));
        }
        cancel(cancelled)?;
        Ok((residual, energy))
    }
    fn linear_step<'a>(
        &'a self,
        data: Assembly<'_, 'a, 'm>,
        cancelled: &impl Fn() -> bool,
    ) -> Result<(State<'a, 'm>, Diagnostics)> {
        let nv = self.nodes.len();
        let np = self.mesh.vertices_m().len();
        let dim = 3 * nv + np;
        let mut matrix = Csr::from_elements(dim, &self.pattern, self.options.sparse, cancelled)?;
        let mut rhs = vec![0.; dim];
        let rho = self.options.density_kg_m3;
        let mu = self.options.dynamic_viscosity_pa_s;
        for (ci, (element, geom)) in self
            .elements
            .iter()
            .zip(self.mesh.cell_geometry())
            .enumerate()
        {
            if ci % 64 == 0 {
                cancel(cancelled)?;
            }
            let mut local = [[0.; 34]; 34];
            let mut load = [0.; 34];
            for q in data.quadrature {
                let mut grad = [[0.; 3]; 10];
                for (i, g) in grad.iter_mut().enumerate() {
                    for a in 0..4 {
                        for (k, v) in g.iter_mut().enumerate() {
                            *v += q.derivative[i][a] * geom.basis_gradients_per_meter()[a][k];
                        }
                    }
                }
                let mut old = [0.; 3];
                let mut force = [0.; 3];
                let mut advector = [0.; 3];
                let mut stage_guess = [0.; 3];
                let mut stage_gradient = [[0.; 3]; 3];
                for (i, &node) in element.nodes.iter().enumerate() {
                    for k in 0..3 {
                        old[k] += q.shape[i] * data.old.velocity[node][k];
                        force[k] += q.shape[i] * data.inputs.body_force[node][k];
                        if let Some(a) = data.advector {
                            advector[k] += q.shape[i] * a[node][k];
                            if data.newton {
                                stage_guess[k] += q.shape[i] * a[node][k];
                                for axis in 0..3 {
                                    stage_gradient[k][axis] += a[node][k] * grad[i][axis];
                                }
                            }
                        }
                        if let Some(w) = data.mesh_velocity {
                            advector[k] -= q.shape[i] * w[node][k];
                        }
                    }
                }
                let weight = q.weight * 6. * geom.volume_m3();
                for i in 0..10 {
                    for k in 0..3 {
                        load[3 * i + k] += weight
                            * q.shape[i]
                            * if data.steady {
                                force[k]
                            } else {
                                rho * old[k] / data.dt + force[k]
                            };
                        if data.newton {
                            let correction: f64 = (0..3)
                                .map(|axis| {
                                    stage_gradient[k][axis]
                                        * (stage_guess[axis] - (1. - data.theta) * old[axis])
                                })
                                .sum();
                            load[3 * i + k] += weight * rho * q.shape[i] * correction;
                        }
                    }
                    for j in 0..10 {
                        let stiffness =
                            grad[i].iter().zip(grad[j]).map(|(a, b)| a * b).sum::<f64>();
                        let adv = advector
                            .iter()
                            .zip(grad[j])
                            .map(|(a, b)| a * b)
                            .sum::<f64>();
                        let spatial = weight * (mu * stiffness + rho * q.shape[i] * adv);
                        let coefficient = if data.steady {
                            data.theta * spatial
                        } else {
                            weight * rho * q.shape[i] * q.shape[j] / data.dt + data.theta * spatial
                        };
                        let newton_extra = if data.newton {
                            convection_newton_extra(
                                weight * rho * q.shape[i] * q.shape[j] * data.theta,
                                &stage_gradient,
                            )
                        } else {
                            [[0.; 3]; 3]
                        };
                        for k in 0..3 {
                            local[3 * i + k][3 * j + k] += coefficient;
                            if data.newton {
                                for axis in 0..3 {
                                    local[3 * i + k][3 * j + axis] += newton_extra[k][axis];
                                }
                            }
                            load[3 * i + k] -= (1. - data.theta)
                                * spatial
                                * data.old.velocity[element.nodes[j]][k];
                            if self.options.viscous_form == ViscousForm::SymmetricGradient {
                                for axis in 0..3 {
                                    let cross = weight * mu * grad[i][axis] * grad[j][k];
                                    local[3 * i + k][3 * j + axis] += data.theta * cross;
                                    load[3 * i + k] -= (1. - data.theta)
                                        * cross
                                        * data.old.velocity[element.nodes[j]][axis];
                                }
                            }
                        }
                    }
                    for j in 0..4 {
                        for k in 0..3 {
                            local[3 * i + k][30 + j] -= weight * grad[i][k] * q.lambda[j];
                            local[30 + j][3 * i + k] += weight * q.lambda[j] * grad[i][k];
                        }
                    }
                }
            }
            let dofs = &self.pattern[ci];
            for (i, &row) in dofs.iter().enumerate() {
                rhs[row] += load[i];
                for (j, &col) in dofs.iter().enumerate() {
                    matrix[(row, col)] += local[i][j];
                }
            }
        }
        for (i, &index) in self.traction_faces.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            let face = &self.mesh.boundary_faces()[index];
            let nodes = self.boundary_face_velocity_nodes(index)?;
            for (&node, force) in nodes
                .iter()
                .zip(data.traction.nodal_load(i, face.area_m2()))
            {
                for k in 0..3 {
                    rhs[3 * node + k] += force[k];
                }
            }
            if self.kinetic_pressure_faces.binary_search(&index).is_ok() && data.advector.is_some()
            {
                let normal = face.outward_normal();
                let advector = data.advector.unwrap();
                for (shape, weight) in kinetic_face_quadrature() {
                    let mut guess = [0.; 3];
                    let mut old = [0.; 3];
                    for (i, &node) in nodes.iter().enumerate() {
                        for k in 0..3 {
                            guess[k] += shape[i] * advector[node][k];
                            old[k] += shape[i] * data.old.velocity[node][k];
                        }
                    }
                    let (coefficient, offset) =
                        kinetic_pressure_linearization(guess, old, data.theta, data.newton);
                    let factor = face.area_m2() * weight * rho;
                    for (i, &row) in nodes.iter().enumerate() {
                        for k in 0..3 {
                            rhs[3 * row + k] += factor * shape[i] * normal[k] * offset;
                            for (j, &col) in nodes.iter().enumerate() {
                                for axis in 0..3 {
                                    matrix[(3 * row + k, 3 * col + axis)] -= factor
                                        * coefficient
                                        * data.theta
                                        * shape[i]
                                        * shape[j]
                                        * normal[k]
                                        * guess[axis];
                                }
                            }
                        }
                    }
                }
            }
            if self.backflow_faces.binary_search(&index).is_ok() {
                let advector = data
                    .advector
                    .ok_or(Error::InvalidInput("P2 backflow requires nonlinear mode"))?;
                let normal = face.outward_normal();
                for (shape, weight) in kinetic_face_quadrature() {
                    let mut relative = [0.; 3];
                    let mut old = [0.; 3];
                    let mut mesh = [0.; 3];
                    for (i, &node) in nodes.iter().enumerate() {
                        for k in 0..3 {
                            let w = data.mesh_velocity.map_or(0., |values| values[node][k]);
                            relative[k] += shape[i] * (advector[node][k] - w);
                            old[k] += shape[i] * data.old.velocity[node][k];
                            mesh[k] += shape[i] * w;
                        }
                    }
                    let (jacobian, offset) = backflow_linearization(
                        relative,
                        normal,
                        self.backflow_coefficient * rho,
                        data.newton,
                    );
                    let factor = face.area_m2() * weight;
                    for (i, &row) in nodes.iter().enumerate() {
                        for k in 0..3 {
                            let shift = offset[k]
                                + (0..3)
                                    .map(|axis| {
                                        jacobian[k][axis]
                                            * (mesh[axis] - (1. - data.theta) * old[axis])
                                    })
                                    .sum::<f64>();
                            rhs[3 * row + k] += factor * shape[i] * shift;
                            for (j, &col) in nodes.iter().enumerate() {
                                for axis in 0..3 {
                                    matrix[(3 * row + k, 3 * col + axis)] += factor
                                        * shape[i]
                                        * shape[j]
                                        * data.theta
                                        * jacobian[k][axis];
                                }
                            }
                        }
                    }
                }
            }
        }
        let mut constraints = Vec::with_capacity(self.boundary.len() * 3 + 1);
        for (i, &v) in self.boundary.iter().enumerate() {
            for k in 0..3 {
                constraints.push((3 * v + k, data.inputs.boundary_velocity[i][k]));
            }
        }
        if self.traction_faces.is_empty() {
            constraints.push((3 * nv + self.gauge, 0.));
        }
        matrix.apply_constraints(&mut rhs, &constraints, cancelled)?;
        matrix.scale_rows(&mut rhs, cancelled)?;
        let solution = if let Some(guess) = data.linear_guess {
            let mut initial = Vec::with_capacity(dim);
            initial.extend(guess.velocity_m_s.iter().flatten().copied());
            initial.extend_from_slice(guess.pressure_pa);
            tetra_sparse::solve_with_initial(
                &matrix,
                &rhs,
                self.options.sparse,
                Some(&initial),
                cancelled,
            )?
        } else {
            tetra_sparse::solve(&matrix, &rhs, self.options.sparse, cancelled)?
        };
        let residual = matrix.residual(&solution.values, &rhs, cancelled)?;
        if residual > self.options.maximum_relative_algebraic_residual {
            return Err(Error::Numerical("P2 algebraic residual"));
        }
        let velocity = (0..nv)
            .map(|i| {
                [
                    solution.values[3 * i],
                    solution.values[3 * i + 1],
                    solution.values[3 * i + 2],
                ]
            })
            .collect::<Vec<_>>();
        let pressure = solution.values[3 * nv..].to_vec();
        let (flux, flux_tolerance) = if self.traction_faces.is_empty() {
            (data.flux, data.flux_tolerance)
        } else {
            let mut sum = 0.;
            let mut absolute = 0.;
            for (i, face) in self.mesh.boundary_faces().iter().enumerate() {
                if i % 4096 == 0 {
                    cancel(cancelled)?;
                }
                let v = face.vertices();
                let mut q = 0.;
                for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                    let edge = *self
                        .edges
                        .get(&key(v[a], v[b]))
                        .ok_or(Error::InvalidInput("P2 boundary edge"))?;
                    q += velocity[edge]
                        .iter()
                        .zip(face.outward_normal())
                        .map(|(u, n)| u * n)
                        .sum::<f64>()
                        * face.area_m2()
                        / 3.;
                }
                sum += q;
                absolute += q.abs();
            }
            (
                sum,
                self.options.absolute_boundary_flux_tolerance_m3_s
                    + self.options.relative_boundary_flux_tolerance * absolute,
            )
        };
        if !flux.is_finite() || !flux_tolerance.is_finite() {
            return Err(Error::Numerical("P2 solved boundary flux"));
        }
        if flux.abs() > flux_tolerance {
            return Err(Error::Numerical("P2 solved boundary flux"));
        }
        let mut weak = vec![0.; np];
        for (ci, (element, geom)) in self
            .elements
            .iter()
            .zip(self.mesh.cell_geometry())
            .enumerate()
        {
            if ci % 128 == 0 {
                cancel(cancelled)?;
            }
            for q in data.quadrature {
                let mut div = 0.;
                for (i, &node) in element.nodes.iter().enumerate() {
                    for a in 0..4 {
                        div += q.derivative[i][a]
                            * velocity[node]
                                .iter()
                                .zip(geom.basis_gradients_per_meter()[a])
                                .map(|(u, g)| u * g)
                                .sum::<f64>();
                    }
                }
                let weight = q.weight * 6. * geom.volume_m3();
                for (i, &v) in element.vertices.iter().enumerate() {
                    weak[v as usize] += weight * q.lambda[i] * div;
                }
            }
        }
        if velocity
            .iter()
            .flatten()
            .chain(&pressure)
            .chain(&weak)
            .any(|v| !v.is_finite())
        {
            return Err(Error::Numerical("P2 solution"));
        }
        if let Some(limits) = self.options.weak_continuity {
            let (rows, scales) = self.weak_continuity_rows(&velocity, cancelled)?;
            // Without natural traction, the gauge replaces this row in the
            // mixed linear system; every other pressure row remains.
            let gauge_row = self.traction_faces.is_empty().then_some(self.gauge);
            check_weak_continuity(&rows, &scales, limits, gauge_row)?;
        }
        cancel(cancelled)?;
        let state = State {
            model: self,
            velocity,
            pressure,
            momentum_residual_n: None,
            time_s: if data.steady {
                data.old.time_s
            } else {
                data.old.time_s + data.dt
            },
        };
        let diag = Diagnostics {
            relative_algebraic_residual: residual,
            maximum_weak_divergence_m3_s: weak.iter().fold(0f64, |a, v| a.max(v.abs())),
            boundary_flux_m3_s: flux,
            boundary_flux_tolerance_m3_s: flux_tolerance,
            nonlinear_defect_n: 0.,
            nonlinear_scale_n: 0.,
            solves: 1,
            sparse_iterations: solution.iterations,
            dense_fallback_solves: usize::from(solution.dense_fallback),
            newton_line_search_backtracks: 0,
            newton_picard_fallbacks: 0,
            sparse_work: solution.coefficient_visits,
        };
        Ok((state, diag))
    }
    fn defect(
        &self,
        adv: &[[f64; 3]],
        velocity: &[[f64; 3]],
        mesh_velocity: Option<&[[f64; 3]]>,
        mapping: &[usize],
        quadrature: &[Quad],
        cancelled: &impl Fn() -> bool,
    ) -> Result<(f64, f64)> {
        let mut defect = vec![[0.; 3]; self.nodes.len()];
        let mut scale = vec![[0.; 3]; self.nodes.len()];
        for (ci, (e, geom)) in self
            .elements
            .iter()
            .zip(self.mesh.cell_geometry())
            .enumerate()
        {
            if ci % 64 == 0 {
                cancel(cancelled)?;
            }
            for q in quadrature {
                let mut diff = [0.; 3];
                let mut u = [0.; 3];
                let mut gradient = [[0.; 3]; 3];
                for (i, &node) in e.nodes.iter().enumerate() {
                    for k in 0..3 {
                        diff[k] += q.shape[i] * (velocity[node][k] - adv[node][k]);
                        u[k] += q.shape[i] * velocity[node][k];
                        for a in 0..4 {
                            for (g, &basis_gradient) in gradient[k]
                                .iter_mut()
                                .zip(geom.basis_gradients_per_meter()[a].iter())
                            {
                                *g += velocity[node][k] * q.derivative[i][a] * basis_gradient;
                            }
                        }
                    }
                }
                let weight = q.weight * 6. * geom.volume_m3() * self.options.density_kg_m3;
                for (i, &node) in e.nodes.iter().enumerate() {
                    if mapping[node] != usize::MAX {
                        continue;
                    }
                    for (k, grad) in gradient.iter().enumerate() {
                        let d = grad.iter().zip(diff).map(|(a, b)| a * b).sum::<f64>();
                        let s = grad.iter().zip(u).map(|(a, b)| a * b).sum::<f64>();
                        defect[node][k] += weight * q.shape[i] * d;
                        scale[node][k] += (weight * q.shape[i] * s).abs();
                    }
                }
            }
        }
        for (j, &face_index) in self.kinetic_pressure_faces.iter().enumerate() {
            if j % 4096 == 0 {
                cancel(cancelled)?;
            }
            let face = &self.mesh.boundary_faces()[face_index];
            let nodes = self.boundary_face_velocity_nodes(face_index)?;
            let normal = face.outward_normal();
            for (shape, weight) in kinetic_face_quadrature() {
                let mut u = [0.; 3];
                let mut a = [0.; 3];
                for (i, &node) in nodes.iter().enumerate() {
                    for k in 0..3 {
                        u[k] += shape[i] * velocity[node][k];
                        a[k] += shape[i] * adv[node][k];
                    }
                }
                let difference = u.iter().zip(a).map(|(u, a)| u * (u - a)).sum::<f64>();
                let speed2 = u.iter().map(|x| x * x).sum::<f64>();
                let factor = 0.5 * self.options.density_kg_m3 * face.area_m2() * weight;
                for (i, &node) in nodes.iter().enumerate() {
                    if mapping[node] != usize::MAX {
                        continue;
                    }
                    for (k, &component) in normal.iter().enumerate() {
                        defect[node][k] -= factor * shape[i] * difference * component;
                        scale[node][k] += (factor * shape[i] * speed2 * component).abs();
                    }
                }
            }
        }
        for (j, &face_index) in self.backflow_faces.iter().enumerate() {
            if j % 4096 == 0 {
                cancel(cancelled)?;
            }
            let face = &self.mesh.boundary_faces()[face_index];
            let nodes = self.boundary_face_velocity_nodes(face_index)?;
            let normal = face.outward_normal();
            for (shape, weight) in kinetic_face_quadrature() {
                let mut current = [0.; 3];
                let mut guess = [0.; 3];
                for (i, &node) in nodes.iter().enumerate() {
                    for k in 0..3 {
                        let mesh = mesh_velocity.map_or(0., |values| values[node][k]);
                        current[k] += shape[i] * (velocity[node][k] - mesh);
                        guess[k] += shape[i] * (adv[node][k] - mesh);
                    }
                }
                let beta_rho = self.backflow_coefficient * self.options.density_kg_m3;
                let current_gamma = beta_rho
                    * (-current.iter().zip(normal).map(|(a, b)| a * b).sum::<f64>()).max(0.);
                let guess_gamma =
                    beta_rho * (-guess.iter().zip(normal).map(|(a, b)| a * b).sum::<f64>()).max(0.);
                let factor = face.area_m2() * weight;
                for (i, &node) in nodes.iter().enumerate() {
                    if mapping[node] != usize::MAX {
                        continue;
                    }
                    for k in 0..3 {
                        defect[node][k] +=
                            factor * shape[i] * (current_gamma - guess_gamma) * current[k];
                        scale[node][k] += (factor * shape[i] * current_gamma * current[k]).abs();
                    }
                }
            }
        }
        let d = defect.iter().flatten().fold(0f64, |a, v| a.max(v.abs()));
        let s = scale.iter().flatten().fold(0f64, |a, v| a.max(*v));
        if !d.is_finite() || !s.is_finite() {
            return Err(Error::Numerical("P2 nonlinear defect"));
        }
        Ok((d, s))
    }
}

#[cfg(test)]
mod traction_tests {
    use super::{
        BoundaryTraction, Model, Options, WeakContinuityLimits, backflow_linearization,
        check_weak_continuity, convection_newton_extra, kinetic_face_quadrature,
        kinetic_pressure_linearization, newton_line_search, quadrature, weak_continuity_rows,
    };
    use hemo_core::Error;
    use hemo_geom::{Point3, volume::TetrahedralMesh};

    #[test]
    fn analytic_weak_continuity_integrates_p2_and_checks_all_active_rows() {
        let mesh = TetrahedralMesh::new(
            vec![
                Point3::new(0., 0., 0.),
                Point3::new(1., 0., 0.),
                Point3::new(0., 1., 0.),
                Point3::new(0., 0., 1.),
            ],
            vec![[0, 1, 2, 3]],
            Default::default(),
            || false,
        )
        .unwrap();
        let model = Model::new(&mesh, 0, Options::default(), || false).unwrap();
        let linear: Vec<_> = model.nodes_m().iter().map(|p| [p.x, p.y, p.z]).collect();
        let (rows, scale) =
            weak_continuity_rows(&mesh, &model.elements, &linear, &|| false).unwrap();
        assert!(rows.iter().all(|r| (r - 0.125).abs() < 1e-15));
        assert_eq!(
            model.weak_continuity_rows(&linear, || false).unwrap(),
            (rows.clone(), scale.clone())
        );
        assert!(matches!(
            model.weak_continuity_rows(&linear[..linear.len() - 1], || false),
            Err(Error::InvalidInput("P2 continuity velocity"))
        ));
        let mut invalid_velocity = linear.clone();
        invalid_velocity[0][0] = f64::NAN;
        assert!(matches!(
            model.weak_continuity_rows(&invalid_velocity, || false),
            Err(Error::InvalidInput("P2 continuity velocity"))
        ));
        let limits = WeakContinuityLimits {
            absolute_m3_s: 1e-10,
            relative: 1e-7,
        };
        assert!(matches!(
            check_weak_continuity(&rows, &scale, limits, None),
            Err(Error::Numerical("P2 weak continuity acceptance"))
        ));
        let divergence_free: Vec<_> = model.nodes_m().iter().map(|p| [p.x, -p.y, 2.]).collect();
        let (rows, scale) =
            weak_continuity_rows(&mesh, &model.elements, &divergence_free, &|| false).unwrap();
        check_weak_continuity(&rows, &scale, limits, None).unwrap();
        let arbitrary: Vec<_> = (0..model.nodes_m().len())
            .map(|i| {
                let x = i as f64 + 1.;
                [x.sin(), (2. * x).cos(), x / 7.]
            })
            .collect();
        let (analytic, _) =
            weak_continuity_rows(&mesh, &model.elements, &arbitrary, &|| false).unwrap();
        let mut integrated = [0.; 4];
        let geometry = &mesh.cell_geometry()[0];
        for q in quadrature() {
            let mut divergence = 0.;
            for (i, &node) in model.elements[0].nodes.iter().enumerate() {
                for a in 0..4 {
                    divergence += q.derivative[i][a]
                        * arbitrary[node]
                            .iter()
                            .zip(geometry.basis_gradients_per_meter()[a])
                            .map(|(u, g)| u * g)
                            .sum::<f64>();
                }
            }
            for (row, value) in integrated.iter_mut().enumerate() {
                *value += q.weight * 6. * geometry.volume_m3() * q.lambda[row] * divergence;
            }
        }
        assert!(
            analytic
                .iter()
                .zip(integrated)
                .all(|(a, b)| (a - b).abs() < 1e-14)
        );
        let one_bad = [1e-4, 0., 0., 0.];
        assert!(check_weak_continuity(&one_bad, &[0.; 4], limits, None).is_err());
        check_weak_continuity(&one_bad, &[0.; 4], limits, Some(0)).unwrap();
        assert!(matches!(
            weak_continuity_rows(&mesh, &model.elements, &linear, &|| true),
            Err(Error::Cancelled)
        ));
        for bad in [
            WeakContinuityLimits {
                absolute_m3_s: 0.,
                relative: 0.,
            },
            WeakContinuityLimits {
                absolute_m3_s: f64::NAN,
                relative: 1.,
            },
            WeakContinuityLimits {
                absolute_m3_s: 1.,
                relative: -1.,
            },
        ] {
            assert!(matches!(
                Model::new(
                    &mesh,
                    0,
                    Options {
                        weak_continuity: Some(bad),
                        ..Default::default()
                    },
                    || false
                ),
                Err(Error::InvalidInput("P2 parameters"))
            ));
        }
    }

    #[test]
    fn backflow_tangent_and_picard_offset_match_ale_residual() {
        let beta_rho = 0.2;
        for normal in [[1., 0., 0.], [0.6, 0.8, 0.]] {
            let residual = |r: [f64; 3]| {
                let gamma =
                    beta_rho * (-r.iter().zip(normal).map(|(a, b)| a * b).sum::<f64>()).max(0.);
                r.map(|x| gamma * x)
            };
            for relative in [[-2., 0.5, 1.], [2., 0.5, 1.], [-0.1, -0.7, 0.4]] {
                for newton in [false, true] {
                    let (jacobian, offset) =
                        backflow_linearization(relative, normal, beta_rho, newton);
                    let expected = residual(relative);
                    for k in 0..3 {
                        let linear = (0..3)
                            .map(|axis| jacobian[k][axis] * relative[axis])
                            .sum::<f64>()
                            - offset[k];
                        assert!((linear - expected[k]).abs() < 1e-14);
                    }
                    if newton {
                        for axis in 0..3 {
                            let mut plus = relative;
                            let mut minus = relative;
                            plus[axis] += 1e-6;
                            minus[axis] -= 1e-6;
                            let fp = residual(plus);
                            let fm = residual(minus);
                            for k in 0..3 {
                                assert!(((fp[k] - fm[k]) / 2e-6 - jacobian[k][axis]).abs() < 1e-10);
                            }
                        }
                    }
                }
            }
        }
        // Fluid velocity 1 with mesh velocity 3 gives relative inflow -2.
        let normal = [1., 0., 0.];
        let (jacobian, _) = backflow_linearization([1. - 3., 0., 0.], normal, beta_rho, false);
        assert!((jacobian[0][0] - 0.4).abs() < 1e-14);
        let (outflow, _) = backflow_linearization([2., 1., 0.], normal, beta_rho, true);
        assert_eq!(outflow, [[0.; 3]; 3]);
    }

    #[test]
    fn kinetic_boundary_quadrature_and_newton_tangent_are_consistent() {
        let q = kinetic_face_quadrature();
        let sum: f64 = q.iter().map(|(_, w)| w).sum();
        assert!((sum - 1.).abs() < 1e-14);
        for i in 0..6 {
            let integral: f64 = q.iter().map(|(shape, w)| shape[i] * w).sum();
            let expected = if i < 3 { 0. } else { 1. / 3. };
            assert!((integral - expected).abs() < 1e-14);
        }
        let old = [0.2, -0.4, 0.6];
        let endpoint = [0.7, 0.1, -0.3];
        for theta in [0.5, 1.] {
            let guess: [f64; 3] =
                std::array::from_fn(|k| theta * endpoint[k] + (1. - theta) * old[k]);
            let speed2: f64 = guess.iter().map(|x| x * x).sum();
            for newton in [false, true] {
                let (coefficient, offset) =
                    kinetic_pressure_linearization(guess, old, theta, newton);
                let linear_at_guess = -coefficient
                    * theta
                    * guess.iter().zip(endpoint).map(|(a, b)| a * b).sum::<f64>()
                    - offset;
                assert!((linear_at_guess + 0.5 * speed2).abs() < 1e-14);
                if newton {
                    for axis in 0..3 {
                        let evaluate = |delta: f64| {
                            let mut u = guess;
                            u[axis] += theta * delta;
                            -0.5 * u.iter().map(|x| x * x).sum::<f64>()
                        };
                        let h = 1e-6;
                        let derivative = (evaluate(h) - evaluate(-h)) / (2. * h);
                        assert!((derivative + theta * guess[axis]).abs() < 1e-10);
                    }
                }
            }
        }
    }
    #[test]
    fn newton_search_requires_descent_and_propagates_errors() {
        let mut visited = Vec::new();
        let (step, rejected) = newton_line_search(1., 1., |alpha| {
            visited.push(alpha);
            Ok((alpha, if alpha > 0.5 { 2. } else { 0.5 }))
        })
        .unwrap();
        assert_eq!(visited, [1., 0.5]);
        assert_eq!(step, 0.5);
        assert_eq!(rejected, 1);
        let mut calls = 0;
        let result = newton_line_search::<()>(1., 1., |_| {
            calls += 1;
            Ok(((), 1.))
        });
        assert!(matches!(
            result,
            Err(Error::Numerical("P2 Newton line search"))
        ));
        assert_eq!(calls, 16);
        let result = newton_line_search::<()>(1., 1., |_| Err(Error::Cancelled));
        assert!(matches!(result, Err(Error::Cancelled)));
        let result = newton_line_search::<()>(1., 1., |_| Ok(((), f64::NAN)));
        assert!(matches!(
            result,
            Err(Error::Numerical("P2 Newton line search residual"))
        ));
    }
    #[test]
    fn newton_convection_tangent_matches_directional_differences() {
        let shape_i = 0.17;
        let shape_j = 0.23;
        let rho_weight = 1.7;
        let stage = [0.8, -0.3, 0.4];
        let mesh_velocity = [0.1, -0.2, 0.05];
        let gradient = [[0.2, 0.3, -0.4], [-0.5, 0.1, 0.2], [0.7, -0.6, 0.3]];
        let trial_gradient = [0.4, -0.2, 0.5];
        for theta in [0.5, 1.] {
            let extra = convection_newton_extra(rho_weight * shape_i * shape_j * theta, &gradient);
            let advector: [f64; 3] = std::array::from_fn(|k| stage[k] - mesh_velocity[k]);
            let base = rho_weight
                * shape_i
                * theta
                * (0..3).map(|k| advector[k] * trial_gradient[k]).sum::<f64>();
            for axis in 0..3 {
                let evaluate = |delta: f64| -> [f64; 3] {
                    let mut a = advector;
                    a[axis] += theta * shape_j * delta;
                    let mut g = gradient;
                    for (i, &d) in trial_gradient.iter().enumerate() {
                        g[axis][i] += theta * delta * d;
                    }
                    std::array::from_fn(|k| {
                        rho_weight * shape_i * (0..3).map(|i| a[i] * g[k][i]).sum::<f64>()
                    })
                };
                let plus = evaluate(1e-6);
                let minus = evaluate(-1e-6);
                for k in 0..3 {
                    let observed = (plus[k] - minus[k]) / 2e-6;
                    let expected = extra[k][axis] + if k == axis { base } else { 0. };
                    assert!(
                        (observed - expected).abs() < 1e-10,
                        "theta={theta} k={k} axis={axis}"
                    );
                }
            }
        }
    }
    #[test]
    fn quadratic_traction_load_matches_independent_degree_four_quadrature() {
        let traction = [[
            [1., -2., 3.],
            [4., 1., -3.],
            [-2., 5., 1.],
            [8., 0., 2.],
            [3., -1., 4.],
            [-5., 2., 7.],
        ]];
        let area = 0.7;
        let analytic = BoundaryTraction::Quadratic(&traction).nodal_load(0, area);
        let a = 0.445948490915965;
        let b = 0.108103018168070;
        let c = 0.091576213509771;
        let d = 0.816847572980459;
        let points = [
            ([a, a, b], 0.223381589678011),
            ([a, b, a], 0.223381589678011),
            ([b, a, a], 0.223381589678011),
            ([c, c, d], 0.109951743655322),
            ([c, d, c], 0.109951743655322),
            ([d, c, c], 0.109951743655322),
        ];
        let mut integrated = [[0.; 3]; 6];
        for ([x, y, z], weight) in points {
            let n = [
                x * (2. * x - 1.),
                y * (2. * y - 1.),
                z * (2. * z - 1.),
                4. * x * y,
                4. * x * z,
                4. * y * z,
            ];
            let value: [f64; 3] =
                std::array::from_fn(|k| (0..6).map(|j| n[j] * traction[0][j][k]).sum());
            for i in 0..6 {
                for (k, &v) in value.iter().enumerate() {
                    integrated[i][k] += area * weight * n[i] * v;
                }
            }
        }
        for (a, b) in analytic.iter().flatten().zip(integrated.iter().flatten()) {
            assert!((a - b).abs() < 1e-14, "{a} != {b}");
        }
    }
}
