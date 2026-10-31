//! Stationary flow / static solid initialization for experimental P2 FSI.
//!
//! Piecewise-constant port pressures and a P2 nodal body-force density drive
//! stationary Stokes or Navier–Stokes flow on each candidate geometry. The
//! solid is a fixed-reference, small-strain elastic body. This is not
//! physiological validation or a guarantee that the connected 0D–1D circuit
//! is in steady state.

use std::{collections::HashSet, ptr};

use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;
use hemo_mechanics::dynamics::{DynamicBody, State as SolidState};
use hemo_solver_3d::{
    tetra_ale::Kinematics,
    tetra_harmonic,
    tetra_p2::{
        BoundaryTraction, Diagnostics as FluidDiagnostics, Inputs as FluidInputs, Model,
        State as FluidState, ViscousForm,
    },
    tetra_stokes::NonlinearOptions,
};

use crate::{
    surface_motion::SurfaceMotion,
    surface_overlap::{CoplanarMortar, ObjectiveMortar},
    tetra_p2_hydrostatic,
};
use tetra_p2_hydrostatic::InitializerInterface;
pub use tetra_p2_hydrostatic::MortarInitializationOptions;

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub fixed_point: tetra_p2_hydrostatic::Options,
    pub fluid_mode: FluidMode,
    /// Admitted sparse coefficient visits across all steady fluid solves.
    pub maximum_total_sparse_work: u64,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            fixed_point: Default::default(),
            fluid_mode: FluidMode::Stokes,
            maximum_total_sparse_work: 50_000_000_000,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub enum FluidMode {
    Stokes,
    NavierStokes(NonlinearOptions),
}

#[derive(Clone, Copy)]
pub struct Inputs<'a> {
    pub face_pressures_pa: &'a [f64],
    /// Additional world-frame traction at six P2 nodes per selected face,
    /// following the reference model's traction-face and node order.
    pub port_traction_offsets_pa: Option<&'a [[[f64; 3]; 6]]>,
    pub fluid_body_force_n_m3: &'a [[f64; 3]],
    pub external_solid_force_n: &'a [[f64; 3]],
}

/// Owned fluid configuration and stationary solid state. Rebuild a model on
/// `fluid_mesh()` and use `fluid_state()` to recover its initial fluid state.
pub struct Equilibrium<'body, 'mesh> {
    fluid_mesh: TetrahedralMesh,
    solid: SolidState<'body, 'mesh>,
    velocity: Vec<[f64; 3]>,
    pressure: Vec<f64>,
    residual: Vec<[f64; 3]>,
    interface_force: Vec<[f64; 3]>,
    face_pressures: Vec<f64>,
    port_traction_offsets: Option<Vec<[[f64; 3]; 6]>>,
    fluid_body_force: Vec<[f64; 3]>,
    external_solid_force: Vec<[f64; 3]>,
    traction_faces: Vec<usize>,
    kinetic_pressure_faces: Vec<usize>,
    viscosity: f64,
    viscous_form: ViscousForm,
    nonlinear_density: Option<f64>,
    iterations: usize,
    maximum_displacement_update: f64,
    maximum_free_force_residual: f64,
    minimum_fluid_jacobian_ratio: f64,
    minimum_solid_jacobian_ratio: f64,
    sparse_work: u64,
    fluid_diagnostics: FluidDiagnostics,
}
impl Equilibrium<'_, '_> {
    pub fn fluid_mesh(&self) -> &TetrahedralMesh {
        &self.fluid_mesh
    }
    pub fn solid(&self) -> &SolidState<'_, '_> {
        &self.solid
    }
    pub fn interface_force_n(&self) -> &[[f64; 3]] {
        &self.interface_force
    }
    pub fn face_pressures_pa(&self) -> &[f64] {
        &self.face_pressures
    }
    pub fn port_traction_offsets_pa(&self) -> Option<&[[[f64; 3]; 6]]> {
        self.port_traction_offsets.as_deref()
    }
    pub fn fluid_body_force_n_m3(&self) -> &[[f64; 3]] {
        &self.fluid_body_force
    }
    pub fn external_solid_force_n(&self) -> &[[f64; 3]] {
        &self.external_solid_force
    }
    pub fn iterations(&self) -> usize {
        self.iterations
    }
    pub fn maximum_displacement_update_m(&self) -> f64 {
        self.maximum_displacement_update
    }
    pub fn maximum_free_force_residual_n(&self) -> f64 {
        self.maximum_free_force_residual
    }
    pub fn minimum_fluid_jacobian_ratio(&self) -> f64 {
        self.minimum_fluid_jacobian_ratio
    }
    pub fn minimum_solid_jacobian_ratio(&self) -> f64 {
        self.minimum_solid_jacobian_ratio
    }
    pub fn sparse_work(&self) -> u64 {
        self.sparse_work
    }
    pub fn fluid_diagnostics(&self) -> FluidDiagnostics {
        self.fluid_diagnostics
    }

    /// Recover the initial fluid state on this exact returned geometry. Its
    /// viscosity, viscous form and traction-face order must match the original model;
    /// a Navier–Stokes state also requires the same density.
    pub fn fluid_state<'a, 'm>(&self, model: &'a Model<'m>) -> Result<FluidState<'a, 'm>> {
        if !ptr::eq(model.mesh(), &self.fluid_mesh)
            || model.traction_faces() != self.traction_faces
            || model.kinetic_pressure_faces() != self.kinetic_pressure_faces
            || model.dynamic_viscosity_pa_s().to_bits() != self.viscosity.to_bits()
            || model.options().viscous_form != self.viscous_form
            || self
                .nonlinear_density
                .is_some_and(|rho| model.density_kg_m3().to_bits() != rho.to_bits())
        {
            return Err(Error::InvalidInput("steady FSI fluid model mismatch"));
        }
        model.initialize_with_momentum_residual(&self.velocity, &self.pressure, &self.residual, 0.)
    }
}

fn check_cancel(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

/// Find a stationary fluid / static-solid configuration by fixed-point
/// iteration. Port pressures follow the reference model's traction-face order
/// and prescribe natural traction `-p*n` plus optional P2 nodal offsets;
/// they do not prescribe the pointwise fluid pressure trace. Offsets are
/// world-frame vectors carried by face/node identity as the mesh deforms.
/// Body-force values follow reference P2 node order and are carried by node
/// identity to the current mesh; they are not resampled from a spatial field.
/// Non-interface exterior fluid vertices remain at their reference positions,
/// except shared vertices owned by the interface. The caller must supply the
/// same initial pressures and forces when restarting the dynamic FSI solver.
///
/// Work admission bounds sparse, harmonic and structural work. Model and mesh
/// construction, topology checks and memory are bounded by their component
/// limits but are not counted in those work budgets. Failed calls leave all
/// inputs unchanged.
pub fn initialize<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    reference_model: &Model<'_>,
    body: &'body DynamicBody<'mesh>,
    inputs: Inputs<'_>,
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<Equilibrium<'body, 'mesh>> {
    initialize_with_interface(
        InitializerInterface::Matching(interface),
        reference_model,
        body,
        inputs,
        options,
        cancelled,
    )
}

/// Initialize stationary flow and a static solid using a coplanar mortar.
pub fn initialize_mortar<'body, 'mesh>(
    interface: &CoplanarMortar<'_>,
    reference_model: &Model<'_>,
    body: &'body DynamicBody<'mesh>,
    inputs: Inputs<'_>,
    options: Options,
    mortar: MortarInitializationOptions,
    cancelled: impl Fn() -> bool,
) -> Result<Equilibrium<'body, 'mesh>> {
    initialize_with_interface(
        InitializerInterface::Mortar(interface, mortar),
        reference_model,
        body,
        inputs,
        options,
        cancelled,
    )
}

/// Initialize stationary flow and a static solid using the objective map and
/// its current-configuration force transpose.
pub fn initialize_objective<'body, 'mesh>(
    interface: &ObjectiveMortar<'_>,
    reference_model: &Model<'_>,
    body: &'body DynamicBody<'mesh>,
    inputs: Inputs<'_>,
    options: Options,
    mortar: MortarInitializationOptions,
    cancelled: impl Fn() -> bool,
) -> Result<Equilibrium<'body, 'mesh>> {
    initialize_with_interface(
        InitializerInterface::Objective(interface, mortar),
        reference_model,
        body,
        inputs,
        options,
        cancelled,
    )
}

fn initialize_with_interface<'body, 'mesh>(
    interface: InitializerInterface<'_, '_>,
    reference_model: &Model<'_>,
    body: &'body DynamicBody<'mesh>,
    inputs: Inputs<'_>,
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<Equilibrium<'body, 'mesh>> {
    check_cancel(&cancelled)?;
    let Inputs {
        face_pressures_pa,
        port_traction_offsets_pa,
        fluid_body_force_n_m3,
        external_solid_force_n,
    } = inputs;
    if !ptr::eq(interface.fluid_reference(), reference_model.mesh())
        || !ptr::eq(interface.structural_reference(), body.mesh())
        || reference_model.traction_faces().is_empty()
        || face_pressures_pa.len() != reference_model.traction_faces().len()
        || face_pressures_pa.iter().any(|v| !v.is_finite())
        || port_traction_offsets_pa.is_some_and(|v| {
            v.len() != reference_model.traction_faces().len()
                || v.iter().flatten().flatten().any(|x| !x.is_finite())
        })
        || fluid_body_force_n_m3.len() != reference_model.nodes_m().len()
        || fluid_body_force_n_m3
            .iter()
            .flatten()
            .any(|v| !v.is_finite())
        || external_solid_force_n.len() != body.mesh().vertices_m().len()
        || external_solid_force_n
            .iter()
            .flatten()
            .any(|v| !v.is_finite())
    {
        return Err(Error::InvalidInput(
            "steady FSI references, pressures, or forces",
        ));
    }
    let selected: HashSet<_> = reference_model.traction_faces().iter().copied().collect();
    for (index, face) in interface.fluid_faces().iter().enumerate() {
        if index % 1024 == 0 {
            check_cancel(&cancelled)?;
        }
        if selected.contains(face) {
            return Err(Error::InvalidInput(
                "steady FSI interface overlaps traction",
            ));
        }
    }
    let o = options.fixed_point;
    if !(1..=64).contains(&o.maximum_iterations)
        || !o.relaxation.is_finite()
        || !(0. ..=1.).contains(&o.relaxation)
        || o.relaxation == 0.
        || !o.absolute_displacement_tolerance_m.is_finite()
        || o.absolute_displacement_tolerance_m <= 0.
        || !o.relative_displacement_tolerance.is_finite()
        || !(0. ..=0.1).contains(&o.relative_displacement_tolerance)
        || !o.absolute_force_tolerance_n.is_finite()
        || o.absolute_force_tolerance_n <= 0.
        || !o.relative_force_tolerance.is_finite()
        || !(0. ..=0.1).contains(&o.relative_force_tolerance)
    {
        return Err(Error::InvalidInput("steady FSI iteration options"));
    }
    let count = o.maximum_iterations as u64;
    let structural = (body.maximum_step_cell_applications() as u64)
        .checked_mul(count)
        .ok_or(Error::ResourceLimit("steady FSI structural work"))?;
    let harmonic = (o.harmonic.maximum_cell_applications as u64)
        .checked_mul(count)
        .ok_or(Error::ResourceLimit("steady FSI harmonic work"))?;
    let fluid_solves = match options.fluid_mode {
        FluidMode::Stokes => 1,
        FluidMode::NavierStokes(config) if (1..=256).contains(&config.maximum_solves) => {
            config.maximum_solves as u64
        }
        FluidMode::NavierStokes(_) => {
            return Err(Error::InvalidInput("steady FSI nonlinear solves"));
        }
    };
    let sparse = (reference_model.options().sparse.maximum_work as u64)
        .checked_mul(fluid_solves)
        .ok_or(Error::ResourceLimit("steady FSI sparse work"))?
        .checked_mul(count)
        .ok_or(Error::ResourceLimit("steady FSI sparse work"))?;
    if structural > o.maximum_total_structural_cell_applications
        || harmonic > o.maximum_total_harmonic_cell_applications
        || sparse > options.maximum_total_sparse_work
    {
        return Err(Error::ResourceLimit("steady FSI admitted work"));
    }
    interface.admit_work(o.maximum_iterations)?;
    let fluid = reference_model.mesh();
    let solid = body.mesh();
    let zero_solid = vec![[0.; 3]; solid.vertices_m().len()];
    let zero_fluid = vec![[0.; 3]; fluid.vertices_m().len()];
    let mut displacement = zero_solid.clone();
    let mut sparse_work = 0u64;
    for iteration in 1..=o.maximum_iterations {
        check_cancel(&cancelled)?;
        let boundary =
            interface.boundary_displacement(&zero_solid, &displacement, &zero_fluid, &cancelled)?;
        let extension = tetra_harmonic::extend(fluid, &boundary, o.harmonic, &cancelled)?;
        // These unit-time paths validate geometry only; they are not a physical history.
        let fluid_motion =
            Kinematics::new(fluid, &extension.displacement_m, 1., o.ale, &cancelled)?;
        let solid_motion = Kinematics::new(solid, &displacement, 1., o.ale, &cancelled)?;
        let fluid_ratio = fluid_motion.minimum_jacobian_ratio();
        let solid_ratio = solid_motion.minimum_jacobian_ratio();
        let current = fluid_motion.into_endpoint_mesh();
        interface.check_geometry(&current, solid_motion.endpoint_mesh(), &cancelled)?;
        let model = Model::new(
            &current,
            reference_model.gauge_vertex(),
            reference_model.options(),
            &cancelled,
        )?
        .with_traction_faces(reference_model.traction_faces(), &cancelled)?
        .with_kinetic_pressure_faces(reference_model.kinetic_pressure_faces(), &cancelled)?;
        if port_traction_offsets_pa.is_some() {
            for (j, &face) in reference_model.traction_faces().iter().enumerate() {
                if j % 1024 == 0 {
                    check_cancel(&cancelled)?;
                }
                if reference_model.mesh().boundary_faces()[face].vertices()
                    != current.boundary_faces()[face].vertices()
                    || reference_model.boundary_face_velocity_nodes(face)?
                        != model.boundary_face_velocity_nodes(face)?
                {
                    return Err(Error::InvalidInput(
                        "steady FSI port traction node identity changed",
                    ));
                }
            }
        }
        let traction: Vec<_> = reference_model
            .traction_faces()
            .iter()
            .zip(face_pressures_pa)
            .map(|(&index, &pressure)| {
                current.boundary_faces()[index]
                    .outward_normal()
                    .map(|n| -pressure * n)
            })
            .collect();
        let quadratic = port_traction_offsets_pa.map(|offsets| {
            traction
                .iter()
                .zip(offsets)
                .map(|(base, face)| face.map(|v| std::array::from_fn(|axis| base[axis] + v[axis])))
                .collect::<Vec<_>>()
        });
        let boundary_traction = quadratic
            .as_ref()
            .map_or(BoundaryTraction::Constant(&traction), |values| {
                BoundaryTraction::Quadratic(values)
            });
        let wall = vec![[0.; 3]; model.boundary_nodes().len()];
        let fluid_inputs = FluidInputs {
            boundary_velocity: &wall,
            body_force: fluid_body_force_n_m3,
        };
        let steady = match options.fluid_mode {
            FluidMode::Stokes => model.steady_stokes_with_boundary_traction(
                fluid_inputs,
                boundary_traction,
                &cancelled,
            )?,
            FluidMode::NavierStokes(config) => model.steady_navier_stokes_with_boundary_traction(
                fluid_inputs,
                boundary_traction,
                config,
                &cancelled,
            )?,
        };
        sparse_work = sparse_work
            .checked_add(steady.diagnostics().sparse_work as u64)
            .ok_or(Error::ResourceLimit("steady FSI sparse work"))?;
        let momentum = steady
            .state()
            .momentum_residual_n()
            .ok_or(Error::InvalidInput("P2 momentum residual required"))?;
        let reaction = interface.reactions(&model, momentum, &displacement, &cancelled)?;
        let mut force = reaction.clone();
        for (force, external) in force.iter_mut().zip(external_solid_force_n) {
            for (a, b) in force.iter_mut().zip(external) {
                *a += b;
            }
        }
        if force.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("steady FSI solid load overflow"));
        }
        let state = body.initial_state(&displacement, &zero_solid, &force, &cancelled)?;
        let mut force_residual = 0f64;
        for (acceleration, mass) in state.acceleration_m_s2().iter().zip(body.lumped_mass_kg()) {
            for &v in acceleration {
                force_residual = force_residual.max((v * mass).abs());
            }
        }
        let force_scale = body.maximum_free_force_n(&force, &cancelled)?;
        let solved = body.static_equilibrium(&force, &cancelled)?;
        let mut difference = 0f64;
        let mut scale = 0f64;
        for (candidate, old) in solved.displacement_m.iter().zip(&displacement) {
            for (&a, &b) in candidate.iter().zip(old) {
                difference = difference.max((a - b).abs());
                scale = scale.max(a.abs()).max(b.abs());
            }
        }
        let displacement_limit = o
            .absolute_displacement_tolerance_m
            .max(o.relative_displacement_tolerance * scale);
        let force_limit = o
            .absolute_force_tolerance_n
            .max(o.relative_force_tolerance * force_scale);
        if !difference.is_finite()
            || !force_residual.is_finite()
            || !displacement_limit.is_finite()
            || !force_limit.is_finite()
        {
            return Err(Error::Numerical("steady FSI convergence overflow"));
        }
        if difference <= displacement_limit && force_residual <= force_limit {
            let velocity = steady.state().velocity_m_s().to_vec();
            let pressure = steady.state().pressure_pa().to_vec();
            let residual = steady
                .state()
                .momentum_residual_n()
                .ok_or(Error::Numerical("steady FSI missing momentum residual"))?
                .to_vec();
            let fluid_diagnostics = steady.diagnostics();
            check_cancel(&cancelled)?;
            return Ok(Equilibrium {
                fluid_mesh: current,
                solid: state,
                velocity,
                pressure,
                residual,
                interface_force: reaction,
                face_pressures: face_pressures_pa.to_vec(),
                port_traction_offsets: port_traction_offsets_pa.map(|v| v.to_vec()),
                fluid_body_force: fluid_body_force_n_m3.to_vec(),
                external_solid_force: external_solid_force_n.to_vec(),
                traction_faces: reference_model.traction_faces().to_vec(),
                kinetic_pressure_faces: reference_model.kinetic_pressure_faces().to_vec(),
                viscosity: reference_model.dynamic_viscosity_pa_s(),
                viscous_form: reference_model.options().viscous_form,
                nonlinear_density: match options.fluid_mode {
                    FluidMode::Stokes => None,
                    FluidMode::NavierStokes(_) => Some(reference_model.density_kg_m3()),
                },
                iterations: iteration,
                maximum_displacement_update: difference,
                maximum_free_force_residual: force_residual,
                minimum_fluid_jacobian_ratio: fluid_ratio,
                minimum_solid_jacobian_ratio: solid_ratio,
                sparse_work,
                fluid_diagnostics,
            });
        }
        for (current, candidate) in displacement.iter_mut().zip(&solved.displacement_m) {
            for (a, &b) in current.iter_mut().zip(candidate) {
                *a += o.relaxation * (b - *a);
            }
        }
    }
    Err(Error::Numerical(
        "steady FSI initialization did not converge",
    ))
}
