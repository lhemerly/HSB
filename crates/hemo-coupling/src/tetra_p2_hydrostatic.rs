//! Bounded hydrostatic initialization for the experimental P2 FSI path.
//!
//! The fluid has zero velocity and body force, with the same constant
//! pressure on all natural-traction faces. Separate initializers support the
//! fixed-reference small-strain model and the finite-strain model, with an
//! optional constant external nodal force. This is not
//! an initializer for a nonuniform pressure, nonzero flow, or a general FSI
//! equilibrium. The caller identifies all interface and traction faces.
//! As in `SurfaceMotion::p2_reactions`, the interface owns the full reaction
//! at shared constrained nodes, including adjacent non-interface walls.

mod hyperelastic;
pub use hyperelastic::{
    HyperelasticEquilibrium, initialize_hyperelastic, initialize_hyperelastic_mortar,
    initialize_hyperelastic_objective,
};

use std::{collections::HashSet, ptr};

use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;
use hemo_mechanics::dynamics::{DynamicBody, State as SolidState};
use hemo_solver_3d::{
    tetra_ale::{Kinematics, Limits as AleLimits},
    tetra_harmonic,
    tetra_p2::{Model, State as FluidState},
};

use crate::{
    surface_motion::SurfaceMotion,
    surface_overlap::{CoplanarMortar, ObjectiveMortar},
};

/// Explicit geometry limits and conservative work reservation for a mortar
/// initializer. Construction, model setup and vector operations are excluded.
#[derive(Clone, Copy, Debug)]
pub struct MortarInitializationOptions {
    pub maximum_gap_m: f64,
    pub minimum_opposition_cos: f64,
    pub maximum_total_mortar_work: u64,
}

/// Worst-case face/sample visits reserved for one fixed-point initialization.
/// Each iteration maps displacement, checks geometry and performs the two
/// reaction transfers. This is an admission bound, not measured work.
pub fn mortar_work_bound(interface: &CoplanarMortar<'_>, maximum_iterations: usize) -> Result<u64> {
    if !(1..=64).contains(&maximum_iterations) {
        return Err(Error::InvalidInput("FSI initialization iteration limit"));
    }
    let work = u64::try_from(interface.options().maximum_work)
        .map_err(|_| Error::ResourceLimit("FSI initialization mortar work"))?;
    work.checked_mul(4)
        .and_then(|n| n.checked_mul(maximum_iterations as u64))
        .ok_or(Error::ResourceLimit("FSI initialization mortar work"))
}

/// Worst-case objective face/sample visits across a fixed-point initialization.
/// Each iteration builds the objective map twice, measures geometry, condenses
/// P2 reactions and applies the objective force transpose. Construction and
/// vector operations are excluded, as in [`mortar_work_bound`].
pub fn objective_mortar_work_bound(
    interface: &ObjectiveMortar<'_>,
    maximum_iterations: usize,
) -> Result<u64> {
    if !(1..=64).contains(&maximum_iterations) {
        return Err(Error::InvalidInput("FSI initialization iteration limit"));
    }
    let work = u64::try_from(interface.base().options().maximum_work)
        .map_err(|_| Error::ResourceLimit("FSI initialization mortar work"))?;
    work.checked_mul(5)
        .and_then(|n| n.checked_mul(maximum_iterations as u64))
        .ok_or(Error::ResourceLimit("FSI initialization mortar work"))
}

#[derive(Clone, Copy)]
pub(crate) enum InitializerInterface<'a, 'm> {
    Matching(&'a SurfaceMotion<'m>),
    Mortar(&'a CoplanarMortar<'m>, MortarInitializationOptions),
    Objective(&'a ObjectiveMortar<'m>, MortarInitializationOptions),
}

impl InitializerInterface<'_, '_> {
    pub(crate) fn fluid_reference(&self) -> &TetrahedralMesh {
        match self {
            Self::Matching(i) => i.fluid_reference(),
            Self::Mortar(i, _) => i.overlap().transfer.fluid_mesh(),
            Self::Objective(i, _) => i.base().overlap().transfer.fluid_mesh(),
        }
    }
    pub(crate) fn structural_reference(&self) -> &TetrahedralMesh {
        match self {
            Self::Matching(i) => i.structural_reference(),
            Self::Mortar(i, _) => i.overlap().transfer.structural_mesh(),
            Self::Objective(i, _) => i.base().overlap().transfer.structural_mesh(),
        }
    }
    pub(crate) fn fluid_faces(&self) -> Vec<usize> {
        match self {
            Self::Matching(i) => i.faces().iter().map(|f| f.fluid_face).collect(),
            Self::Mortar(i, _) => i.fluid_faces().collect(),
            Self::Objective(i, _) => i.base().fluid_faces().collect(),
        }
    }
    pub(crate) fn admit_work(&self, iterations: usize) -> Result<()> {
        let (limits, bound) = match self {
            Self::Matching(_) => return Ok(()),
            Self::Mortar(i, limits) => (limits, mortar_work_bound(i, iterations)?),
            Self::Objective(i, limits) => (limits, objective_mortar_work_bound(i, iterations)?),
        };
        if !limits.maximum_gap_m.is_finite()
            || limits.maximum_gap_m < 0.
            || !limits.minimum_opposition_cos.is_finite()
            || !(0. ..=1.).contains(&limits.minimum_opposition_cos)
            || limits.minimum_opposition_cos == 0.
            || limits.maximum_total_mortar_work == 0
        {
            return Err(Error::InvalidInput("FSI initialization mortar options"));
        }
        if bound > limits.maximum_total_mortar_work {
            return Err(Error::ResourceLimit("FSI initialization mortar work"));
        }
        Ok(())
    }
    pub(crate) fn boundary_displacement(
        &self,
        zero_solid: &[[f64; 3]],
        displacement: &[[f64; 3]],
        zero_fluid: &[[f64; 3]],
        cancelled: &impl Fn() -> bool,
    ) -> Result<Vec<[f64; 3]>> {
        match self {
            Self::Matching(i) => i.boundary_increment(zero_solid, displacement, zero_fluid),
            Self::Mortar(i, _) => {
                let values = i.interpolate(displacement, cancelled)?.values;
                let mut boundary = zero_fluid.to_vec();
                for (j, &vertex) in i.fluid_vertices().iter().enumerate() {
                    if j % 4096 == 0 && cancelled() {
                        return Err(Error::Cancelled);
                    }
                    boundary[vertex] = values[j];
                }
                Ok(boundary)
            }
            Self::Objective(i, _) => {
                let state = i.state(displacement, cancelled)?;
                let mut boundary = zero_fluid.to_vec();
                for (j, &vertex) in i.fluid_vertices().iter().enumerate() {
                    if j % 4096 == 0 && cancelled() {
                        return Err(Error::Cancelled);
                    }
                    boundary[vertex] = state.displacement_m()[j];
                }
                Ok(boundary)
            }
        }
    }
    pub(crate) fn check_geometry(
        &self,
        fluid: &TetrahedralMesh,
        solid: &TetrahedralMesh,
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        match self {
            Self::Matching(i) => {
                i.traction_transfer(fluid, solid, cancelled)?;
                Ok(())
            }
            Self::Mortar(i, o) => i
                .measure_configuration(fluid, solid, cancelled)?
                .admit(o.maximum_gap_m, o.minimum_opposition_cos),
            Self::Objective(i, o) => i
                .base()
                .measure_configuration(fluid, solid, cancelled)?
                .admit(o.maximum_gap_m, o.minimum_opposition_cos),
        }
    }
    pub(crate) fn reactions(
        &self,
        model: &Model<'_>,
        residual: &[[f64; 3]],
        displacement: &[[f64; 3]],
        cancelled: &impl Fn() -> bool,
    ) -> Result<Vec<[f64; 3]>> {
        match self {
            Self::Matching(i) => Ok(i
                .p2_reactions_from_residual(model, residual, cancelled)?
                .structural_force_n),
            Self::Mortar(i, _) => {
                let reaction = i.condense_p2_reactions(model, residual, cancelled)?;
                Ok(i.distribute_forces(&reaction.vertex_forces_n, cancelled)?
                    .values)
            }
            Self::Objective(i, _) => {
                let reaction = i.base().condense_p2_reactions(model, residual, cancelled)?;
                Ok(i.state(displacement, cancelled)?
                    .distribute_forces(&reaction.vertex_forces_n, cancelled)?
                    .values)
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub maximum_iterations: usize,
    pub relaxation: f64,
    pub absolute_displacement_tolerance_m: f64,
    pub relative_displacement_tolerance: f64,
    pub absolute_force_tolerance_n: f64,
    pub relative_force_tolerance: f64,
    /// Conservative admitted cell applications for static solves and checks.
    pub maximum_total_structural_cell_applications: u64,
    /// Conservative admitted harmonic cell applications across iterations.
    pub maximum_total_harmonic_cell_applications: u64,
    pub harmonic: tetra_harmonic::Options,
    /// Checks linear paths from each reference mesh to its candidate shape.
    pub ale: AleLimits,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            maximum_iterations: 30,
            relaxation: 0.5,
            absolute_displacement_tolerance_m: 1e-10,
            relative_displacement_tolerance: 1e-6,
            absolute_force_tolerance_n: 1e-9,
            relative_force_tolerance: 1e-6,
            maximum_total_structural_cell_applications: 1_000_000_000,
            maximum_total_harmonic_cell_applications: 500_000_000,
            harmonic: Default::default(),
            ale: Default::default(),
        }
    }
}

/// Owned fluid geometry and a static solid state bound to the original body.
/// The fluid model must be rebuilt on `fluid_mesh` before calling `fluid_state`.
pub struct Equilibrium<'body, 'mesh> {
    fluid_mesh: TetrahedralMesh,
    solid: SolidState<'body, 'mesh>,
    fluid_momentum_residual_n: Vec<[f64; 3]>,
    interface_force_n: Vec<[f64; 3]>,
    pressure_pa: f64,
    iterations: usize,
    maximum_displacement_update_m: f64,
    maximum_free_force_residual_n: f64,
    minimum_fluid_jacobian_ratio: f64,
    minimum_solid_jacobian_ratio: f64,
    traction_faces: Vec<usize>,
    kinetic_pressure_faces: Vec<usize>,
}

impl Equilibrium<'_, '_> {
    pub fn fluid_mesh(&self) -> &TetrahedralMesh {
        &self.fluid_mesh
    }
    pub fn solid(&self) -> &SolidState<'_, '_> {
        &self.solid
    }
    pub fn fluid_momentum_residual_n(&self) -> &[[f64; 3]] {
        &self.fluid_momentum_residual_n
    }
    pub fn interface_force_n(&self) -> &[[f64; 3]] {
        &self.interface_force_n
    }
    pub fn pressure_pa(&self) -> f64 {
        self.pressure_pa
    }
    pub fn iterations(&self) -> usize {
        self.iterations
    }
    pub fn maximum_displacement_update_m(&self) -> f64 {
        self.maximum_displacement_update_m
    }
    pub fn maximum_free_force_residual_n(&self) -> f64 {
        self.maximum_free_force_residual_n
    }
    pub fn minimum_fluid_jacobian_ratio(&self) -> f64 {
        self.minimum_fluid_jacobian_ratio
    }
    pub fn minimum_solid_jacobian_ratio(&self) -> f64 {
        self.minimum_solid_jacobian_ratio
    }
    /// Construct the zero-velocity fluid state on this exact returned mesh.
    /// Traction-face order and membership must match the reference model.
    pub fn fluid_state<'a, 'm>(&self, model: &'a Model<'m>) -> Result<FluidState<'a, 'm>> {
        if !ptr::eq(model.mesh(), &self.fluid_mesh)
            || model.traction_faces() != self.traction_faces
            || model.kinetic_pressure_faces() != self.kinetic_pressure_faces
        {
            return Err(Error::InvalidInput("hydrostatic fluid model mismatch"));
        }
        let velocity = vec![[0.; 3]; model.nodes_m().len()];
        let pressure = vec![self.pressure_pa; model.mesh().vertices_m().len()];
        model.initialize_with_momentum_residual(
            &velocity,
            &pressure,
            &self.fluid_momentum_residual_n,
            0.,
        )
    }
}

fn check_cancel(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

fn pressure_residual(
    model: &Model<'_>,
    pressure_pa: f64,
    cancelled: &impl Fn() -> bool,
) -> Result<Vec<[f64; 3]>> {
    let selected: HashSet<_> = model.traction_faces().iter().copied().collect();
    let mut residual = vec![[0.; 3]; model.nodes_m().len()];
    for (index, face) in model.mesh().boundary_faces().iter().enumerate() {
        if index % 1024 == 0 {
            check_cancel(cancelled)?;
        }
        if selected.contains(&index) {
            continue;
        }
        let nodes = model.boundary_face_velocity_nodes(index)?;
        // For constant pressure, P2 vertex basis functions have zero mean on
        // the face; each edge basis integrates to one third of its area.
        for node in &nodes[3..] {
            for (component, normal) in residual[*node].iter_mut().zip(face.outward_normal()) {
                *component -= face.area_m2() * pressure_pa * normal / 3.;
            }
        }
    }
    if residual.iter().flatten().any(|v| !v.is_finite()) {
        return Err(Error::Numerical("hydrostatic pressure residual overflow"));
    }
    Ok(residual)
}

/// Find a hydrostatic fluid / static solid state from fixed reference meshes.
///
/// The reference fluid model must have natural-traction faces and share the
/// exact reference mesh used by `interface`; the body must similarly share
/// its structural reference mesh. The interface cannot overlap a traction
/// face. The external nodal solid load remains constant and must also be
/// supplied as the old load to a subsequent FSI step. Non-interface fluid
/// boundary vertices remain at their reference positions, except shared
/// vertices owned by the interface. All inputs remain unchanged on error.
///
/// Work admission bounds harmonic and structural cell applications; model
/// construction, mesh topology checks, and memory are separately bounded by
/// their component limits and are not counted as cell applications.
pub fn initialize<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    reference_model: &Model<'_>,
    body: &'body DynamicBody<'mesh>,
    pressure_pa: f64,
    external_solid_force_n: &[[f64; 3]],
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<Equilibrium<'body, 'mesh>> {
    initialize_with_interface(
        InitializerInterface::Matching(interface),
        reference_model,
        body,
        pressure_pa,
        external_solid_force_n,
        options,
        cancelled,
    )
}

/// Initialize a hydrostatic fluid and static solid on a coplanar mortar.
#[allow(clippy::too_many_arguments)]
pub fn initialize_mortar<'body, 'mesh>(
    interface: &CoplanarMortar<'_>,
    reference_model: &Model<'_>,
    body: &'body DynamicBody<'mesh>,
    pressure_pa: f64,
    external_solid_force_n: &[[f64; 3]],
    options: Options,
    mortar: MortarInitializationOptions,
    cancelled: impl Fn() -> bool,
) -> Result<Equilibrium<'body, 'mesh>> {
    initialize_with_interface(
        InitializerInterface::Mortar(interface, mortar),
        reference_model,
        body,
        pressure_pa,
        external_solid_force_n,
        options,
        cancelled,
    )
}

/// Initialize a hydrostatic solid/fluid equilibrium using the objective map.
#[allow(clippy::too_many_arguments)]
pub fn initialize_objective<'body, 'mesh>(
    interface: &ObjectiveMortar<'_>,
    reference_model: &Model<'_>,
    body: &'body DynamicBody<'mesh>,
    pressure_pa: f64,
    external_solid_force_n: &[[f64; 3]],
    options: Options,
    mortar: MortarInitializationOptions,
    cancelled: impl Fn() -> bool,
) -> Result<Equilibrium<'body, 'mesh>> {
    initialize_with_interface(
        InitializerInterface::Objective(interface, mortar),
        reference_model,
        body,
        pressure_pa,
        external_solid_force_n,
        options,
        cancelled,
    )
}

fn initialize_with_interface<'body, 'mesh>(
    interface: InitializerInterface<'_, '_>,
    reference_model: &Model<'_>,
    body: &'body DynamicBody<'mesh>,
    pressure_pa: f64,
    external_solid_force_n: &[[f64; 3]],
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<Equilibrium<'body, 'mesh>> {
    check_cancel(&cancelled)?;
    if !ptr::eq(interface.fluid_reference(), reference_model.mesh())
        || !ptr::eq(interface.structural_reference(), body.mesh())
        || reference_model.traction_faces().is_empty()
        || !pressure_pa.is_finite()
        || external_solid_force_n.len() != body.mesh().vertices_m().len()
        || external_solid_force_n
            .iter()
            .flatten()
            .any(|v| !v.is_finite())
    {
        return Err(Error::InvalidInput(
            "hydrostatic references, pressure, or force",
        ));
    }
    let selected: HashSet<_> = reference_model.traction_faces().iter().copied().collect();
    for (index, face) in interface.fluid_faces().iter().enumerate() {
        if index % 1024 == 0 {
            check_cancel(&cancelled)?;
        }
        if selected.contains(face) {
            return Err(Error::InvalidInput(
                "hydrostatic interface overlaps traction",
            ));
        }
    }
    if !(1..=64).contains(&options.maximum_iterations)
        || !options.relaxation.is_finite()
        || !(0. ..=1.).contains(&options.relaxation)
        || options.relaxation == 0.
        || !options.absolute_displacement_tolerance_m.is_finite()
        || options.absolute_displacement_tolerance_m <= 0.
        || !options.relative_displacement_tolerance.is_finite()
        || !(0. ..=0.1).contains(&options.relative_displacement_tolerance)
        || !options.absolute_force_tolerance_n.is_finite()
        || options.absolute_force_tolerance_n <= 0.
        || !options.relative_force_tolerance.is_finite()
        || !(0. ..=0.1).contains(&options.relative_force_tolerance)
    {
        return Err(Error::InvalidInput("hydrostatic iteration options"));
    }
    let iterations = options.maximum_iterations as u64;
    let structural_bound = (body.maximum_step_cell_applications() as u64)
        .checked_mul(iterations)
        .ok_or(Error::ResourceLimit("hydrostatic structural work"))?;
    let harmonic_bound = (options.harmonic.maximum_cell_applications as u64)
        .checked_mul(iterations)
        .ok_or(Error::ResourceLimit("hydrostatic harmonic work"))?;
    if structural_bound > options.maximum_total_structural_cell_applications
        || harmonic_bound > options.maximum_total_harmonic_cell_applications
    {
        return Err(Error::ResourceLimit("hydrostatic admitted work"));
    }
    interface.admit_work(options.maximum_iterations)?;
    let fluid = reference_model.mesh();
    let solid = body.mesh();
    let zero_solid = vec![[0.; 3]; solid.vertices_m().len()];
    let zero_fluid = vec![[0.; 3]; fluid.vertices_m().len()];
    let mut displacement = zero_solid.clone();
    for iteration in 1..=options.maximum_iterations {
        check_cancel(&cancelled)?;
        let boundary =
            interface.boundary_displacement(&zero_solid, &displacement, &zero_fluid, &cancelled)?;
        let extension = tetra_harmonic::extend(fluid, &boundary, options.harmonic, &cancelled)?;
        // The unit interval is a geometric homotopy, not physical time.
        let fluid_motion = Kinematics::new(
            fluid,
            &extension.displacement_m,
            1.,
            options.ale,
            &cancelled,
        )?;
        let solid_motion = Kinematics::new(solid, &displacement, 1., options.ale, &cancelled)?;
        let fluid_ratio = fluid_motion.minimum_jacobian_ratio();
        let solid_ratio = solid_motion.minimum_jacobian_ratio();
        let current = fluid_motion.into_endpoint_mesh();
        interface.check_geometry(&current, solid_motion.endpoint_mesh(), &cancelled)?;
        let current_model = Model::new(
            &current,
            reference_model.gauge_vertex(),
            reference_model.options(),
            &cancelled,
        )?
        .with_traction_faces(reference_model.traction_faces(), &cancelled)?
        .with_kinetic_pressure_faces(reference_model.kinetic_pressure_faces(), &cancelled)?;
        let residual = pressure_residual(&current_model, pressure_pa, &cancelled)?;
        let reaction = interface.reactions(&current_model, &residual, &displacement, &cancelled)?;
        let mut force = reaction.clone();
        for (force, external) in force.iter_mut().zip(external_solid_force_n) {
            for (a, b) in force.iter_mut().zip(external) {
                *a += b;
            }
        }
        if force.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("hydrostatic solid load overflow"));
        }
        let state = body.initial_state(&displacement, &zero_solid, &force, &cancelled)?;
        let mut force_residual = 0f64;
        for (acceleration, mass) in state.acceleration_m_s2().iter().zip(body.lumped_mass_kg()) {
            for &value in acceleration {
                force_residual = force_residual.max((value * mass).abs());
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
        let displacement_limit = options
            .absolute_displacement_tolerance_m
            .max(options.relative_displacement_tolerance * scale);
        let force_limit = options
            .absolute_force_tolerance_n
            .max(options.relative_force_tolerance * force_scale);
        if !difference.is_finite()
            || !force_residual.is_finite()
            || !displacement_limit.is_finite()
            || !force_limit.is_finite()
        {
            return Err(Error::Numerical("hydrostatic convergence overflow"));
        }
        if difference <= displacement_limit && force_residual <= force_limit {
            check_cancel(&cancelled)?;
            return Ok(Equilibrium {
                fluid_mesh: current,
                solid: state,
                fluid_momentum_residual_n: residual,
                interface_force_n: reaction,
                pressure_pa,
                iterations: iteration,
                maximum_displacement_update_m: difference,
                maximum_free_force_residual_n: force_residual,
                minimum_fluid_jacobian_ratio: fluid_ratio,
                minimum_solid_jacobian_ratio: solid_ratio,
                traction_faces: reference_model.traction_faces().to_vec(),
                kinetic_pressure_faces: reference_model.kinetic_pressure_faces().to_vec(),
            });
        }
        for (current, candidate) in displacement.iter_mut().zip(&solved.displacement_m) {
            for (a, &b) in current.iter_mut().zip(candidate) {
                *a += options.relaxation * (b - *a);
            }
        }
    }
    Err(Error::Numerical(
        "hydrostatic initialization did not converge",
    ))
}
