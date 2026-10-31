//! Hydrostatic initialization for finite-strain FSI.
use super::*;

/// Owned fluid geometry and a finite-strain static solid state bound to the original body.
/// The fluid model must be rebuilt on `fluid_mesh` before calling `fluid_state`.
pub struct HyperelasticEquilibrium<'body, 'mesh> {
    fluid_mesh: TetrahedralMesh,
    solid: hemo_mechanics::hyperelastic::dynamics::State<'body, 'mesh>,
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

impl HyperelasticEquilibrium<'_, '_> {
    pub fn fluid_mesh(&self) -> &TetrahedralMesh {
        &self.fluid_mesh
    }
    pub fn solid(&self) -> &hemo_mechanics::hyperelastic::dynamics::State<'_, '_> {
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

/// Initialize a pressure-balanced finite-strain solid and hydrostatic fluid on a matching interface.
pub fn initialize_hyperelastic<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    reference_model: &Model<'_>,
    body: &'body hemo_mechanics::hyperelastic::dynamics::DynamicBody<'mesh>,
    pressure_pa: f64,
    external_solid_force_n: &[[f64; 3]],
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticEquilibrium<'body, 'mesh>> {
    initialize_hyperelastic_with_interface(
        InitializerInterface::Matching(interface),
        reference_model,
        body,
        pressure_pa,
        external_solid_force_n,
        options,
        cancelled,
    )
}

/// Initialize a pressure-balanced finite-strain solid and hydrostatic fluid on a fixed-reference mortar.
#[allow(clippy::too_many_arguments)]
pub fn initialize_hyperelastic_mortar<'body, 'mesh>(
    interface: &CoplanarMortar<'_>,
    reference_model: &Model<'_>,
    body: &'body hemo_mechanics::hyperelastic::dynamics::DynamicBody<'mesh>,
    pressure_pa: f64,
    external_solid_force_n: &[[f64; 3]],
    options: Options,
    mortar: MortarInitializationOptions,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticEquilibrium<'body, 'mesh>> {
    initialize_hyperelastic_with_interface(
        InitializerInterface::Mortar(interface, mortar),
        reference_model,
        body,
        pressure_pa,
        external_solid_force_n,
        options,
        cancelled,
    )
}

/// Initialize a pressure-balanced finite-strain solid and hydrostatic fluid on an objective interface.
#[allow(clippy::too_many_arguments)]
pub fn initialize_hyperelastic_objective<'body, 'mesh>(
    interface: &ObjectiveMortar<'_>,
    reference_model: &Model<'_>,
    body: &'body hemo_mechanics::hyperelastic::dynamics::DynamicBody<'mesh>,
    pressure_pa: f64,
    external_solid_force_n: &[[f64; 3]],
    options: Options,
    mortar: MortarInitializationOptions,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticEquilibrium<'body, 'mesh>> {
    initialize_hyperelastic_with_interface(
        InitializerInterface::Objective(interface, mortar),
        reference_model,
        body,
        pressure_pa,
        external_solid_force_n,
        options,
        cancelled,
    )
}

fn initialize_hyperelastic_with_interface<'body, 'mesh>(
    interface: InitializerInterface<'_, '_>,
    reference_model: &Model<'_>,
    body: &'body hemo_mechanics::hyperelastic::dynamics::DynamicBody<'mesh>,
    pressure_pa: f64,
    external_solid_force_n: &[[f64; 3]],
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticEquilibrium<'body, 'mesh>> {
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
    // Each iteration includes a dynamic-state residual evaluation in addition
    // to the full bounded static solve.
    let structural_per_iteration = u64::try_from(body.maximum_step_cell_applications())
        .ok()
        .and_then(|work| {
            u64::try_from(body.mesh().cells().len())
                .ok()
                .and_then(|n| work.checked_add(n))
        })
        .ok_or(Error::ResourceLimit("hydrostatic structural work"))?;
    let structural_bound = structural_per_iteration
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
        let solved = body.static_equilibrium(&displacement, &force, &cancelled)?;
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
            return Ok(HyperelasticEquilibrium {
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
