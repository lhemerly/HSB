//! Manufactured one-step finite-strain dynamics on the prepared pipe solid.
//! The geometry scale and loads are synthetic, not upstream FSI conditions.
use hemo_geom::{Point3, volume::VolumeLimits};
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use hemo_mechanics::hyperelastic::{
    Limits, Material,
    dynamics::{Acceptance, DynamicBody},
    material_response,
    static_solve::Options,
};
use serde_json::json;
use std::{
    fs,
    io::{self, Read},
    path::Path,
};

const DT: f64 = 0.01;
fn velocity(p: Point3<f64>) -> [f64; 3] {
    [0.2 * p.x + 0.1 * p.y, -0.15 * p.y + 0.05 * p.z, 0.1 * p.z]
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err(
            "usage: svmultiphysics_solid_dynamics SOLID.vtu NEW_REPORT.json NEW_FIELDS.json".into(),
        );
    }
    let mut data = Vec::new();
    fs::File::open(Path::new(&args[0]))?
        .take(64_000_001)
        .read_to_end(&mut data)?;
    if data.len() > 64_000_000 {
        return Err("mesh input too large".into());
    }
    let source = read_tetrahedral(&data, &[], VtuLimits::default(), || false)?;
    // A placeholder numerical scale, not a verified upstream unit conversion.
    let mesh = source.into_si(1.0, VolumeLimits::default(), || false)?.mesh;
    let material = Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    };
    let options = Options {
        limits: Limits::default(),
        relative_tolerance: 1e-10,
        absolute_tolerance_n: 1e-6,
        linear_relative_tolerance: 1e-7,
        maximum_newton_iterations: 20,
        maximum_linear_iterations: 1_000,
        maximum_backtracks: 20,
        maximum_cell_applications: 200_000_000,
    };
    let body = DynamicBody::new(&mesh, material, 1000.0, &[], options, || false)?;
    let zero = vec![[0.0; 3]; mesh.vertices_m().len()];
    let initial_velocity: Vec<_> = mesh.vertices_m().iter().copied().map(velocity).collect();
    let initial = body.initial_state(&zero, &initial_velocity, &zero, || false)?;
    let deformation = [
        [1.002, 0.001, 0.0],
        [0.0, 0.9985, 0.0005],
        [0.0, 0.0, 1.001],
    ];
    let stress = material_response(material, deformation)?.first_piola_pa;
    let mut endpoint_force = zero.clone();
    for (&cell, geom) in mesh.cells().iter().zip(mesh.cell_geometry()) {
        for (a, vertex) in cell.iter().enumerate() {
            for (i, value) in endpoint_force[*vertex as usize].iter_mut().enumerate() {
                *value += geom.volume_m3()
                    * (0..3)
                        .map(|j| stress[i][j] * geom.basis_gradients_per_meter()[a][j])
                        .sum::<f64>();
            }
        }
    }
    let trial = initial.trial_step(DT, &endpoint_force, || false)?;
    let d = trial.diagnostics();
    let residual = d.free_residual_norm_n;
    let energy_residual = d.energy_residual_j;
    let external_work = d.external_work_j;
    let newton = d.newton_iterations;
    let linear = d.linear_iterations;
    let minimum_jacobian = d.minimum_jacobian;
    let next = trial.commit(Acceptance {
        relative_energy_residual: 0.01,
        absolute_energy_residual_j: 1e-6,
    })?;
    let mut displacement_error = 0.0_f64;
    let mut velocity_error = 0.0_f64;
    let mut acceleration_error = 0.0_f64;
    for (i, v) in initial_velocity.iter().enumerate() {
        for (axis, &expected) in v.iter().enumerate() {
            displacement_error =
                displacement_error.max((next.displacement_m()[i][axis] - DT * expected).abs());
            velocity_error = velocity_error.max((next.velocity_m_s()[i][axis] - expected).abs());
            acceleration_error = acceleration_error.max(next.acceleration_m_s2()[i][axis].abs());
        }
    }
    if displacement_error >= 1e-8
        || velocity_error >= 1e-6
        || acceleration_error >= 1e-4
        || residual >= 1e-3
    {
        return Err(io::Error::other("predeclared solid dynamics gate failed").into());
    }
    let report = json!({"schema":"heart-svmultiphysics-solid-dynamics-v1", "points":mesh.vertices_m().len(),
        "cells":mesh.cells().len(), "time_s":next.time_s(), "newton_iterations":newton,
        "linear_iterations":linear, "maximum_displacement_error_m":displacement_error,
        "maximum_velocity_error_m_s":velocity_error, "maximum_acceleration_error_m_s2":acceleration_error,
        "free_residual_norm_n":residual, "initial_kinetic_energy_j":initial.kinetic_energy_j(),
        "final_kinetic_energy_j":next.kinetic_energy_j(), "final_strain_energy_j":next.strain_energy_j(),
        "external_work_j":external_work, "energy_residual_j":energy_residual, "minimum_jacobian":minimum_jacobian,
        "placeholder_metres_per_source_unit":1.0, "upstream_physical_units_verified":false,
        "external_solver_comparison":false, "fsi_run":false, "all_declared_checks_passed":true});
    let fields = json!({"schema":"heart-svmultiphysics-solid-dynamics-fields-v1", "initial_velocity_m_s":initial_velocity,
        "displacement_m":next.displacement_m(), "velocity_m_s":next.velocity_m_s(),
        "acceleration_m_s2":next.acceleration_m_s2(), "endpoint_force_n":endpoint_force,
        "lumped_mass_kg":body.lumped_mass_kg()});
    let output = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[2])?;
    serde_json::to_writer(output, &fields)?;
    let output = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[1])?;
    serde_json::to_writer_pretty(output, &report)?;
    Ok(())
}
