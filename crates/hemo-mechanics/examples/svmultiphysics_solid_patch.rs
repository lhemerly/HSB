//! Affine finite-strain patch on the prepared upstream solid pipe geometry.
//! This is not an upstream-model comparison or a dynamic FSI simulation.
use hemo_geom::{Point3, volume::VolumeLimits};
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use hemo_mechanics::{
    Constraint,
    hyperelastic::{
        Limits, Material, evaluate,
        static_solve::{Options, solve},
    },
};
use serde_json::json;
use std::{
    fs,
    io::{self, Read},
    path::Path,
};

fn exact(p: Point3<f64>) -> [f64; 3] {
    [
        0.02 * p.x + 0.01 * p.y,
        -0.015 * p.y + 0.005 * p.z,
        0.01 * p.z,
    ]
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err(
            "usage: svmultiphysics_solid_patch SOLID.vtu NEW_REPORT.json NEW_FIELDS.json".into(),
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
    // Placeholder only: upstream units remain unknown.
    let mesh = source.into_si(1.0, VolumeLimits::default(), || false)?.mesh;
    let material = Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    };
    let reference: Vec<_> = mesh.vertices_m().iter().copied().map(exact).collect();
    let mut boundary = vec![false; mesh.vertices_m().len()];
    for face in mesh.boundary_faces() {
        for vertex in face.vertices() {
            boundary[vertex as usize] = true;
        }
    }
    let mut constraints = Vec::new();
    for (vertex, &is_boundary) in boundary.iter().enumerate() {
        if is_boundary {
            for (axis, &displacement_m) in reference[vertex].iter().enumerate() {
                constraints.push(Constraint {
                    vertex,
                    axis,
                    displacement_m,
                });
            }
        }
    }
    let options = Options {
        limits: Limits::default(),
        relative_tolerance: 0.0,
        absolute_tolerance_n: 1e-6,
        linear_relative_tolerance: 1e-7,
        maximum_newton_iterations: 20,
        maximum_linear_iterations: 1_000,
        maximum_backtracks: 20,
        maximum_cell_applications: 200_000_000,
    };
    let zero = vec![[0.0; 3]; mesh.vertices_m().len()];
    let analytical = evaluate(&mesh, material, &reference, options.limits, || false)?;
    let result = solve(&mesh, material, &zero, &zero, &constraints, options, || {
        false
    })?;
    let mut maximum_error = 0.0_f64;
    for (actual, expected) in result.displacement_m.iter().zip(&reference) {
        for i in 0..3 {
            maximum_error = maximum_error.max((actual[i] - expected[i]).abs());
        }
    }
    let relative_energy_difference =
        (result.evaluation.strain_energy_j - analytical.strain_energy_j).abs()
            / analytical.strain_energy_j.abs();
    if maximum_error >= 1e-7
        || result.free_residual_norm_n >= 1e-5
        || relative_energy_difference >= 1e-8
        || !relative_energy_difference.is_finite()
    {
        return Err(io::Error::other("predeclared solid patch gate failed").into());
    }
    let report = json!({"schema":"heart-svmultiphysics-solid-patch-v1", "points":mesh.vertices_m().len(),
        "cells":mesh.cells().len(), "boundary_vertices":boundary.iter().filter(|&&x| x).count(),
        "newton_iterations":result.iterations, "linear_iterations":result.linear_iterations,
        "maximum_displacement_component_error_m":maximum_error, "free_residual_norm_n":result.free_residual_norm_n,
        "strain_energy_j":result.evaluation.strain_energy_j, "reference_strain_energy_j":analytical.strain_energy_j,
        "relative_energy_difference":relative_energy_difference, "minimum_jacobian":result.evaluation.minimum_jacobian,
        "placeholder_metres_per_source_unit":1.0, "upstream_physical_units_verified":false,
        "external_solver_comparison":false, "dynamic_fsi_run":false, "all_declared_checks_passed":true});
    let fields = json!({"schema":"heart-svmultiphysics-solid-patch-fields-v1",
        "displacement_m":result.displacement_m, "internal_force_n":result.evaluation.internal_force_n,
        "reaction_force_n":result.reaction_force_n});
    let fields_output = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[2])?;
    serde_json::to_writer(fields_output, &fields)?;
    let output = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[1])?;
    serde_json::to_writer_pretty(output, &report)?;
    Ok(())
}
