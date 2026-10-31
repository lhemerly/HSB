//! Fixed synthetic two-way chamber/solid trajectory for independent audit.
use hemo_coupling::elastic_cavity::inertial::{Model, Options, State};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material, Options as SolidOptions,
    dynamics::{Acceptance, DynamicBody, FixedDof},
};
use serde_json::{Value, json};
use std::{
    fs::{self, OpenOptions},
    io::Write,
    path::Path,
};
fn snapshot(
    state: &State<'_, '_, '_>,
    work: f64,
    residual: f64,
    inventory: f64,
    evaluations: usize,
) -> Value {
    json!({"time":state.time_s(),"pressure":state.pressure_pa(),"volume":state.volume_m3(),"displacement":state.solid().displacement_m(),"velocity":state.solid().velocity_m_s(),"acceleration":state.solid().acceleration_m_s2(),"kinetic":state.solid().kinetic_energy_j(),"strain":state.solid().strain_energy_j(),"fluid_energy":state.fluid_energy_j(),"work":work,"energy_residual":residual,"inventory_residual":inventory,"evaluations":evaluations})
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 2 {
        return Err("usage: inertial_cavity_reference NEW_DIR".into());
    }
    let out = Path::new(&args[1]);
    fs::create_dir(out)?;
    let points = vec![
        Point3::new(0., 0., 0.),
        Point3::new(1., 0., 0.),
        Point3::new(0., 1., 0.),
        Point3::new(0., 0., 1.),
        Point3::new(1., 1., 1.),
    ];
    let cells = vec![[0, 1, 2, 3], [1, 2, 3, 4]];
    let mesh = TetrahedralMesh::new(points, cells.clone(), Default::default(), || false)?;
    let face_ids: Vec<_> = [[0, 1, 2], [0, 1, 3]]
        .iter()
        .map(|target| {
            mesh.boundary_faces()
                .iter()
                .position(|f| {
                    let mut x = f.vertices();
                    x.sort_unstable();
                    x == *target
                })
                .unwrap()
        })
        .collect();
    let fixed = [
        FixedDof { vertex: 0, axis: 0 },
        FixedDof { vertex: 0, axis: 1 },
        FixedDof { vertex: 0, axis: 2 },
        FixedDof { vertex: 1, axis: 2 },
        FixedDof { vertex: 2, axis: 0 },
    ];
    let material = Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    };
    let config = SolidOptions {
        relative_tolerance: 1e-12,
        absolute_tolerance_n: 1e-12,
        ..SolidOptions::default()
    };
    let body = DynamicBody::new(&mesh, material, 1000., &fixed, config, || false)?;
    let model = Model::new(&body, &face_ids, 1., 1e-5, || false)?;
    let mut displacement = vec![[0.; 3]; 5];
    let mut velocity = displacement.clone();
    for i in 1..5 {
        for a in 0..3 {
            displacement[i][a] = (i * 3 + a + 1) as f64 * 1e-6;
            velocity[i][a] = (i as f64 - 2.) * (a as f64 - 1.) * 1e-4;
        }
    }
    for c in &fixed {
        displacement[c.vertex][c.axis] = 0.;
        velocity[c.vertex][c.axis] = 0.;
    }
    let mut state = model.initialize(&displacement, &velocity, 30., || false)?;
    let mut history = vec![snapshot(&state, 0., 0., 0., 0)];
    let options = Options {
        maximum_pressure_evaluations: 8,
        pressure_perturbation_pa: 1.,
        maximum_absolute_pressure_pa: 1e6,
        pressure_tolerance_pa: 1e-10,
        inventory_tolerance_m3: 1e-12,
        relative_energy_tolerance: 1e-9,
        absolute_energy_tolerance_j: 1e-12,
        solid_acceptance: Acceptance {
            relative_energy_residual: 1e-9,
            absolute_energy_residual_j: 1e-13,
        },
    };
    for _ in 0..50 {
        let trial = model
            .trial_step(&state, 0.001, options, || false)
            .map_err(|e| e.cause)?;
        let report = *trial.report();
        state = trial.commit();
        history.push(snapshot(
            &state,
            report.pressure_work_j,
            report.combined_energy_residual_j,
            report.fluid_inventory_residual_m3,
            report.pressure_evaluations,
        ));
    }
    let record = json!({"schema":"inertial-cavity-reference-v1","vertices":mesh.vertices_m().iter().map(|p|[p[0],p[1],p[2]]).collect::<Vec<_>>(),"cells":cells,"faces":[[0,1,2],[0,1,3]],"fixed":fixed.iter().map(|c|[c.vertex,c.axis]).collect::<Vec<_>>(),"young_pa":1e6,"poisson":0.3,"density":1000.,"reference_volume":1.,"compliance":1e-5,"dt":0.001,"steps":50,"gradient":model.volume_gradient_m2(),"mass":body.lumped_mass_kg(),"history":history});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("case.json"))?;
    serde_json::to_writer(&mut file, &record)?;
    file.flush()?;
    Ok(())
}
