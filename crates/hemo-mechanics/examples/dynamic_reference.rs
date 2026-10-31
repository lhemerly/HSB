//! Fixed multi-degree structural dynamics fixture for the independent audit.
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material, Options,
    dynamics::{Acceptance, DynamicBody, FixedDof, State},
};
use serde_json::{Value, json};
use std::{
    fs::{self, OpenOptions},
    io::Write,
    path::Path,
};
fn frame(state: &State<'_, '_>, reaction: &[[f64; 3]], work: f64, residual: f64) -> Value {
    json!({"time":state.time_s(),"displacement":state.displacement_m(),"velocity":state.velocity_m_s(),"acceleration":state.acceleration_m_s2(),"force":state.force_n(),"kinetic":state.kinetic_energy_j(),"strain":state.strain_energy_j(),"reaction":reaction,"work":work,"energy_residual":residual})
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 2 {
        return Err("usage: dynamic_reference NEW_DIRECTORY".into());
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
    let options = Options {
        relative_tolerance: 1e-12,
        absolute_tolerance_n: 1e-12,
        ..Options::default()
    };
    let body = DynamicBody::new(&mesh, material, 1000., &fixed, options, || false)?;
    let mut displacement = vec![[0.; 3]; 5];
    let mut velocity = displacement.clone();
    for i in 1..5 {
        for axis in 0..3 {
            displacement[i][axis] = (i * 3 + axis + 1) as f64 * 1e-6;
            velocity[i][axis] = (i as f64 - 2.) * (axis as f64 - 1.) * 1e-4;
        }
    }
    for c in &fixed {
        displacement[c.vertex][c.axis] = 0.;
        velocity[c.vertex][c.axis] = 0.;
    }
    let forces = |step: usize| -> Vec<[f64; 3]> {
        (0..5)
            .map(|i| {
                std::array::from_fn(|a| {
                    (i as f64 - 1.5) * (a as f64 - 0.5) * (0.02 + step as f64 * 0.001)
                })
            })
            .collect()
    };
    let mut state = body.initial_state(&displacement, &velocity, &forces(0), || false)?;
    let mut frames = vec![frame(&state, &[[0.; 3]; 5], 0., 0.)];
    for step in 1..=50 {
        let trial = state.trial_step(0.001, &forces(step), || false)?;
        let d = trial.diagnostics();
        let reaction = d.reaction_force_n.clone();
        let work = d.external_work_j;
        let residual = d.energy_residual_j;
        state = trial.commit(Acceptance {
            relative_energy_residual: 1e-9,
            absolute_energy_residual_j: 1e-13,
        })?;
        frames.push(frame(&state, &reaction, work, residual));
    }
    let record = json!({"schema":"dynamic-elasticity-fixture-v1","vertices":mesh.vertices_m().iter().map(|p|[p[0],p[1],p[2]]).collect::<Vec<_>>(),"cells":cells,"fixed":fixed.iter().map(|x|[x.vertex,x.axis]).collect::<Vec<_>>(),"young_pa":1e6,"poisson":0.3,"density":1000.,"dt":0.001,"steps":50,"lumped_mass":body.lumped_mass_kg(),"frames":frames});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("case.json"))?;
    serde_json::to_writer(&mut file, &record)?;
    file.flush()?;
    Ok(())
}
