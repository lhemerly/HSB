//! Fixed synthetic cavity-reservoir fixtures for independent time integration audits.
use hemo_coupling::elastic_cavity::inertial::{
    Model as Cavity, Options,
    reservoir::{Model, State},
};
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
    s: &State<'_, '_, '_, '_>,
    flow: f64,
    transfer: f64,
    wall: f64,
    diss: f64,
    residual: f64,
    inventory: f64,
) -> Value {
    json!({"time":s.time_s(),"pc":s.cavity().pressure_pa(),"pr":s.reservoir_pressure_pa(),"vc":s.cavity().volume_m3(),"vr":s.reservoir_volume_m3(),"displacement":s.cavity().solid().displacement_m(),"velocity":s.cavity().solid().velocity_m_s(),"acceleration":s.cavity().solid().acceleration_m_s2(),"kinetic":s.cavity().solid().kinetic_energy_j(),"strain":s.cavity().solid().strain_energy_j(),"cavity_energy":s.cavity().fluid_energy_j(),"reservoir_energy":s.reservoir_energy_j(),"mean_flow":flow,"transfer":transfer,"wall_delta":wall,"dissipation":diss,"energy_residual":residual,"inventory_residual":inventory})
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 4 {
        return Err("usage: inertial_reservoir_reference single|multi STEPS NEW_DIR".into());
    }
    let kind = &args[1];
    let steps: usize = args[2].parse()?;
    if !(kind == "single" && [25, 50, 100, 200].contains(&steps) || kind == "multi" && steps == 50)
    {
        return Err("unsupported case".into());
    }
    let out = Path::new(&args[3]);
    fs::create_dir(out)?;
    let single = kind == "single";
    let mut points = vec![
        Point3::new(0., 0., 0.),
        Point3::new(1., 0., 0.),
        Point3::new(0., 1., 0.),
        Point3::new(0., 0., 1.),
    ];
    let mut cells = vec![[0, 1, 2, 3]];
    if !single {
        points.push(Point3::new(1., 1., 1.));
        cells.push([1, 2, 3, 4]);
    }
    let mesh = TetrahedralMesh::new(points, cells.clone(), Default::default(), || false)?;
    let face_vertices: Vec<[u32; 3]> = if single {
        vec![[1, 2, 3]]
    } else {
        vec![[0, 1, 2], [0, 1, 3]]
    };
    let face_ids: Vec<_> = face_vertices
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
    let n = mesh.vertices_m().len();
    let fixed: Vec<_> = if single {
        (0..4)
            .flat_map(|vertex| {
                (0..3).filter_map(move |axis| {
                    if vertex == 1 && axis == 0 {
                        None
                    } else {
                        Some(FixedDof { vertex, axis })
                    }
                })
            })
            .collect()
    } else {
        vec![
            FixedDof { vertex: 0, axis: 0 },
            FixedDof { vertex: 0, axis: 1 },
            FixedDof { vertex: 0, axis: 2 },
            FixedDof { vertex: 1, axis: 2 },
            FixedDof { vertex: 2, axis: 0 },
        ]
    };
    let body = DynamicBody::new(
        &mesh,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1000.,
        &fixed,
        SolidOptions {
            relative_tolerance: 1e-12,
            absolute_tolerance_n: 1e-12,
            ..SolidOptions::default()
        },
        || false,
    )?;
    let (cc, cr, pc, pr) = if single {
        (1e-6, 1e-6, 100., 200.)
    } else {
        (1e-5, 2e-5, 30., 60.)
    };
    let cavity = Cavity::new(&body, &face_ids, 1., cc, || false)?;
    let model = Model::new(&cavity, 1., cr, 1e5)?;
    let mut u = vec![[0.; 3]; n];
    let mut v = u.clone();
    if single {
        v[1][0] = 0.0002;
    } else {
        for i in 1..n {
            for a in 0..3 {
                u[i][a] = (i * 3 + a + 1) as f64 * 1e-6;
                v[i][a] = (i as f64 - 2.) * (a as f64 - 1.) * 1e-4;
            }
        }
        for c in &fixed {
            u[c.vertex][c.axis] = 0.;
            v[c.vertex][c.axis] = 0.;
        }
    }
    let mut state = model.initialize(&u, &v, pc, pr, || false)?;
    let mut history = vec![snapshot(&state, 0., 0., 0., 0., 0., 0.)];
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
    let dt = 0.05 / steps as f64;
    for _ in 0..steps {
        let trial = model
            .trial_step(&state, dt, options, || false)
            .map_err(|x| x.cause)?;
        let r = *trial.report();
        state = trial.commit();
        history.push(snapshot(
            &state,
            r.mean_flow_m3_s,
            r.transferred_volume_m3,
            r.wall_volume_change_m3,
            r.resistor_dissipation_j,
            r.total_energy_residual_j,
            r.total_inventory_residual_m3,
        ));
    }
    let record = json!({"schema":"inertial-reservoir-fixture-v1","kind":kind,"vertices":mesh.vertices_m().iter().map(|p|[p[0],p[1],p[2]]).collect::<Vec<_>>(),"cells":cells,"faces":face_vertices,"fixed":fixed.iter().map(|c|[c.vertex,c.axis]).collect::<Vec<_>>(),"young_pa":1e6,"poisson":0.3,"density":1000.,"cavity_reference_volume":1.,"cavity_compliance":cc,"reservoir_unstressed_volume":1.,"reservoir_compliance":cr,"resistance":1e5,"dt":dt,"steps":steps,"gradient":cavity.volume_gradient_m2(),"mass":body.lumped_mass_kg(),"history":history});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("case.json"))?;
    serde_json::to_writer(&mut file, &record)?;
    file.flush()?;
    Ok(())
}
