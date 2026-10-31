//! Finer synthetic inertial-cavity wave-transit trajectories.
use hemo_coupling::elastic_cavity::{
    inertial::{
        Model as Cavity, Options as PressureOptions,
        network::{Model, Options, Report, State},
    },
    network_cavity::WorkBudget,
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
#[allow(dead_code)]
#[path = "support/elastic_cavity_circulation.rs"]
mod fixture;
fn snapshot(s: &State<'_, '_, '_, '_>, report: Option<&Report>) -> Value {
    let circ = s.circulation();
    let cells: Vec<_> = circ.network().segments()[0]
        .vessel()
        .cells()
        .map(|c| json!([c.area.value, c.flow.value]))
        .collect();
    let p: Vec<_> = circ.pressures().unwrap().iter().map(|x| x.value).collect();
    let report=report.map(|r|json!({"pressure_evaluations":r.pressure_evaluations,"completed_steps":r.completed_network_steps,"completed_attempts":r.completed_network_attempts,"pressure_residual":r.pressure_residual_pa,"mean_flow":r.mean_flow_m3_s,"transfer":r.transferred_volume_m3,"wall_delta":r.wall_volume_change_m3,"initial_network_volume":r.initial_circulation_volume_m3,"final_network_volume":r.final_circulation_volume_m3,"source_residual":r.circulation_source_residual_m3,"inventory_residual":r.combined_inventory_residual_m3,"initial_compartment_pressure":r.initial_compartment_pressure_pa,"final_compartment_pressure":r.final_compartment_pressure_pa,"structural_work":r.structural_work_j,"pressure_work":r.pressure_work_j,"work_residual":r.pressure_work_residual_j,"solid_energy_delta":r.solid_energy_change_j,"chamber_energy_delta":r.chamber_energy_change_j,"network_source_work":r.network_source_work_j,"resistor_loss":r.coupling_resistor_dissipation_j,"interface_residual":r.interface_energy_residual_j,"network_steps":r.network.steps,"network_attempts":r.network.attempts,"endpoint_ports":r.endpoint_ports.iter().map(|p|json!({"node":p.network_node,"compartment":p.compartment,"pressure":p.vessel_pressure.value,"compartment_pressure":p.compartment_pressure.value,"outward_flow":p.outward_flow.value,"blocked":p.blocked})).collect::<Vec<_>>(),"vessel_energy":r.network.vessel_energy.map(|v|json!({"initial_elastic":v.initial_elastic_j,"initial_kinetic":v.initial_kinetic_j,"final_elastic":v.final_elastic_j,"final_kinetic":v.final_kinetic_j,"viscous":v.viscous_dissipation_j,"pressure_work_out":v.boundary_pressure_work_out_j,"kinetic_work_out":v.boundary_kinetic_work_out_j,"unresolved":v.unresolved_residual_j}))}));
    json!({"time":s.time_s(),"cavity_pressure":s.cavity().pressure_pa(),"cavity_volume":s.cavity().volume_m3(),"displacement":s.cavity().solid().displacement_m(),"velocity":s.cavity().solid().velocity_m_s(),"acceleration":s.cavity().solid().acceleration_m_s2(),"solid_kinetic":s.cavity().solid().kinetic_energy_j(),"solid_strain":s.cavity().solid().strain_energy_j(),"chamber_energy":s.cavity().fluid_energy_j(),"compartment_volumes":circ.volumes_m3(),"compartment_pressures":p,"cells":cells,"report":report})
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: inertial_network_wavefront_limited CELLS NEW_DIR".into());
    }
    let cells: usize = args[1].parse()?;
    if ![128, 256, 512].contains(&cells) {
        return Err("unsupported case".into());
    }
    let max_step = 0.000025;
    let steps = 24;
    let out = Path::new(&args[2]);
    fs::create_dir(out)?;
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
    )?;
    let face = mesh
        .boundary_faces()
        .iter()
        .position(|f| {
            let mut a = f.vertices();
            a.sort_unstable();
            a == [1, 2, 3]
        })
        .ok_or("face")?;
    let fixed: Vec<_> = (0..4)
        .flat_map(|vertex| {
            (0..3).filter_map(move |axis| {
                if vertex == 1 && axis == 0 {
                    None
                } else {
                    Some(FixedDof { vertex, axis })
                }
            })
        })
        .collect();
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
    let cavity = Cavity::new(&body, &[face], 1., 1e-6, || false)?;
    let model = Model::new(&cavity, 1, 5e6)?;
    let zero = vec![[0.; 3]; 4];
    let mut state = model.initialize(
        fixture::circulation_with_cells_and_scheme(
            max_step,
            false,
            [0.069, 0.531],
            cells,
            hemo_solver_1d::network::SpatialScheme::LimitedFiniteVolume,
        ),
        &zero,
        &zero,
        0.1,
        || false,
    )?;
    let options = Options {
        pressure: PressureOptions {
            maximum_pressure_evaluations: 8,
            pressure_perturbation_pa: 1.,
            maximum_absolute_pressure_pa: 1e6,
            pressure_tolerance_pa: 1e-8,
            inventory_tolerance_m3: 1e-12,
            relative_energy_tolerance: 1e-9,
            absolute_energy_tolerance_j: 1e-12,
            solid_acceptance: Acceptance {
                relative_energy_residual: 1e-9,
                absolute_energy_residual_j: 1e-13,
            },
        },
        network: WorkBudget {
            maximum_network_steps: 100_000,
            maximum_network_attempts: 200_000,
        },
        interface_energy_tolerance_j: 1e-9,
    };
    let mut history = vec![snapshot(&state, None)];
    let dt = 0.060 / steps as f64;
    for _ in 0..steps {
        let trial = model
            .trial_step(&state, dt, options, || false)
            .map_err(|e| e.cause)?;
        let report = trial.report().clone();
        state = trial.commit();
        history.push(snapshot(&state, Some(&report)));
    }
    let record = json!({"schema":"inertial-network-wavefront-limited-fixture-v1","steps":steps,"duration":0.060,"dt":dt,"network_maximum_step":max_step,"vessel_length":0.01,"vessel_cells":cells,"compliances":[3.5e-7,7.5e-7],"unstressed_volumes":[1e-4,1e-4],"coupling_resistance":5e6,"chamber_compliance":1e-6,"wall_gradient":cavity.volume_gradient_m2(),"young":1e6,"poisson":0.3,"solid_density":1000.,"history":history});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("case.json"))?;
    serde_json::to_writer(&mut file, &record)?;
    file.flush()?;
    Ok(())
}
