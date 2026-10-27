//! Frozen static cavity cases for the independent analytical audit.
use hemo_coupling::elastic_cavity::{CavityCase, Config};
use serde_json::json;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let case = CavityCase::new()?;
    let configs = [
        Config::default(),
        Config {
            pressure_relaxation: 1.,
            ..Config::default()
        },
        Config {
            reference_fluid_bulk_modulus_pa: 0.,
            ..Config::default()
        },
        Config {
            reference_pressure_pa: 0.,
            ..Config::default()
        },
    ];
    let mut runs = Vec::new();
    for c in configs {
        let r = case.solve(c, || false).map_err(|f| f.cause)?;
        let interface: Vec<_> = case
            .solid_mesh()
            .vertices_m()
            .iter()
            .zip(&r.solid_displacement_m)
            .filter(|(p, _)| p.x == 1.)
            .map(|(_, u)| *u)
            .collect();
        runs.push(json!({"young":c.young_modulus_pa,"poisson":c.poisson_ratio,"p0":c.reference_pressure_pa,"bulk":c.reference_fluid_bulk_modulus_pa,"relaxation":c.pressure_relaxation,
            "pressure":r.pressure_pa,"target_pressure":r.target_pressure_pa,"residual":r.pressure_residual_pa,"volume":r.fluid_volume_m3,"interface_displacements":interface,
            "iterations":r.iterations,"kinematic_error":r.maximum_interface_displacement_error_m,"cell_gcl":r.maximum_cell_geometric_residual_m3,
            "fluid_work":r.fluid_interface_work_j,"solid_work":r.structural_load_work_j,"strain_energy":r.elastic_strain_energy_j,"pressure_volume_work":r.pressure_volume_work_j}));
    }
    println!("{}", json!({"runs":runs}));
    Ok(())
}
