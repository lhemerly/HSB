//! Fixed synthetic three-port comparison; not an anatomical flow model.
use std::{
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
};

use hemo_coupling::sparse_pressure_reservoir::{
    Limits,
    circulation::{Binding, MultiscaleState},
};
use hemo_solver_3d::{
    Config,
    voxel::{
        CollisionMode,
        sparse::{
            SparseDomain, SparseState,
            pressure::{Acceptance, BoundaryNode, PortPressure, PressureDomain, PressureState},
        },
    },
};
use serde_json::json;

#[allow(dead_code)]
#[path = "support/pressure_channel_circulation.rs"]
mod fixture;

fn f32s(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut file = BufWriter::new(OpenOptions::new().write(true).create_new(true).open(path)?);
    for value in values {
        file.write_all(&value.to_le_bytes())?;
    }
    file.flush()
}
fn u32s(path: &Path, values: &[u32]) -> std::io::Result<()> {
    let mut file = BufWriter::new(OpenOptions::new().write(true).create_new(true).open(path)?);
    for value in values {
        file.write_all(&value.to_le_bytes())?;
    }
    file.flush()
}
fn limits(cap: Option<f64>) -> Limits {
    Limits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: cap,
        solver: Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    }
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 2 {
        return Err("usage: sparse_multiscale_collision legacy|corrected NEW_OUTPUT_DIR".into());
    }
    let name = args[0].to_str().ok_or("collision mode")?;
    let mode = match name {
        "legacy" => CollisionMode::Legacy,
        "corrected" => CollisionMode::RestMassCorrection,
        _ => return Err("collision mode".into()),
    };
    let out = Path::new(&args[1]);
    fs::create_dir(out)?;
    let (_, circulation) = fixture::parts(8, 91, 100., 0.0005, false, 1060., None);
    let config = Config {
        dimensions: [6, 6, 5],
        spacing_m: 0.0005,
        timestep_s: 0.12 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let at = |x: usize, y: usize, z: usize| ((z * 6 + y) * 6 + x) as u32;
    let mut mask = vec![0u8; 180];
    let mut nodes = Vec::new();
    for z in 1..4 {
        for y in 1..5 {
            for x in 1..5 {
                mask[at(x, y, z) as usize] = 1;
            }
            for (x, inner, port_id) in [(0, 1, 3), (5, 4, 7)] {
                mask[at(x, y, z) as usize] = 1;
                nodes.push(BoundaryNode {
                    dense_index: at(x, y, z),
                    adjacent_interior_dense_index: at(inner, y, z),
                    port_id,
                });
            }
        }
        for x in 1..5 {
            mask[at(x, 0, z) as usize] = 1;
            nodes.push(BoundaryNode {
                dense_index: at(x, 0, z),
                adjacent_interior_dense_index: at(x, 1, z),
                port_id: 42,
            });
        }
    }
    let base = SparseDomain::new(config, &mask, None, || false)?;
    let domain = PressureDomain::new(base.clone(), &nodes, &[3, 7, 42], || false)?;
    let rest = PressureState::new(domain.clone(), SparseState::at_rest(base.clone())?)?;
    let p = circulation.pressures()?;
    let row = vec![
        PortPressure {
            port_id: 3,
            gauge_pa: p[0].value,
        },
        PortPressure {
            port_id: 7,
            gauge_pa: p[1].value,
        },
        PortPressure {
            port_id: 42,
            gauge_pa: p[0].value,
        },
    ];
    let seed = rest
        .trial_cpu(&[row], || false)?
        .commit(limits(None).solver)?;
    let input = SparseState::from_shifted(base, seed.sparse().shifted_populations().to_vec(), 0)?
        .with_collision_mode(mode);
    let flow = PressureState::new(domain, input)?;
    let original = MultiscaleState::new(
        flow,
        circulation,
        vec![
            Binding {
                port_id: 3,
                compartment: 0,
            },
            Binding {
                port_id: 7,
                compartment: 1,
            },
            Binding {
                port_id: 42,
                compartment: 0,
            },
        ],
        1e-5,
        || false,
    )?;
    let indices = original.fluid().flow().sparse().domain().dense_indices();
    u32s(&out.join("indices.u32"), indices)?;
    f32s(
        &out.join("step-0.f32"),
        original.fluid().flow().sparse().shifted_populations(),
    )?;
    let initial_volumes = original.circulation().volumes_m3().to_vec();
    let initial_circulation_volume = original.circulation().total_volume().value;
    let initial_mass = original.fluid().flow().interior_mass_kg()?;
    let capped = match original.trial_cpu(4, limits(Some(1e-8)), fixture::budget(), |_| false) {
        Ok(x) => {
            let _ = x.commit();
            json!({"status":"passed"})
        }
        Err(e) => {
            json!({"status":"failed","cause":format!("{:?}",e.cause),"completed_steps":e.completed_steps})
        }
    };
    let full = original
        .trial_cpu(4, limits(None), fixture::budget(), |_| false)?
        .commit();
    let mut state = original.clone();
    let mut records = Vec::new();
    for k in 1..=4 {
        let trial = state.trial_cpu(1, limits(None), fixture::budget(), |_| false)?;
        let s = &trial.steps()[0];
        records.push(json!({"end_time_s":s.exchange.end_time_s,"port_mass_kg":s.exchange.ports.iter().map(|x|json!({"id":x.port_id,"outward_mass_kg":x.outward_mass_kg,"outward_nominal_m3_s":x.outward_nominal_m3_s})).collect::<Vec<_>>(),
            "collision_mass_kg":s.exchange.collision_mass_change_kg,"pressure_pa":s.pressures_pa.iter().map(|x|json!({"id":x.port_id,"value":x.gauge_pa})).collect::<Vec<_>>(),
            "compartment_volumes_m3":s.compartment_volumes_m3,"initial_circulation_volume_m3":s.initial_circulation_volume_m3,"final_circulation_volume_m3":s.final_circulation_volume_m3,"circulation_source_residual_m3":s.circulation_source_residual_m3,
            "global_mass_residual_kg":s.global_mass_residual_kg,"pressure_residual_pa":s.pressure_residual_pa,"probe_transfer_max_difference_kg":s.probe_transfer_max_difference_kg,"network_steps":s.network.steps,"network_attempts":s.network.attempts}));
        state = trial.commit();
        f32s(
            &out.join(format!("step-{k}.f32")),
            state.fluid().flow().sparse().shifted_populations(),
        )?;
    }
    if state.fluid().flow().sparse().shifted_populations()
        != full.fluid().flow().sparse().shifted_populations()
        || state.circulation().volumes_m3() != full.circulation().volumes_m3()
        || state.fluid().relative_absolute_collision_source().to_bits()
            != full.fluid().relative_absolute_collision_source().to_bits()
    {
        return Err("split replay mismatch".into());
    }
    let summary = json!({"schema":"sparse-multiscale-collision-v1","mode":name,"initial_circulation_volumes_m3":initial_volumes,"initial_circulation_volume_m3":initial_circulation_volume,"initial_interior_mass_kg":initial_mass,"final_relative_collision_source":state.fluid().relative_absolute_collision_source(),"split_exact":true,"capped":capped,"steps":records,"clinical_validation":false});
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("summary.json"))?;
    serde_json::to_writer_pretty(file, &summary)?;
    println!("{name} complete");
    Ok(())
}
