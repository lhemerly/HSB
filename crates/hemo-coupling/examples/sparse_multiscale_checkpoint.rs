//! Separate-process synthetic compact multiscale checkpoint replay.
use hemo_coupling::sparse_pressure_reservoir::{
    Limits,
    circulation::{Binding, MultiscaleState, checkpoint::MAX_CHECKPOINT_BYTES},
};
use hemo_solver_3d::voxel::{CollisionMode, sparse::pressure::Acceptance};
use std::{
    fs::{self, File, OpenOptions},
    io::{Read, Write},
    path::Path,
};

#[path = "../../hemo-solver-3d/examples/support/sparse_pressure_channel.rs"]
mod compact;
#[allow(dead_code)]
#[path = "support/pressure_channel_circulation.rs"]
mod fixture;
fn limits() -> Limits {
    Limits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: None,
        solver: Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    }
}
fn initial(mode: CollisionMode) -> Result<MultiscaleState, Box<dyn std::error::Error>> {
    let (channel, circulation) = fixture::parts(8, 91, 100., 0.0005, false, 1060., None);
    let flow = compact::build(
        channel.config().clone(),
        channel.shifted_populations().to_vec(),
        0,
        mode,
    )?;
    Ok(MultiscaleState::new(
        flow,
        circulation,
        vec![
            Binding {
                port_id: 1,
                compartment: 0,
            },
            Binding {
                port_id: 2,
                compartment: 1,
            },
        ],
        1e-5,
        || false,
    )?)
}
fn write(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    let mut f = OpenOptions::new().write(true).create_new(true).open(path)?;
    f.write_all(bytes)?;
    f.flush()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 4 {
        return Err(
            "usage: sparse_multiscale_checkpoint write|read legacy|corrected CHECKPOINT NEW_DIR"
                .into(),
        );
    }
    let action = args[0].to_str().ok_or("action")?;
    let mode = match args[1].to_str() {
        Some("legacy") => CollisionMode::Legacy,
        Some("corrected") => CollisionMode::RestMassCorrection,
        _ => return Err("mode".into()),
    };
    let input = Path::new(&args[2]);
    let out = Path::new(&args[3]);
    fs::create_dir(out)?;
    let initial = initial(mode)?;
    match action {
        "write" => {
            let full = initial
                .trial_cpu(8, limits(), fixture::budget(), |_| false)?
                .commit();
            let partial = initial
                .trial_cpu(3, limits(), fixture::budget(), |_| false)?
                .commit();
            write(input, &partial.to_checkpoint_bytes(|| false)?)?;
            write(&out.join("final.bin"), &full.to_checkpoint_bytes(|| false)?)?;
        }
        "read" => {
            let mut bytes = Vec::new();
            File::open(input)?
                .take((MAX_CHECKPOINT_BYTES + 1) as u64)
                .read_to_end(&mut bytes)?;
            let restored =
                MultiscaleState::from_checkpoint_bytes(&bytes, &initial, 1e-5, || false)?;
            if restored.fluid().flow().sparse().steps() != 3 {
                return Err("unexpected checkpoint step".into());
            }
            let final_state = restored
                .trial_cpu(5, limits(), fixture::budget(), |_| false)?
                .commit();
            write(
                &out.join("final.bin"),
                &final_state.to_checkpoint_bytes(|| false)?,
            )?;
        }
        _ => return Err("action".into()),
    }
    println!("{action} complete");
    Ok(())
}
