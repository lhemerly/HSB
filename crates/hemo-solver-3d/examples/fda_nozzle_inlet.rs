//! Idealized periodic inlet-tube comparison to the FDA nozzle PIV dataset.
//! Not the nozzle geometry, a patient simulation, or clinical validation.
use hemo_solver_3d::{
    Acceptance, Config,
    voxel::{Domain, VoxelState},
};
use serde_json::json;
use std::{
    env,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

const R: f64 = 0.006;
const Q: f64 = 5.20624e-6;
const RHO: f64 = 1056.;
const MU: f64 = 0.0035;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    if !(2..=3).contains(&args.len()) {
        return Err(
            "usage: fda_nozzle_inlet 32|48|64 NEW_OUTPUT_DIRECTORY [STEPS_PER_BLOCK]".into(),
        );
    }
    let n: usize = args[0].to_str().ok_or("invalid width")?.parse()?;
    if ![32, 48, 64].contains(&n) {
        return Err("width must be 32, 48 or 64".into());
    }
    let steps: usize = match args.get(2) {
        Some(value) => value.to_str().ok_or("invalid step count")?.parse()?,
        None => 2000,
    };
    if ![2000, 3000, 4000, 6000, 8000].contains(&steps) {
        return Err("unsupported steps per block".into());
    }
    let h = 4. * R / n as f64;
    let peak = 2. * Q / (std::f64::consts::PI * R * R);
    let dt = 0.05 * h / peak;
    let acc = 8. * MU * Q / (RHO * std::f64::consts::PI * R.powi(4));
    let cfg = Config {
        dimensions: [3, n, n],
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: RHO,
        dynamic_viscosity_pa_s: MU,
        acceleration_x_m_s2: acc,
        wall_y: false,
    };
    let count = cfg.cells()?;
    let mut mask = Vec::with_capacity(count);
    let density = vec![1.; count];
    let mut velocity = Vec::with_capacity(count);
    for z in 0..n {
        for y in 0..n {
            for _x in 0..3 {
                let py = (y as f64 + 0.5) * h - 2. * R;
                let pz = (z as f64 + 0.5) * h - 2. * R;
                let r2 = py * py + pz * pz;
                let inside = r2 < R * R;
                mask.push(u8::from(inside));
                velocity.push([
                    if inside {
                        peak * (1. - r2 / (R * R))
                    } else {
                        0.
                    },
                    0.,
                    0.,
                ]);
            }
        }
    }
    let state = VoxelState::initialize(Domain::new(cfg.clone(), mask)?, &density, &velocity)?;
    let acceptance = Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_drift: 0.002,
    };
    let trial1 = state
        .trial_cpu(steps, || false)
        .map_err(|e| format!("first trial: {e}"))?;
    let diag1 = *trial1.diagnostics();
    let first = trial1.commit(acceptance)?;
    let trial2 = first
        .trial_cpu(steps, || false)
        .map_err(|e| format!("second trial: {e}"))?;
    let diag2 = *trial2.diagnostics();
    let second = trial2.commit(acceptance)?;
    let f1 = first.fields()?;
    let f2 = second.fields()?;
    let mut max_change = 0_f64;
    let mut q = 0.;
    for (a, b) in f1.iter().zip(&f2) {
        if let (Some(a), Some(b)) = (a, b) {
            max_change = max_change.max((a.velocity_m_s[0] - b.velocity_m_s[0]).abs());
        }
    }
    let output = Path::new(&args[1]);
    fs::create_dir(output)?;
    let mut csv = BufWriter::new(
        File::options()
            .write(true)
            .create_new(true)
            .open(output.join("profile.csv"))?,
    );
    writeln!(csv, "y_m,z_m,velocity_x_m_s")?;
    for z in 0..n {
        for y in 0..n {
            let idx = (z * n + y) * 3 + 1;
            if let Some(v) = f2[idx] {
                let py = (y as f64 + 0.5) * h - 2. * R;
                let pz = (z as f64 + 0.5) * h - 2. * R;
                writeln!(csv, "{py:.17e},{pz:.17e},{:.17e}", v.velocity_m_s[0])?;
                q += v.velocity_m_s[0] * h * h;
            }
        }
    }
    csv.flush()?;
    let drift = |initial: f64, final_: f64| (final_ / initial - 1.).abs();
    let change = max_change / peak;
    let report = json!({"schema":"heart-fda-nozzle-inlet-voxel-v1","status":if change<=0.03 {"completed"} else {"steady_indicator_failed"},"scope":"periodic straight tube initialized with analytic Poiseuille profile; not full nozzle or clinical validation","width":n,"axial_cells":3,"spacing_m":h,"time_step_s":dt,"total_steps":2*steps,"radius_m":R,"nominal_flow_m3_s":Q,"model_flow_m3_s":q,"peak_analytic_m_s":peak,"density_kg_m3":RHO,"dynamic_viscosity_pa_s":MU,"acceleration_m_s2":acc,"relative_final_block_change":change,"steady_indicator_limit":0.03,"max_mach":[diag1.maximum_mach,diag2.maximum_mach],"relative_mass_drift":[drift(diag1.initial_mass_lattice,diag1.final_mass_lattice),drift(diag2.initial_mass_lattice,diag2.final_mass_lattice)]});
    serde_json::to_writer_pretty(
        File::options()
            .write(true)
            .create_new(true)
            .open(output.join("run.json"))?,
        &report,
    )?;
    println!("{}", serde_json::to_string(&report)?);
    if change > 0.03 {
        return Err("predeclared steady indicator failed".into());
    }
    Ok(())
}
