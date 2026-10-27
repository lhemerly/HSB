//! Synthetic two-reservoir channel coupling, not physiological validation.
use hemo_core::{
    Pressure, Volume,
    boundary::Compliance,
    uom::si::{pressure::pascal, volume::cubic_meter},
};
use hemo_coupling::pressure_reservoir::{CoupledState, CouplingLimits};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::{
    Config, Q,
    pressure_channel::{ChannelAcceptance, CollisionMode, PressureChannelState},
};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

fn save(path: &Path, v: &[f32]) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().create_new(true).write(true).open(path)?);
    for x in v {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn reservoir() -> Compartment {
    Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(5e-7).expect("constant"),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    }
}
fn run(
    input: &Path,
    n: usize,
    steps: usize,
    out: &Path,
    mode: CollisionMode,
) -> Result<(), Box<dyn std::error::Error>> {
    if ![(8, 91), (16, 363), (32, 1450), (16, 726), (16, 1452)].contains(&(n, steps)) {
        return Err("unsupported case".into());
    }
    let start = Instant::now();
    let h = 0.004 / n as f64;
    let dt = 0.2 / steps as f64;
    let cfg = Config {
        dimensions: [n, n, n],
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let pin = 50. * (n - 1) as f64 * h;
    let scale = cfg.density_kg_m3 * (h / dt).powi(2) / 3.;
    let (channel, values) = if input == Path::new("analytic") {
        let densities: Vec<f64> = (0..n * n * n)
            .map(|i| 1. + pin * (1. - 2. * (i % n) as f64 / (n - 1) as f64) / scale)
            .collect();
        let state = PressureChannelState::initialize(cfg, &densities, &vec![[0.; 3]; n * n * n])?;
        let values = state.shifted_populations().to_vec();
        (state, values)
    } else {
        let len = n * n * n * Q * 4;
        let mut bytes = Vec::new();
        File::open(input)?
            .take((len + 1) as u64)
            .read_to_end(&mut bytes)?;
        if bytes.len() != len {
            return Err("input size".into());
        }
        let values: Vec<f32> = bytes
            .as_chunks::<4>()
            .0
            .iter()
            .map(|x| f32::from_le_bytes(*x))
            .collect();
        (
            PressureChannelState::from_shifted(cfg, values.clone(), 0)?,
            values,
        )
    };
    let channel = channel.with_collision_mode(mode);
    let fields = channel.fields()?;
    let initial_pressure_error = fields
        .iter()
        .enumerate()
        .map(|(i, f)| {
            let expected = pin * (1. - 2. * (i % n) as f64 / (n - 1) as f64);
            (f.pressure_pa - expected).abs()
        })
        .fold(0., f64::max);
    let initial_velocity = fields
        .iter()
        .flat_map(|f| f.velocity_m_s)
        .map(f64::abs)
        .fold(0., f64::max);
    let volumes = [
        Volume::new::<cubic_meter>(1e-4 + 5e-7 * pin),
        Volume::new::<cubic_meter>(1e-4 - 5e-7 * pin),
    ];
    let initial = CoupledState::new(channel, [reservoir(), reservoir()], volumes, 1e-5)?;
    let limits = CouplingLimits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: None,
        channel: ChannelAcceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    };
    let trial = initial
        .trial_cpu(steps, limits, || false)
        .map_err(|e| format!("coupling failed: {e}"))?;
    let rows:Vec<_>=trial.steps.iter().map(|s|json!({"time_s":s.end_time_s,"pressure_pa":s.reservoir_pressure_pa,"volume_m3":s.reservoir_volume_m3,
        "inlet_outward_mass_kg":s.exchange.inlet_outward_mass_kg,"outlet_outward_mass_kg":s.exchange.outlet_outward_mass_kg,
        "inlet_outward_nominal_m3_s":s.exchange.inlet_outward_nominal_m3_s,"outlet_outward_nominal_m3_s":s.exchange.outlet_outward_nominal_m3_s,
        "collision_mass_change_kg":s.exchange.collision_mass_change_kg,"channel_initial_mass_kg":s.channel_initial_mass_kg,
        "channel_final_mass_kg":s.channel_final_mass_kg,"channel_mass_residual_kg":s.channel_mass_residual_kg,"channel_maximum_mach":s.channel_maximum_mach,
        "pressure_roundtrip_max_pa":s.pressure_roundtrip_max_pa,"probe_transfer_max_difference_kg":s.probe_transfer_max_difference_kg,
        "global_mass_residual_kg":s.global_mass_residual_kg,"pressure_transfer_work_j":s.pressure_transfer_work_j})).collect();
    let final_state = trial.commit();
    fs::create_dir(out)?;
    save(&out.join("initial.f32"), &values)?;
    save(
        &out.join("final.f32"),
        final_state.channel().shifted_populations(),
    )?;
    let report = json!({"schema":"pressure-reservoir-benchmark-v1","n":n,"steps":steps,"spacing_m":h,"timestep_s":dt,"density_kg_m3":1060.,
        "compliance_m3_pa":5e-7,"unstressed_volume_m3":1e-4,"initial_volume_m3":[volumes[0].value,volumes[1].value],
        "initial_pressure_pa":[pin,-pin],"collision_mode":format!("{:?}",final_state.channel().collision_mode()),"initial_max_pressure_error_pa":initial_pressure_error,
        "initial_max_velocity_m_s":initial_velocity,"records":rows,"wall_s":start.elapsed().as_secs_f64(),"clinical_acceptance":false});
    serde_json::to_writer_pretty(
        File::options()
            .write(true)
            .create_new(true)
            .open(out.join("report.json"))?,
        &report,
    )?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().collect();
    if a.len() != 5 && a.len() != 6 {
        return Err(
            "usage: pressure_reservoir_benchmark INPUT N STEPS OUTPUT [legacy|corrected]".into(),
        );
    }
    let mode = match a.get(5).map(String::as_str).unwrap_or("legacy") {
        "legacy" => CollisionMode::Legacy,
        "corrected" => CollisionMode::RestMassCorrection,
        _ => return Err("unsupported collision mode".into()),
    };
    run(
        Path::new(&a[1]),
        a[2].parse()?,
        a[3].parse()?,
        Path::new(&a[4]),
        mode,
    )
}
