//! Matched CPU/Vulkan aligned-channel reservoir research fixture.
use hemo_core::{
    Pressure, Volume,
    boundary::Compliance,
    uom::si::{pressure::pascal, volume::cubic_meter},
};
use hemo_coupling::pressure_reservoir::{CoupledState, CouplingLimits};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::{
    Config, Q,
    pressure_channel::{
        ChannelAcceptance, CollisionMode, PressureChannelState, gpu::PressureChannelGpu,
    },
};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
fn reservoir(c: f64) -> Compartment {
    Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(c).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    }
}
fn save(path: &Path, v: &[f32]) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(path)?);
    for x in v {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn run(
    case: &str,
    backend: &str,
    input: &Path,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let begin = Instant::now();
    let (n, steps, height, duration, cl, cr, gradient, mean) = match case {
        "symmetric" => (8, 91, 0.004, 0.2, 5e-7, 5e-7, -100., 0.),
        "reversed" => (12, 123, 0.0036, 0.12, 3.5e-7, 7.5e-7, 140., 0.3),
        "reversed-492" => (24, 492, 0.0036, 0.12, 3.5e-7, 7.5e-7, 140., 0.3),
        "reversed-984" => (24, 984, 0.0036, 0.12, 3.5e-7, 7.5e-7, 140., 0.3),
        "reversed-1968" => (24, 1968, 0.0036, 0.12, 3.5e-7, 7.5e-7, 140., 0.3),
        _ => return Err("unsupported case".into()),
    };
    let h = height / n as f64;
    let dt = duration / steps as f64;
    let cfg = Config {
        dimensions: [n, n, n],
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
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
    let channel = PressureChannelState::from_shifted(cfg, values.clone(), 0)?
        .with_collision_mode(CollisionMode::RestMassCorrection);
    let l = (n - 1) as f64 * h;
    let left = mean - gradient * l / 2.;
    let right = mean + gradient * l / 2.;
    let volumes = [
        Volume::new::<cubic_meter>(1e-4 + cl * left),
        Volume::new::<cubic_meter>(1e-4 + cr * right),
    ];
    let initial = CoupledState::new(channel, [reservoir(cl), reservoir(cr)], volumes, 1e-5)?;
    let before = initial.to_checkpoint_bytes()?;
    let limits = CouplingLimits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: Some(1e-8),
        channel: ChannelAcceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    };
    let (trial, identity, timing) = match backend {
        "cpu" => {
            let t = Instant::now();
            let trial = initial
                .trial_cpu(steps, limits, || false)
                .map_err(|e| format!("CPU: {e}"))?;
            (
                trial,
                json!({"kind":"CPU","threads":4}),
                json!({"solve_s":t.elapsed().as_secs_f64()}),
            )
        }
        "vulkan" => {
            let t = Instant::now();
            let gpu = PressureChannelGpu::new_vulkan()?;
            let setup = t.elapsed().as_secs_f64();
            let identity = gpu.identity().clone();
            let (trial, timing) = initial
                .trial_vulkan(&gpu, steps, limits, || false)
                .map_err(|e| format!("Vulkan: {e}"))?;
            (
                trial,
                json!({"kind":"hardware GPU","name":identity.name,"backend":identity.backend,"device_type":identity.device_type,"vendor":identity.vendor,"device":identity.device,"driver":identity.driver,"driver_info":identity.driver_info,"timestamp_queries":identity.timestamp_queries}),
                json!({"device_setup_s":setup,"channel_trials":timing.channel_trials,"boundary_retargets":timing.boundary_retargets,"input_setup_s":timing.input_setup_seconds,"solve_s":timing.solve_seconds,"readback_s":timing.readback_seconds,"device_s":timing.device_seconds,"max_gpu_buffer_bytes":timing.max_allocated_buffer_bytes}),
            )
        }
        _ => return Err("unsupported backend".into()),
    };
    if initial.to_checkpoint_bytes()? != before {
        return Err("committed state mutated".into());
    }
    let rows:Vec<_>=trial.steps.iter().map(|s|json!({"time_s":s.end_time_s,"pressure_pa":s.reservoir_pressure_pa,"volume_m3":s.reservoir_volume_m3,
  "inlet_outward_mass_kg":s.exchange.inlet_outward_mass_kg,"outlet_outward_mass_kg":s.exchange.outlet_outward_mass_kg,
  "inlet_outward_nominal_m3_s":s.exchange.inlet_outward_nominal_m3_s,"outlet_outward_nominal_m3_s":s.exchange.outlet_outward_nominal_m3_s,
  "collision_mass_change_kg":s.exchange.collision_mass_change_kg,"channel_initial_mass_kg":s.channel_initial_mass_kg,"channel_final_mass_kg":s.channel_final_mass_kg,
  "channel_mass_residual_kg":s.channel_mass_residual_kg,"channel_maximum_mach":s.channel_maximum_mach,"pressure_roundtrip_max_pa":s.pressure_roundtrip_max_pa,
  "probe_transfer_max_difference_kg":s.probe_transfer_max_difference_kg,"global_mass_residual_kg":s.global_mass_residual_kg,"pressure_transfer_work_j":s.pressure_transfer_work_j})).collect();
    let state = trial.commit();
    let ledger = state.collision_source_ledger();
    fs::create_dir(out)?;
    save(&out.join("initial.f32"), &values)?;
    save(
        &out.join("final.f32"),
        state.channel().shifted_populations(),
    )?;
    let report = json!({"schema":"pressure-reservoir-gpu-fixture-v1","case":case,"n":n,"steps":steps,"spacing_m":h,"timestep_s":dt,"density_kg_m3":1060.,
  "compliance_m3_pa":[cl,cr],"initial_volume_m3":[volumes[0].value,volumes[1].value],"initial_pressure_pa":[left,right],"records":rows,
  "collision_source_reference_mass_kg":ledger.reference_channel_mass_kg,"collision_source_accumulated_kg":ledger.accumulated_absolute_collision_kg,
  "backend":identity,"timing":timing,"wall_s":begin.elapsed().as_secs_f64(),"clinical_acceptance":false});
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
    if a.len() != 5 {
        return Err("usage: fixture CASE cpu|vulkan INPUT OUTPUT".into());
    }
    run(&a[1], &a[2], Path::new(&a[3]), Path::new(&a[4]))
}
