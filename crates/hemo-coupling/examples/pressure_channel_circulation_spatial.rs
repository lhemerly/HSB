//! Reproducible synthetic three-domain staggered-coupling fixture.
#[allow(dead_code)]
#[path = "support/pressure_channel_circulation.rs"]
mod fixture;
use hemo_core::{
    Time, Volume, VolumeRate,
    boundary::Resistance,
    uom::si::{time::second, volume::cubic_meter, volume_rate::cubic_meter_per_second},
};
use hemo_coupling::{
    Circulation, CirculationOptions, PortConnection,
    pressure_reservoir::circulation::MultiscaleState,
};
use hemo_solver_1d::{
    CellState,
    network::{Network, NetworkNode, NetworkOptions, NetworkSegment},
};
use hemo_solver_3d::{
    Config,
    pressure_channel::{CollisionMode, PressureChannelState, gpu::PressureChannelGpu},
};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
fn save(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(path)?);
    for x in values {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn run(
    case: &str,
    backend: &str,
    seed: &Path,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let t = Instant::now();
    let (dimensions, steps) = match case {
        "coarse" => ([24usize, 24usize, 24usize], 492usize),
        "fine" => ([47usize, 48usize, 48usize], 1968usize),
        _ => return Err("unsupported case".into()),
    };
    let vessel_cells = 512;
    let step = 0.12 / 7872.0;
    let [nx, ny, nz] = dimensions;
    let h = 0.0036 / ny as f64;
    let length = (nx - 1) as f64 * h;
    let count = 24 * 24 * 24 * 19 * 4;
    let mut bytes = Vec::new();
    File::open(seed)?
        .take((count + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != count {
        return Err("seed size".into());
    }
    let seed_values: Vec<f32> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|v| f32::from_le_bytes(*v))
        .collect();
    let (coarse, initial) = fixture::parts(24, 492, 140., step, false, 1060., Some(seed_values));
    let channel = if case == "coarse" {
        coarse
    } else {
        let cfg = Config {
            dimensions,
            spacing_m: h,
            timestep_s: 0.12 / steps as f64,
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            acceleration_x_m_s2: 0.,
            wall_y: true,
        };
        let scale = 1060. * (h / cfg.timestep_s).powi(2) / 3.;
        let density: Vec<_> = (0..nx * ny * nz)
            .map(|i| 1. + (0.3 + 140. * ((i % nx) as f64 * h - length / 2.)) / scale)
            .collect();
        PressureChannelState::initialize(cfg, &density, &vec![[0.; 3]; nx * ny * nz])?
            .with_collision_mode(CollisionMode::RestMassCorrection)
    };
    let values = channel.shifted_populations().to_vec();
    let mut initial_pressure_error = 0f64;
    let mut initial_speed = 0f64;
    for (i, cell) in channel.fields()?.iter().enumerate() {
        let expected = 0.3 + 140. * ((i % nx) as f64 * h - length / 2.);
        initial_pressure_error = initial_pressure_error.max((cell.pressure_pa - expected).abs());
        initial_speed =
            initial_speed.max(cell.velocity_m_s.iter().map(|v| v * v).sum::<f64>().sqrt());
    }
    let tube = initial.network().segments()[0].vessel().tube();
    let cells = vec![
        CellState {
            area: tube.reference_area(),
            flow: VolumeRate::new::<cubic_meter_per_second>(0.)
        };
        vessel_cells
    ];
    let network = Network::new(
        vec![NetworkSegment::new(7, 0, 1, tube, cells)?],
        vec![NetworkNode::External, NetworkNode::External],
        NetworkOptions::default(),
    )?;
    let r = Resistance::from_si(1e6)?;
    let ports = (0..2)
        .map(|i| PortConnection {
            network_node: i,
            compartment: i,
            vessel_to_compartment: r,
            compartment_to_vessel: r,
        })
        .collect();
    let volumes: Vec<_> = initial
        .volumes_m3()
        .iter()
        .map(|&v| Volume::new::<cubic_meter>(v))
        .collect();
    let circulation = Circulation::new(
        network,
        initial.circuit().clone(),
        &volumes,
        ports,
        CirculationOptions {
            maximum_step: Time::new::<second>(step),
            ..Default::default()
        },
    )?;
    let state = MultiscaleState::new(channel, circulation, [0, 1], 1e-5)?;
    let initial_circuit_volume = state.circulation().volumes_m3().to_vec();
    let initial_vessel_volume = state.circulation().network().vessel_volume().value;
    let (trial, identity, timing) = match backend {
        "cpu" => {
            let begin = Instant::now();
            let trial = state.trial_cpu(steps, fixture::limits(), fixture::budget(), |_| false)?;
            (
                trial,
                json!({"kind":"CPU","threads":4}),
                json!({"solve_s":begin.elapsed().as_secs_f64()}),
            )
        }
        "vulkan" => {
            let begin = Instant::now();
            let gpu = PressureChannelGpu::new_vulkan()?;
            let setup = begin.elapsed().as_secs_f64();
            let id = gpu.identity().clone();
            let (trial, timing) =
                state.trial_vulkan(&gpu, steps, fixture::limits(), fixture::budget(), |_| false)?;
            (
                trial,
                json!({"kind":"hardware GPU","name":id.name,"backend":id.backend,"device_type":id.device_type,"vendor":id.vendor,"device":id.device,"driver":id.driver,"driver_info":id.driver_info,"timestamp_queries":id.timestamp_queries}),
                json!({"device_setup_s":setup,"channel_trials":timing.channel_trials,"boundary_retargets":timing.boundary_retargets,"input_setup_s":timing.input_setup_seconds,"solve_s":timing.solve_seconds,"readback_s":timing.readback_seconds,"device_s":timing.device_seconds,"max_gpu_buffer_bytes":timing.max_allocated_buffer_bytes}),
            )
        }
        _ => return Err("unsupported backend".into()),
    };
    let records:Vec<_>=trial.steps.iter().map(|s| {
        let x=&s.channel;json!({"time_s":x.end_time_s,"pressure_pa":x.reservoir_pressure_pa,"volume_m3":x.reservoir_volume_m3,
          "inlet_outward_mass_kg":x.exchange.inlet_outward_mass_kg,"outlet_outward_mass_kg":x.exchange.outlet_outward_mass_kg,
          "inlet_outward_nominal_m3_s":x.exchange.inlet_outward_nominal_m3_s,"outlet_outward_nominal_m3_s":x.exchange.outlet_outward_nominal_m3_s,
          "collision_mass_change_kg":x.exchange.collision_mass_change_kg,"channel_initial_mass_kg":x.channel_initial_mass_kg,"channel_final_mass_kg":x.channel_final_mass_kg,
          "channel_mass_residual_kg":x.channel_mass_residual_kg,"channel_maximum_mach":x.channel_maximum_mach,"pressure_roundtrip_max_pa":x.pressure_roundtrip_max_pa,
          "probe_transfer_max_difference_kg":x.probe_transfer_max_difference_kg,"global_mass_residual_kg":x.global_mass_residual_kg,"pressure_transfer_work_j":x.pressure_transfer_work_j,
          "network_steps":s.network.steps,"network_attempts":s.network.attempts,"network_substeps_s":s.network.accepted_step_durations_seconds,"network_external_volume_in_m3":s.network.external_volume_in.value,
          "network_volume_balance_error_m3":s.network.volume_balance_error.value,"circulation_source_residual_m3":s.circulation_source_residual_m3,
          "initial_circulation_volume_m3":s.initial_circulation_volume_m3,"final_circulation_volume_m3":s.final_circulation_volume_m3,
          "final_vessel_volume_m3":s.final_vessel_volume_m3,"final_circuit_volume_m3":s.final_circuit_volume_m3,
          "ports":s.port_states.iter().map(|p|json!({"node":p.network_node,"compartment":p.compartment,"vessel_pressure_pa":p.vessel_pressure.value,
            "compartment_pressure_pa":p.compartment_pressure.value,"outward_flow_m3_s":p.outward_flow.value,"blocked":p.blocked})).collect::<Vec<_>>()})
    }).collect();
    let committed = trial.commit();
    let ledger = committed.collision_source_ledger();
    let final_cells: Vec<_> = committed.circulation().network().segments()[0]
        .vessel()
        .cells()
        .map(|c| json!({"area_m2":c.area.value,"flow_m3_s":c.flow.value}))
        .collect();
    fs::create_dir(out)?;
    save(&out.join("initial.f32"), &values)?;
    save(
        &out.join("final.f32"),
        committed.channel().channel().shifted_populations(),
    )?;
    let report = json!({"schema":"pressure-channel-circulation-fixture-v1","n":ny,"dimensions":dimensions,"length_m":length,"initial_max_pressure_error_pa":initial_pressure_error,"initial_max_speed_m_s":initial_speed,"steps":steps,"spacing_m":h,"timestep_s":0.12/steps as f64,"density_kg_m3":1060.,
       "vessel_cells":vessel_cells,"maximum_circuit_step_s":step,"backend":identity,"timing":timing,"initial_circuit_volume_m3":initial_circuit_volume,"initial_vessel_volume_m3":initial_vessel_volume,
       "initial_pressure_pa":state.channel().pressures_pa()?,"collision_source_reference_mass_kg":ledger.reference_channel_mass_kg,
       "collision_source_accumulated_kg":ledger.accumulated_absolute_collision_kg,"final_cells":final_cells,"records":records,"wall_s":t.elapsed().as_secs_f64(),"clinical_acceptance":false});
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
        return Err("usage: fixture coarse|fine cpu|vulkan SEED OUTPUT".into());
    }
    run(&a[1], &a[2], Path::new(&a[3]), Path::new(&a[4]))
}
