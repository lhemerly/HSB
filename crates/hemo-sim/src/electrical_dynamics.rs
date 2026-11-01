//! Bounded one-way activation-driven finite-strain dynamics, research only.
use super::*;
use hemo_geom::volume::VolumeLimits;
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use hemo_mechanics::{
    dynamics::FixedDof,
    hyperelastic::{
        Material, active,
        dynamics::{Acceptance, DynamicBody},
        static_solve::Options,
    },
};
use std::ffi::OsString;

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Config {
    schema: String,
    dt_s: f64,
    steps: usize,
    save_every_steps: usize,
    pulse_duration_s: f64,
    peak_tension_pa: f64,
    fiber: [f64; 3],
    young_modulus_pa: f64,
    poisson_ratio: f64,
    density_kg_m3: f64,
    clamp_box_min_m: [f64; 3],
    clamp_box_max_m: [f64; 3],
    probe_nodes: Vec<usize>,
    absolute_force_tolerance_n: f64,
    relative_energy_residual: f64,
    absolute_energy_residual_j: f64,
    maximum_total_cell_applications: Option<u64>,
    surface_traction: Option<SurfaceTraction>,
    circulation_traction: Option<CirculationTraction>,
    measurement_traction: Option<MeasurementTraction>,
    assume_no_reactivation_after_electrical_run: bool,
    provenance: String,
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct SurfaceTraction {
    box_min_m: [f64; 3],
    box_max_m: [f64; 3],
    traction_pa: [f64; 3],
    ramp_duration_s: f64,
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct CirculationTraction {
    box_min_m: [f64; 3],
    box_max_m: [f64; 3],
    direction: [f64; 3],
    field: String,
    time_scale_s_per_unit: f64,
    time_offset_s: f64,
    pressure_scale_pa_per_unit: f64,
    pressure_offset_pa: f64,
    source_time_unit_asserted: String,
    source_pressure_unit_asserted: String,
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct MeasurementTraction {
    box_min_m: [f64; 3],
    box_max_m: [f64; 3],
    direction: [f64; 3],
    time_scale_s_per_unit: f64,
    time_offset_s: f64,
    pressure_scale_pa_per_unit: f64,
    pressure_offset_pa: f64,
    source_time_unit_asserted: String,
    source_pressure_unit_asserted: String,
    source_provenance_asserted: String,
    #[serde(default)]
    pressure_sigma_multiplier: f64,
}
impl MeasurementTraction {
    fn mapping(&self) -> CirculationTraction {
        CirculationTraction {
            box_min_m: self.box_min_m,
            box_max_m: self.box_max_m,
            direction: self.direction,
            field: "pressure:measurement".to_owned(),
            time_scale_s_per_unit: self.time_scale_s_per_unit,
            time_offset_s: self.time_offset_s,
            pressure_scale_pa_per_unit: self.pressure_scale_pa_per_unit,
            pressure_offset_pa: self.pressure_offset_pa,
            source_time_unit_asserted: self.source_time_unit_asserted.clone(),
            source_pressure_unit_asserted: self.source_pressure_unit_asserted.clone(),
        }
    }
}

struct PressureWave {
    times: Vec<f64>,
    pressures: Vec<f64>,
    receipt_hash: String,
    source_receipt: Value,
    standard_deviation_present: bool,
    standard_deviation_range: Option<[f64; 2]>,
}
impl PressureWave {
    fn validate_mapping(cfg: &CirculationTraction) -> Result<()> {
        let valid_label =
            |s: &str| !s.trim().is_empty() && s.len() <= 128 && !s.chars().any(char::is_control);
        let norm = cfg.direction.iter().map(|v| v * v).sum::<f64>().sqrt();
        if !valid_label(&cfg.field)
            || !cfg.field.starts_with("pressure:")
            || !valid_label(&cfg.source_time_unit_asserted)
            || !valid_label(&cfg.source_pressure_unit_asserted)
            || !cfg.time_scale_s_per_unit.is_finite()
            || cfg.time_scale_s_per_unit <= 0.0
            || !cfg.time_offset_s.is_finite()
            || !cfg.pressure_scale_pa_per_unit.is_finite()
            || cfg.pressure_scale_pa_per_unit <= 0.0
            || !cfg.pressure_offset_pa.is_finite()
            || !norm.is_finite()
            || (norm - 1.0).abs() > 1e-9
        {
            return Err("invalid pressure traction mapping".into());
        }
        Ok(())
    }
    fn validate_samples(times: &[f64], pressures: &[f64]) -> Result<()> {
        if times.len() < 2
            || times.len() != pressures.len()
            || times.iter().any(|t| !t.is_finite())
            || times.windows(2).any(|w| w[1] <= w[0])
            || pressures.iter().any(|p| !p.is_finite() || p.abs() > 1e6)
        {
            return Err("invalid transformed pressure series".into());
        }
        Ok(())
    }
    fn read(dir: &Path, cfg: &CirculationTraction) -> Result<Self> {
        Self::validate_mapping(cfg)?;
        let run = compare::read_run(dir)?;
        let field = run
            .plot
            .fields
            .iter()
            .find(|f| f.name == cfg.field)
            .ok_or("circulation pressure field not found")?;
        if run.plot.times.len() < 2 || run.plot.times.len() != field.values.len() {
            return Err("invalid circulation pressure series".into());
        }
        let times: Vec<_> = run
            .plot
            .times
            .iter()
            .map(|t| t * cfg.time_scale_s_per_unit + cfg.time_offset_s)
            .collect();
        let pressures: Vec<_> = field
            .values
            .iter()
            .map(|p| p * cfg.pressure_scale_pa_per_unit + cfg.pressure_offset_pa)
            .collect();
        Self::validate_samples(&times, &pressures)?;
        Ok(Self {
            times,
            pressures,
            receipt_hash: run.receipt_hash,
            source_receipt: run.receipt,
            standard_deviation_present: false,
            standard_deviation_range: None,
        })
    }

    fn read_measurements(path: &Path, cfg: &MeasurementTraction) -> Result<Self> {
        let mapping = cfg.mapping();
        Self::validate_mapping(&mapping)?;
        if cfg.source_provenance_asserted.trim().is_empty()
            || cfg.source_provenance_asserted.len() > 256
            || cfg.source_provenance_asserted.chars().any(char::is_control)
            || !cfg.pressure_sigma_multiplier.is_finite()
            || cfg.pressure_sigma_multiplier.abs() > 3.0
        {
            return Err("invalid pressure measurement provenance".into());
        }
        let data = bounded_file(path, MAX_INPUT)?;
        let samples = observe::parse_data(&data)?;
        if cfg.pressure_sigma_multiplier != 0.0 && samples.iter().any(|v| v.stddev.is_none()) {
            return Err("pressure sensitivity requires source standard deviations".into());
        }
        let times: Vec<_> = samples
            .iter()
            .map(|v| v.time * cfg.time_scale_s_per_unit + cfg.time_offset_s)
            .collect();
        let pressures: Vec<_> = samples
            .iter()
            .map(|v| {
                let value = if cfg.pressure_sigma_multiplier == 0.0 {
                    v.value
                } else {
                    v.value + cfg.pressure_sigma_multiplier * v.stddev.unwrap_or(0.0)
                };
                value * cfg.pressure_scale_pa_per_unit + cfg.pressure_offset_pa
            })
            .collect();
        Self::validate_samples(&times, &pressures)?;
        let standard_deviation_range = samples[0].stddev.map(|_| {
            samples
                .iter()
                .filter_map(|v| v.stddev)
                .fold([f64::INFINITY, 0.0_f64], |range, value| {
                    [range[0].min(value), range[1].max(value)]
                })
        });
        Ok(Self {
            times,
            pressures,
            receipt_hash: digest(&data),
            source_receipt: Value::Null,
            standard_deviation_present: samples[0].stddev.is_some(),
            standard_deviation_range,
        })
    }

    fn sample(&self, time: f64) -> Result<f64> {
        if !time.is_finite() {
            return Err("mechanics time outside pressure source range".into());
        }
        // Mechanical durations are bounded to 0.5 s. Permit only a tiny
        // absolute rounding discrepancy at an endpoint; do not extrapolate.
        const ENDPOINT_ROUNDING_S: f64 = 64.0 * f64::EPSILON;
        let first = self.times[0];
        let last = self.times[self.times.len() - 1];
        let time = if time < first && first - time <= ENDPOINT_ROUNDING_S {
            first
        } else if time > last && time - last <= ENDPOINT_ROUNDING_S {
            last
        } else if time < first || time > last {
            return Err("mechanics time outside pressure source range".into());
        } else {
            time
        };
        let upper = self.times.partition_point(|t| *t < time);
        if upper == 0 || self.times[upper] == time {
            return Ok(self.pressures[upper]);
        }
        let alpha = (time - self.times[upper - 1]) / (self.times[upper] - self.times[upper - 1]);
        let pressure = (1.0 - alpha) * self.pressures[upper - 1] + alpha * self.pressures[upper];
        if !alpha.is_finite() || !(0.0..=1.0).contains(&alpha) || !pressure.is_finite() {
            return Err("invalid pressure interpolation".into());
        }
        Ok(pressure)
    }
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    const HELP: &str = "Usage: hemo-sim electrical-dynamics --mesh ORIGINAL.vtu --electrical-run RUN_DIR --config CONFIG.json --output NEW_DIRECTORY [--circulation-run RUN_DIR | --pressure-data CSV]\nOne-way activation-driven dynamic solid; research only, not a clinical heart simulation.";
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let mut opts = HashMap::new();
    let mut iter = args.iter();
    while let Some(key) = iter.next() {
        let key = key.to_str().ok_or("invalid option")?;
        if opts
            .insert(key, iter.next().ok_or("missing option value")?)
            .is_some()
        {
            return Err("duplicate option".into());
        }
    }
    if !(opts.len() == 4 || opts.len() == 5)
        || !["--mesh", "--electrical-run", "--config", "--output"]
            .iter()
            .all(|k| opts.contains_key(k))
        || (opts.len() == 5
            && !opts.contains_key("--circulation-run")
            && !opts.contains_key("--pressure-data"))
    {
        return Err(HELP.into());
    }
    let mesh_bytes = bounded_file(Path::new(opts["--mesh"]), MAX_ARTIFACT)?;
    let config = bounded_file(Path::new(opts["--config"]), MAX_INPUT)?;
    let cfg: Config = serde_json::from_value(serde_json::from_slice::<Unique>(&config)?.0)?;
    if usize::from(cfg.surface_traction.is_some())
        + usize::from(cfg.circulation_traction.is_some())
        + usize::from(cfg.measurement_traction.is_some())
        > 1
        || cfg.circulation_traction.is_some() != opts.contains_key("--circulation-run")
        || cfg.measurement_traction.is_some() != opts.contains_key("--pressure-data")
    {
        return Err("select one traction mode with its required pressure source".into());
    }
    let circulation_wave = cfg
        .circulation_traction
        .as_ref()
        .map(|load| PressureWave::read(Path::new(opts["--circulation-run"]), load))
        .transpose()?;
    let pressure_wave = match (circulation_wave, cfg.measurement_traction.as_ref()) {
        (Some(wave), None) => Some(wave),
        (None, Some(load)) => Some(PressureWave::read_measurements(
            Path::new(opts["--pressure-data"]),
            load,
        )?),
        (None, None) => None,
        _ => return Err("conflicting pressure sources".into()),
    };
    let work_limit = cfg
        .maximum_total_cell_applications
        .unwrap_or(20_000_000_000);
    let duration = cfg.dt_s * cfg.steps as f64;
    if cfg.schema != "heart-electrical-dynamics-v1"
        || !cfg.dt_s.is_finite()
        || cfg.dt_s <= 0.0
        || cfg.dt_s > 0.01
        || cfg.steps == 0
        || cfg.steps > 1000
        || cfg.save_every_steps == 0
        || !cfg.steps.is_multiple_of(cfg.save_every_steps)
        || cfg.steps / cfg.save_every_steps + 1 > 101
        || !duration.is_finite()
        || duration > 0.5
        || !cfg.pulse_duration_s.is_finite()
        || cfg.pulse_duration_s <= 0.0
        || !cfg.peak_tension_pa.is_finite()
        || cfg.peak_tension_pa < 0.0
        || !cfg.density_kg_m3.is_finite()
        || cfg.density_kg_m3 <= 0.0
        || !cfg.absolute_force_tolerance_n.is_finite()
        || cfg.absolute_force_tolerance_n <= 0.0
        || cfg.absolute_force_tolerance_n > 1e-6
        || !cfg.relative_energy_residual.is_finite()
        || !(0.0..=0.1).contains(&cfg.relative_energy_residual)
        || !cfg.absolute_energy_residual_j.is_finite()
        || cfg.absolute_energy_residual_j < 0.0
        || work_limit == 0
        || work_limit > 60_000_000_000
        || cfg.provenance.trim().is_empty()
        || cfg.provenance.len() > 256
        || cfg.provenance.chars().any(char::is_control)
        || cfg
            .fiber
            .iter()
            .chain(&cfg.clamp_box_min_m)
            .chain(&cfg.clamp_box_max_m)
            .any(|v| !v.is_finite())
        || (0..3).any(|i| cfg.clamp_box_min_m[i] > cfg.clamp_box_max_m[i])
        || cfg.probe_nodes.is_empty()
        || cfg.probe_nodes.len() > 16
        || cfg.probe_nodes.iter().collect::<HashSet<_>>().len() != cfg.probe_nodes.len()
    {
        return Err("invalid dynamics configuration".into());
    }
    let electric_dir = Path::new(opts["--electrical-run"]);
    let record_bytes = bounded_file(&electric_dir.join("run.json"), MAX_INPUT)?;
    let record = serde_json::from_slice::<Unique>(&record_bytes)?.0;
    let electric_config = bounded_file(&electric_dir.join("config.json"), MAX_INPUT)?;
    let activation = bounded_file(&electric_dir.join("activation.csv"), MAX_OUTPUT)?;
    if record["schema"] != "heart-br77-mesh-result-v1"
        || record["status"] != "completed"
        || record["mesh_sha256"] != digest(&mesh_bytes)
        || record["config_sha256"] != digest(&electric_config)
        || record["activation_sha256"] != digest(&activation)
    {
        return Err("electrical run receipt or input hashes do not match".into());
    }
    let electric = serde_json::from_slice::<Unique>(&electric_config)?.0;
    let scale = electric["mesh_scale_to_m"]
        .as_f64()
        .ok_or("missing mesh scale")?;
    let end = record["end_time_s"]
        .as_f64()
        .filter(|v| v.is_finite() && *v >= 0.0)
        .ok_or("invalid electrical end time")?;
    if duration > end && !cfg.assume_no_reactivation_after_electrical_run {
        return Err(
            "duration exceeds electrical run; explicit no-reactivation assumption required".into(),
        );
    }
    let started = Instant::now();
    let cancelled = || started.elapsed() > Duration::from_secs(WALL_SECS);
    let source = read_tetrahedral(
        &mesh_bytes,
        &[],
        VtuLimits {
            input_bytes: MAX_ARTIFACT as usize,
            decoded_bytes: MAX_ARTIFACT as usize,
            vertices: 5000,
            cells: 25_000,
            selected_arrays: 0,
        },
        cancelled,
    )?;
    let imported = source.into_si(
        scale,
        VolumeLimits {
            maximum_vertices: 5000,
            maximum_cells: 25_000,
            maximum_face_records: 100_000,
            ..VolumeLimits::default()
        },
        cancelled,
    )?;
    let mesh = &imported.mesh;
    let nodes = mesh.vertices_m().len();
    let cells = mesh.cells().len();
    if record["nodes"].as_u64() != Some(nodes as u64)
        || record["tetrahedra"].as_u64() != Some(cells as u64)
        || cfg.probe_nodes.iter().any(|&i| i >= nodes)
    {
        return Err("electrical mesh dimensions or probes mismatch".into());
    }
    let times = electrical_mechanics::parse_activation(&activation, mesh, end)?;
    let mut fixed = Vec::new();
    let mut clamped = 0usize;
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        if (0..3).all(|j| p[j] >= cfg.clamp_box_min_m[j] && p[j] <= cfg.clamp_box_max_m[j]) {
            clamped += 1;
            for axis in 0..3 {
                fixed.push(FixedDof { vertex: i, axis });
            }
        }
    }
    if clamped == 0 || clamped == nodes {
        return Err("clamp must contain some but not all nodes".into());
    }
    // Dead (reference-configuration) traction. A uniform vector integrates
    // exactly as area/3 per vertex of each selected P1 boundary triangle.
    let mut full_load = vec![[0.0_f64; 3]; nodes];
    let mut load_faces = 0usize;
    let mut load_area = 0.0_f64;
    let selection = if let Some(load) = &cfg.surface_traction {
        if !load.ramp_duration_s.is_finite()
            || load.ramp_duration_s <= 0.0
            || load.ramp_duration_s > 0.5
            || load
                .traction_pa
                .iter()
                .any(|v| !v.is_finite() || v.abs() > 1e6)
            || load.traction_pa.iter().all(|&v| v == 0.0)
        {
            return Err("invalid surface traction".into());
        }
        Some((load.box_min_m, load.box_max_m, load.traction_pa))
    } else {
        cfg.circulation_traction
            .as_ref()
            .map(|load| (load.box_min_m, load.box_max_m, load.direction))
            .or_else(|| {
                cfg.measurement_traction
                    .as_ref()
                    .map(|load| (load.box_min_m, load.box_max_m, load.direction))
            })
    };
    if let Some((box_min, box_max, traction)) = selection {
        if box_min.iter().chain(&box_max).any(|v| !v.is_finite())
            || (0..3).any(|i| box_min[i] > box_max[i])
        {
            return Err("invalid surface traction box".into());
        }
        for face in mesh.boundary_faces() {
            let vertices = face.vertices();
            if vertices.iter().all(|&id| {
                let p = mesh.vertices_m()[id as usize];
                (0..3).all(|i| p[i] >= box_min[i] && p[i] <= box_max[i])
            }) {
                load_faces += 1;
                load_area += face.area_m2();
                for id in vertices {
                    for (i, value) in traction.iter().enumerate() {
                        full_load[id as usize][i] += face.area_m2() * value / 3.0;
                    }
                }
            }
        }
        if load_faces == 0
            || !load_area.is_finite()
            || load_area <= 0.0
            || full_load.iter().flatten().any(|v| !v.is_finite())
            || full_load.iter().enumerate().all(|(id, force)| {
                let p = mesh.vertices_m()[id];
                let constrained = (0..3)
                    .all(|i| p[i] >= cfg.clamp_box_min_m[i] && p[i] <= cfg.clamp_box_max_m[i]);
                constrained || force.iter().all(|&v| v == 0.0)
            })
        {
            return Err("surface traction selects no free boundary load".into());
        }
    }
    let options = Options {
        absolute_tolerance_n: cfg.absolute_force_tolerance_n,
        // The CLI promises an absolute free-force bound, including with
        // nonzero surface loads. The library default adds a relative term.
        relative_tolerance: 0.0,
        maximum_cell_applications: 100_000_000,
        ..Options::default()
    };
    let body = DynamicBody::new(
        mesh,
        Material {
            young_modulus_pa: cfg.young_modulus_pa,
            poisson_ratio: cfg.poisson_ratio,
        },
        cfg.density_kg_m3,
        &fixed,
        options,
        cancelled,
    )?;
    let fibers = vec![cfg.fiber; cells];
    let zero = vec![[0.0; 3]; nodes];
    let load_at = |time: f64| -> Result<(f64, Vec<[f64; 3]>)> {
        let multiplier = if let Some(wave) = &pressure_wave {
            wave.sample(time)?
        } else {
            cfg.surface_traction
                .as_ref()
                .map_or(0.0, |load| (time / load.ramp_duration_s).min(1.0))
        };
        let force: Vec<[f64; 3]> = full_load
            .iter()
            .map(|f| f.map(|v| v * multiplier))
            .collect();
        if force.iter().flatten().any(|v| !v.is_finite()) {
            return Err("surface load overflow".into());
        }
        Ok((multiplier, force))
    };
    // Require the requested interval to lie within the source waveform.
    if let Some(wave) = &pressure_wave {
        wave.sample(0.0)?;
        wave.sample(duration)?;
    }
    let (initial_pressure, initial_force) = load_at(0.0)?;
    let initial_tension = electrical_mechanics::tension_at(
        mesh,
        &times,
        0.0,
        cfg.pulse_duration_s,
        cfg.peak_tension_pa,
    )?;
    let mut state = body.initial_active_state(
        &zero,
        &zero,
        &initial_force,
        active::Field {
            reference_fibers: &fibers,
            tension_pa: &initial_tension,
        },
        cancelled,
    )?;
    let reserved_work = state
        .maximum_step_cell_applications()
        .checked_mul(cfg.steps)
        .ok_or("dynamic work overflow")?;
    if reserved_work as u64 > work_limit {
        return Err("dynamic cumulative work limit".into());
    }
    let acceptance = Acceptance {
        relative_energy_residual: cfg.relative_energy_residual,
        absolute_energy_residual_j: cfg.absolute_energy_residual_j,
    };
    let mut frames: Vec<(usize, f64, Vec<u8>)> = Vec::new();
    let mut frame_bytes = 0usize;
    let mut trace = Vec::new();
    writeln!(
        trace,
        "step,time_s,node_id,ux_m,uy_m,uz_m,vx_m_s,vy_m_s,vz_m_s,ax_m_s2,ay_m_s2,az_m_s2"
    )?;
    let mut diagnostics = Vec::new();
    let mut load_trace = Vec::new();
    if pressure_wave.is_some() {
        writeln!(
            load_trace,
            "step,time_s,pressure_pa,resultant_x_n,resultant_y_n,resultant_z_n"
        )?;
        writeln!(
            load_trace,
            "0,0,{initial_pressure:.17e},{:.17e},{:.17e},{:.17e}",
            initial_force.iter().map(|f| f[0]).sum::<f64>(),
            initial_force.iter().map(|f| f[1]).sum::<f64>(),
            initial_force.iter().map(|f| f[2]).sum::<f64>()
        )?;
    }
    writeln!(
        diagnostics,
        "step,time_s,kinetic_energy_j,passive_strain_energy_j,active_work_j,external_work_j,energy_residual_j,free_residual_norm_n,minimum_jacobian,newton_iterations,linear_iterations"
    )?;
    let mut max_residual = 0.0_f64;
    let mut max_energy_residual = 0.0_f64;
    let mut active_work = 0.0_f64;
    let mut external_work = 0.0_f64;
    let mut min_j = 1.0_f64;
    for step in 0..=cfg.steps {
        if step > 0 {
            let next_time = state.time_s() + cfg.dt_s;
            if next_time > end && !cfg.assume_no_reactivation_after_electrical_run {
                return Err(
                    "dynamics extend beyond electrical run without a no-reactivation assumption"
                        .into(),
                );
            }
            let next_tension = electrical_mechanics::tension_at(
                mesh,
                &times,
                next_time,
                cfg.pulse_duration_s,
                cfg.peak_tension_pa,
            )?;
            let (pressure, force) = load_at(next_time)?;
            let trial = state.trial_step(cfg.dt_s, &force, &next_tension, cancelled)?;
            let d = trial.diagnostics();
            max_residual = max_residual.max(d.free_residual_norm_n);
            max_energy_residual = max_energy_residual.max(d.energy_residual_j.abs());
            active_work += d.active_work_j;
            external_work += d.external_work_j;
            min_j = min_j.min(d.minimum_jacobian);
            if !active_work.is_finite() || !external_work.is_finite() {
                return Err("dynamic work overflow".into());
            }
            writeln!(
                diagnostics,
                "{step},{next_time:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{},{}",
                d.final_kinetic_energy_j,
                d.final_passive_strain_energy_j,
                d.active_work_j,
                d.external_work_j,
                d.energy_residual_j,
                d.free_residual_norm_n,
                d.minimum_jacobian,
                d.newton_iterations,
                d.linear_iterations
            )?;
            state = trial.commit(acceptance)?;
            if pressure_wave.is_some() {
                writeln!(
                    load_trace,
                    "{step},{next_time:.17e},{pressure:.17e},{:.17e},{:.17e},{:.17e}",
                    force.iter().map(|f| f[0]).sum::<f64>(),
                    force.iter().map(|f| f[1]).sum::<f64>(),
                    force.iter().map(|f| f[2]).sum::<f64>()
                )?;
            }
        }
        if step % cfg.save_every_steps == 0 {
            for &id in &cfg.probe_nodes {
                let u = state.displacement_m()[id];
                let v = state.velocity_m_s()[id];
                let a = state.acceleration_m_s2()[id];
                writeln!(
                    trace,
                    "{step},{:.17e},{id},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                    state.time_s(),
                    u[0],
                    u[1],
                    u[2],
                    v[0],
                    v[1],
                    v[2],
                    a[0],
                    a[1],
                    a[2]
                )?;
            }
            let vtk = electrical_mechanics::vtu(
                mesh,
                state.displacement_m(),
                state.tension_pa(),
                Some((state.velocity_m_s(), state.acceleration_m_s2())),
            )?;
            frame_bytes = frame_bytes
                .checked_add(vtk.len())
                .ok_or("frame size overflow")?;
            if frame_bytes as u64 > MAX_OUTPUT {
                return Err("cumulative frame size limit".into());
            }
            frames.push((step, state.time_s(), vtk));
        }
    }
    let output = Path::new(opts["--output"]);
    private_dir(output)?;
    let frame_dir = output.join("frames");
    private_dir(&frame_dir)?;
    private_file(&output.join("config.json"))?.write_all(&config)?;
    private_file(&output.join("trace.csv"))?.write_all(&trace)?;
    private_file(&output.join("diagnostics.csv"))?.write_all(&diagnostics)?;
    if pressure_wave.is_some() {
        private_file(&output.join("load_trace.csv"))?.write_all(&load_trace)?;
    }
    let mut collection = Vec::new();
    writeln!(
        collection,
        "<?xml version=\"1.0\"?><VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\"><Collection>"
    )?;
    let mut manifest = Vec::new();
    for (index, (step, time, bytes)) in frames.iter().enumerate() {
        let name = format!("frame-{index:03}.vtu");
        private_file(&frame_dir.join(&name))?.write_all(bytes)?;
        writeln!(
            collection,
            "<DataSet timestep=\"{time:.17e}\" group=\"\" part=\"0\" file=\"frames/{name}\"/>"
        )?;
        manifest.push(json!({"step":step,"time_s":time,"file":format!("frames/{name}"),"sha256":digest(bytes)}));
    }
    writeln!(collection, "</Collection></VTKFile>")?;
    private_file(&output.join("series.pvd"))?.write_all(&collection)?;
    let resultant = (0..3)
        .map(|axis| full_load.iter().map(|f| f[axis]).sum::<f64>())
        .collect::<Vec<_>>();
    let surface = cfg.surface_traction.as_ref().map(|load| json!({"faces":load_faces,"reference_area_m2":load_area,"full_resultant_n":resultant,"ramp_duration_s":load.ramp_duration_s,"interpretation":"fixed reference-area traction vector, not follower pressure"}));
    let circulation = cfg.circulation_traction.as_ref().zip(pressure_wave.as_ref()).map(|(load, wave)| json!({"field":load.field,"source_time_unit_asserted":load.source_time_unit_asserted,"source_pressure_unit_asserted":load.source_pressure_unit_asserted,"time_scale_s_per_unit":load.time_scale_s_per_unit,"time_offset_s":load.time_offset_s,"pressure_scale_pa_per_unit":load.pressure_scale_pa_per_unit,"pressure_offset_pa":load.pressure_offset_pa,"direction":load.direction,"faces":load_faces,"reference_area_m2":load_area,"resultant_n_per_pa":resultant,"source_receipt_sha256":wave.receipt_hash,"source_case_sha256":wave.source_receipt["case_sha256"],"source_solver_sha256":wave.source_receipt["solver_sha256"],"source_csv_sha256":wave.source_receipt["result"]["csv_sha256"],"load_trace_sha256":digest(&load_trace),"interpolation":"piecewise linear; no extrapolation","interpretation":"prescribed 0D pressure scaled to fixed-direction reference traction; no feedback"}));
    let measurement = cfg.measurement_traction.as_ref().zip(pressure_wave.as_ref()).map(|(load, wave)| json!({"source_time_unit_asserted":load.source_time_unit_asserted,"source_pressure_unit_asserted":load.source_pressure_unit_asserted,"source_provenance_asserted":load.source_provenance_asserted,"time_scale_s_per_unit":load.time_scale_s_per_unit,"time_offset_s":load.time_offset_s,"pressure_scale_pa_per_unit":load.pressure_scale_pa_per_unit,"pressure_offset_pa":load.pressure_offset_pa,"direction":load.direction,"faces":load_faces,"reference_area_m2":load_area,"resultant_n_per_pa":resultant,"source_csv_sha256":wave.receipt_hash,"source_samples":wave.times.len(),"source_standard_deviation_present":wave.standard_deviation_present,"source_standard_deviation_range":wave.standard_deviation_range,"pressure_sigma_multiplier":load.pressure_sigma_multiplier,"uncertainty":"coherent source-standard-deviation shift only; no statistical uncertainty propagation","load_trace_sha256":digest(&load_trace),"interpolation":"piecewise linear; no extrapolation","interpretation":"recorded pressure scaled to fixed-direction reference traction; no feedback"}));
    let result = json!({"schema":"heart-electrical-dynamics-result-v1","status":"completed","scope":"one-way activation-driven undamped solid dynamics; research only, not clinical","mesh_sha256":digest(&mesh_bytes),"electrical_run_sha256":digest(&record_bytes),"activation_sha256":digest(&activation),"config_sha256":digest(&config),"trace_sha256":digest(&trace),"diagnostics_sha256":digest(&diagnostics),"series_sha256":digest(&collection),"nodes":nodes,"tetrahedra":cells,"clamped_nodes":clamped,"steps":cfg.steps,"dt_s":cfg.dt_s,"final_time_s":state.time_s(),"electrical_end_time_s":end,"extrapolates_beyond_electrical_run":state.time_s()>end,"assume_no_reactivation_after_electrical_run":cfg.assume_no_reactivation_after_electrical_run,"frames":manifest,"max_free_residual_norm_n":max_residual,"max_absolute_step_energy_residual_j":max_energy_residual,"total_active_work_j":active_work,"total_external_work_j":external_work,"surface_traction":surface,"circulation_traction":circulation,"measurement_traction":measurement,"minimum_jacobian":min_j,"force_tolerance_n":cfg.absolute_force_tolerance_n,"energy_acceptance":{"relative":cfg.relative_energy_residual,"absolute_j":cfg.absolute_energy_residual_j},"reserved_cell_applications":reserved_work,"maximum_total_cell_applications":work_limit,"wall_limit_seconds":WALL_SECS,"provenance_asserted":cfg.provenance,"limitations":"first activation only, heuristic tension, uniform fiber, isotropic material, fixed clamp, optional prescribed reference traction is not follower pressure; no statistical uncertainty propagation; no mechanical feedback to circulation, damping or feedback to electrical activation; no independent electromechanical or clinical validation"});
    write_json(&output.join("run.json.partial"), &result)?;
    fs::rename(output.join("run.json.partial"), output.join("run.json"))?;
    println!(
        "Electrical dynamics complete: {} (research only)",
        output.display()
    );
    Ok(())
}
