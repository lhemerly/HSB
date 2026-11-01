//! Bounded experimental BR77 tissue simulation on a caller-supplied VTU mesh.
use super::*;
use hemo_electrophysiology::{
    Conductivity, Model as DiffusionModel,
    beeler_reuter::{EquationVariant, State as CellState},
    beeler_reuter_tissue::{Model as TissueModel, WorkLimits},
};
use hemo_geom::volume::VolumeLimits;
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use std::ffi::OsString;

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Config {
    schema: String,
    mesh_scale_to_m: f64,
    mesh_units_asserted: String,
    fiber: [f64; 3],
    longitudinal_diffusion_m2_s: f64,
    transverse_diffusion_m2_s: f64,
    time_step_ms: f64,
    steps: usize,
    sample_every_steps: usize,
    pulse_steps: usize,
    stimulus_ua_mm2: f64,
    stimulus_box_min_m: [f64; 3],
    stimulus_box_max_m: [f64; 3],
    activation_threshold_mv: f64,
    probe_nodes: Vec<usize>,
    provenance: String,
    #[serde(default)]
    equation_variant: Variant,
}

#[derive(Clone, Copy, Default, serde::Deserialize)]
#[serde(rename_all = "kebab-case")]
enum Variant {
    #[default]
    Cellml,
    CepsRounded,
}

impl Variant {
    fn model(self) -> EquationVariant {
        match self {
            Self::Cellml => EquationVariant::Cellml,
            Self::CepsRounded => EquationVariant::CepsRoundedRates,
        }
    }
    fn label(self) -> &'static str {
        match self {
            Self::Cellml => "cellml",
            Self::CepsRounded => "ceps-rounded",
        }
    }
}

#[allow(clippy::manual_is_multiple_of)] // Preserve workspace MSRV.
fn config_check(c: &Config) -> Result<()> {
    if c.schema != "heart-br77-mesh-run-v1" {
        return Err("unsupported electrical configuration".into());
    }
    for text in [&c.mesh_units_asserted, &c.provenance] {
        if text.trim().is_empty() || text.len() > 256 || text.chars().any(char::is_control) {
            return Err("invalid units or provenance".into());
        }
    }
    if !c.mesh_scale_to_m.is_finite()
        || c.mesh_scale_to_m <= 0.0
        || !c.time_step_ms.is_finite()
        || c.time_step_ms <= 0.0
        || !c.stimulus_ua_mm2.is_finite()
        || c.stimulus_ua_mm2 == 0.0
        || !c.activation_threshold_mv.is_finite()
    {
        return Err("invalid scale, timestep, stimulus or threshold".into());
    }
    if c.steps == 0
        || c.steps > 80_000
        || c.sample_every_steps == 0
        || c.steps % c.sample_every_steps != 0
        || c.pulse_steps == 0
        || c.pulse_steps > c.steps
    {
        return Err("invalid step or sampling counts".into());
    }
    if c.probe_nodes.is_empty()
        || c.probe_nodes.len() > 64
        || c.probe_nodes.iter().copied().collect::<HashSet<_>>().len() != c.probe_nodes.len()
    {
        return Err("probe nodes must be unique and bounded".into());
    }
    if c.stimulus_box_min_m
        .iter()
        .chain(&c.stimulus_box_max_m)
        .any(|x| !x.is_finite())
        || (0..3).any(|i| c.stimulus_box_min_m[i] > c.stimulus_box_max_m[i])
    {
        return Err("invalid stimulus box".into());
    }
    if c.fiber.iter().any(|v| !v.is_finite())
        || !c.longitudinal_diffusion_m2_s.is_finite()
        || c.longitudinal_diffusion_m2_s <= 0.0
        || !c.transverse_diffusion_m2_s.is_finite()
        || c.transverse_diffusion_m2_s <= 0.0
    {
        return Err("invalid diffusion settings".into());
    }
    let rows = (c.steps / c.sample_every_steps + 1)
        .checked_mul(c.probe_nodes.len())
        .ok_or("trace size overflow")?;
    if rows > 100_000 {
        return Err("trace row limit".into());
    }
    Ok(())
}

fn activation_vtu(
    mesh: &hemo_geom::volume::TetrahedralMesh,
    times: &[Option<f64>],
    cells: &[CellState],
) -> Result<Vec<u8>> {
    if times.len() != mesh.vertices_m().len() || cells.len() != times.len() {
        return Err("activation export size mismatch".into());
    }
    let mut out = Vec::new();
    writeln!(out, "<?xml version=\"1.0\"?>")?;
    writeln!(
        out,
        "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\">",
        times.len(),
        mesh.cells().len()
    )?;
    writeln!(
        out,
        "<PointData><DataArray type=\"Float64\" Name=\"activation_time_s\" format=\"ascii\">"
    )?;
    for time in times {
        let t = time.unwrap_or(-1.0);
        if !t.is_finite() {
            return Err("nonfinite activation time".into());
        }
        writeln!(out, "{t:.17e}")?;
    }
    writeln!(
        out,
        "</DataArray><DataArray type=\"UInt8\" Name=\"activated\" format=\"ascii\">"
    )?;
    for time in times {
        writeln!(out, "{}", u8::from(time.is_some()))?;
    }
    writeln!(
        out,
        "</DataArray><DataArray type=\"Float64\" Name=\"final_voltage_mv\" format=\"ascii\">"
    )?;
    for cell in cells {
        if !cell.voltage_mv.is_finite() {
            return Err("nonfinite voltage".into());
        }
        writeln!(out, "{:.17e}", cell.voltage_mv)?;
    }
    writeln!(
        out,
        "</DataArray></PointData><Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">"
    )?;
    for p in mesh.vertices_m() {
        writeln!(out, "{:.17e} {:.17e} {:.17e}", p.x, p.y, p.z)?;
    }
    writeln!(
        out,
        "</DataArray></Points><Cells><DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">"
    )?;
    for cell in mesh.cells() {
        writeln!(out, "{} {} {} {}", cell[0], cell[1], cell[2], cell[3])?;
    }
    writeln!(
        out,
        "</DataArray><DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">"
    )?;
    for i in 1..=mesh.cells().len() {
        write!(out, "{} ", i * 4)?;
    }
    writeln!(
        out,
        "</DataArray><DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">"
    )?;
    for _ in mesh.cells() {
        write!(out, "10 ")?;
    }
    writeln!(
        out,
        "</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>"
    )?;
    if out.len() as u64 > MAX_OUTPUT {
        return Err("activation VTU size limit".into());
    }
    Ok(out)
}

#[allow(clippy::manual_is_multiple_of)] // Preserve workspace MSRV.
pub(super) fn run(args: &[OsString]) -> Result<()> {
    const HELP: &str = "Usage: hemo-sim electrical --mesh TETRAHEDRAL.vtu --config CONFIG.json --output NEW_DIRECTORY\nRuns bounded experimental Beeler-Reuter tissue on a supplied mesh. Not a human-calibrated model; research only.";
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let mut opts = HashMap::new();
    let mut it = args.iter();
    while let Some(key) = it.next() {
        let key = key.to_str().ok_or("invalid option")?;
        let value = it.next().ok_or("missing option value")?;
        if opts.insert(key, value).is_some() {
            return Err("duplicate option".into());
        }
    }
    if opts.len() != 3
        || !["--mesh", "--config", "--output"]
            .iter()
            .all(|k| opts.contains_key(k))
    {
        return Err(HELP.into());
    }
    let mesh_bytes = bounded_file(Path::new(opts["--mesh"]), MAX_ARTIFACT)?;
    let config = bounded_file(Path::new(opts["--config"]), MAX_INPUT)?;
    let cfg: Config = serde_json::from_value(serde_json::from_slice::<Unique>(&config)?.0)?;
    config_check(&cfg)?;
    let start = Instant::now();
    let cancelled = || start.elapsed() > Duration::from_secs(WALL_SECS);
    let vtu_limits = VtuLimits {
        input_bytes: MAX_ARTIFACT as usize,
        decoded_bytes: MAX_ARTIFACT as usize,
        vertices: 5000,
        cells: 25_000,
        selected_arrays: 0,
    };
    let volume_limits = VolumeLimits {
        maximum_vertices: 5000,
        maximum_cells: 25_000,
        maximum_face_records: 100_000,
        ..VolumeLimits::default()
    };
    let input = read_tetrahedral(&mesh_bytes, &[], vtu_limits, cancelled)?;
    let imported = input.into_si(cfg.mesh_scale_to_m, volume_limits, cancelled)?;
    let mesh = &imported.mesh;
    let nodes = mesh.vertices_m().len();
    let cells = mesh.cells().len();
    if cfg.probe_nodes.iter().any(|&n| n >= nodes) {
        return Err("probe node out of range".into());
    }
    let node_work = nodes.checked_mul(cfg.steps).ok_or("nodal work overflow")?;
    let cell_work = cells.checked_mul(cfg.steps).ok_or("cell work overflow")?;
    if node_work > 100_000_000 || cell_work > 200_000_000 {
        return Err("electrical cumulative work limit".into());
    }
    let c = Conductivity {
        fiber: cfg.fiber,
        longitudinal_m2_s: cfg.longitudinal_diffusion_m2_s,
        transverse_m2_s: cfg.transverse_diffusion_m2_s,
    };
    let diffusion =
        DiffusionModel::new(mesh, &vec![c; cells], None, Default::default(), cancelled)?;
    let dt = cfg.time_step_ms / 1000.0;
    if !dt.is_finite() || dt <= 0.0 || dt > diffusion.diffusion_step_limit_s() {
        return Err("timestep exceeds diffusion limit".into());
    }
    let tissue = TissueModel::new_with_variant(&diffusion, cfg.equation_variant.model())?;
    let mut state = tissue.initial_state(
        &vec![CellState::default(); nodes],
        cfg.activation_threshold_mv,
        None,
        cancelled,
    )?;
    let mut selected = 0usize;
    let source: Vec<f64> = mesh
        .cells()
        .iter()
        .map(|ids| {
            let within = ids.iter().all(|&id| {
                let p = mesh.vertices_m()[id as usize];
                (0..3).all(|axis| {
                    p[axis] >= cfg.stimulus_box_min_m[axis]
                        && p[axis] <= cfg.stimulus_box_max_m[axis]
                })
            });
            if within {
                selected += 1;
                cfg.stimulus_ua_mm2
            } else {
                0.0
            }
        })
        .collect();
    if selected == 0 {
        return Err("stimulus box contains no complete tetrahedra".into());
    }
    let pulse = tissue.project_cell_stimulus(&source, cells, cancelled)?;
    let zero = vec![0.0; nodes];
    let limits = WorkLimits {
        maximum_nodal_updates: nodes,
        maximum_cell_applications: cells,
    };
    let output = Path::new(opts["--output"]);
    private_dir(output)?;
    let mut trace = Vec::new();
    writeln!(
        trace,
        "probe_id,node_id,x_m,y_m,z_m,time_ms,voltage_mv,m,h,j,calcium,d,f,x1"
    )?;
    for step in 0..=cfg.steps {
        if step % cfg.sample_every_steps == 0 {
            for (probe_id, &node_id) in cfg.probe_nodes.iter().enumerate() {
                let p = mesh.vertices_m()[node_id];
                let cell = state.cells()[node_id];
                writeln!(
                    trace,
                    "{probe_id},{node_id},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                    p.x,
                    p.y,
                    p.z,
                    state.time_s() * 1000.0,
                    cell.voltage_mv,
                    cell.m,
                    cell.h,
                    cell.j,
                    cell.calcium,
                    cell.d,
                    cell.f,
                    cell.x1
                )?;
                if trace.len() as u64 > MAX_OUTPUT {
                    return Err("trace output size limit".into());
                }
            }
        }
        if step < cfg.steps {
            state = tissue.step(
                &state,
                dt,
                if step < cfg.pulse_steps {
                    &pulse
                } else {
                    &zero
                },
                limits,
                cancelled,
            )?;
        }
    }
    let mut activation = Vec::new();
    writeln!(activation, "node_id,x_m,y_m,z_m,activation_s")?;
    let mut activated = 0usize;
    for (i, (p, time)) in mesh
        .vertices_m()
        .iter()
        .zip(state.electrical().activation_times_s())
        .enumerate()
    {
        if let Some(time) = time {
            activated += 1;
            writeln!(
                activation,
                "{i},{:.17e},{:.17e},{:.17e},{time:.17e}",
                p.x, p.y, p.z
            )?;
        } else {
            writeln!(activation, "{i},{:.17e},{:.17e},{:.17e},", p.x, p.y, p.z)?;
        }
    }
    let mut stimulus = Vec::new();
    writeln!(
        stimulus,
        "node_id,x_m,y_m,z_m,source_ua_mm2,lumped_volume_m3"
    )?;
    for (i, ((p, s), mass)) in mesh
        .vertices_m()
        .iter()
        .zip(&pulse)
        .zip(diffusion.lumped_volumes_m3())
        .enumerate()
    {
        writeln!(
            stimulus,
            "{i},{:.17e},{:.17e},{:.17e},{s:.17e},{mass:.17e}",
            p.x, p.y, p.z
        )?;
    }
    let vtu = activation_vtu(mesh, state.electrical().activation_times_s(), state.cells())?;
    private_file(&output.join("config.json"))?.write_all(&config)?;
    private_file(&output.join("trace.csv"))?.write_all(&trace)?;
    private_file(&output.join("activation.csv"))?.write_all(&activation)?;
    private_file(&output.join("activation.vtu"))?.write_all(&vtu)?;
    private_file(&output.join("stimulus.csv"))?.write_all(&stimulus)?;
    let record = json!({"schema":"heart-br77-mesh-result-v1","status":"completed","scope":"historical BR77 tissue model, research only; not human-calibrated or clinical validation","mesh_sha256":digest(&mesh_bytes),"config_sha256":digest(&config),"mesh_units_asserted":cfg.mesh_units_asserted,"provenance_asserted":cfg.provenance,"equation_variant":cfg.equation_variant.label(),"nodes":nodes,"tetrahedra":cells,"stimulated_cells":selected,"activated_nodes":activated,"steps":cfg.steps,"sample_every_steps":cfg.sample_every_steps,"samples_per_probe":cfg.steps/cfg.sample_every_steps+1,"end_time_s":state.time_s(),"diffusion_step_limit_s":diffusion.diffusion_step_limit_s(),"node_work":node_work,"cell_work":cell_work,"wall_limit_seconds":WALL_SECS,"trace_sha256":digest(&trace),"activation_sha256":digest(&activation),"activation_vtu_sha256":digest(&vtu),"stimulus_sha256":digest(&stimulus),"mesh_input_copied":false,"external_solver_run":false,"limitations":"uniform fiber and diffusion; cellwise box stimulus; default BR77 initial state; no external solver validation or clinical use"});
    write_json(&output.join("run.json.partial"), &record)?;
    fs::rename(output.join("run.json.partial"), output.join("run.json"))?;
    println!(
        "Electrical tissue run complete: {} ({activated}/{nodes} activated; research only)",
        output.display()
    );
    Ok(())
}
