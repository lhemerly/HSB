//! One-way, bounded electrical activation to static active solid research preview.
use super::*;
use hemo_geom::volume::VolumeLimits;
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use hemo_mechanics::{
    Constraint,
    hyperelastic::{
        Material, active,
        static_solve::{self, Options},
    },
};
use std::ffi::OsString;

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Config {
    schema: String,
    sample_time_s: f64,
    pulse_duration_s: f64,
    peak_tension_pa: f64,
    fiber: [f64; 3],
    young_modulus_pa: f64,
    poisson_ratio: f64,
    clamp_box_min_m: [f64; 3],
    clamp_box_max_m: [f64; 3],
    provenance: String,
}

pub(super) fn parse_activation(
    raw: &[u8],
    mesh: &hemo_geom::volume::TetrahedralMesh,
    end: f64,
) -> Result<Vec<Option<f64>>> {
    let content = std::str::from_utf8(raw)?;
    let mut lines = content.lines();
    if lines.next() != Some("node_id,x_m,y_m,z_m,activation_s") {
        return Err("invalid activation header".into());
    }
    let mut times = Vec::with_capacity(mesh.vertices_m().len());
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        let line = lines.next().ok_or("missing activation row")?;
        let fields: Vec<_> = line.split(',').collect();
        if fields.len() != 5 || fields[0].parse::<usize>()? != i {
            return Err("invalid activation node order".into());
        }
        for j in 0..3 {
            let v = fields[j + 1].parse::<f64>()?;
            if !v.is_finite() || v != p[j] {
                return Err("activation coordinates do not match mesh".into());
            }
        }
        let t = if fields[4].is_empty() {
            None
        } else {
            let t: f64 = fields[4].parse()?;
            if !t.is_finite() || t < 0.0 || t > end {
                return Err("invalid activation time".into());
            }
            Some(t)
        };
        times.push(t);
    }
    if lines.next().is_some() {
        return Err("extra activation rows".into());
    }
    Ok(times)
}

fn tension(
    mesh: &hemo_geom::volume::TetrahedralMesh,
    times: &[Option<f64>],
    cfg: &Config,
) -> Result<Vec<f64>> {
    tension_at(
        mesh,
        times,
        cfg.sample_time_s,
        cfg.pulse_duration_s,
        cfg.peak_tension_pa,
    )
}

pub(super) fn tension_at(
    mesh: &hemo_geom::volume::TetrahedralMesh,
    times: &[Option<f64>],
    time_s: f64,
    duration_s: f64,
    peak_pa: f64,
) -> Result<Vec<f64>> {
    if times.len() != mesh.vertices_m().len()
        || !time_s.is_finite()
        || time_s < 0.0
        || !duration_s.is_finite()
        || duration_s <= 0.0
        || !peak_pa.is_finite()
        || peak_pa < 0.0
    {
        return Err("invalid tension inputs".into());
    }
    let mut result = Vec::with_capacity(mesh.cells().len());
    for cell in mesh.cells() {
        let mut value = 0.0;
        for &id in cell {
            if let Some(start) = times[id as usize] {
                let elapsed = time_s - start;
                if elapsed >= 0.0 && elapsed < duration_s {
                    value +=
                        peak_pa * (std::f64::consts::PI * elapsed / duration_s).sin().powi(2) / 4.0;
                }
            }
        }
        if !value.is_finite() {
            return Err("nonfinite tension".into());
        }
        result.push(value);
    }
    Ok(result)
}

type Kinematics<'a> = (&'a [[f64; 3]], &'a [[f64; 3]]);

pub(super) fn vtu(
    mesh: &hemo_geom::volume::TetrahedralMesh,
    displacement: &[[f64; 3]],
    tension: &[f64],
    dynamic: Option<Kinematics<'_>>,
) -> Result<Vec<u8>> {
    if displacement.len() != mesh.vertices_m().len()
        || tension.len() != mesh.cells().len()
        || displacement
            .iter()
            .flatten()
            .chain(tension)
            .any(|v| !v.is_finite())
        || dynamic.is_some_and(|(v, a)| {
            v.len() != displacement.len()
                || a.len() != displacement.len()
                || v.iter()
                    .flatten()
                    .chain(a.iter().flatten())
                    .any(|x| !x.is_finite())
        })
    {
        return Err("invalid mechanics VTU fields".into());
    }
    let mut out = Vec::new();
    writeln!(
        out,
        "<?xml version=\"1.0\"?><VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\">",
        mesh.vertices_m().len(),
        mesh.cells().len()
    )?;
    writeln!(
        out,
        "<PointData><DataArray type=\"Float64\" Name=\"displacement_m\" NumberOfComponents=\"3\" format=\"ascii\">"
    )?;
    for u in displacement {
        writeln!(out, "{:.17e} {:.17e} {:.17e}", u[0], u[1], u[2])?;
    }
    if let Some((velocity, acceleration)) = dynamic {
        writeln!(
            out,
            "</DataArray><DataArray type=\"Float64\" Name=\"velocity_m_s\" NumberOfComponents=\"3\" format=\"ascii\">"
        )?;
        for v in velocity {
            writeln!(out, "{:.17e} {:.17e} {:.17e}", v[0], v[1], v[2])?;
        }
        writeln!(
            out,
            "</DataArray><DataArray type=\"Float64\" Name=\"acceleration_m_s2\" NumberOfComponents=\"3\" format=\"ascii\">"
        )?;
        for a in acceleration {
            writeln!(out, "{:.17e} {:.17e} {:.17e}", a[0], a[1], a[2])?;
        }
    }
    writeln!(
        out,
        "</DataArray></PointData><CellData><DataArray type=\"Float64\" Name=\"active_tension_pa\" format=\"ascii\">"
    )?;
    for t in tension {
        writeln!(out, "{t:.17e}")?;
    }
    writeln!(
        out,
        "</DataArray></CellData><Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">"
    )?;
    for p in mesh.vertices_m() {
        writeln!(out, "{:.17e} {:.17e} {:.17e}", p.x, p.y, p.z)?;
    }
    writeln!(
        out,
        "</DataArray></Points><Cells><DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">"
    )?;
    for c in mesh.cells() {
        writeln!(out, "{} {} {} {}", c[0], c[1], c[2], c[3])?;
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
        return Err("VTU output size limit".into());
    }
    Ok(out)
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    const HELP: &str = "Usage: hemo-sim electrical-mechanics --mesh ORIGINAL.vtu --electrical-run RUN_DIR --config CONFIG.json --output NEW_DIRECTORY\nComputes a one-way static research mechanics snapshot from BR77 activation. Not clinical.";
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let mut opts = HashMap::new();
    let mut iter = args.iter();
    while let Some(k) = iter.next() {
        let key = k.to_str().ok_or("invalid option")?;
        if opts
            .insert(key, iter.next().ok_or("missing option value")?)
            .is_some()
        {
            return Err("duplicate option".into());
        }
    }
    if opts.len() != 4
        || !["--mesh", "--electrical-run", "--config", "--output"]
            .iter()
            .all(|k| opts.contains_key(k))
    {
        return Err(HELP.into());
    }
    let mesh_bytes = bounded_file(Path::new(opts["--mesh"]), MAX_ARTIFACT)?;
    let config = bounded_file(Path::new(opts["--config"]), MAX_INPUT)?;
    let cfg: Config = serde_json::from_value(serde_json::from_slice::<Unique>(&config)?.0)?;
    if cfg.schema != "heart-electrical-mechanics-v1"
        || !cfg.sample_time_s.is_finite()
        || cfg.sample_time_s < 0.0
        || !cfg.pulse_duration_s.is_finite()
        || cfg.pulse_duration_s <= 0.0
        || !cfg.peak_tension_pa.is_finite()
        || cfg.peak_tension_pa < 0.0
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
    {
        return Err("invalid mechanics configuration".into());
    }
    let source = Path::new(opts["--electrical-run"]);
    let record_bytes = bounded_file(&source.join("run.json"), MAX_INPUT)?;
    let record = serde_json::from_slice::<Unique>(&record_bytes)?.0;
    let electric_config = bounded_file(&source.join("config.json"), MAX_INPUT)?;
    let activation = bounded_file(&source.join("activation.csv"), MAX_OUTPUT)?;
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
    if cfg.sample_time_s > end {
        return Err("sample time exceeds electrical run".into());
    }
    let started = Instant::now();
    let cancelled = || started.elapsed() > Duration::from_secs(WALL_SECS);
    let source_mesh = read_tetrahedral(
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
    let imported = source_mesh.into_si(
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
    if record["nodes"].as_u64() != Some(mesh.vertices_m().len() as u64)
        || record["tetrahedra"].as_u64() != Some(mesh.cells().len() as u64)
    {
        return Err("electrical mesh dimensions mismatch".into());
    }
    let times = parse_activation(&activation, mesh, end)?;
    let tensions = tension(mesh, &times, &cfg)?;
    let fibers = vec![cfg.fiber; mesh.cells().len()];
    let mut constraints = Vec::new();
    let mut clamped = vec![false; mesh.vertices_m().len()];
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        if (0..3).all(|j| p[j] >= cfg.clamp_box_min_m[j] && p[j] <= cfg.clamp_box_max_m[j]) {
            clamped[i] = true;
            for axis in 0..3 {
                constraints.push(Constraint {
                    vertex: i,
                    axis,
                    displacement_m: 0.0,
                });
            }
        }
    }
    if constraints.is_empty() || clamped.iter().all(|v| *v) {
        return Err("clamp must contain some but not all nodes".into());
    }
    let zero = vec![[0.0; 3]; mesh.vertices_m().len()];
    let material = Material {
        young_modulus_pa: cfg.young_modulus_pa,
        poisson_ratio: cfg.poisson_ratio,
    };
    let field = active::Field {
        reference_fibers: &fibers,
        tension_pa: &tensions,
    };
    let initial = active::evaluate(mesh, material, &zero, field, Default::default(), cancelled)?;
    let initial_residual = initial
        .internal_force_n
        .iter()
        .zip(&clamped)
        .filter(|(_, fixed)| !**fixed)
        .flat_map(|(force, _)| force.iter())
        .fold(0.0_f64, |norm, &value| norm.hypot(value));
    if !initial_residual.is_finite() || (initial_residual > 0.0 && initial_residual < 1e-18) {
        return Err("initial free force is too small for the supported tolerance".into());
    }
    let target = (initial_residual * 1e-6).max(1e-18);
    let options = Options {
        maximum_cell_applications: 100_000_000,
        absolute_tolerance_n: target,
        ..Options::default()
    };
    let solution = static_solve::solve_active(
        mesh,
        material,
        &zero,
        &zero,
        &constraints,
        field,
        options,
        cancelled,
    )?;
    let mut displacement = Vec::new();
    writeln!(displacement, "node_id,x_m,y_m,z_m,ux_m,uy_m,uz_m")?;
    for (i, (p, u)) in mesh
        .vertices_m()
        .iter()
        .zip(&solution.displacement_m)
        .enumerate()
    {
        writeln!(
            displacement,
            "{i},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            p.x, p.y, p.z, u[0], u[1], u[2]
        )?;
    }
    let mut cell_output = Vec::new();
    writeln!(cell_output, "cell_id,active_tension_pa")?;
    for (i, t) in tensions.iter().enumerate() {
        writeln!(cell_output, "{i},{t:.17e}")?;
    }
    let vtk = vtu(mesh, &solution.displacement_m, &tensions, None)?;
    let output = Path::new(opts["--output"]);
    private_dir(output)?;
    private_file(&output.join("config.json"))?.write_all(&config)?;
    private_file(&output.join("displacement.csv"))?.write_all(&displacement)?;
    private_file(&output.join("tension.csv"))?.write_all(&cell_output)?;
    private_file(&output.join("mechanics.vtu"))?.write_all(&vtk)?;
    let info = json!({"schema":"heart-electrical-mechanics-result-v1","status":"completed","scope":"one-way static active solid snapshot; research only, not clinical","mesh_sha256":digest(&mesh_bytes),"electrical_run_sha256":digest(&record_bytes),"activation_sha256":digest(&activation),"config_sha256":digest(&config),"displacement_sha256":digest(&displacement),"tension_sha256":digest(&cell_output),"mechanics_vtu_sha256":digest(&vtk),"nodes":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"clamped_nodes":constraints.len()/3,"initial_free_residual_norm_n":initial_residual,"residual_tolerance_n":target,"free_residual_norm_n":solution.free_residual_norm_n,"newton_iterations":solution.iterations,"linear_iterations":solution.linear_iterations,"sample_time_s":cfg.sample_time_s,"electrical_end_time_s":end,"provenance_asserted":cfg.provenance,"limitations":"first activation only, heuristic sine-squared tension, uniform fiber and isotropic neo-Hookean material, fixed clamp, no pressure or feedback, static equilibrium, no independent clinical validation"});
    write_json(&output.join("run.json.partial"), &info)?;
    fs::rename(output.join("run.json.partial"), output.join("run.json"))?;
    println!(
        "Electrical-mechanics snapshot complete: {} (research only)",
        output.display()
    );
    Ok(())
}
