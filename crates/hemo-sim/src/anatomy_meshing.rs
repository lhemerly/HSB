//! Geometry-preserving meshing through a trusted, separately installed TetGen.
use super::*;
use hemo_io::tetgen;
use std::io::BufWriter;

const FLAGS: &str = "-pYq1.4/5C";
const NATIVE_WALL_SECONDS: u64 = 120;

pub(super) fn run(args: &[std::ffi::OsString]) -> Result<()> {
    if args.len() == 1 && args[0] == "--help" {
        println!(
            "Usage: hemo-sim mesh-anatomy --anatomy-report anatomy.json --surface surface.vtp --mesher /path/to/tetgen --output NEW_DIRECTORY [--conditioning auto|physical|image-grid]\nRun a separately installed trusted TetGen on an imported closed SI anatomy surface. Auto uses verified half-voxel coordinates when source-grid metadata is present, then restores original source vertices exactly and admits the mesh in physical units. Physical mode retains direct metre coordinates. Fixed surface-preserving quality request, bounded Linux execution and boundary/volume checks. Writes mesh.vtu for prepare-anatomy-solid. No anatomical inference, repair, physiological or clinical acceptance. TetGen is not linked or bundled."
        );
        return Ok(());
    }
    if !cfg!(target_os = "linux") {
        return Err("bounded anatomy meshing requires Linux".into());
    }
    let mut options = HashMap::new();
    let mut it = args.iter();
    while let Some(key) = it.next() {
        let key = key.to_str().ok_or("invalid option")?;
        let value = it.next().ok_or("missing option value")?;
        if ![
            "--anatomy-report",
            "--surface",
            "--mesher",
            "--output",
            "--conditioning",
        ]
        .contains(&key)
            || options.insert(key, value).is_some()
        {
            return Err("unknown or duplicate option".into());
        }
    }
    if ["--anatomy-report", "--surface", "--mesher", "--output"]
        .iter()
        .any(|key| !options.contains_key(key))
    {
        return Err("see mesh-anatomy --help".into());
    }
    let report = bounded_file(Path::new(options["--anatomy-report"]), 1_000_000)?;
    let surface_bytes = bounded_file(Path::new(options["--surface"]), u64::MAX)?;
    let (anatomy_report, surface) = anatomy_solid::read_surface(&report, &surface_bytes)?;
    let mode = options
        .get("--conditioning")
        .map(|v| v.to_str().ok_or("invalid conditioning mode"))
        .transpose()?
        .unwrap_or("auto");
    let conditioning = match mode {
        "physical" => None,
        "auto" => anatomy_conditioning::Conditioning::from_report(&anatomy_report, &surface)?,
        "image-grid" => Some(
            anatomy_conditioning::Conditioning::from_report(&anatomy_report, &surface)?
                .ok_or("image-grid conditioning requires source-grid metadata")?,
        ),
        _ => return Err("conditioning must be auto, physical or image-grid".into()),
    };
    let mesher = Path::new(options["--mesher"]).canonicalize()?;
    let mesher_hash = digest(&bounded_file(&mesher, 64 * 1024 * 1024)?);
    let output = Path::new(options["--output"]);
    private_dir(output)?;
    let output = output.canonicalize()?;
    private_file(&output.join("anatomy.json"))?.write_all(&report)?;
    private_file(&output.join("source-surface.vtp"))?.write_all(&surface_bytes)?;
    if let Some(grid) = &conditioning {
        tetgen::write_smesh(
            &surface,
            BufWriter::new(private_file(&output.join("physical-surface.smesh"))?),
        )?;
        grid.write_smesh(
            &surface,
            BufWriter::new(private_file(&output.join("surface.smesh"))?),
        )?;
    } else {
        tetgen::write_smesh(
            &surface,
            BufWriter::new(private_file(&output.join("surface.smesh"))?),
        )?;
    }
    let log = private_file(&output.join("mesher.log"))?;
    let errlog = log.try_clone()?;
    let mut receipt = json!({
        "schema":"heart-anatomy-meshing-v1", "status":"failed", "coordinate_units":"m",
        "anatomy_report_sha256":digest(&report), "surface_sha256":digest(&surface_bytes),
        "mesher_sha256":mesher_hash, "arguments":[FLAGS,"surface.smesh"],
        "quality_targets":{"radius_edge_ratio":1.4,"minimum_dihedral_degrees":5,"maximum_added_points":null,"guaranteed":false},
        "limits":{"native_wall_seconds":NATIVE_WALL_SECONDS,"native_cpu_seconds":90,"native_address_space_bytes":2147483648u64,"native_file_bytes":100000000,"vertices":null,"tetrahedra":null,"admission_seconds":120},
        "limitations":["Trusted external mesher selected by the operator; executable hash identifies bytes, not authenticated source.","Exact boundary/volume and library mesh admission; not anatomical validity, nonadjacent intersection certification or solver-quality convergence.","No smoothing, surface repair, invented hole/region points or anatomical boundary inference.","TetGen is separately installed and unbundled; its own licensing terms apply."],
        "clinical_validation":false
    });
    receipt["conditioning"] = conditioning
        .as_ref()
        .map(|g| g.receipt.clone())
        .unwrap_or_else(|| json!({"method":"physical","requested_mode":mode}));
    receipt["conditioning"]["requested_mode"] = json!(mode);
    receipt["conditioning"]["native_surface_sha256"] = json!(digest(&bounded_file(
        &output.join("surface.smesh"),
        u64::MAX
    )?));
    let result = (|| -> Result<Value> {
        let mut child = Command::new("setpriv")
            .args([
                "--pdeathsig",
                "KILL",
                "--",
                "/bin/sh",
                "-c",
                "[ \"$PPID\" = \"$1\" ] || exit 125; shift; exec \"$@\"",
                "heart-mesher-parent-guard",
            ])
            .arg(std::process::id().to_string())
            .arg("prlimit")
            .args([
                "--cpu=90",
                "--as=2147483648",
                "--fsize=100000000",
                "--nofile=64",
                "--core=0",
                "--",
            ])
            .arg(&mesher)
            .args([FLAGS, "surface.smesh"])
            .current_dir(&output)
            .env_clear()
            .env("PATH", "/usr/bin:/bin")
            .env("LC_ALL", "C")
            .env("OMP_NUM_THREADS", "1")
            .stdin(Stdio::null())
            .stdout(Stdio::from(log))
            .stderr(Stdio::from(errlog))
            .spawn()?;
        let start = Instant::now();
        let status = loop {
            match child.try_wait() {
                Ok(Some(status)) => break status,
                Ok(None) => {}
                Err(error) => {
                    let _ = child.kill();
                    let _ = child.wait();
                    return Err(error.into());
                }
            }
            if start.elapsed() >= Duration::from_secs(NATIVE_WALL_SECONDS) {
                let _ = child.kill();
                let _ = child.wait();
                return Err("mesher exceeded wall-time limit".into());
            }
            thread::sleep(Duration::from_millis(25));
        };
        receipt["native_elapsed_seconds"] = json!(start.elapsed().as_secs_f64());
        receipt["exit_code"] = json!(status.code());
        if !status.success() {
            return Err("native mesher failed; inspect mesher.log".into());
        }
        let nodes = bounded_file(&output.join("surface.1.node"), 100_000_000)?;
        let elements = bounded_file(&output.join("surface.1.ele"), 100_000_000)?;
        let restored = conditioning
            .as_ref()
            .map(|g| g.restore_nodes(&nodes))
            .transpose()?;
        if let Some(world) = &restored {
            private_file(&output.join("restored.node"))?.write_all(world)?;
            receipt["conditioning"]["restored_node_sha256"] = json!(digest(world));
            receipt["conditioning"]["original_source_coordinates_restored_exactly"] = json!(true);
        }
        let admission = Instant::now();
        let mesh = tetgen::read_linear_tetrahedral(
            std::str::from_utf8(restored.as_deref().unwrap_or(&nodes))?,
            std::str::from_utf8(&elements)?,
            1.0,
            svmp_solid::limits(),
            || admission.elapsed() >= Duration::from_secs(120),
        )?;
        let correspondence = anatomy_solid::match_mesh(&surface, &mesh)?;
        tetgen::write_vtu(
            &mesh,
            BufWriter::new(private_file(&output.join("mesh.vtu"))?),
        )?;
        Ok(
            json!({"mesh_sha256":digest(&bounded_file(&output.join("mesh.vtu"),100_000_000)?),"node_sha256":digest(&nodes),"element_sha256":digest(&elements),"vertices":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"boundary_faces":mesh.boundary_faces().len(),"anatomy_mesh_link":correspondence}),
        )
    })();
    match result {
        Ok(value) => {
            receipt["status"] = json!("meshed_unvalidated");
            receipt["result"] = value;
        }
        Err(error) => {
            receipt["error"] = json!(error.to_string());
        }
    }
    // Native output is retained inside a private directory; keep file modes
    // private as well. Unknown output trees are never traversed or removed.
    for entry in fs::read_dir(&output)? {
        let entry = entry?;
        if entry.file_type()?.is_file() {
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                fs::set_permissions(entry.path(), fs::Permissions::from_mode(0o600))?;
            }
        }
    }
    if let Ok(log) = bounded_file(&output.join("mesher.log"), 100_000_000) {
        receipt["mesher_log_sha256"] = json!(digest(&log));
    }
    write_json(&output.join("meshing.json"), &receipt)?;
    if receipt["status"] != "meshed_unvalidated" {
        return Err("anatomy meshing failed; inspect meshing.json and mesher.log".into());
    }
    println!(
        "Meshed geometry-linked research anatomy: {}",
        output.display()
    );
    Ok(())
}
