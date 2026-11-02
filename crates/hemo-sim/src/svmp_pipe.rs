//! Execute pinned public pipe/LV cases with a trusted native svMultiPhysics.
//! Process completion is explicitly separate from numerical benchmark acceptance.
use super::*;
use std::ffi::OsString;

const MANIFEST: &[u8] = include_bytes!("../../../docs/evidence/svmultiphysics-pipe-reference.json");
const LV_MANIFEST: &[u8] =
    include_bytes!("../../../docs/evidence/svmultiphysics-lv-reference.json");
const COUPLED_MANIFEST: &[u8] =
    include_bytes!("../../../docs/evidence/svmultiphysics-lv-coupled-reference.json");
const ACTIVATION_MANIFEST: &[u8] =
    include_bytes!("../../../docs/evidence/svmultiphysics-electromechanics-reference.json");
const CONTRACTION_MANIFEST: &[u8] =
    include_bytes!("../../../docs/evidence/svmultiphysics-active-lv-reference.json");
const BUILD_SOURCE_MANIFEST: &[u8] =
    include_bytes!("../../../docs/evidence/svmultiphysics-build-source-manifest.json");

pub(super) fn build_context(bytes: &[u8], solver_hash: &str) -> Result<Value> {
    let record = serde_json::from_slice::<Unique>(bytes)?.0;
    let source_manifest: Value = serde_json::from_slice(BUILD_SOURCE_MANIFEST)?;
    let files = source_manifest["files"]
        .as_array()
        .ok_or("invalid built-in build manifest")?;
    let total: u64 = files.iter().map(|v| v["size"].as_u64().unwrap_or(0)).sum();
    if record["schema"] != "heart-svmultiphysics-source-build-v1"
        || record["status"] != "completed"
        || record["solver_sha256"] != solver_hash
        || record["source"]["repository"] != source_manifest["repository"]
        || record["source"]["revision"] != source_manifest["revision"]
        || record["source"]["manifest_sha256"] != digest(BUILD_SOURCE_MANIFEST)
        || record["source"]["files_verified"].as_u64() != Some(files.len() as u64)
        || record["source"]["bytes_verified"].as_u64() != Some(total)
        || record["source_after_build"] != record["source"]
    {
        return Err(
            "source-build record does not match the pinned source profile and executable".into(),
        );
    }
    Ok(
        json!({"record_sha256":digest(bytes),"source_revision":source_manifest["revision"],"source_manifest_sha256":digest(BUILD_SOURCE_MANIFEST),"files_verified_in_record":files.len(),"solver_sha256":solver_hash,"identity_limits":"record and binary hashes match; records are not authenticated and do not prove dynamic library loading or simulation accuracy"}),
    )
}

fn checked_input(source: &Path, descriptor: &Value) -> Result<Vec<u8>> {
    checked_input_limit(source, descriptor, MAX_INPUT)
}

fn checked_input_limit(source: &Path, descriptor: &Value, limit: u64) -> Result<Vec<u8>> {
    let bytes = bounded_file(source, limit)?;
    if descriptor["size"].as_u64() != Some(bytes.len() as u64)
        || descriptor["sha256"].as_str() != Some(digest(&bytes).as_str())
    {
        return Err(format!("pinned case input mismatch: {}", source.display()).into());
    }
    Ok(bytes)
}

fn save_receipt(output: &Path, receipt: &Value) -> Result<()> {
    write_json(&output.join("execution.next.json"), receipt)?;
    fs::rename(
        output.join("execution.next.json"),
        output.join("execution.json"),
    )?;
    Ok(())
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    run_pinned(args, Kind::Pipe)
}

pub(super) fn run_lv(args: &[OsString]) -> Result<()> {
    run_pinned(args, Kind::Lv)
}

pub(super) fn inflate_lv(args: &[OsString]) -> Result<()> {
    run_pinned(args, Kind::Inflation)
}

pub(super) fn couple_lv(args: &[OsString]) -> Result<()> {
    run_pinned(args, Kind::Coupled)
}
pub(super) fn fill_lv(args: &[OsString]) -> Result<()> {
    run_pinned(args, Kind::Filling)
}
pub(super) fn activation(args: &[OsString]) -> Result<()> {
    run_pinned(args, Kind::Activation)
}
pub(super) fn contract_lv(args: &[OsString]) -> Result<()> {
    run_pinned(args, Kind::Contraction)
}

#[derive(PartialEq, Eq)]
enum Kind {
    Pipe,
    Lv,
    Inflation,
    Coupled,
    Filling,
    Activation,
    Contraction,
}

fn retain_inputs(parent: &Path, inputs: &[(String, Vec<u8>)]) -> Result<()> {
    for (name, bytes) in inputs {
        let path = parent.join(name);
        let mut builder = fs::DirBuilder::new();
        builder.recursive(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        builder.create(path.parent().ok_or("invalid built-in path")?)?;
        private_file(&path)?.write_all(bytes)?;
    }
    Ok(())
}

fn run_pinned(args: &[OsString], kind: Kind) -> Result<()> {
    let activation = kind == Kind::Activation;
    let contraction = kind == Kind::Contraction;
    let lv = kind != Kind::Pipe && !activation;
    let full = kind == Kind::Inflation;
    let filling = kind == Kind::Filling;
    let coupled = kind == Kind::Coupled || filling;
    let changed = full || coupled || activation || contraction;
    let command_name = if contraction {
        "contract-lv"
    } else if activation {
        "activation-slab"
    } else if filling {
        "fill-lv"
    } else if coupled {
        "couple-lv"
    } else if full {
        "inflate-lv"
    } else if lv {
        "run-3d-lv"
    } else {
        "run-3d-pipe"
    };
    let description = if contraction {
        "one-second published anisotropic active LV experiment"
    } else if activation {
        "fixed TTP / active-stress cardiac slab experiment"
    } else if filling {
        "one-second finite-pressure passive LV filling"
    } else if coupled {
        "three-step native passive LV / svZeroDSolver coupling"
    } else if full {
        "one-second idealized passive LV inflation"
    } else if lv {
        "hash-pinned public five-step passive NeoHookean LV"
    } else {
        "hash-pinned public five-step FSI pipe"
    };
    let manifest_bytes = if contraction {
        CONTRACTION_MANIFEST
    } else if activation {
        ACTIVATION_MANIFEST
    } else if coupled {
        COUPLED_MANIFEST
    } else if lv {
        LV_MANIFEST
    } else {
        MANIFEST
    };
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        if contraction {
            println!(
                "Usage: hemo-sim contract-lv --solver SVMULTIPHYSICS --build-record BUILD.json --case-dir PINNED_ACTIVE_LV --runtime-prefix OPENMPI_PREFIX --library-dir DIRECTORY [--library-dir DIRECTORY ...] --output NEW_DIRECTORY [--time-step 0.005|0.001] [--active-scale 0..1.5] [--pressure-scale 0.5..1.5] [--loading-profile upstream|published-ode]\nOne second on the published idealized anisotropic LV, using prescribed tension, nonphysiological pressure and Robin support. Defaults: 5ms tissue step, scale factors 1, original upstream loads. published-ode uses separately verified solutions of the same published loading equations; its native accuracy is under assessment. All native steps retained; twenty deformation frames. Linux, trusted native runtime, no Python runtime. CPU/wall limits: 1800/2100s at 5ms, 5400/5700s at 1ms; 8GiB address space. Reports convergence separately; independent displacement accuracy remains unaccepted; no electrical/circuit/patient or medical acceptance."
            );
            return Ok(());
        }
        if activation {
            println!(
                "Usage: hemo-sim activation-slab --solver SVMULTIPHYSICS --build-record BUILD.json --case-dir VERIFIED_CASE_ROOT --runtime-prefix OPENMPI_PREFIX --library-dir DIRECTORY [--library-dir DIRECTORY ...] --output NEW_DIRECTORY [--model Regazzoni|NashPanfilov|LandNiederer] [--duration-ms 1..20] [--ionic-step-ms 0.01|0.1|1]\nFixed 4305-node public slab, 1 ms steps; defaults Regazzoni, 20 ms and 0.01 ms ionic integration. Use ionic step 1 only to reproduce the original reference. Linux, trusted native runtime, no Python runtime. Retains electrical/calcium/tension/deformation fields, all native results, first-step reference comparison and every structural stopping status. Iteration exhaustion is reported explicitly; process completion does not imply convergence, a heartbeat or medical validation."
            );
            return Ok(());
        }
        println!(
            "Usage: hemo-sim {command_name} --solver SVMULTIPHYSICS --case-dir PINNED_PUBLIC_CASE --runtime-prefix OPENMPI_PREFIX --library-dir DIRECTORY [--library-dir DIRECTORY ...] --output NEW_DIRECTORY [--build-record BUILD.json]\nRuns only the {description}. Linux; trusted native executable and runtime required. One singleton MPI rank. No Python runtime required. An optional build record must match the pinned source profile and executable hash. Process completion is separate from numerical benchmark acceptance. LV retains upstream CGS input, with explicit output-unit mapping and an offline deformation view. No anatomical or medical acceptance."
        );
        if full {
            println!(
                "Experiment options: [--time-step 0.01|0.005|0.0025|0.00125] [--end-pressure-pa 250..2000] [--young-modulus-pa 5000..20000]. Defaults: 0.01 s, 1000 Pa, E=10000 Pa. Fixed one-second ramp on pinned idealized geometry. Original and effective inputs retained; twenty frames. Nonlinear step residuals checked; physical accuracy and temporal convergence require a separate audit."
            );
        }
        if filling {
            println!(
                "Required: --zero-d-library LIBSVZERO_INTERFACE.so. Optional: --zero-d-build-record BUILD.json, --time-step 0.01|0.005|0.0025, --source-pressure-pa 500..2000, --resistance-pa-s-m3 1e7..5e7. Defaults: 0.01 s, 1000 Pa, 2e7 Pa·s/m³. Chosen synthetic parameters, not patient values. Fixed one-second duration and 0.1-second source ramp. All native steps retained; twenty displayed frames. Strict final nonlinear residuals and no linear warnings required. Independent physical acceptance requires a separate audit."
            );
        } else if coupled {
            println!(
                "Required: --zero-d-library LIBSVZERO_INTERFACE.so. Optional: --zero-d-build-record BUILD.json. Runs the pinned 0.03-second LV/resistor coupling regression. Only the shared-library location changes. Retains original/effective inputs, circuit pressure/flow in SI, three deformation frames and all native warnings. No cardiac cycle or general coupling accuracy acceptance."
            );
        }
        return Ok(());
    }
    if !cfg!(target_os = "linux") {
        return Err(format!("{command_name} requires Linux").into());
    }
    let mut opts = HashMap::new();
    let mut libraries = Vec::new();
    let mut iter = args.iter();
    while let Some(key) = iter.next() {
        let key = key.to_str().ok_or("invalid option")?;
        let value = iter.next().ok_or("missing option value")?;
        if key == "--library-dir" {
            if libraries.len() >= 8 {
                return Err("at most eight library directories".into());
            }
            let path = Path::new(value).canonicalize()?;
            if !path.is_dir() || libraries.contains(&path) {
                return Err("invalid or duplicate library directory".into());
            }
            libraries.push(path);
        } else if opts.insert(key, value).is_some() {
            return Err("duplicate option".into());
        }
    }
    let experiment_options = ["--time-step", "--end-pressure-pa", "--young-modulus-pa"];
    if opts.keys().any(|key| {
        !([
            "--solver",
            "--case-dir",
            "--runtime-prefix",
            "--output",
            "--build-record",
        ]
        .contains(key)
            || (full && experiment_options.contains(key))
            || (filling
                && [
                    "--time-step",
                    "--source-pressure-pa",
                    "--resistance-pa-s-m3",
                ]
                .contains(key))
            || (coupled && ["--zero-d-library", "--zero-d-build-record"].contains(key))
            || (activation && ["--model", "--duration-ms", "--ionic-step-ms"].contains(key))
            || (contraction
                && [
                    "--time-step",
                    "--active-scale",
                    "--pressure-scale",
                    "--loading-profile",
                ]
                .contains(key)))
    }) || libraries.is_empty()
        || !["--solver", "--case-dir", "--runtime-prefix", "--output"]
            .iter()
            .all(|k| opts.contains_key(k))
    {
        return Err(format!("see hemo-sim {command_name} --help").into());
    }
    if (activation || contraction) && !opts.contains_key("--build-record") {
        return Err(format!("{command_name} requires the pinned native --build-record").into());
    }
    let contraction_parameters = if contraction {
        Some(super::lv_contraction::Parameters::parse(&opts)?)
    } else {
        None
    };
    let contraction_fine = contraction_parameters.is_some_and(|p| p.steps() == 1000);
    let contraction_cpu = if contraction_fine { 5400 } else { 1800 };
    let contraction_wall = if contraction_fine { 5700 } else { 2100 };
    let activation_parameters = if activation {
        Some(super::svmp_activation::Parameters::parse(&opts)?)
    } else {
        None
    };
    if coupled && !opts.contains_key("--zero-d-library") {
        return Err("couple-lv requires --zero-d-library".into());
    }
    let zero_d = if coupled {
        Some(super::lv_coupling::Library::read(&opts)?)
    } else {
        None
    };
    let inflation = if full {
        Some(super::lv_inflation::Parameters::parse(&opts)?)
    } else {
        None
    };
    let filling_parameters = if filling {
        Some(super::lv_coupling::FillingParameters::parse(&opts)?)
    } else {
        None
    };
    let solver = Path::new(opts["--solver"]).canonicalize()?;
    // The official statically VTK-linked binary exceeds the 0D runner's 64 MiB
    // executable limit. This command separately admits at most 128 MiB.
    let solver_hash = digest(&bounded_file(&solver, MAX_OUTPUT)?);
    let build_record = opts
        .get("--build-record")
        .map(|path| bounded_file(Path::new(path), MAX_INPUT))
        .transpose()?;
    let source_build = build_record
        .as_deref()
        .map(|bytes| build_context(bytes, &solver_hash))
        .transpose()?;
    let runtime = Path::new(opts["--runtime-prefix"]).canonicalize()?;
    if !runtime.is_dir() {
        return Err("runtime prefix must be a directory".into());
    }
    let library_path = env::join_paths(&libraries)?;
    let source = Path::new(opts["--case-dir"]).canonicalize()?;
    let manifest: Value = serde_json::from_slice(manifest_bytes)?;
    let mut inputs = Vec::new();
    for (name, descriptor) in manifest["files"]
        .as_object()
        .ok_or("invalid built-in manifest")?
    {
        inputs.push((
            name.clone(),
            checked_input_limit(
                &source.join(name),
                descriptor,
                if contraction {
                    3_000_000
                } else if activation {
                    2_000_000
                } else {
                    MAX_INPUT
                },
            )?,
        ));
    }
    let reference_name = if coupled { "result_003" } else { "result_005" };
    let reference_file = format!("{reference_name}.vtu");
    if !activation && !contraction {
        inputs.push((
            reference_file.clone(),
            checked_input(&source.join(&reference_file), &manifest[reference_name])?,
        ));
    }
    let originals = inputs.clone();
    if let Some(p) = inflation {
        inputs = p.effective_inputs(&originals)?;
    }
    if let Some(library) = &zero_d {
        inputs = library.effective_inputs(&originals)?;
    }
    if let Some(p) = filling_parameters {
        inputs = p.effective_inputs(&inputs)?;
    }
    if let Some(p) = &activation_parameters {
        inputs = p.effective_inputs(&originals)?;
    }
    if let Some(p) = contraction_parameters {
        inputs = p.effective_inputs(&originals)?;
    }
    let output = Path::new(opts["--output"]);
    private_dir(output)?;
    let output = output.canonicalize()?;
    let case_dir = output.join("case");
    private_dir(&case_dir)?;
    let working_dir = if activation {
        case_dir.join("electromechanics/slab")
    } else {
        case_dir.clone()
    };
    let configuration = activation_parameters
        .as_ref()
        .map(|p| format!("solver_{}.xml", p.model))
        .unwrap_or_else(|| "solver.xml".into());
    if let Some(bytes) = &build_record {
        private_file(&output.join("build-record.json"))?.write_all(bytes)?;
    }
    retain_inputs(&case_dir, &inputs)?;
    if changed {
        let original_dir = output.join("original-case");
        private_dir(&original_dir)?;
        retain_inputs(&original_dir, &originals)?;
    }
    let mut receipt = json!({"schema":if filling{"heart-svmultiphysics-lv-filling-v1"}else if coupled{"heart-svmultiphysics-lv-coupled-v1"}else if full{"heart-svmultiphysics-lv-inflation-v1"}else if lv{"heart-svmultiphysics-lv-cli-v1"}else{"heart-svmultiphysics-pipe-cli-v1"},"status":"running","scope":format!("{description}; no Heart or clinical validation"),"benchmark_acceptance":if full || filling{"not_applicable_modified_inputs"}else{"not_evaluated"},"units":if lv{"upstream CGS input; output coordinates/displacement in original mesh metres; explicit output_units retained"}else{"unverified"},"case_revision":manifest["commit"],"case_manifest_sha256":digest(manifest_bytes),"solver_sha256":solver_hash,"runner_sha256":digest(&bounded_file(&env::current_exe()?,MAX_OUTPUT)?),"runtime_prefix_asserted":runtime,"library_directories_asserted":libraries,"runtime_relocation":["OPAL_PREFIX","PMIX_PREFIX","PRTE_PREFIX"],"launch":"direct singleton MPI process; one rank","limits":{"wall_seconds":WALL_SECS,"cpu_seconds":90,"address_space_bytes":8589934592u64,"file_bytes":MAX_OUTPUT},"limitations":"Executable and inputs are hashed; dynamic library identities and executable source revision are not established. Process completion does not certify output physics or benchmark agreement."});
    if let Some(p) = inflation {
        receipt["experiment"] = serde_json::to_value(p)?;
        receipt["duration_s"] = json!(1.0);
        receipt["effective_inputs"] = json!(
            inputs
                .iter()
                .map(|(name, b)| json!({"file":name,"bytes":b.len(),"sha256":digest(b)}))
                .collect::<Vec<_>>()
        );
    }
    if lv {
        receipt["output_units"] = manifest["output_units"].clone();
    }
    if let Some(library) = &zero_d {
        receipt["zero_d_library"] = library.retain_record(&output)?;
        receipt["effective_inputs"] = json!(
            inputs
                .iter()
                .map(|(name, b)| json!({"file":name,"bytes":b.len(),"sha256":digest(b)}))
                .collect::<Vec<_>>()
        );
        receipt["duration_s"] = json!(0.03);
    }
    if let Some(p) = filling_parameters {
        receipt["duration_s"] = json!(1.0);
        receipt["experiment"] = serde_json::to_value(p)?;
    }
    if let Some(p) = &activation_parameters {
        receipt["schema"] = json!("heart-native-activation-slab-v1");
        receipt["experiment"] = serde_json::to_value(p)?;
        receipt["units"] = json!(
            "native mm, ms, g; report explicitly converts lengths to m, tension to Pa and calcium to micromol/L; membrane potential stays mV"
        );
        receipt["case_revision"] = manifest["revision"].clone();
        receipt["benchmark_acceptance"] =
            json!("first-step fields checked separately from structural stopping");
        receipt["effective_inputs"] = json!(
            inputs
                .iter()
                .map(|(name, b)| json!({"file":name,"bytes":b.len(),"sha256":digest(b)}))
                .collect::<Vec<_>>()
        );
    }
    if let Some(p) = contraction_parameters {
        receipt["schema"] = json!("heart-native-lv-contraction-v1");
        receipt["experiment"] = serde_json::to_value(p)?;
        receipt["units"] =
            json!("SI: metre, second, kg, Pa; raw displacement m, velocity m/s and stress Pa");
        receipt["output_units"] =
            json!({"coordinates":"m","displacement":"m","velocity":"m/s","stress":"Pa","time":"s"});
        receipt["case_revision"] = manifest["revision"].clone();
        receipt["duration_s"] = json!(1.0);
        receipt["effective_inputs"] = json!(
            inputs
                .iter()
                .map(|(n, b)| json!({"file":n,"bytes":b.len(),"sha256":digest(b)}))
                .collect::<Vec<_>>()
        );
        receipt["limits"]["cpu_seconds"] = json!(contraction_cpu);
        receipt["limits"]["wall_seconds"] = json!(contraction_wall);
        if p.loading_profile == super::lv_contraction::LoadingProfile::PublishedOde {
            let reference = super::lv_contraction::LOADING_REFERENCE;
            private_file(&output.join("loading-reference.json"))?.write_all(reference)?;
            receipt["loading_reference_sha256"] = json!(digest(reference));
        }
    }
    if let Some(context) = source_build {
        receipt["source_build"] = context;
        receipt["limitations"] = json!(
            "Source-build record matches the pinned profile and executable hash; records are not authenticated and dynamic library loading is not certified. Process completion is separate from benchmark acceptance."
        );
    }
    save_receipt(&output, &receipt)?;
    let result = (|| -> Result<Value> {
        let log = private_file(&output.join("solver.log"))?;
        let errlog = log.try_clone()?;
        let mut command = Command::new("prlimit");
        command
            .arg(if contraction {
                if contraction_fine {
                    "--cpu=5400"
                } else {
                    "--cpu=1800"
                }
            } else {
                "--cpu=90"
            })
            .args([
                "--as=8589934592",
                "--fsize=134217728",
                "--nofile=256",
                "--core=0",
                "--",
            ])
            .arg(&solver)
            .arg(&configuration)
            .current_dir(&working_dir)
            .env_clear()
            .env("PATH", "/usr/bin:/bin")
            .env("LC_ALL", "C")
            .env("OMP_NUM_THREADS", "1")
            .env("OPENBLAS_NUM_THREADS", "1")
            .env("OPAL_PREFIX", &runtime)
            .env("PMIX_PREFIX", &runtime)
            .env("PRTE_PREFIX", &runtime)
            .env("LD_LIBRARY_PATH", library_path)
            .stdin(Stdio::null())
            .stdout(Stdio::from(log))
            .stderr(Stdio::from(errlog));
        // Preserve the caller's actual home. OpenMPI needs this when passwd
        // lookup is unavailable; do not assign a different home directory.
        if let Some(actual_home) = env::var_os("HOME") {
            command.env("HOME", actual_home);
        }
        let mut child = command.spawn()?;
        let start = Instant::now();
        let status = loop {
            if let Some(status) = child.try_wait()? {
                break status;
            }
            if start.elapsed()
                >= Duration::from_secs(if contraction {
                    contraction_wall
                } else {
                    WALL_SECS
                })
            {
                let _ = child.kill();
                let _ = child.wait();
                return Err("svMultiPhysics exceeded wall-time limit".into());
            }
            thread::sleep(Duration::from_millis(50));
        };
        receipt["elapsed_seconds"] = json!(start.elapsed().as_secs_f64());
        receipt["exit_code"] = json!(status.code());
        receipt["solver_log_sha256"] = json!(digest(&bounded_file(
            &output.join("solver.log"),
            MAX_OUTPUT
        )?));
        if !status.success() {
            return Err("native solver failed; inspect solver.log".into());
        }
        if let Some(p) = inflation {
            let raw = bounded_file(&output.join("solver.log"), MAX_OUTPUT)?;
            receipt["native_residual_gate"] = super::lv_inflation::log_summary(
                std::str::from_utf8(&raw)?,
                p.steps(),
                p.save_interval(),
            )?;
        }
        for (name, expected) in &inputs {
            let limit = if name == "libsvzero_interface.so" {
                MAX_OUTPUT
            } else {
                if contraction {
                    3_000_000
                } else if activation {
                    2_000_000
                } else {
                    MAX_INPUT
                }
            };
            if bounded_file(&case_dir.join(name), limit)? != *expected {
                return Err("solver changed a pinned input".into());
            }
        }
        if activation && digest(&bounded_file(&solver, MAX_OUTPUT)?) != solver_hash {
            return Err("native solver executable changed during the experiment".into());
        }
        if changed {
            for (name, expected) in &originals {
                if bounded_file(
                    &output.join("original-case").join(name),
                    if contraction {
                        3_000_000
                    } else if activation {
                        2_000_000
                    } else {
                        MAX_INPUT
                    },
                )? != *expected
                {
                    return Err("solver changed a retained original LV input".into());
                }
            }
        }
        let end_step = inflation
            .map(|p| p.steps())
            .or_else(|| filling_parameters.map(|p| p.steps()))
            .or_else(|| activation_parameters.as_ref().map(|p| p.duration_ms))
            .or_else(|| contraction_parameters.map(|p| p.steps()))
            .unwrap_or(if coupled { 3 } else { 5 });
        let result_file = format!(
            "{}1-procs/result_{end_step:03}.vtu",
            if activation {
                "case/electromechanics/slab/"
            } else {
                "case/"
            }
        );
        let result = bounded_file(&output.join(&result_file), MAX_OUTPUT)?;
        if result.is_empty() {
            return Err("native solver produced an empty result".into());
        }
        if let Some(p) = contraction_parameters {
            let raw = bounded_file(&output.join("solver.log"), MAX_OUTPUT)?;
            receipt["numerical_status"] = super::svmp_activation::structural_status_config(
                std::str::from_utf8(&raw)?,
                p.steps(),
                10,
                1e-9,
            )?;
            receipt["presentation"] =
                super::svmp_lv_view::write_contraction(&output, &case_dir, &solver_hash, p)?;
        } else if let Some(p) = &activation_parameters {
            receipt["presentation"] = super::svmp_activation::write(&output, p)?;
            receipt["numerical_status"] = receipt["presentation"]["structural_stopping"].clone();
        } else if coupled {
            let library = zero_d.as_ref().ok_or("missing admitted 0D library")?;
            library.recheck()?;
            let log = bounded_file(&output.join("solver.log"), MAX_OUTPUT)?;
            receipt["native_residual_gate"] = super::lv_inflation::log_summary_policy(
                std::str::from_utf8(&log)?,
                filling_parameters.map(|p| p.steps()).unwrap_or(3),
                1,
                20,
                !filling,
            )?;
            let circuit = super::lv_coupling::write_circuit(&output, filling_parameters)?;
            receipt["circuit"] = circuit.clone();
            receipt["presentation"] = if let Some(p) = filling_parameters {
                super::svmp_lv_view::write_filling(&output, &case_dir, &solver_hash, &circuit, p)?
            } else {
                super::svmp_lv_view::write_coupled(&output, &case_dir, &solver_hash, &circuit)?
            };
        } else if lv {
            receipt["presentation"] =
                super::svmp_lv_view::write(&output, &case_dir, &solver_hash, inflation.as_ref())?;
        }
        Ok(
            json!({"file":result_file,"bytes":result.len(),"sha256":digest(&result),"validation":"presence and identity only; fields, output time, convergence and accuracy require separate audit"}),
        )
    })();
    match result {
        Ok(value) => {
            receipt["status"] = json!("completed_unvalidated");
            receipt["result"] = value;
        }
        Err(error) => {
            receipt["status"] = json!("failed");
            receipt["error"] = json!(error.to_string());
        }
    }
    save_receipt(&output, &receipt)?;
    if receipt["status"] != "completed_unvalidated" {
        return Err("pinned case execution failed; inspect execution.json and solver.log".into());
    }
    if activation {
        println!(
            "Activation report: {}/index.html. Structural stopping status: {}. This run remains numerically unaccepted.",
            output.display(),
            receipt["numerical_status"]["status"]
        );
    } else {
        println!(
            "Native {description} process completed: {}. Benchmark acceptance not evaluated; compare retained fields and time independently.",
            output.display()
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn build_record_must_match_binary_and_pinned_profile() {
        // Generated metadata tests record binding, not an actual source build.
        let manifest: Value = serde_json::from_slice(BUILD_SOURCE_MANIFEST).unwrap();
        let files = manifest["files"].as_array().unwrap();
        let source = json!({"repository":manifest["repository"],"revision":manifest["revision"],"manifest_sha256":digest(BUILD_SOURCE_MANIFEST),"files_verified":files.len(),"bytes_verified":files.iter().map(|x|x["size"].as_u64().unwrap()).sum::<u64>()});
        let mut record = json!({"schema":"heart-svmultiphysics-source-build-v1","status":"completed","source":source,"source_after_build":source,"solver_sha256":"generated-binary-id"});
        let encode = |v: &Value| serde_json::to_vec(v).unwrap();
        assert!(build_context(&encode(&record), "generated-binary-id").is_ok());
        assert!(build_context(&encode(&record), "different-binary-id").is_err());
        record["source_after_build"]["revision"] = json!("different");
        assert!(build_context(&encode(&record), "generated-binary-id").is_err());
    }
    #[test]
    fn pinned_input_requires_both_length_and_digest() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("mesh");
        fs::write(&path, b"public mesh").unwrap();
        let descriptor = json!({"size":11,"sha256":digest(b"public mesh")});
        assert_eq!(checked_input(&path, &descriptor).unwrap(), b"public mesh");
        fs::write(&path, b"edited mesh").unwrap();
        assert!(checked_input(&path, &descriptor).is_err());
        fs::write(&path, b"public mesh extra").unwrap();
        assert!(checked_input(&path, &descriptor).is_err());
    }
}
