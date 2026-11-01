//! Execute pinned public pipe/LV cases with a trusted native svMultiPhysics.
//! Process completion is explicitly separate from numerical benchmark acceptance.
use super::*;
use std::ffi::OsString;

const MANIFEST: &[u8] = include_bytes!("../../../docs/evidence/svmultiphysics-pipe-reference.json");
const LV_MANIFEST: &[u8] =
    include_bytes!("../../../docs/evidence/svmultiphysics-lv-reference.json");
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
    let bytes = bounded_file(source, MAX_INPUT)?;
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
    run_pinned(args, false)
}

pub(super) fn run_lv(args: &[OsString]) -> Result<()> {
    run_pinned(args, true)
}

fn run_pinned(args: &[OsString], lv: bool) -> Result<()> {
    let command_name = if lv { "run-3d-lv" } else { "run-3d-pipe" };
    let description = if lv {
        "hash-pinned public five-step passive NeoHookean LV"
    } else {
        "hash-pinned public five-step FSI pipe"
    };
    let manifest_bytes = if lv { LV_MANIFEST } else { MANIFEST };
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!(
            "Usage: hemo-sim {command_name} --solver SVMULTIPHYSICS --case-dir PINNED_PUBLIC_CASE --runtime-prefix OPENMPI_PREFIX --library-dir DIRECTORY [--library-dir DIRECTORY ...] --output NEW_DIRECTORY [--build-record BUILD.json]\nRuns only the {description}. Linux; trusted native executable and runtime required. One singleton MPI rank. No Python runtime required. An optional build record must match the pinned source profile and executable hash. Process completion is separate from numerical benchmark acceptance. LV retains upstream CGS input, with explicit output-unit mapping and an offline deformation view. No anatomical or medical acceptance."
        );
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
    if opts.len() != 4 + usize::from(opts.contains_key("--build-record"))
        || libraries.is_empty()
        || !["--solver", "--case-dir", "--runtime-prefix", "--output"]
            .iter()
            .all(|k| opts.contains_key(k))
    {
        return Err(format!("see hemo-sim {command_name} --help").into());
    }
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
        inputs.push((name.clone(), checked_input(&source.join(name), descriptor)?));
    }
    inputs.push((
        "result_005.vtu".into(),
        checked_input(&source.join("result_005.vtu"), &manifest["result_005"])?,
    ));
    let output = Path::new(opts["--output"]);
    private_dir(output)?;
    let output = output.canonicalize()?;
    let case_dir = output.join("case");
    private_dir(&case_dir)?;
    if let Some(bytes) = &build_record {
        private_file(&output.join("build-record.json"))?.write_all(bytes)?;
    }
    for (name, bytes) in &inputs {
        let path = case_dir.join(name);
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
    let mut receipt = json!({"schema":if lv{"heart-svmultiphysics-lv-cli-v1"}else{"heart-svmultiphysics-pipe-cli-v1"},"status":"running","scope":format!("{description}; no Heart or clinical validation"),"benchmark_acceptance":"not_evaluated","units":if lv{"upstream CGS input; output coordinates/displacement in original mesh metres; explicit output_units retained"}else{"unverified"},"case_revision":manifest["commit"],"case_manifest_sha256":digest(manifest_bytes),"solver_sha256":solver_hash,"runner_sha256":digest(&bounded_file(&env::current_exe()?,MAX_OUTPUT)?),"runtime_prefix_asserted":runtime,"library_directories_asserted":libraries,"runtime_relocation":["OPAL_PREFIX","PMIX_PREFIX","PRTE_PREFIX"],"launch":"direct singleton MPI process; one rank","limits":{"wall_seconds":WALL_SECS,"cpu_seconds":90,"address_space_bytes":8589934592u64,"file_bytes":MAX_OUTPUT},"limitations":"Executable and inputs are hashed; dynamic library identities and executable source revision are not established. Process completion does not certify output physics or benchmark agreement."});
    if lv {
        receipt["output_units"] = manifest["output_units"].clone();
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
            .args([
                "--cpu=90",
                "--as=8589934592",
                "--fsize=134217728",
                "--nofile=256",
                "--core=0",
                "--",
            ])
            .arg(&solver)
            .arg("solver.xml")
            .current_dir(&case_dir)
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
            if start.elapsed() >= Duration::from_secs(WALL_SECS) {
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
        for (name, expected) in &inputs {
            if bounded_file(&case_dir.join(name), MAX_INPUT)? != *expected {
                return Err("solver changed a pinned input".into());
            }
        }
        let result = bounded_file(&case_dir.join("1-procs/result_005.vtu"), MAX_OUTPUT)?;
        if result.is_empty() {
            return Err("native solver produced an empty result".into());
        }
        if lv {
            receipt["presentation"] = super::svmp_lv_view::write(&output, &case_dir, &solver_hash)?;
        }
        Ok(
            json!({"file":"case/1-procs/result_005.vtu","bytes":result.len(),"sha256":digest(&result),"validation":"presence and identity only; fields, output time, convergence and accuracy require separate audit"}),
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
    println!(
        "Native {description} process completed: {}. Benchmark acceptance not evaluated; compare retained fields and time independently.",
        output.display()
    );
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
