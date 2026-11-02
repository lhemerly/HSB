//! Owned immutable anatomy/model snapshots and bounded native CLI jobs.
//! The host selects executables. HTTP callers supply data, never commands.
use super::*;
use std::{
    process::{Child, Command, Stdio},
    thread,
    time::{Duration, Instant},
};

const MAX_MODELS: usize = 4;
const MAX_RUNS: usize = 4;
const MESH_BYTES: usize = 100_000_000;
const SETUP_BYTES: usize = 16_000_000;
const MODEL_FILES: &[(&str, &str)] = &[
    ("anatomy.json", "anatomy.json"),
    ("review.json", "review.json"),
    ("surface.vtp", "surface.vtp"),
    ("mesh.vtu", "mesh.vtu"),
    ("setup.json", "setup.json"),
    ("case.json", "prepared/case.json"),
    ("preparation.json", "prepared/preparation.json"),
    ("preparation.log", "preparation.log"),
];
const RUN_FILES: &[(&str, &str)] = &[
    ("execution.json", "output/execution.json"),
    ("case.json", "output/case.json"),
    ("source.vtu", "output/source.vtu"),
    ("solver.log", "output/solver.log"),
    ("driver.log", "driver.log"),
    ("index.html", "output/index.html"),
    ("displacement.json", "output/displacement.json"),
];

fn native_result_name(name: &str) -> bool {
    name.strip_prefix("native/1-procs/result_")
        .and_then(|s| s.strip_suffix(".vtu"))
        .and_then(|s| s.parse::<u32>().ok())
        .is_some_and(|step| step > 0 && name == format!("native/1-procs/result_{step:03}.vtu"))
}

fn result_schedule(case: &[u8]) -> Result<Vec<String>> {
    #[derive(Deserialize)]
    struct Timing {
        number_of_steps: u32,
        output_interval_steps: u32,
    }
    #[derive(Deserialize)]
    struct Frames {
        schema: String,
        #[serde(default)]
        dynamics: Option<Timing>,
    }
    let case: Frames = serde_json::from_slice(case)?;
    let steps = match (case.schema.as_str(), case.dynamics) {
        (
            "heart-native-transient-neo-hookean-solid-case-v1"
            | "heart-native-active-transient-solid-case-v1",
            Some(d),
        ) => {
            if d.output_interval_steps == 0
                || d.number_of_steps % d.output_interval_steps != 0
                || !(2..=1024).contains(&(d.number_of_steps / d.output_interval_steps))
            {
                return Err(Error::Invalid("invalid transient frame schedule"));
            }
            (1..=d.number_of_steps / d.output_interval_steps)
                .map(|i| i * d.output_interval_steps)
                .collect::<Vec<_>>()
        }
        ("heart-native-solid-case-v1" | "heart-native-neo-hookean-solid-case-v1", None) => {
            vec![1, 2]
        }
        _ => return Err(Error::Invalid("unknown native case/frame contract")),
    };
    Ok(steps
        .iter()
        .map(|step| format!("native/1-procs/result_{step:03}.vtu"))
        .collect())
}

#[cfg(test)]
mod frame_tests {
    use super::*;
    #[test]
    fn operator_time_budget_is_positive_and_strict() {
        for (cpu, wall, valid) in [
            (0, 0, false),
            (10, 9, false),
            (10, 10, true),
            (7200, 7500, true),
        ] {
            assert_eq!(
                AnatomyTimeBudget {
                    cpu_seconds: cpu,
                    wall_seconds: wall
                }
                .valid(),
                valid
            );
        }
        assert!(
            serde_json::from_value::<AnatomyTimeBudget>(
                serde_json::json!({"cpu_seconds":10,"wall_seconds":20,"unexpected":true})
            )
            .is_err()
        );
        assert!(serde_json::from_value::<RunInput>(serde_json::json!({"linear_backend":"petsc-gamg","resource_profile":"anatomy","acknowledge_research_only":true,"cpu_seconds":7200})).is_err());
    }
    #[test]
    fn frame_names_and_schedules_have_one_canonical_path() {
        assert!(native_result_name("native/1-procs/result_004.vtu"));
        for name in [
            "native/1-procs/result_000.vtu",
            "native/1-procs/result_0004.vtu",
            "native/1-procs/result_4.vtu",
            "native/1-procs/../result_004.vtu",
            "native/1-procs/result_004.vtu/../../case.json",
            "/native/1-procs/result_004.vtu",
        ] {
            assert!(!native_result_name(name));
        }
        let transient=br#"{"schema":"heart-native-transient-neo-hookean-solid-case-v1","dynamics":{"number_of_steps":12,"output_interval_steps":4}}"#;
        assert_eq!(
            result_schedule(transient).unwrap(),
            [
                "native/1-procs/result_004.vtu",
                "native/1-procs/result_008.vtu",
                "native/1-procs/result_012.vtu"
            ]
        );
        assert!(result_schedule(br#"{"schema":"heart-native-transient-neo-hookean-solid-case-v1","dynamics":{"number_of_steps":12,"output_interval_steps":5}}"#).is_err());
        assert!(
            result_schedule(br#"{"schema":"heart-native-transient-neo-hookean-solid-case-v1"}"#)
                .is_err()
        );
    }
}

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NativeRuntimeConfig {
    pub runner: PathBuf,
    pub solver: PathBuf,
    pub runtime_prefix: PathBuf,
    pub library_directories: Vec<PathBuf>,
    pub build_record: PathBuf,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub anatomy_time_budget: Option<AnatomyTimeBudget>,
}
/// Trusted operator configuration; never a request field.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AnatomyTimeBudget {
    pub cpu_seconds: u32,
    pub wall_seconds: u32,
}
impl AnatomyTimeBudget {
    fn valid(&self) -> bool {
        self.cpu_seconds > 0 && self.wall_seconds >= self.cpu_seconds
    }
}
#[derive(Clone)]
pub struct NativeRuntime {
    config: NativeRuntimeConfig,
    identity: RuntimeIdentity,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RuntimeIdentity {
    pub runner_sha256: String,
    pub solver_sha256: String,
    pub build_record_sha256: String,
}
pub(super) fn read(path: &Path, limit: usize) -> Result<Zeroizing<Vec<u8>>> {
    let mut bytes = Zeroizing::new(Vec::new());
    File::open(path)?
        .take(limit as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() > limit {
        return Err(Error::Invalid("native input or artifact byte limit"));
    }
    Ok(bytes)
}
pub(super) fn file_hash(path: &Path, limit: usize) -> Result<(usize, String)> {
    if !fs::symlink_metadata(path)?.file_type().is_file() {
        return Err(Error::State);
    }
    let mut f = File::open(path)?;
    let mut hash = Sha256::new();
    let mut bytes = 0usize;
    let mut block = Zeroizing::new([0u8; 65536]);
    loop {
        let n = f.read(&mut block[..])?;
        if n == 0 {
            break;
        }
        bytes = bytes
            .checked_add(n)
            .filter(|&n| n <= limit)
            .ok_or(Error::Invalid("native artifact byte limit"))?;
        hash.update(&block[..n]);
    }
    Ok((bytes, format!("{:x}", hash.finalize())))
}
impl NativeRuntime {
    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        Self::new(serde_json::from_slice(&read(path.as_ref(), 65_536)?)?)
    }
    pub fn new(mut config: NativeRuntimeConfig) -> Result<Self> {
        if config
            .anatomy_time_budget
            .as_ref()
            .is_some_and(|b| !b.valid())
        {
            return Err(Error::Invalid(
                "positive anatomy time budget with wall >= CPU required",
            ));
        }
        if !cfg!(target_os = "linux")
            || config.library_directories.is_empty()
            || config.library_directories.len() > 16
        {
            return Err(Error::Invalid(
                "Linux native runtime and 1..16 library directories required",
            ));
        }
        config.runner = config.runner.canonicalize()?;
        config.solver = config.solver.canonicalize()?;
        config.runtime_prefix = config.runtime_prefix.canonicalize()?;
        config.build_record = config.build_record.canonicalize()?;
        for path in &mut config.library_directories {
            *path = path.canonicalize()?;
            if !path.is_dir() {
                return Err(Error::State);
            }
        }
        if !config.runtime_prefix.is_dir() {
            return Err(Error::State);
        }
        let identity = RuntimeIdentity {
            runner_sha256: file_hash(&config.runner, 134_217_728)?.1,
            solver_sha256: file_hash(&config.solver, 134_217_728)?.1,
            build_record_sha256: file_hash(&config.build_record, 10_000_000)?.1,
        };
        Ok(Self { config, identity })
    }
    fn verify(&self) -> Result<()> {
        if file_hash(&self.config.runner, 134_217_728)?.1 != self.identity.runner_sha256
            || file_hash(&self.config.solver, 134_217_728)?.1 != self.identity.solver_sha256
            || file_hash(&self.config.build_record, 10_000_000)?.1
                != self.identity.build_record_sha256
        {
            return Err(Error::State);
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamSolidModelStatus")]
pub enum ModelStatus {
    Preparing,
    Ready,
    Failed,
    CancelRequested,
    Cancelled,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamSolidRunStatus")]
pub enum RunStatus {
    Running,
    CompletedUnvalidated,
    Failed,
    CancelRequested,
    Cancelled,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamSolidFailure")]
pub enum Failure {
    InvalidModel,
    SolverFailed,
    LaunchFailed,
    RuntimeChanged,
    ResourceLimit,
    Interrupted,
    StorageFailed,
    InvalidOutput,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum LinearBackend {
    Fsils,
    PetscGamg,
    PetscIlu,
}
impl LinearBackend {
    fn argument(self) -> &'static str {
        match self {
            Self::Fsils => "fsils",
            Self::PetscGamg => "petsc-gamg",
            Self::PetscIlu => "petsc-ilu",
        }
    }
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum ResourceProfile {
    Standard,
    Anatomy,
}
impl ResourceProfile {
    fn argument(self) -> &'static str {
        match self {
            Self::Standard => "standard",
            Self::Anatomy => "anatomy",
        }
    }
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamSolidRunInput")]
pub struct RunInput {
    pub linear_backend: LinearBackend,
    pub resource_profile: ResourceProfile,
    pub acknowledge_research_only: bool,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamSolidArtifactInfo")]
pub struct ArtifactInfo {
    pub artifact: String,
    pub bytes: usize,
    pub sha256: String,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamSolidRun")]
pub struct Run {
    pub run_id: Uuid,
    pub model_id: Uuid,
    pub status: RunStatus,
    pub settings: RunInput,
    pub runtime: RuntimeIdentity,
    pub failure: Option<Failure>,
    pub artifacts: Vec<ArtifactInfo>,
    pub physical_validation: String,
    pub clinical_validation: bool,
    pub gpu_numerical_execution_verified: bool,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamSolidModel")]
pub struct Model {
    pub model_id: Uuid,
    pub anatomy_id: Uuid,
    pub retention_policy_version: String,
    pub source_anatomy_report_sha256: String,
    pub source_surface_sha256: String,
    pub source_mesh_sha256: String,
    #[serde(default)]
    pub source_mesh_id: Option<Uuid>,
    pub setup_sha256: String,
    pub anatomy_review: anatomy::AnatomyReview,
    pub status: ModelStatus,
    pub failure: Option<Failure>,
    pub artifacts: Vec<ArtifactInfo>,
    pub runs: Vec<Run>,
    pub clinical_validation: bool,
}
fn model_dir(root: &Path, exam: Uuid, model: Uuid) -> PathBuf {
    root.join(exam.to_string()).join(format!("solid-{model}"))
}
fn run_dir(root: &Path, exam: Uuid, model: Uuid, run: Uuid) -> PathBuf {
    model_dir(root, exam, model).join(format!("run-{run}"))
}
fn model(record: &Record, id: Uuid) -> Result<&Model> {
    record
        .exam
        .solid_models
        .iter()
        .find(|m| m.model_id == id)
        .ok_or(Error::NotFound)
}
fn model_mut(record: &mut Record, id: Uuid) -> Result<&mut Model> {
    record
        .exam
        .solid_models
        .iter_mut()
        .find(|m| m.model_id == id)
        .ok_or(Error::NotFound)
}

impl ExamStore {
    pub fn with_native_runtime(mut self, runtime: NativeRuntime) -> Result<Self> {
        Arc::get_mut(&mut self.0).ok_or(Error::State)?.native = Some(runtime);
        Ok(self)
    }
    pub fn native_enabled(&self) -> bool {
        self.0.native.is_some()
    }
    pub fn solid_model(&self, exam: Uuid, owner: Uuid, id: Uuid) -> Result<Model> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        Ok(model(&Self::entry(&mut s, exam, owner)?.record, id)?.clone())
    }
    pub fn solid_run(&self, exam: Uuid, owner: Uuid, id: Uuid, run: Uuid) -> Result<Run> {
        self.solid_model(exam, owner, id)?
            .runs
            .into_iter()
            .find(|r| r.run_id == run)
            .ok_or(Error::NotFound)
    }
    pub fn start_solid_model(
        &self,
        exam: Uuid,
        owner: Uuid,
        anatomy_id: Uuid,
        mesh: Zeroizing<Vec<u8>>,
        setup: Zeroizing<Vec<u8>>,
    ) -> Result<(Model, SolidJob)> {
        self.start_solid_model_input(exam, owner, anatomy_id, mesh, setup, None)
    }
    pub fn start_solid_model_from_mesh(
        &self,
        exam: Uuid,
        owner: Uuid,
        anatomy_id: Uuid,
        mesh_id: Uuid,
        setup: Zeroizing<Vec<u8>>,
    ) -> Result<(Model, SolidJob)> {
        let (mesh, _) = self.mesh_artifact(exam, owner, mesh_id, "mesh.vtu")?;
        self.start_solid_model_input(exam, owner, anatomy_id, mesh, setup, Some(mesh_id))
    }
    fn start_solid_model_input(
        &self,
        exam: Uuid,
        owner: Uuid,
        anatomy_id: Uuid,
        mesh: Zeroizing<Vec<u8>>,
        setup: Zeroizing<Vec<u8>>,
        source_mesh_id: Option<Uuid>,
    ) -> Result<(Model, SolidJob)> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        if e.active {
            return Err(Error::Busy);
        }
        if let Some(id) = source_mesh_id {
            let m = e
                .record
                .exam
                .meshes
                .iter()
                .find(|m| m.mesh_id == id)
                .ok_or(Error::NotFound)?;
            if m.status != crate::meshing::Status::Ready
                || m.anatomy_id != anatomy_id
                || !m
                    .artifacts
                    .iter()
                    .any(|i| i.artifact == "mesh.vtu" && i.sha256 == digest(&mesh))
            {
                return Err(Error::Invalid(
                    "ready mesh from the exact selected anatomy required",
                ));
            }
        }
        let runtime = self.0.native.clone().ok_or(Error::NativeUnavailable)?;
        if mesh.is_empty()
            || mesh.len() > MESH_BYTES
            || setup.is_empty()
            || setup.len() > SETUP_BYTES
            || mesh.len().saturating_add(setup.len()) > self.0.options.artifact_bytes
        {
            return Err(Error::Invalid("native model input limits"));
        }
        if e.record.exam.solid_models.len() >= MAX_MODELS {
            return Err(Error::Capacity);
        }
        let a = e
            .record
            .exam
            .anatomy
            .as_ref()
            .filter(|a| a.anatomy_id == anatomy_id)
            .ok_or(Error::NotFound)?;
        if a.status != anatomy::Status::Ready || a.review != anatomy::AnatomyReview::CallerAttested
        {
            return Err(Error::Invalid("ready caller-reviewed anatomy required"));
        }
        let hash = |kind| {
            a.artifacts
                .iter()
                .find(|i| i.artifact == kind)
                .map(|i| i.sha256.clone())
                .ok_or(Error::State)
        };
        let snapshot = Zeroizing::new(serde_json::to_vec_pretty(a)?);
        let id = Uuid::new_v4();
        let m = Model {
            model_id: id,
            anatomy_id,
            retention_policy_version: POLICY_VERSION.into(),
            source_anatomy_report_sha256: hash(anatomy::AnatomyArtifact::Report)?,
            source_surface_sha256: hash(anatomy::AnatomyArtifact::Surface)?,
            source_mesh_sha256: digest(&mesh),
            source_mesh_id,
            setup_sha256: digest(&setup),
            anatomy_review: a.review,
            status: ModelStatus::Preparing,
            failure: None,
            artifacts: Vec::new(),
            runs: Vec::new(),
            clinical_validation: false,
        };
        let mut updated = e.record.clone();
        updated.exam.solid_models.push(m.clone());
        save(&self.0.root, &updated)?;
        e.record = updated;
        e.active = true;
        e.active_solid = Some(id);
        e.cancelled = Arc::new(AtomicBool::new(false));
        Ok((
            m,
            SolidJob {
                store: self.clone(),
                exam,
                model: id,
                run: None,
                runtime,
                cancelled: e.cancelled.clone(),
                input: Some(ModelInputs {
                    mesh,
                    setup,
                    review: snapshot,
                }),
                finished: false,
            },
        ))
    }
    pub fn start_solid_run(
        &self,
        exam: Uuid,
        owner: Uuid,
        id: Uuid,
        input: RunInput,
    ) -> Result<(Run, SolidJob)> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        if e.active {
            return Err(Error::Busy);
        }
        let runtime = self.0.native.clone().ok_or(Error::NativeUnavailable)?;
        let m = model(&e.record, id)?;
        if m.status != ModelStatus::Ready || !input.acknowledge_research_only {
            return Err(Error::Invalid(
                "prepared research model and acknowledgment required",
            ));
        }
        if m.runs.len() >= MAX_RUNS {
            return Err(Error::Capacity);
        }
        let run = Run {
            run_id: Uuid::new_v4(),
            model_id: id,
            status: RunStatus::Running,
            settings: input,
            runtime: runtime.identity.clone(),
            failure: None,
            artifacts: Vec::new(),
            physical_validation: "not_evaluated".into(),
            clinical_validation: false,
            gpu_numerical_execution_verified: false,
        };
        let mut updated = e.record.clone();
        model_mut(&mut updated, id)?.runs.push(run.clone());
        save(&self.0.root, &updated)?;
        e.record = updated;
        e.active = true;
        e.active_solid = Some(run.run_id);
        e.cancelled = Arc::new(AtomicBool::new(false));
        Ok((
            run.clone(),
            SolidJob {
                store: self.clone(),
                exam,
                model: id,
                run: Some(run),
                runtime,
                cancelled: e.cancelled.clone(),
                input: None,
                finished: false,
            },
        ))
    }
    pub fn cancel_solid(
        &self,
        exam: Uuid,
        owner: Uuid,
        id: Uuid,
        run: Option<Uuid>,
    ) -> Result<Model> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        let mut updated = e.record.clone();
        let m = model_mut(&mut updated, id)?;
        if let Some(run) = run {
            let r = m
                .runs
                .iter_mut()
                .find(|r| r.run_id == run)
                .ok_or(Error::NotFound)?;
            if e.active_solid == Some(run) {
                r.status = RunStatus::CancelRequested;
            }
        } else if e.active_solid == Some(id) {
            m.status = ModelStatus::CancelRequested;
        }
        if e.active_solid == Some(run.unwrap_or(id)) {
            save(&self.0.root, &updated)?;
            e.record = updated;
            e.cancelled.store(true, Ordering::Release);
        }
        Ok(model(&e.record, id)?.clone())
    }
    pub fn delete_solid_model(&self, exam: Uuid, owner: Uuid, id: Uuid) -> Result<()> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        model(&e.record, id)?;
        if e.active {
            return Err(Error::Busy);
        }
        let mut updated = e.record.clone();
        updated.exam.solid_models.retain(|m| m.model_id != id);
        save(&self.0.root, &updated)?;
        e.record = updated;
        let path = model_dir(&self.0.root, exam, id);
        if path.exists() {
            fs::remove_dir_all(path)?;
        }
        sync_dir(&self.0.root.join(exam.to_string()))?;
        Ok(())
    }
    pub fn solid_artifact(
        &self,
        exam: Uuid,
        owner: Uuid,
        id: Uuid,
        run: Option<Uuid>,
        name: &str,
    ) -> Result<(Zeroizing<Vec<u8>>, ArtifactInfo)> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        let m = model(&e.record, id)?;
        let (base, info, files) = if let Some(run) = run {
            let r = m
                .runs
                .iter()
                .find(|r| r.run_id == run)
                .ok_or(Error::NotFound)?;
            (
                run_dir(&self.0.root, exam, id, run),
                &r.artifacts,
                RUN_FILES,
            )
        } else {
            (model_dir(&self.0.root, exam, id), &m.artifacts, MODEL_FILES)
        };
        let info = info
            .iter()
            .find(|i| i.artifact == name)
            .cloned()
            .ok_or(Error::NotFound)?;
        let relative = files
            .iter()
            .find(|(n, _)| *n == name)
            .map(|(_, p)| (*p).to_owned())
            .or_else(|| {
                (run.is_some() && native_result_name(name)).then(|| format!("output/{name}"))
            })
            .ok_or(Error::NotFound)?;
        let file = File::open(base.join(relative))?;
        drop(s);
        let mut bytes = Zeroizing::new(Vec::new());
        file.take(self.0.options.artifact_bytes as u64 + 1)
            .read_to_end(&mut bytes)?;
        if bytes.len() != info.bytes || digest(&bytes) != info.sha256 {
            return Err(Error::State);
        }
        Ok((bytes, info))
    }
}

struct ModelInputs {
    mesh: Zeroizing<Vec<u8>>,
    setup: Zeroizing<Vec<u8>>,
    review: Zeroizing<Vec<u8>>,
}
pub struct SolidJob {
    store: ExamStore,
    exam: Uuid,
    model: Uuid,
    run: Option<Run>,
    runtime: NativeRuntime,
    cancelled: Arc<AtomicBool>,
    input: Option<ModelInputs>,
    finished: bool,
}
pub(super) struct ChildGuard(pub(super) Child);
impl Drop for ChildGuard {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
pub(super) fn disk_bytes(root: &Path, limit: usize) -> Result<usize> {
    let mut stack = vec![root.to_path_buf()];
    let mut total = 0usize;
    let mut count = 0usize;
    while let Some(path) = stack.pop() {
        for item in fs::read_dir(path)? {
            let item = item?;
            count += 1;
            if count > 2048 {
                return Err(Error::Invalid("native file count limit"));
            }
            let kind = item.file_type()?;
            if kind.is_dir() {
                stack.push(item.path());
            } else if kind.is_file() {
                total = total
                    .checked_add(usize::try_from(item.metadata()?.len()).map_err(|_| Error::State)?)
                    .filter(|&n| n <= limit)
                    .ok_or(Error::Invalid("native model disk limit"))?;
            } else {
                return Err(Error::State);
            }
        }
    }
    Ok(total)
}
pub(super) fn inventory(
    root: &Path,
    files: &[(&str, &str)],
    limit: usize,
    success: bool,
) -> Result<Vec<ArtifactInfo>> {
    let mut out = Vec::new();
    for &(name, relative) in files {
        if !success
            && (name == "index.html" || name == "displacement.json" || name.starts_with("native/"))
        {
            continue;
        }
        let path = root.join(relative);
        if !path.exists() {
            continue;
        }
        let (bytes, sha256) = file_hash(&path, limit)?;
        out.push(ArtifactInfo {
            artifact: name.into(),
            bytes,
            sha256,
        });
    }
    Ok(out)
}

fn inventory_run(root: &Path, limit: usize, success: bool) -> Result<Vec<ArtifactInfo>> {
    let mut out = inventory(root, RUN_FILES, limit, success)?;
    if success {
        let r: serde_json::Value =
            serde_json::from_slice(&read(&root.join("output/execution.json"), 2_000_000)?)?;
        let results = r["results"]
            .as_array()
            .filter(|v| (2..=1024).contains(&v.len()))
            .ok_or(Error::State)?;
        let mut seen = std::collections::HashSet::new();
        for result in results {
            let name = result["file"]
                .as_str()
                .filter(|n| native_result_name(n) && seen.insert((*n).to_owned()))
                .ok_or(Error::State)?;
            let (bytes, sha256) = file_hash(&root.join("output").join(name), limit)?;
            if result["bytes"].as_u64() != Some(bytes as u64) || result["sha256"] != sha256 {
                return Err(Error::State);
            }
            out.push(ArtifactInfo {
                artifact: name.to_owned(),
                bytes,
                sha256,
            });
        }
    }
    Ok(out)
}
impl SolidJob {
    pub fn run(mut self) {
        let result = self.process();
        self.finish(result);
        self.finished = true;
    }
    fn execute(
        &self,
        args: &[std::ffi::OsString],
        directory: &Path,
        log: &str,
        wall: u64,
        cpu: u64,
    ) -> std::result::Result<(), Failure> {
        if self.cancelled.load(Ordering::Acquire) {
            return Err(Failure::Interrupted);
        }
        self.runtime.verify().map_err(|_| Failure::RuntimeChanged)?;
        let log = private_file(&directory.join(log)).map_err(|_| Failure::StorageFailed)?;
        let error = log.try_clone().map_err(|_| Failure::StorageFailed)?;
        let mut command = Command::new("setpriv");
        command
            .args([
                "--pdeathsig",
                "KILL",
                "--",
                "/bin/sh",
                "-c",
                "[ \"$PPID\" = \"$1\" ] || exit 125; shift; exec \"$@\"",
                "heart-api-native-parent-guard",
            ])
            .arg(std::process::id().to_string())
            .arg("prlimit")
            .arg(format!("--cpu={cpu}"))
            .args([
                "--as=8589934592",
                "--fsize=134217728",
                "--nofile=256",
                "--core=0",
                "--",
            ])
            .arg(&self.runtime.config.runner)
            .args(args)
            .current_dir(directory)
            .env_clear()
            .env("PATH", "/usr/bin:/bin")
            .env("LC_ALL", "C")
            .stdin(Stdio::null())
            .stdout(Stdio::from(log))
            .stderr(Stdio::from(error));
        if let Some(home) = std::env::var_os("HOME") {
            command.env("HOME", home);
        }
        let mut child = ChildGuard(command.spawn().map_err(|_| Failure::LaunchFailed)?);
        let start = Instant::now();
        let root = model_dir(&self.store.0.root, self.exam, self.model);
        let mut cancel_started = None;
        loop {
            if self.cancelled.load(Ordering::Acquire) {
                if self.run.is_none() {
                    return Err(Failure::Interrupted);
                }
                // Let the CLI kill/reap its solver and retain its own cancelled
                // receipt. The guard still kills the runner if it stalls.
                if cancel_started.is_none() {
                    let mut marker = private_file(&directory.join("cancel"))
                        .map_err(|_| Failure::StorageFailed)?;
                    marker
                        .write_all(b"cancel\n")
                        .and_then(|_| marker.sync_all())
                        .map_err(|_| Failure::StorageFailed)?;
                    cancel_started = Some(Instant::now());
                }
                if cancel_started.is_some_and(|s| s.elapsed() >= Duration::from_secs(5)) {
                    return Err(Failure::Interrupted);
                }
            }
            if start.elapsed() >= Duration::from_secs(wall)
                || disk_bytes(&root, self.store.0.options.artifact_bytes).is_err()
            {
                return Err(Failure::ResourceLimit);
            }
            if let Some(status) = child.0.try_wait().map_err(|_| Failure::LaunchFailed)? {
                if self.cancelled.load(Ordering::Acquire) {
                    return Err(Failure::Interrupted);
                }
                return if status.success() {
                    Ok(())
                } else {
                    Err(if self.run.is_some() {
                        Failure::SolverFailed
                    } else {
                        Failure::InvalidModel
                    })
                };
            }
            thread::sleep(Duration::from_millis(100));
        }
    }
    fn process(&mut self) -> std::result::Result<(), Failure> {
        let root = model_dir(&self.store.0.root, self.exam, self.model);
        let owner = {
            let s = self
                .store
                .0
                .state
                .lock()
                .map_err(|_| Failure::StorageFailed)?;
            s.entries
                .get(&self.exam)
                .ok_or(Failure::StorageFailed)?
                .record
                .owner
        };
        let m = self
            .store
            .solid_model(self.exam, owner, self.model)
            .map_err(|_| Failure::StorageFailed)?;
        if let Some(run) = &self.run {
            // Recheck every retained preparation input, including the review
            // snapshot, before trusting the native case's relative mesh path.
            for info in &m.artifacts {
                let relative = MODEL_FILES
                    .iter()
                    .find(|(n, _)| *n == info.artifact)
                    .ok_or(Failure::InvalidOutput)?
                    .1;
                let got = file_hash(&root.join(relative), self.store.0.options.artifact_bytes)
                    .map_err(|_| Failure::StorageFailed)?;
                if got != (info.bytes, info.sha256.clone()) {
                    return Err(Failure::InvalidOutput);
                }
            }
            if file_hash(&root.join("prepared/mesh.vtu"), MESH_BYTES)
                .map_err(|_| Failure::InvalidOutput)?
                .1
                != m.source_mesh_sha256
            {
                return Err(Failure::InvalidOutput);
            }
            let case = m
                .artifacts
                .iter()
                .find(|a| a.artifact == "case.json")
                .ok_or(Failure::InvalidOutput)?;
            let dir = run_dir(&self.store.0.root, self.exam, self.model, run.run_id);
            private_dir(&dir).map_err(|_| Failure::StorageFailed)?;
            let c = &self.runtime.config;
            let mut args: Vec<std::ffi::OsString> = vec![
                "solid-3d".into(),
                "--case".into(),
                root.join("prepared/case.json").into(),
                "--solver".into(),
                c.solver.clone().into(),
                "--build-record".into(),
                c.build_record.clone().into(),
                "--runtime-prefix".into(),
                c.runtime_prefix.clone().into(),
                "--output".into(),
                dir.join("output").into(),
                "--linear-backend".into(),
                run.settings.linear_backend.argument().into(),
                "--resource-profile".into(),
                run.settings.resource_profile.argument().into(),
                "--cancel-file".into(),
                dir.join("cancel").into(),
            ];
            for lib in &c.library_directories {
                args.push("--library-dir".into());
                args.push(lib.clone().into());
            }
            let (mut wall, mut cpu) = match run.settings.resource_profile {
                ResourceProfile::Standard => (160, 120),
                ResourceProfile::Anatomy => (700, 630),
            };
            if let Some(b) = c
                .anatomy_time_budget
                .as_ref()
                .filter(|_| matches!(run.settings.resource_profile, ResourceProfile::Anatomy))
            {
                args.extend([
                    "--cpu-seconds".into(),
                    b.cpu_seconds.to_string().into(),
                    "--wall-seconds".into(),
                    b.wall_seconds.to_string().into(),
                ]);
                cpu = u64::from(b.cpu_seconds) + 30;
                wall = u64::from(b.wall_seconds) + 40;
            }
            self.execute(&args, &dir, "driver.log", wall, cpu)?;
            let raw = read(&dir.join("output/execution.json"), 2_000_000)
                .map_err(|_| Failure::InvalidOutput)?;
            let r: serde_json::Value =
                serde_json::from_slice(&raw).map_err(|_| Failure::InvalidOutput)?;
            if r["schema"] != "heart-native-solid-run-v1"
                || r["status"] != "completed_unvalidated"
                || r["runner_sha256"] != self.runtime.identity.runner_sha256
                || r["solver_sha256"] != self.runtime.identity.solver_sha256
                || r["case_sha256"] != case.sha256
                || r["source_mesh_sha256"] != m.source_mesh_sha256
                || r["gpu_numerical_execution_verified"] != false
            {
                return Err(Failure::InvalidOutput);
            }
            for (name, key) in [
                ("index.html", "report_sha256"),
                ("displacement.json", "displacement_json_sha256"),
            ] {
                if r[key]
                    != file_hash(
                        &dir.join("output").join(name),
                        self.store.0.options.artifact_bytes,
                    )
                    .map_err(|_| Failure::InvalidOutput)?
                    .1
                {
                    return Err(Failure::InvalidOutput);
                }
            }
            let schedule = result_schedule(
                &read(&root.join("prepared/case.json"), MESH_BYTES)
                    .map_err(|_| Failure::InvalidOutput)?,
            )
            .map_err(|_| Failure::InvalidOutput)?;
            let results = r["results"].as_array().ok_or(Failure::InvalidOutput)?;
            if results.len() != schedule.len() {
                return Err(Failure::InvalidOutput);
            }
            for (name, result) in schedule.iter().zip(results) {
                let hash = file_hash(
                    &dir.join("output").join(name),
                    self.store.0.options.artifact_bytes,
                )
                .map_err(|_| Failure::InvalidOutput)?;
                if result["file"] != name.as_str()
                    || result["sha256"] != hash.1
                    || result["bytes"].as_u64() != Some(hash.0 as u64)
                {
                    return Err(Failure::InvalidOutput);
                }
            }
        } else {
            private_dir(&root).map_err(|_| Failure::StorageFailed)?;
            let ModelInputs {
                mesh,
                setup,
                review,
            } = self.input.take().ok_or(Failure::InvalidModel)?;
            let (report, _) = self
                .store
                .anatomy_artifact(
                    self.exam,
                    owner,
                    m.anatomy_id,
                    anatomy::AnatomyArtifact::Report,
                )
                .map_err(|_| Failure::StorageFailed)?;
            let (surface, _) = self
                .store
                .anatomy_artifact(
                    self.exam,
                    owner,
                    m.anatomy_id,
                    anatomy::AnatomyArtifact::Surface,
                )
                .map_err(|_| Failure::StorageFailed)?;
            for (name, bytes) in [
                ("anatomy.json", report.as_slice()),
                ("surface.vtp", surface.as_slice()),
                ("mesh.vtu", mesh.as_slice()),
                ("setup.json", setup.as_slice()),
                ("review.json", review.as_slice()),
            ] {
                let mut file =
                    private_file(&root.join(name)).map_err(|_| Failure::StorageFailed)?;
                file.write_all(bytes)
                    .and_then(|_| file.sync_all())
                    .map_err(|_| Failure::StorageFailed)?;
            }
            let args = vec![
                "prepare-anatomy-solid".into(),
                "--anatomy-report".into(),
                root.join("anatomy.json").into(),
                "--surface".into(),
                root.join("surface.vtp").into(),
                "--mesh".into(),
                root.join("mesh.vtu").into(),
                "--setup".into(),
                root.join("setup.json").into(),
                "--output".into(),
                root.join("prepared").into(),
            ];
            self.execute(&args, &root, "preparation.log", 150, 120)?;
            let raw = read(&root.join("prepared/preparation.json"), 2_000_000)
                .map_err(|_| Failure::InvalidOutput)?;
            let r: serde_json::Value =
                serde_json::from_slice(&raw).map_err(|_| Failure::InvalidOutput)?;
            if r["schema"] != "heart-anatomy-solid-preparation-v1"
                || r["status"] != "prepared_unvalidated"
                || r["anatomy_report_sha256"] != m.source_anatomy_report_sha256
                || r["surface_sha256"] != m.source_surface_sha256
                || r["mesh_sha256"] != m.source_mesh_sha256
                || r["setup_sha256"] != m.setup_sha256
                || r["anatomy_context"]["exam_id"] != self.exam.to_string()
                || r["anatomy_context"]["anatomy_id"] != m.anatomy_id.to_string()
                || r["case_sha256"]
                    != file_hash(&root.join("prepared/case.json"), MESH_BYTES)
                        .map_err(|_| Failure::InvalidOutput)?
                        .1
            {
                return Err(Failure::InvalidOutput);
            }
        }
        disk_bytes(&root, self.store.0.options.artifact_bytes)
            .map_err(|_| Failure::ResourceLimit)?;
        sync_dir(&root).map_err(|_| Failure::StorageFailed)?;
        Ok(())
    }
    fn finish(&self, mut result: std::result::Result<(), Failure>) {
        let root = if let Some(run) = &self.run {
            run_dir(&self.store.0.root, self.exam, self.model, run.run_id)
        } else {
            model_dir(&self.store.0.root, self.exam, self.model)
        };
        let collected = if self.run.is_some() {
            inventory_run(&root, self.store.0.options.artifact_bytes, result.is_ok())
        } else {
            inventory(
                &root,
                MODEL_FILES,
                self.store.0.options.artifact_bytes,
                result.is_ok(),
            )
        };
        let mut artifacts = match collected {
            Ok(a) => a,
            Err(_) => {
                result = Err(Failure::StorageFailed);
                Vec::new()
            }
        };
        if let Ok(mut s) = self.store.0.state.lock()
            && let Some(e) = s.entries.get_mut(&self.exam)
            && e.active_solid == Some(self.run.as_ref().map_or(self.model, |r| r.run_id))
        {
            let cancelled = self.cancelled.load(Ordering::Acquire);
            if cancelled && self.run.is_some() {
                artifacts.retain(|a| {
                    a.artifact != "index.html"
                        && a.artifact != "displacement.json"
                        && !a.artifact.starts_with("native/")
                });
            }
            if let Ok(m) = model_mut(&mut e.record, self.model) {
                if let Some(run) = &self.run {
                    if let Some(r) = m.runs.iter_mut().find(|r| r.run_id == run.run_id) {
                        r.status = if cancelled {
                            RunStatus::Cancelled
                        } else if result.is_ok() {
                            RunStatus::CompletedUnvalidated
                        } else {
                            RunStatus::Failed
                        };
                        r.failure = if cancelled { None } else { result.err() };
                        r.artifacts = artifacts;
                    }
                } else {
                    m.status = if cancelled {
                        ModelStatus::Cancelled
                    } else if result.is_ok() {
                        ModelStatus::Ready
                    } else {
                        ModelStatus::Failed
                    };
                    m.failure = if cancelled { None } else { result.err() };
                    m.artifacts = artifacts;
                }
            }
            if save(&self.store.0.root, &e.record).is_err() {
                if let Ok(m) = model_mut(&mut e.record, self.model) {
                    if let Some(run) = &self.run {
                        if let Some(r) = m.runs.iter_mut().find(|r| r.run_id == run.run_id) {
                            r.status = RunStatus::Failed;
                            r.failure = Some(Failure::StorageFailed);
                            r.artifacts.clear();
                        }
                    } else {
                        m.status = ModelStatus::Failed;
                        m.failure = Some(Failure::StorageFailed);
                        m.artifacts.clear();
                    }
                }
                let _ = save(&self.store.0.root, &e.record);
            }
            e.active = false;
            e.active_solid = None;
        }
    }
}
impl Drop for SolidJob {
    fn drop(&mut self) {
        if !self.finished {
            self.finish(Err(Failure::Interrupted));
        }
    }
}

pub(super) fn recover(record: &mut Record) -> Result<bool> {
    if record.exam.solid_models.len() > MAX_MODELS {
        return Err(Error::State);
    }
    let mut changed = false;
    let mut ids = std::collections::HashSet::new();
    for m in &mut record.exam.solid_models {
        if !ids.insert(m.model_id) || m.runs.len() > MAX_RUNS || m.clinical_validation {
            return Err(Error::State);
        }
        if matches!(
            m.status,
            ModelStatus::Preparing | ModelStatus::CancelRequested
        ) {
            m.status = ModelStatus::Failed;
            m.failure = Some(Failure::Interrupted);
            m.artifacts.clear();
            changed = true;
        }
        for r in &mut m.runs {
            if r.model_id != m.model_id
                || !ids.insert(r.run_id)
                || r.clinical_validation
                || r.gpu_numerical_execution_verified
                || r.physical_validation != "not_evaluated"
            {
                return Err(Error::State);
            }
            if matches!(r.status, RunStatus::Running | RunStatus::CancelRequested) {
                r.status = RunStatus::Failed;
                r.failure = Some(Failure::Interrupted);
                r.artifacts.clear();
                changed = true;
            }
        }
    }
    Ok(changed)
}
