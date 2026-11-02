//! Owned anatomy meshing jobs using a separately configured native executable.
use super::solid::{ArtifactInfo, ChildGuard, disk_bytes, file_hash, inventory, read};
use super::*;
use std::{
    process::{Command, Stdio},
    thread,
    time::{Duration, Instant},
};

const MAX_MESHES: usize = 4;
const FILES: &[(&str, &str)] = &[
    ("anatomy.json", "anatomy.json"),
    ("review.json", "review.json"),
    ("surface.vtp", "surface.vtp"),
    ("mesh.vtu", "output/mesh.vtu"),
    ("meshing.json", "output/meshing.json"),
    ("mesher.log", "output/mesher.log"),
    ("driver.log", "driver.log"),
];
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MeshingRuntimeConfig {
    pub runner: PathBuf,
    pub mesher: PathBuf,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamMeshingRuntimeIdentity")]
pub struct RuntimeIdentity {
    pub runner_sha256: String,
    pub mesher_sha256: String,
}
#[derive(Clone)]
pub struct MeshingRuntime {
    config: MeshingRuntimeConfig,
    identity: RuntimeIdentity,
}
impl MeshingRuntime {
    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        Self::new(serde_json::from_slice(&read(path.as_ref(), 65536)?)?)
    }
    pub fn new(mut config: MeshingRuntimeConfig) -> Result<Self> {
        if !cfg!(target_os = "linux") {
            return Err(Error::Invalid("Linux meshing runtime required"));
        }
        config.runner = config.runner.canonicalize()?;
        config.mesher = config.mesher.canonicalize()?;
        let identity = RuntimeIdentity {
            runner_sha256: file_hash(&config.runner, 134217728)?.1,
            mesher_sha256: file_hash(&config.mesher, 67108864)?.1,
        };
        Ok(Self { config, identity })
    }
    fn verify(&self) -> Result<()> {
        if file_hash(&self.config.runner, 134217728)?.1 != self.identity.runner_sha256
            || file_hash(&self.config.mesher, 67108864)?.1 != self.identity.mesher_sha256
        {
            return Err(Error::State);
        }
        Ok(())
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamMeshStatus")]
pub enum Status {
    Processing,
    Ready,
    Failed,
    CancelRequested,
    Cancelled,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamMeshingFailure")]
pub enum Failure {
    InvalidAnatomy,
    MesherFailed,
    LaunchFailed,
    RuntimeChanged,
    ResourceLimit,
    Interrupted,
    StorageFailed,
    InvalidOutput,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamMeshInput")]
pub struct Input {
    pub anatomy_id: Uuid,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamMeshSummary")]
pub struct Summary {
    pub vertices: usize,
    pub tetrahedra: usize,
    pub boundary_faces: usize,
    pub volume_m3: f64,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamMesh")]
pub struct Mesh {
    pub mesh_id: Uuid,
    pub anatomy_id: Uuid,
    pub retention_policy_version: String,
    pub source_anatomy_report_sha256: String,
    pub source_surface_sha256: String,
    pub anatomy_review: anatomy::AnatomyReview,
    pub runtime: RuntimeIdentity,
    pub status: Status,
    pub failure: Option<Failure>,
    pub summary: Option<Summary>,
    pub artifacts: Vec<ArtifactInfo>,
    pub clinical_validation: bool,
}
fn directory(root: &Path, exam: Uuid, mesh: Uuid) -> PathBuf {
    root.join(exam.to_string()).join(format!("mesh-{mesh}"))
}
fn find(record: &Record, id: Uuid) -> Result<&Mesh> {
    record
        .exam
        .meshes
        .iter()
        .find(|m| m.mesh_id == id)
        .ok_or(Error::NotFound)
}
fn find_mut(record: &mut Record, id: Uuid) -> Result<&mut Mesh> {
    record
        .exam
        .meshes
        .iter_mut()
        .find(|m| m.mesh_id == id)
        .ok_or(Error::NotFound)
}
impl ExamStore {
    pub fn with_meshing_runtime(mut self, runtime: MeshingRuntime) -> Result<Self> {
        Arc::get_mut(&mut self.0).ok_or(Error::State)?.meshing = Some(runtime);
        Ok(self)
    }
    pub fn meshing_enabled(&self) -> bool {
        self.0.meshing.is_some()
    }
    pub fn mesh(&self, exam: Uuid, owner: Uuid, id: Uuid) -> Result<Mesh> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        Ok(find(&Self::entry(&mut s, exam, owner)?.record, id)?.clone())
    }
    pub fn start_mesh(&self, exam: Uuid, owner: Uuid, input: Input) -> Result<(Mesh, MeshJob)> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        if e.active {
            return Err(Error::Busy);
        }
        let runtime = self.0.meshing.clone().ok_or(Error::MeshingUnavailable)?;
        if e.record.exam.meshes.len() >= MAX_MESHES {
            return Err(Error::Capacity);
        }
        let a = e
            .record
            .exam
            .anatomy
            .as_ref()
            .filter(|a| a.anatomy_id == input.anatomy_id)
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
        let review = Zeroizing::new(serde_json::to_vec_pretty(a)?);
        let mesh = Mesh {
            mesh_id: Uuid::new_v4(),
            anatomy_id: a.anatomy_id,
            retention_policy_version: POLICY_VERSION.into(),
            source_anatomy_report_sha256: hash(anatomy::AnatomyArtifact::Report)?,
            source_surface_sha256: hash(anatomy::AnatomyArtifact::Surface)?,
            anatomy_review: a.review,
            runtime: runtime.identity.clone(),
            status: Status::Processing,
            failure: None,
            summary: None,
            artifacts: Vec::new(),
            clinical_validation: false,
        };
        let mut updated = e.record.clone();
        updated.exam.meshes.push(mesh.clone());
        save(&self.0.root, &updated)?;
        e.record = updated;
        e.active = true;
        e.active_mesh = Some(mesh.mesh_id);
        e.cancelled = Arc::new(AtomicBool::new(false));
        let job = MeshJob {
            store: self.clone(),
            exam,
            owner,
            mesh: mesh.clone(),
            runtime,
            cancelled: e.cancelled.clone(),
            review,
            finished: false,
        };
        Ok((mesh, job))
    }
    pub fn cancel_mesh(&self, exam: Uuid, owner: Uuid, id: Uuid) -> Result<Mesh> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        find(&e.record, id)?;
        if e.active_mesh == Some(id) {
            let mut updated = e.record.clone();
            find_mut(&mut updated, id)?.status = Status::CancelRequested;
            save(&self.0.root, &updated)?;
            e.record = updated;
            e.cancelled.store(true, Ordering::Release);
        }
        Ok(find(&e.record, id)?.clone())
    }
    pub fn delete_mesh(&self, exam: Uuid, owner: Uuid, id: Uuid) -> Result<()> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        find(&e.record, id)?;
        if e.active {
            return Err(Error::Busy);
        }
        let mut updated = e.record.clone();
        updated.exam.meshes.retain(|m| m.mesh_id != id);
        save(&self.0.root, &updated)?;
        e.record = updated;
        let path = directory(&self.0.root, exam, id);
        if path.exists() {
            fs::remove_dir_all(path)?;
        }
        sync_dir(&self.0.root.join(exam.to_string()))?;
        Ok(())
    }
    pub fn mesh_artifact(
        &self,
        exam: Uuid,
        owner: Uuid,
        id: Uuid,
        name: &str,
    ) -> Result<(Zeroizing<Vec<u8>>, ArtifactInfo)> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        let m = find(&e.record, id)?;
        let info = m
            .artifacts
            .iter()
            .find(|i| i.artifact == name)
            .cloned()
            .ok_or(Error::NotFound)?;
        let relative = FILES
            .iter()
            .find(|(n, _)| *n == name)
            .ok_or(Error::NotFound)?
            .1;
        let file = File::open(directory(&self.0.root, exam, id).join(relative))?;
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
pub struct MeshJob {
    store: ExamStore,
    exam: Uuid,
    owner: Uuid,
    mesh: Mesh,
    runtime: MeshingRuntime,
    cancelled: Arc<AtomicBool>,
    review: Zeroizing<Vec<u8>>,
    finished: bool,
}
impl MeshJob {
    pub fn run(mut self) {
        let result = self.process();
        self.finish(result);
        self.finished = true;
    }
    fn process(&self) -> std::result::Result<Summary, Failure> {
        if self.cancelled.load(Ordering::Acquire) {
            return Err(Failure::Interrupted);
        }
        self.runtime.verify().map_err(|_| Failure::RuntimeChanged)?;
        let m = &self.mesh;
        let root = directory(&self.store.0.root, self.exam, m.mesh_id);
        private_dir(&root).map_err(|_| Failure::StorageFailed)?;
        for (kind, name, hash) in [
            (
                anatomy::AnatomyArtifact::Report,
                "anatomy.json",
                &m.source_anatomy_report_sha256,
            ),
            (
                anatomy::AnatomyArtifact::Surface,
                "surface.vtp",
                &m.source_surface_sha256,
            ),
        ] {
            let (bytes, info) = self
                .store
                .anatomy_artifact(self.exam, self.owner, m.anatomy_id, kind)
                .map_err(|_| Failure::InvalidAnatomy)?;
            if info.sha256 != *hash {
                return Err(Failure::InvalidAnatomy);
            }
            private_file(&root.join(name))
                .and_then(|mut f| {
                    f.write_all(&bytes)?;
                    f.sync_all()
                })
                .map_err(|_| Failure::StorageFailed)?;
        }
        private_file(&root.join("review.json"))
            .and_then(|mut f| {
                f.write_all(&self.review)?;
                f.sync_all()
            })
            .map_err(|_| Failure::StorageFailed)?;
        let log = private_file(&root.join("driver.log")).map_err(|_| Failure::StorageFailed)?;
        let err = log.try_clone().map_err(|_| Failure::StorageFailed)?;
        let mut command = Command::new("setpriv");
        command
            .args([
                "--pdeathsig",
                "KILL",
                "--",
                "/bin/sh",
                "-c",
                "[ \"$PPID\" = \"$1\" ] || exit 125; shift; exec \"$@\"",
                "heart-api-meshing-parent-guard",
            ])
            .arg(std::process::id().to_string())
            .arg("prlimit")
            .args([
                "--cpu=260",
                "--as=3221225472",
                "--fsize=100000000",
                "--nofile=64",
                "--core=0",
                "--",
            ])
            .arg(&self.runtime.config.runner)
            .arg("mesh-anatomy")
            .arg("--anatomy-report")
            .arg(root.join("anatomy.json"))
            .arg("--surface")
            .arg(root.join("surface.vtp"))
            .arg("--mesher")
            .arg(&self.runtime.config.mesher)
            .arg("--output")
            .arg(root.join("output"))
            .current_dir(&root)
            .env_clear()
            .env("PATH", "/usr/bin:/bin")
            .env("LC_ALL", "C")
            .stdin(Stdio::null())
            .stdout(Stdio::from(log))
            .stderr(Stdio::from(err));
        let mut child = ChildGuard(command.spawn().map_err(|_| Failure::LaunchFailed)?);
        let start = Instant::now();
        loop {
            if self.cancelled.load(Ordering::Acquire) {
                return Err(Failure::Interrupted);
            }
            if start.elapsed() >= Duration::from_secs(280)
                || disk_bytes(&root, self.store.0.options.artifact_bytes).is_err()
            {
                return Err(Failure::ResourceLimit);
            }
            if let Some(status) = child.0.try_wait().map_err(|_| Failure::LaunchFailed)? {
                if !status.success() {
                    return Err(Failure::MesherFailed);
                }
                break;
            }
            thread::sleep(Duration::from_millis(50));
        }
        self.runtime.verify().map_err(|_| Failure::RuntimeChanged)?;
        let raw = read(&root.join("output/meshing.json"), 2_000_000)
            .map_err(|_| Failure::InvalidOutput)?;
        let r: serde_json::Value =
            serde_json::from_slice(&raw).map_err(|_| Failure::InvalidOutput)?;
        let result = &r["result"];
        let mesh_hash = file_hash(&root.join("output/mesh.vtu"), 100_000_000)
            .map_err(|_| Failure::InvalidOutput)?
            .1;
        if r["schema"] != "heart-anatomy-meshing-v1"
            || r["status"] != "meshed_unvalidated"
            || r["coordinate_units"] != "m"
            || r["anatomy_report_sha256"] != m.source_anatomy_report_sha256
            || r["surface_sha256"] != m.source_surface_sha256
            || r["mesher_sha256"] != m.runtime.mesher_sha256
            || r["clinical_validation"] != false
            || result["mesh_sha256"] != mesh_hash
            || result["anatomy_mesh_link"]["coordinate_maximum_difference_m"] != 0
        {
            return Err(Failure::InvalidOutput);
        }
        let count = |key: &str, minimum: u64, maximum: u64| {
            result[key]
                .as_u64()
                .filter(|&n| n >= minimum && n <= maximum)
                .map(|n| n as usize)
                .ok_or(Failure::InvalidOutput)
        };
        let volume = result["anatomy_mesh_link"]["tetrahedral_volume_m3"]
            .as_f64()
            .filter(|n| n.is_finite() && *n > 0.)
            .ok_or(Failure::InvalidOutput)?;
        let error = result["anatomy_mesh_link"]["relative_volume_difference"]
            .as_f64()
            .filter(|n| n.is_finite() && *n >= 0. && *n <= 1e-8)
            .ok_or(Failure::InvalidOutput)?;
        let _ = error;
        Ok(Summary {
            vertices: count("vertices", 4, 100000)?,
            tetrahedra: count("tetrahedra", 1, 500000)?,
            boundary_faces: count("boundary_faces", 4, 1000000)?,
            volume_m3: volume,
        })
    }
    fn finish(&self, mut result: std::result::Result<Summary, Failure>) {
        let root = directory(&self.store.0.root, self.exam, self.mesh.mesh_id);
        let mut artifacts = match inventory(
            &root,
            FILES,
            self.store.0.options.artifact_bytes,
            result.is_ok(),
        ) {
            Ok(a) => a,
            Err(_) => {
                result = Err(Failure::StorageFailed);
                Vec::new()
            }
        };
        if let Ok(mut s) = self.store.0.state.lock() {
            if let Some(e) = s.entries.get_mut(&self.exam) {
                if e.active_mesh != Some(self.mesh.mesh_id) {
                    return;
                }
                let cancelled = self.cancelled.load(Ordering::Acquire);
                if cancelled || result.is_err() {
                    artifacts.retain(|i| i.artifact != "mesh.vtu");
                }
                if let Ok(m) = find_mut(&mut e.record, self.mesh.mesh_id) {
                    m.status = if cancelled {
                        Status::Cancelled
                    } else if result.is_ok() {
                        Status::Ready
                    } else {
                        Status::Failed
                    };
                    m.failure = if cancelled {
                        None
                    } else {
                        result.as_ref().err().copied()
                    };
                    m.summary = if cancelled { None } else { result.ok() };
                    m.artifacts = artifacts;
                }
                if save(&self.store.0.root, &e.record).is_err() {
                    if let Ok(m) = find_mut(&mut e.record, self.mesh.mesh_id) {
                        m.status = Status::Failed;
                        m.failure = Some(Failure::StorageFailed);
                        m.summary = None;
                        m.artifacts.clear();
                    }
                    let _ = save(&self.store.0.root, &e.record);
                }
                e.active = false;
                e.active_mesh = None;
            }
        }
    }
}
impl Drop for MeshJob {
    fn drop(&mut self) {
        if !self.finished {
            self.finish(Err(Failure::Interrupted));
        }
    }
}
pub(super) fn recover(record: &mut Record) -> Result<bool> {
    if record.exam.meshes.len() > MAX_MESHES {
        return Err(Error::State);
    }
    let mut ids = std::collections::HashSet::new();
    let mut changed = false;
    for m in &mut record.exam.meshes {
        if !ids.insert(m.mesh_id) || m.clinical_validation {
            return Err(Error::State);
        }
        if matches!(m.status, Status::Processing | Status::CancelRequested) {
            m.status = Status::Failed;
            m.failure = Some(Failure::Interrupted);
            m.summary = None;
            m.artifacts.clear();
            changed = true;
        }
    }
    Ok(changed)
}
