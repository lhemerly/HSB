//! Private owned medical-exam assets and bounded preview jobs. Raw images never
//! enter the scientific dataset/publication repository.
pub mod anatomy;
pub mod meshing;
pub mod reconstruction;
pub mod solid;
use hemo_io::{
    Limits,
    dicom::{NativeDicomParser, TimingPolicy},
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    collections::HashMap,
    fs::{self, File, OpenOptions},
    io::{Read, Write},
    path::{Path, PathBuf},
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, Ordering},
    },
};
use uuid::Uuid;
use zeroize::Zeroizing;

pub const POLICY_VERSION: &str = "private-exams-v5";
const MAX_RECORD_BYTES: usize = 16_000_000;
fn legacy_policy_version() -> String {
    "private-exams-v1".into()
}
pub const POLICY: &str = "Raw exams, uploaded labelmaps and derived previews, masks and surfaces are retained in private host storage until owner deletion or replacement of their derived version. Model predictions and immutable corrected labelmap revisions, per-region masks/surfaces and model diagnostics are retained until reconstruction or exam deletion. A source revision with retained child corrections must be deleted after those children. Temporary model interchange files are removed when processing ends. Generated meshes retain private anatomy/review snapshots, mesher inputs and diagnostics until mesh or exam deletion. Native solid models retain private anatomy/review snapshots, supplied or generated meshes/setups, inputs, logs and simulation artifacts until model or exam deletion; replacing anatomy or deleting a generated mesh does not delete model snapshots. Failed native trials remain retained. They are not automatically published or used for training. Cancel processing and wait for a terminal state before deleting a busy exam or model. In-flight responses and operator backups require separate handling. Images, models and results may contain identifying information. Caller review is an attestation, not independent anatomical or clinical validation.";

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("exam not found")]
    NotFound,
    #[error("exam capacity reached")]
    Capacity,
    #[error("exam processing is busy")]
    Busy,
    #[error("native exam runtime is not configured")]
    NativeUnavailable,
    #[error("exam meshing runtime is not configured")]
    MeshingUnavailable,
    #[error("exam reconstruction runtime is not configured")]
    ReconstructionUnavailable,
    #[error("invalid exam input: {0}")]
    Invalid(&'static str),
    #[error("exam image processing failed: {0}")]
    Model(#[from] hemo_core::Error),
    #[error("private exam storage failed")]
    Io(#[from] std::io::Error),
    #[error("private exam metadata failed")]
    Json(#[from] serde_json::Error),
    #[error("private exam state is invalid")]
    State,
}
pub type Result<T> = std::result::Result<T, Error>;

#[derive(Clone, Copy)]
pub struct Options {
    pub maximum_exams: usize,
    pub maximum_files: usize,
    pub input_bytes: usize,
    pub decoded_bytes: usize,
    pub voxels: usize,
    pub artifact_bytes: usize,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            maximum_exams: 8,
            maximum_files: 4096,
            input_bytes: 500_000_000,
            decoded_bytes: 500_000_000,
            voxels: 100_000_000,
            artifact_bytes: 500_000_000,
        }
    }
}
impl Options {
    fn limits(self) -> Limits {
        Limits {
            input_bytes: self.input_bytes,
            decoded_bytes: self.decoded_bytes,
            voxels: self.voxels,
            ..Limits::default()
        }
    }
    fn validate(self) -> Result<()> {
        if !(1..=128).contains(&self.maximum_exams)
            || !(1..=10000).contains(&self.maximum_files)
            || !(1..=500_000_000).contains(&self.input_bytes)
            || !(1..=500_000_000).contains(&self.decoded_bytes)
            || !(1..=100_000_000).contains(&self.voxels)
            || !(1..=500_000_000).contains(&self.artifact_bytes)
        {
            return Err(Error::Invalid("exam limits"));
        }
        Ok(())
    }
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamSource")]
pub struct Source {
    pub kind: SourceKind,
    pub reference: Option<String>,
    pub license: Option<String>,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamSourceKind")]
pub enum SourceKind {
    ProvidedExam,
    PublicResearch,
    Synthetic,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamCineGrouping")]
pub enum CineGrouping {
    #[default]
    ExactTiming,
    NominalCardiacCycleBins,
}
impl CineGrouping {
    pub fn timing_policy(self) -> TimingPolicy {
        match self {
            Self::ExactTiming => TimingPolicy::Exact,
            Self::NominalCardiacCycleBins => TimingPolicy::NominalCardiacCycleBins,
        }
    }
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamCardiacPhase")]
pub struct CardiacPhase {
    pub index: u32,
    pub count: u32,
    pub trigger_time_range_ms: [f64; 2],
    pub nominal_interval_range_ms: [f64; 2],
}
#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamStatus")]
pub enum Status {
    Uploaded,
    PreviewProcessing,
    PreviewReady,
    PreviewFailed,
    CancelRequested,
    Cancelled,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamSeries")]
pub struct Series {
    pub series_id: String,
    pub modality: String,
    pub files: usize,
    pub matrix: Option<[u32; 2]>,
    pub multi_frame_object: bool,
    #[serde(default)]
    pub temporal_position: Option<u32>,
    #[serde(default)]
    pub trigger_time_ms: Option<f64>,
    #[serde(default)]
    pub cardiac_phase: Option<CardiacPhase>,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamVolume")]
pub struct Volume {
    pub dimensions: [usize; 3],
    pub origin_m: [f64; 3],
    pub axes_m: [[f64; 3]; 3],
    pub biped_patient_coordinates: bool,
    pub maximum_slice_fit_error_m: Option<f64>,
}
#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[schemars(rename = "ExamArtifact")]
pub enum Artifact {
    #[serde(rename = "preview.html")]
    Preview,
    #[serde(rename = "volume.nrrd")]
    Volume,
}
impl Artifact {
    pub fn filename(self) -> &'static str {
        match self {
            Self::Preview => "preview.html",
            Self::Volume => "volume.nrrd",
        }
    }
    pub fn media_type(self) -> &'static str {
        match self {
            Self::Preview => "text/html; charset=utf-8",
            Self::Volume => "application/octet-stream",
        }
    }
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamArtifactInfo")]
pub struct ArtifactInfo {
    pub artifact: Artifact,
    pub bytes: usize,
    pub sha256: String,
}
#[derive(Clone, Copy, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamFailure")]
pub enum Failure {
    ImageUnsupported,
    ProcessingFailed,
    Interrupted,
    StorageFailed,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Exam {
    pub exam_id: Uuid,
    #[serde(default = "legacy_policy_version")]
    pub retention_policy_version: String,
    pub status: Status,
    pub source: Source,
    #[serde(default)]
    pub cine_grouping: CineGrouping,
    pub input_files: usize,
    pub input_bytes: usize,
    pub source_sha256: Vec<String>,
    pub series: Vec<Series>,
    pub selected_series: Option<String>,
    pub job_id: Option<Uuid>,
    pub volume: Option<Volume>,
    pub artifacts: Vec<ArtifactInfo>,
    pub failure: Option<Failure>,
    pub anatomical_review_required: bool,
    pub simulation_ready: bool,
    #[serde(default)]
    pub anatomy: Option<anatomy::Anatomy>,
    #[serde(default)]
    pub solid_models: Vec<solid::Model>,
    #[serde(default)]
    pub meshes: Vec<meshing::Mesh>,
    #[serde(default)]
    pub reconstructions: Vec<reconstruction::Reconstruction>,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExamListItem {
    pub exam_id: Uuid,
    pub source: Source,
    pub status: Status,
    pub input_files: usize,
    pub input_bytes: usize,
    pub anatomy_status: Option<anatomy::Status>,
    pub model_count: usize,
    pub processing: bool,
}
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    name: String,
    bytes: usize,
    sha256: String,
    series_id: String,
}
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Record {
    version: u32,
    owner: Uuid,
    exam: Exam,
    inputs: Vec<Input>,
    artifact_directory: Option<Uuid>,
}
struct Entry {
    record: Record,
    active: bool,
    active_anatomy: bool,
    active_solid: Option<Uuid>,
    active_mesh: Option<Uuid>,
    active_reconstruction: Option<Uuid>,
    cancelled: Arc<AtomicBool>,
}
struct State {
    entries: HashMap<Uuid, Entry>,
    reserved: usize,
}
struct Inner {
    root: PathBuf,
    options: Options,
    state: Mutex<State>,
    _lease: File,
    native: Option<solid::NativeRuntime>,
    meshing: Option<meshing::MeshingRuntime>,
    reconstruction: Vec<reconstruction::Runtime>,
}
#[derive(Clone)]
pub struct ExamStore(Arc<Inner>);

fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}
fn private_dir(path: &Path) -> std::io::Result<()> {
    let mut b = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        b.mode(0o700);
    }
    b.create(path)
}
fn private_file(path: &Path) -> std::io::Result<File> {
    let mut b = OpenOptions::new();
    b.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        b.mode(0o600);
    }
    b.open(path)
}
fn sync_dir(path: &Path) -> std::io::Result<()> {
    #[cfg(unix)]
    {
        File::open(path)?.sync_all()?;
    }
    Ok(())
}
fn save(root: &Path, record: &Record) -> Result<()> {
    let directory = root.join(record.exam.exam_id.to_string());
    let tmp = directory.join(format!(".metadata-{}.tmp", Uuid::new_v4()));
    let result = (|| -> Result<()> {
        let bytes = Zeroizing::new(serde_json::to_vec(record)?);
        if bytes.len() > MAX_RECORD_BYTES {
            return Err(Error::State);
        }
        let mut file = private_file(&tmp)?;
        file.write_all(&bytes)?;
        file.write_all(b"\n")?;
        file.sync_all()?;
        fs::rename(&tmp, directory.join("exam.json"))?;
        sync_dir(&directory)?;
        Ok(())
    })();
    if result.is_err() {
        let _ = fs::remove_file(&tmp);
    }
    result
}

impl ExamStore {
    pub fn list(&self, owner: Uuid) -> Result<Vec<ExamListItem>> {
        let state = self.0.state.lock().map_err(|_| Error::State)?;
        let mut exams: Vec<_> = state
            .entries
            .values()
            .filter(|e| e.record.owner == owner)
            .map(|e| {
                let x = &e.record.exam;
                ExamListItem {
                    exam_id: x.exam_id,
                    source: x.source.clone(),
                    status: x.status,
                    input_files: x.input_files,
                    input_bytes: x.input_bytes,
                    anatomy_status: x.anatomy.as_ref().map(|a| a.status),
                    model_count: x.solid_models.len(),
                    processing: e.active,
                }
            })
            .collect();
        exams.sort_by_key(|e| e.exam_id);
        Ok(exams)
    }
    pub fn open(path: impl AsRef<Path>, options: Options) -> Result<Self> {
        options.validate()?;
        let path = path.as_ref();
        if !path.exists() {
            let mut b = fs::DirBuilder::new();
            b.recursive(true);
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt;
                b.mode(0o700);
            }
            b.create(path)?;
        }
        let root = path.canonicalize()?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            if fs::metadata(&root)?.permissions().mode() & 0o077 != 0 {
                return Err(Error::Invalid("exam root must be owner-only"));
            }
        }
        let mut lock = OpenOptions::new();
        lock.read(true).write(true).create(true).truncate(false);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            lock.mode(0o600);
        }
        let lease = lock.open(root.join(".lease"))?;
        fs2::FileExt::try_lock_exclusive(&lease).map_err(|_| Error::Busy)?;
        let mut entries = HashMap::new();
        for item in fs::read_dir(&root)? {
            let item = item?;
            let name = item.file_name();
            let name = name.to_str().ok_or(Error::State)?;
            if name == ".lease" {
                continue;
            }
            if name.starts_with(".upload-") && item.file_type()?.is_dir() {
                fs::remove_dir_all(item.path())?;
                continue;
            }
            let id = Uuid::parse_str(name).map_err(|_| Error::State)?;
            if !item.file_type()?.is_dir() {
                return Err(Error::State);
            }
            let mut bytes = Vec::new();
            File::open(item.path().join("exam.json"))?
                .take(MAX_RECORD_BYTES as u64 + 1)
                .read_to_end(&mut bytes)?;
            if bytes.len() > MAX_RECORD_BYTES {
                return Err(Error::State);
            }
            let mut record: Record = serde_json::from_slice(&bytes)?;
            if record.version != 1
                || record.exam.exam_id != id
                || record.inputs.len() > options.maximum_files
                || record.exam.simulation_ready
                || record.exam.input_bytes > options.input_bytes
            {
                return Err(Error::State);
            }
            for (i, input) in record.inputs.iter().enumerate() {
                if input.name != format!("{i:06}.dcm") || input.sha256.len() != 64 {
                    return Err(Error::State);
                }
            }
            if matches!(
                record.exam.status,
                Status::PreviewProcessing | Status::CancelRequested
            ) {
                record.exam.status = Status::PreviewFailed;
                record.exam.failure = Some(Failure::Interrupted);
                save(&root, &record)?;
            }
            let mut anatomy_changed = false;
            if let Some(anatomy) = &mut record.exam.anatomy
                && matches!(
                    anatomy.status,
                    anatomy::Status::Processing | anatomy::Status::CancelRequested
                )
            {
                anatomy.status = anatomy::Status::Failed;
                anatomy.failure = Some(Failure::Interrupted);
                anatomy.artifacts.clear();
                anatomy.summary = None;
                record.exam.anatomical_review_required = true;
                anatomy_changed = true;
            }
            if anatomy_changed {
                save(&root, &record)?;
            }
            if solid::recover(&mut record)? {
                save(&root, &record)?;
            }
            if meshing::recover(&mut record)? {
                save(&root, &record)?;
            }
            if reconstruction::recover(&root, &mut record)? {
                save(&root, &record)?;
            }
            for child in fs::read_dir(item.path())? {
                let child = child?;
                let name = child.file_name();
                let name = name.to_string_lossy();
                if child.file_type()?.is_dir()
                    && (name.starts_with(".job-")
                        || name
                            .strip_prefix("reconstruction-")
                            .and_then(|s| Uuid::parse_str(s).ok())
                            .is_some_and(|id| {
                                !record
                                    .exam
                                    .reconstructions
                                    .iter()
                                    .any(|r| r.reconstruction_id == id)
                            })
                        || name.starts_with(".anatomy-job-")
                        || name
                            .strip_prefix("mesh-")
                            .and_then(|s| Uuid::parse_str(s).ok())
                            .is_some_and(|id| !record.exam.meshes.iter().any(|m| m.mesh_id == id))
                        || name
                            .strip_prefix("solid-")
                            .and_then(|s| Uuid::parse_str(s).ok())
                            .is_some_and(|id| {
                                !record.exam.solid_models.iter().any(|m| m.model_id == id)
                            })
                        || name
                            .strip_prefix("anatomy-")
                            .and_then(|s| Uuid::parse_str(s).ok())
                            .is_some_and(|id| {
                                !record.exam.anatomy.as_ref().is_some_and(|a| {
                                    a.anatomy_id == id && a.status == anatomy::Status::Ready
                                })
                            })
                        || Uuid::parse_str(&name)
                            .is_ok_and(|job| Some(job) != record.artifact_directory))
                {
                    fs::remove_dir_all(child.path())?;
                }
            }
            entries.insert(
                id,
                Entry {
                    record,
                    active: false,
                    active_anatomy: false,
                    active_solid: None,
                    active_mesh: None,
                    active_reconstruction: None,
                    cancelled: Arc::new(AtomicBool::new(false)),
                },
            );
            if entries.len() > options.maximum_exams {
                return Err(Error::Capacity);
            }
        }
        sync_dir(&root)?;
        Ok(Self(Arc::new(Inner {
            root,
            options,
            state: Mutex::new(State {
                entries,
                reserved: 0,
            }),
            _lease: lease,
            native: None,
            meshing: None,
            reconstruction: Vec::new(),
        })))
    }
    pub fn options(&self) -> Options {
        self.0.options
    }
    pub fn create(&self, owner: Uuid, source: Source, instances: &[&[u8]]) -> Result<Exam> {
        self.create_with_grouping(owner, source, instances, CineGrouping::ExactTiming)
    }
    pub fn create_with_grouping(
        &self,
        owner: Uuid,
        source: Source,
        instances: &[&[u8]],
        cine_grouping: CineGrouping,
    ) -> Result<Exam> {
        if instances.is_empty()
            || instances.len() > self.0.options.maximum_files
            || source.reference.as_ref().is_some_and(|s| s.len() > 512)
            || source.license.as_ref().is_some_and(|s| s.len() > 256)
        {
            return Err(Error::Invalid("exam fields"));
        }
        let bytes = instances
            .iter()
            .try_fold(0usize, |sum, b| {
                sum.checked_add(b.len())
                    .filter(|&n| n <= self.0.options.input_bytes)
            })
            .ok_or(Error::Invalid("exam input byte limit"))?;
        {
            let mut s = self.0.state.lock().map_err(|_| Error::State)?;
            if s.entries.len() + s.reserved >= self.0.options.maximum_exams {
                return Err(Error::Capacity);
            }
            s.reserved += 1;
        }
        let id = Uuid::new_v4();
        let stage = self.0.root.join(format!(".upload-{id}"));
        let result = (|| -> Result<Record> {
            private_dir(&stage)?;
            let raw = stage.join("raw");
            private_dir(&raw)?;
            let mut inputs = Vec::new();
            for (i, bytes) in instances.iter().enumerate() {
                if bytes.is_empty() {
                    return Err(Error::Invalid("empty DICOM instance"));
                }
                let name = format!("{i:06}.dcm");
                let sha256 = digest(bytes);
                if inputs.iter().any(|p: &Input| p.sha256 == sha256) {
                    return Err(Error::Invalid("duplicate DICOM instance"));
                }
                let mut file = private_file(&raw.join(&name))?;
                file.write_all(bytes)?;
                file.sync_all()?;
                inputs.push(Input {
                    name,
                    bytes: bytes.len(),
                    sha256,
                    series_id: String::new(),
                });
            }
            let groups = hemo_viewer::discovery::discover_with_policy(
                &raw,
                self.0.options.limits(),
                cine_grouping.timing_policy(),
            )
            .map_err(|_| Error::Invalid("could not inspect CT/MR series"))?;
            let mut series = Vec::new();
            let mut assigned = 0;
            for group in groups {
                let mut single = Vec::new();
                for path in group.files {
                    let frames =
                        hemo_viewer::discovery::frame_count(&path, self.0.options.limits())
                            .map_err(|_| Error::Invalid("invalid DICOM frame metadata"))?;
                    let index = path
                        .file_stem()
                        .and_then(|s| s.to_str())
                        .and_then(|s| s.parse::<usize>().ok())
                        .ok_or(Error::State)?;
                    if frames > 1 {
                        let key = digest(
                            format!("{id}:{}:{}", group.code, inputs[index].sha256).as_bytes(),
                        );
                        inputs[index].series_id = key.clone();
                        assigned += 1;
                        series.push(Series {
                            series_id: key,
                            modality: group.modality.into(),
                            files: 1,
                            matrix: group.matrix.map(|(x, y)| [x, y]),
                            multi_frame_object: true,
                            temporal_position: None,
                            trigger_time_ms: None,
                            cardiac_phase: None,
                        });
                    } else {
                        single.push(index);
                    }
                }
                if !single.is_empty() {
                    let key = digest(format!("{id}:{}", group.code).as_bytes());
                    for &i in &single {
                        inputs[i].series_id = key.clone();
                        assigned += 1;
                    }
                    series.push(Series {
                        series_id: key,
                        modality: group.modality.into(),
                        files: single.len(),
                        matrix: group.matrix.map(|(x, y)| [x, y]),
                        multi_frame_object: false,
                        temporal_position: group.temporal_position,
                        trigger_time_ms: group.trigger_time_ms,
                        cardiac_phase: group
                            .cardiac_phase
                            .map(|phase| -> Result<CardiacPhase> {
                                Ok(CardiacPhase {
                                    index: phase.index,
                                    count: phase.count,
                                    trigger_time_range_ms: group
                                        .trigger_time_range_ms
                                        .ok_or(Error::State)?,
                                    nominal_interval_range_ms: group
                                        .nominal_interval_range_ms
                                        .ok_or(Error::State)?,
                                })
                            })
                            .transpose()?,
                    });
                }
            }
            if assigned != inputs.len() || series.is_empty() || series.len() > 128 {
                return Err(Error::Invalid(
                    "upload must contain supported CT/MR images in at most128 groups",
                ));
            }
            series.sort_by(|a, b| {
                a.cardiac_phase
                    .as_ref()
                    .map(|p| (p.count, p.index))
                    .cmp(&b.cardiac_phase.as_ref().map(|p| (p.count, p.index)))
                    .then_with(|| {
                        a.temporal_position
                            .cmp(&b.temporal_position)
                            .then_with(|| match (a.trigger_time_ms, b.trigger_time_ms) {
                                (Some(a), Some(b)) => a.total_cmp(&b),
                                (None, Some(_)) => std::cmp::Ordering::Less,
                                (Some(_), None) => std::cmp::Ordering::Greater,
                                (None, None) => std::cmp::Ordering::Equal,
                            })
                            .then_with(|| a.series_id.cmp(&b.series_id))
                    })
            });
            let exam = Exam {
                exam_id: id,
                retention_policy_version: POLICY_VERSION.into(),
                status: Status::Uploaded,
                source,
                cine_grouping,
                input_files: inputs.len(),
                input_bytes: bytes,
                source_sha256: inputs.iter().map(|i| i.sha256.clone()).collect(),
                series,
                selected_series: None,
                job_id: None,
                volume: None,
                artifacts: Vec::new(),
                failure: None,
                anatomical_review_required: true,
                simulation_ready: false,
                anatomy: None,
                solid_models: Vec::new(),
                meshes: Vec::new(),
                reconstructions: Vec::new(),
            };
            let record = Record {
                version: 1,
                owner,
                exam,
                inputs,
                artifact_directory: None,
            };
            let mut file = private_file(&stage.join("exam.json"))?;
            serde_json::to_writer(&mut file, &record)?;
            file.write_all(b"\n")?;
            file.sync_all()?;
            sync_dir(&raw)?;
            sync_dir(&stage)?;
            fs::rename(&stage, self.0.root.join(id.to_string()))?;
            sync_dir(&self.0.root)?;
            Ok(record)
        })();
        let mut state = self.0.state.lock().map_err(|_| Error::State)?;
        match result {
            Ok(record) => {
                state.reserved -= 1;
                let exam = record.exam.clone();
                state.entries.insert(
                    id,
                    Entry {
                        record,
                        active: false,
                        active_anatomy: false,
                        active_solid: None,
                        active_mesh: None,
                        active_reconstruction: None,
                        cancelled: Arc::new(AtomicBool::new(false)),
                    },
                );
                Ok(exam)
            }
            Err(error) => {
                let mut cleaned = true;
                for p in [&stage, &self.0.root.join(id.to_string())] {
                    if p.exists() && fs::remove_dir_all(p).is_err() {
                        cleaned = false;
                    }
                }
                if cleaned {
                    state.reserved -= 1;
                }
                Err(error)
            }
        }
    }
    fn entry(state: &mut State, id: Uuid, owner: Uuid) -> Result<&mut Entry> {
        state
            .entries
            .get_mut(&id)
            .filter(|e| e.record.owner == owner)
            .ok_or(Error::NotFound)
    }
    pub fn get(&self, id: Uuid, owner: Uuid) -> Result<Exam> {
        let mut state = self.0.state.lock().map_err(|_| Error::State)?;
        Ok(Self::entry(&mut state, id, owner)?.record.exam.clone())
    }
    pub fn start_preview(&self, id: Uuid, owner: Uuid, series: &str) -> Result<(Exam, PreviewJob)> {
        let mut state = self.0.state.lock().map_err(|_| Error::State)?;
        let entry = Self::entry(&mut state, id, owner)?;
        if entry.active {
            return Err(Error::Busy);
        }
        if !entry
            .record
            .exam
            .series
            .iter()
            .any(|s| s.series_id == series)
        {
            return Err(Error::Invalid("unknown exam series"));
        }
        let job = Uuid::new_v4();
        let previous = entry.record.clone();
        entry.record.artifact_directory = None;
        entry.record.exam.status = Status::PreviewProcessing;
        entry.record.exam.selected_series = Some(series.into());
        entry.record.exam.job_id = Some(job);
        entry.record.exam.volume = None;
        entry.record.exam.artifacts.clear();
        entry.record.exam.failure = None;
        if let Err(error) = save(&self.0.root, &entry.record) {
            entry.record = previous;
            return Err(error);
        }
        let cleanup = (|| -> Result<()> {
            let directory = self.0.root.join(id.to_string());
            for item in fs::read_dir(&directory)? {
                let item = item?;
                let name = item.file_name();
                let name = name.to_string_lossy();
                if item.file_type()?.is_dir()
                    && (name.starts_with(".job-") || Uuid::parse_str(&name).is_ok())
                {
                    fs::remove_dir_all(item.path())?;
                }
            }
            Ok(())
        })();
        if let Err(error) = cleanup {
            entry.record.exam.status = Status::PreviewFailed;
            entry.record.exam.failure = Some(Failure::StorageFailed);
            let _ = save(&self.0.root, &entry.record);
            return Err(error);
        }
        entry.active = true;
        entry.cancelled = Arc::new(AtomicBool::new(false));
        Ok((
            entry.record.exam.clone(),
            PreviewJob {
                store: self.clone(),
                id,
                job,
                inputs: entry
                    .record
                    .inputs
                    .iter()
                    .filter(|i| i.series_id == series)
                    .cloned()
                    .collect(),
                cancelled: entry.cancelled.clone(),
                finished: false,
                cine_grouping: entry.record.exam.cine_grouping,
            },
        ))
    }
    pub fn cancel(&self, id: Uuid, owner: Uuid) -> Result<Exam> {
        let mut state = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut state, id, owner)?;
        if e.active
            && !e.active_anatomy
            && e.active_solid.is_none()
            && e.active_mesh.is_none()
            && e.active_reconstruction.is_none()
        {
            e.cancelled.store(true, Ordering::Release);
            e.record.exam.status = Status::CancelRequested;
            save(&self.0.root, &e.record)?;
        }
        Ok(e.record.exam.clone())
    }
    pub fn delete(&self, id: Uuid, owner: Uuid) -> Result<()> {
        let mut state = self.0.state.lock().map_err(|_| Error::State)?;
        if Self::entry(&mut state, id, owner)?.active {
            return Err(Error::Busy);
        }
        let path = self.0.root.join(id.to_string());
        if path.exists() {
            fs::remove_dir_all(path)?;
        }
        sync_dir(&self.0.root)?;
        state.entries.remove(&id);
        Ok(())
    }
    pub fn artifact(
        &self,
        id: Uuid,
        owner: Uuid,
        artifact: Artifact,
    ) -> Result<(Zeroizing<Vec<u8>>, ArtifactInfo)> {
        let mut state = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut state, id, owner)?;
        let info = e
            .record
            .exam
            .artifacts
            .iter()
            .find(|a| a.artifact == artifact)
            .cloned()
            .ok_or(Error::NotFound)?;
        let directory = e.record.artifact_directory.ok_or(Error::NotFound)?;
        drop(state);
        let path = self
            .0
            .root
            .join(id.to_string())
            .join(directory.to_string())
            .join(artifact.filename());
        let mut bytes = Zeroizing::new(Vec::new());
        File::open(path)?
            .take(self.0.options.artifact_bytes as u64 + 1)
            .read_to_end(&mut bytes)?;
        if bytes.len() != info.bytes
            || bytes.len() > self.0.options.artifact_bytes
            || digest(&bytes) != info.sha256
        {
            return Err(Error::State);
        }
        Ok((bytes, info))
    }
}

pub struct PreviewJob {
    store: ExamStore,
    id: Uuid,
    job: Uuid,
    inputs: Vec<Input>,
    cancelled: Arc<AtomicBool>,
    finished: bool,
    cine_grouping: CineGrouping,
}
impl PreviewJob {
    pub fn run(mut self) {
        let result = self.process();
        if let Ok(mut state) = self.store.0.state.lock()
            && let Some(entry) = state.entries.get_mut(&self.id)
            && entry.record.exam.job_id == Some(self.job)
        {
            let cancelled = self.cancelled.load(Ordering::Acquire);
            match result {
                Ok((volume, artifacts)) if !cancelled => {
                    entry.record.exam.status = Status::PreviewReady;
                    entry.record.exam.volume = Some(volume);
                    entry.record.exam.artifacts = artifacts;
                    entry.record.artifact_directory = Some(self.job);
                }
                _ if cancelled => {
                    entry.record.exam.status = Status::Cancelled;
                }
                Err(Error::Model(_)) => {
                    entry.record.exam.status = Status::PreviewFailed;
                    entry.record.exam.failure = Some(Failure::ImageUnsupported);
                }
                _ => {
                    entry.record.exam.status = Status::PreviewFailed;
                    entry.record.exam.failure = Some(Failure::ProcessingFailed);
                }
            }
            if save(&self.store.0.root, &entry.record).is_err() {
                entry.record.exam.status = Status::PreviewFailed;
                entry.record.exam.failure = Some(Failure::StorageFailed);
                entry.record.exam.artifacts.clear();
                entry.record.exam.volume = None;
                entry.record.artifact_directory = None;
                let _ = save(&self.store.0.root, &entry.record);
            }
            entry.active = false;
        }
        let directory = self.store.0.root.join(self.id.to_string());
        let _ = fs::remove_dir_all(directory.join(format!(".job-{}", self.job)));
        let keep = self.store.0.state.lock().ok().is_some_and(|state| {
            state.entries.get(&self.id).is_some_and(|e| {
                e.record.exam.status == Status::PreviewReady
                    && e.record.artifact_directory == Some(self.job)
            })
        });
        if !keep {
            let _ = fs::remove_dir_all(directory.join(self.job.to_string()));
        }
        self.finished = true;
    }
    fn process(&self) -> Result<(Volume, Vec<ArtifactInfo>)> {
        let case = self.store.0.root.join(self.id.to_string());
        let tmp = case.join(format!(".job-{}", self.job));
        private_dir(&tmp)?;
        let mut bytes = Vec::new();
        for input in &self.inputs {
            if self.cancelled.load(Ordering::Acquire) {
                return Err(Error::Busy);
            }
            let mut b = Zeroizing::new(Vec::new());
            File::open(case.join("raw").join(&input.name))?
                .take(self.store.0.options.input_bytes as u64 + 1)
                .read_to_end(&mut b)?;
            if b.len() != input.bytes || digest(&b) != input.sha256 {
                return Err(Error::State);
            }
            bytes.push(b);
        }
        let refs: Vec<_> = bytes.iter().map(|b| b.as_slice()).collect();
        let volume = NativeDicomParser.parse_series_with_timing_policy(
            &refs,
            self.store.0.options.limits(),
            self.cine_grouping.timing_policy(),
        )?;
        if self.cancelled.load(Ordering::Acquire) {
            return Err(Error::Busy);
        }
        let html = hemo_viewer::render_volume(&volume)?;
        if html.len() > self.store.0.options.artifact_bytes {
            return Err(Error::Invalid("derived image artifact limit"));
        }
        let mut file = private_file(&tmp.join("preview.html"))?;
        file.write_all(html.as_bytes())?;
        file.sync_all()?;
        let mut artifacts = vec![ArtifactInfo {
            artifact: Artifact::Preview,
            bytes: html.len(),
            sha256: digest(html.as_bytes()),
        }];
        if volume.biped_patient_coordinates() {
            if volume.voxels().len().saturating_mul(4).saturating_add(4096)
                > self
                    .store
                    .0
                    .options
                    .artifact_bytes
                    .saturating_sub(html.len())
            {
                return Err(Error::Invalid("derived image artifact limit"));
            }
            let path = tmp.join("volume.nrrd");
            let mut file = private_file(&path)?;
            hemo_viewer::nrrd::write_nrrd(&volume, &mut file)?;
            file.sync_all()?;
            let size = fs::metadata(&path)?.len() as usize;
            let mut hash = Sha256::new();
            let mut reader = File::open(path)?;
            let mut chunk = Zeroizing::new([0u8; 65536]);
            loop {
                let n = reader.read(&mut chunk[..])?;
                if n == 0 {
                    break;
                }
                hash.update(&chunk[..n]);
            }
            artifacts.push(ArtifactInfo {
                artifact: Artifact::Volume,
                bytes: size,
                sha256: format!("{hash:x}", hash = hash.finalize()),
            });
        }
        if artifacts.iter().map(|a| a.bytes).sum::<usize>() > self.store.0.options.artifact_bytes {
            return Err(Error::Invalid("derived image artifact limit"));
        }
        let origin = volume.origin_m();
        let axes = volume.voxel_axes_m();
        let metadata = Volume {
            dimensions: volume.dimensions(),
            origin_m: [origin.x, origin.y, origin.z],
            axes_m: axes.map(|v| [v.x, v.y, v.z]),
            biped_patient_coordinates: volume.biped_patient_coordinates(),
            maximum_slice_fit_error_m: volume.max_slice_origin_fit_error_m(),
        };
        sync_dir(&tmp)?;
        fs::rename(&tmp, case.join(self.job.to_string()))?;
        sync_dir(&case)?;
        Ok((metadata, artifacts))
    }
}
impl Drop for PreviewJob {
    fn drop(&mut self) {
        if !self.finished {
            self.cancelled.store(true, Ordering::Release);
            if let Ok(mut state) = self.store.0.state.lock()
                && let Some(e) = state.entries.get_mut(&self.id)
                && e.record.exam.job_id == Some(self.job)
            {
                e.active = false;
                e.record.exam.status = Status::PreviewFailed;
                e.record.exam.failure = Some(Failure::Interrupted);
                let _ = save(&self.store.0.root, &e.record);
            }
            let directory = self.store.0.root.join(self.id.to_string());
            let _ = fs::remove_dir_all(directory.join(format!(".job-{}", self.job)));
            let _ = fs::remove_dir_all(directory.join(self.job.to_string()));
        }
    }
}
