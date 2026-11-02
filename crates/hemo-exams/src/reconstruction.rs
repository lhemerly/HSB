//! Owned, immutable CT/MR predictions and externally edited labelmap revisions.
use super::solid::{ArtifactInfo, disk_bytes, file_hash, inventory, read};
use super::*;
use serde_json::json;
use std::{
    io::BufWriter,
    process::{Child, Command, Stdio},
    thread,
    time::{Duration, Instant},
};

const MAX_RECONSTRUCTIONS: usize = 8;
const MODEL_PATH: &str = "nnUNet/3d_fullres/Task253_TotalSegmentator_part3_cardiac_1139subj/nnUNetTrainerV2_ep4000_nomirror__nnUNetPlansv2.1";
const MODEL_FILES: &[(&str, &str)] = &[
    (
        "plans.pkl",
        "4ad8918570a132b03df5b063163f6d38b0b0462e9dc6cd5a3c983a1b006ea09f",
    ),
    (
        "fold_0/model_final_checkpoint.model",
        "6fcd6e711a6eeb2241590a3f51b52fc96479cc75807b59ca6de0eb4fb506d944",
    ),
    (
        "fold_0/model_final_checkpoint.model.pkl",
        "ecad9946ada1036c133d6febef2f3098030f28894eb57ab60477e30439693444",
    ),
];
const MR_MODEL: &str = "nnU-Net ACDC 2d fold0";
const MR_MODEL_PATH: &str = "2d/Task027_ACDC/nnUNetTrainerV2__nnUNetPlansv2.1";
const MR_MODEL_FILES: &[(&str, &str)] = &[
    (
        "plans.pkl",
        "db7ae6589783d56e2c74d76ed392d67bd9c6fa6cb4b8764e695670323916e7f1",
    ),
    (
        "fold_0/model_final_checkpoint.model",
        "c8985f6e18b7738c2bd6c5c035717d7f8350b80b584d59313fe47658f58d3cd5",
    ),
    (
        "fold_0/model_final_checkpoint.model.pkl",
        "032cd36b304dc0cd10609879d2580008fcba94fc94dea60c1619f349f3d82184",
    ),
    (
        "postprocessing.json",
        "6f45a2371cb3406e7574085a7c8b54da6fe81748858be620fb1426828f315cdc",
    ),
];
const WHOLE_MR_MODEL: &str = "LinFlo-Net 0.6.0 combined4 MR";
const WHOLE_MR_MODEL_FILES: &[(&str, &str)] = &[
    (
        "best_model.pth",
        "445c4500feb84433c33cbdc84a473297eeb7f343a887233ef63c20643c52b63d",
    ),
    (
        "highres_template.vtp",
        "ea46da4c431949e0e4df28e9248d9a5a70b6d56d613e1353b7975be4475a7a47",
    ),
    (
        "linflonet-0.6.0-py3-none-any.whl",
        "52ab98e91f525f85454cbe7309dcb62a31b9738b7b3976a2cb4e2fc3ffc44dc3",
    ),
];
pub const LABELS: &[u32] = &[44, 45, 46, 47, 48, 49, 50];
const CARDIAC_LABELS: &[u32] = &[44, 45, 46, 47, 48];
pub fn label_name(label: u32) -> Option<&'static str> {
    Some(match label {
        44 => "heart_myocardium",
        45 => "heart_atrium_left",
        46 => "heart_ventricle_left",
        47 => "heart_atrium_right",
        48 => "heart_ventricle_right",
        49 => "aorta",
        50 => "pulmonary_artery",
        _ => return None,
    })
}
pub fn structure(label: u32) -> Option<anatomy::Structure> {
    use anatomy::Structure::*;
    Some(match label {
        44 => HeartMyocardium,
        45 => LeftAtriumBloodPool,
        46 => LeftVentricleBloodPool,
        47 => RightAtriumBloodPool,
        48 => RightVentricleBloodPool,
        49 => Aorta,
        50 => PulmonaryArteryBloodPool,
        _ => return None,
    })
}
fn files() -> Vec<(String, String)> {
    let mut out = [
        "source.json",
        "labels.nrrd",
        "prediction.json",
        "model.log",
        "reconstruction.json",
    ]
    .into_iter()
    .map(|s| (s.into(), s.into()))
    .collect::<Vec<_>>();
    for label in LABELS {
        for suffix in ["mask.nrrd", "surface.vtp", "anatomy.json"] {
            let s = format!("label-{label}-{suffix}");
            out.push((s.clone(), s));
        }
    }
    out
}
fn file_inventory(root: &Path, limit: usize) -> Result<Vec<ArtifactInfo>> {
    let files = files();
    let refs = files
        .iter()
        .map(|(a, b)| (a.as_str(), b.as_str()))
        .collect::<Vec<_>>();
    inventory(root, &refs, limit, true)
}
fn directory(root: &Path, exam: Uuid, id: Uuid) -> PathBuf {
    root.join(exam.to_string())
        .join(format!("reconstruction-{id}"))
}
fn find(record: &Record, id: Uuid) -> Result<&Reconstruction> {
    record
        .exam
        .reconstructions
        .iter()
        .find(|r| r.reconstruction_id == id)
        .ok_or(Error::NotFound)
}
fn find_mut(record: &mut Record, id: Uuid) -> Result<&mut Reconstruction> {
    record
        .exam
        .reconstructions
        .iter_mut()
        .find(|r| r.reconstruction_id == id)
        .ok_or(Error::NotFound)
}
fn write(path: &Path, bytes: &[u8]) -> Result<()> {
    let mut f = private_file(path)?;
    f.write_all(bytes)?;
    f.sync_all()?;
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamReconstructionDevice")]
pub enum Device {
    Cpu,
    Gpu,
}
/// Nominal model coverage; it does not establish acquisition suitability.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamReconstructionProfile")]
pub enum Profile {
    #[default]
    CtWholeHeart,
    MrCineVentricles,
    #[serde(rename = "mr_3d_whole_heart")]
    Mr3dWholeHeart,
}
impl Profile {
    fn modality(self) -> &'static str {
        match self {
            Self::CtWholeHeart => "CT",
            Self::MrCineVentricles | Self::Mr3dWholeHeart => "MR",
        }
    }
    fn labels(self) -> &'static [u32] {
        match self {
            Self::CtWholeHeart | Self::MrCineVentricles => CARDIAC_LABELS,
            Self::Mr3dWholeHeart => LABELS,
        }
    }
    fn supports(self, label: u32) -> bool {
        match self {
            Self::CtWholeHeart => CARDIAC_LABELS.contains(&label),
            Self::MrCineVentricles => matches!(label, 44 | 46 | 48),
            Self::Mr3dWholeHeart => LABELS.contains(&label),
        }
    }
    fn structure(self, label: u32) -> Option<anatomy::Structure> {
        if matches!(self, Self::MrCineVentricles | Self::Mr3dWholeHeart) && label == 44 {
            Some(anatomy::Structure::LeftVentricleMyocardium)
        } else {
            structure(label)
        }
    }
    fn label_name(self, label: u32) -> Option<&'static str> {
        if matches!(self, Self::MrCineVentricles | Self::Mr3dWholeHeart) && label == 44 {
            Some("heart_ventricle_left_myocardium")
        } else {
            label_name(label)
        }
    }
}
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RuntimeConfig {
    pub python: PathBuf,
    pub worker: PathBuf,
    pub weights: PathBuf,
    pub device: Device,
    pub threads: usize,
    #[serde(default)]
    pub profile: Profile,
    #[serde(default = "default_model")]
    pub model: String,
    #[serde(default = "default_model_files")]
    pub model_files_sha256: std::collections::BTreeMap<String, String>,
}
fn default_model() -> String {
    "TotalSegmentator 1.5.7 Task253 fold0".into()
}
fn default_model_files() -> std::collections::BTreeMap<String, String> {
    MODEL_FILES
        .iter()
        .map(|(a, b)| (format!("{MODEL_PATH}/{a}"), b.to_string()))
        .collect()
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamReconstructionRuntimeIdentity")]
pub struct RuntimeIdentity {
    pub python_sha256: String,
    pub worker_sha256: String,
    pub model: String,
    pub model_files_sha256: std::collections::BTreeMap<String, String>,
    pub device: Device,
    pub threads: usize,
    #[serde(default)]
    pub profile: Profile,
}
#[derive(Clone)]
pub struct Runtime {
    config: RuntimeConfig,
    identity: RuntimeIdentity,
}
impl Runtime {
    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().canonicalize()?;
        let mut c: RuntimeConfig = serde_json::from_slice(&read(&path, 65536)?)?;
        for p in [&mut c.python, &mut c.worker, &mut c.weights] {
            if p.is_relative() {
                *p = path.parent().ok_or(Error::State)?.join(&*p);
            }
        }
        Self::new(c)
    }
    pub fn new(mut config: RuntimeConfig) -> Result<Self> {
        if !cfg!(target_os = "linux") || !(1..=8).contains(&config.threads) {
            return Err(Error::Invalid(
                "Linux reconstruction runtime and 1..8 threads required",
            ));
        }
        // Executing through the venv symlink is required to retain its packages.
        if config.python.is_relative() {
            config.python = std::env::current_dir()?.join(&config.python);
        }
        config.worker = config.worker.canonicalize()?;
        config.weights = config.weights.canonicalize()?;
        if config.model.is_empty()
            || config.model.len() > 128
            || config.model_files_sha256.is_empty()
            || config.model_files_sha256.len() > 32
            || config.model_files_sha256.iter().any(|(p, h)| {
                Path::new(p)
                    .components()
                    .any(|c| !matches!(c, std::path::Component::Normal(_)))
                    || p.is_empty()
                    || h.len() != 64
                    || !h
                        .bytes()
                        .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase())
            })
        {
            return Err(Error::Invalid("invalid reconstruction model manifest"));
        }
        if config.model == default_model()
            && (config.model_files_sha256 != default_model_files()
                || config.profile != Profile::CtWholeHeart)
        {
            return Err(Error::Invalid(
                "published model identity requires its published weights",
            ));
        }
        if config.model == MR_MODEL
            && (config.profile != Profile::MrCineVentricles
                || config.model_files_sha256
                    != MR_MODEL_FILES
                        .iter()
                        .map(|(a, b)| (format!("{MR_MODEL_PATH}/{a}"), b.to_string()))
                        .collect())
        {
            return Err(Error::Invalid(
                "published MR model identity requires its published weights and profile",
            ));
        }
        if config.model == WHOLE_MR_MODEL
            && (config.profile != Profile::Mr3dWholeHeart
                || config.model_files_sha256
                    != WHOLE_MR_MODEL_FILES
                        .iter()
                        .map(|(a, b)| (a.to_string(), b.to_string()))
                        .collect())
        {
            return Err(Error::Invalid(
                "published whole-heart MR model identity requires its pinned files and profile",
            ));
        }
        let identity = RuntimeIdentity {
            python_sha256: file_hash(&config.python.canonicalize()?, 134217728)?.1,
            worker_sha256: file_hash(&config.worker, 1_000_000)?.1,
            model: config.model.clone(),
            model_files_sha256: config.model_files_sha256.clone(),
            device: config.device,
            threads: config.threads,
            profile: config.profile,
        };
        let runtime = Self { config, identity };
        runtime.verify()?;
        Ok(runtime)
    }
    fn verify(&self) -> Result<()> {
        if file_hash(&self.config.python.canonicalize()?, 134217728)?.1
            != self.identity.python_sha256
            || file_hash(&self.config.worker, 1_000_000)?.1 != self.identity.worker_sha256
        {
            return Err(Error::State);
        }
        for (name, expected) in &self.identity.model_files_sha256 {
            if file_hash(&self.config.weights.join(name), 536870912)?.1 != *expected {
                return Err(Error::State);
            }
        }
        Ok(())
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamReconstructionStatus")]
pub enum Status {
    Processing,
    Ready,
    Failed,
    CancelRequested,
    Cancelled,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamReconstructionFailure")]
pub enum Failure {
    InvalidImage,
    InvalidOutput,
    ModelFailed,
    HeartNotDetected,
    LaunchFailed,
    RuntimeChanged,
    ResourceLimit,
    Interrupted,
    StorageFailed,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "ExamReconstructionPartStatus")]
pub enum PartStatus {
    Ready,
    Absent,
    SurfaceRejected,
    NotPredicted,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamReconstructionPart")]
pub struct Part {
    pub label: u32,
    pub name: String,
    pub proposed_structure: anatomy::Structure,
    pub selected_voxels: usize,
    pub touches_image_boundary: bool,
    pub status: PartStatus,
    pub surface_vertices: Option<usize>,
    pub surface_triangles: Option<usize>,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamReconstruction")]
pub struct Reconstruction {
    pub reconstruction_id: Uuid,
    pub prediction_id: Uuid,
    pub parent_reconstruction_id: Option<Uuid>,
    pub parent_labels_sha256: Option<String>,
    pub retention_policy_version: String,
    pub series_id: String,
    pub cine_grouping: CineGrouping,
    pub cardiac_phase: Option<CardiacPhase>,
    /// Caller attests the MR series is a short-axis cine stack.
    #[serde(default)]
    pub mr_short_axis_cine: bool,
    pub source: Source,
    pub dicom_source_sha256: Vec<String>,
    pub runtime: RuntimeIdentity,
    pub status: Status,
    pub failure: Option<Failure>,
    pub labels_sha256: Option<String>,
    pub dimensions: Option<[usize; 3]>,
    pub parts: Vec<Part>,
    pub artifacts: Vec<ArtifactInfo>,
    pub anatomical_review_required: bool,
    pub clinical_validation: bool,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamReconstructionInput")]
pub struct Input {
    pub series_id: String,
    #[serde(default)]
    pub profile: Option<Profile>,
    #[serde(default)]
    pub mr_short_axis_cine: bool,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamReconstructionCorrectionInput")]
pub struct CorrectionInput {
    pub parent_labels_sha256: String,
    pub source: Source,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamReconstructionAnatomyInput")]
pub struct AnatomyInput {
    pub label: u32,
}

impl ExamStore {
    pub fn with_reconstruction_runtime(mut self, runtime: Runtime) -> Result<Self> {
        let inner = Arc::get_mut(&mut self.0).ok_or(Error::State)?;
        if inner
            .reconstruction
            .iter()
            .any(|r| r.config.profile == runtime.config.profile)
        {
            return Err(Error::Invalid(
                "only one reconstruction runtime per profile is allowed",
            ));
        }
        inner.reconstruction.push(runtime);
        Ok(self)
    }
    pub fn reconstruction_enabled(&self) -> bool {
        !self.0.reconstruction.is_empty()
    }
    pub fn reconstruction_for_modality(&self, modality: &str) -> bool {
        self.0
            .reconstruction
            .iter()
            .any(|r| r.config.profile.modality() == modality)
    }
    pub fn reconstruction_profiles(&self) -> Vec<Profile> {
        [
            Profile::CtWholeHeart,
            Profile::MrCineVentricles,
            Profile::Mr3dWholeHeart,
        ]
        .into_iter()
        .filter(|p| self.0.reconstruction.iter().any(|r| r.config.profile == *p))
        .collect()
    }
    pub fn reconstruction(&self, exam: Uuid, owner: Uuid, id: Uuid) -> Result<Reconstruction> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        Ok(find(&Self::entry(&mut s, exam, owner)?.record, id)?.clone())
    }
    pub fn start_reconstruction(
        &self,
        exam: Uuid,
        owner: Uuid,
        input: Input,
    ) -> Result<(Reconstruction, ReconstructionJob)> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        if e.active {
            return Err(Error::Busy);
        }
        let series = e
            .record
            .exam
            .series
            .iter()
            .find(|x| x.series_id == input.series_id)
            .ok_or(Error::Invalid("unknown reconstruction series"))?;
        if input
            .profile
            .is_some_and(|p| p.modality() != series.modality)
        {
            return Err(Error::Invalid(
                "reconstruction profile and DICOM modality differ",
            ));
        }
        let candidates = self
            .0
            .reconstruction
            .iter()
            .filter(|r| {
                r.config.profile.modality() == series.modality
                    && input.profile.is_none_or(|p| p == r.config.profile)
            })
            .collect::<Vec<_>>();
        let runtime = match candidates.as_slice() {
            [] => return Err(Error::ReconstructionUnavailable),
            [runtime] => (*runtime).clone(),
            _ => {
                return Err(Error::Invalid(
                    "select an explicit reconstruction profile when several support this modality",
                ));
            }
        };
        if runtime.config.profile == Profile::MrCineVentricles && !input.mr_short_axis_cine {
            return Err(Error::Invalid(
                "MR ventricular prediction requires a short-axis cine acquisition attestation",
            ));
        }
        if runtime.config.profile == Profile::CtWholeHeart && input.mr_short_axis_cine {
            return Err(Error::Invalid(
                "MR acquisition attestation cannot be used for CT",
            ));
        }
        if runtime.config.profile == Profile::Mr3dWholeHeart
            && (input.profile != Some(Profile::Mr3dWholeHeart) || input.mr_short_axis_cine)
        {
            return Err(Error::Invalid(
                "whole-heart MR requires an explicit mr_3d_whole_heart profile and a 3D whole-heart acquisition, not a cine stack",
            ));
        }
        let id = Uuid::new_v4();
        let r = Reconstruction {
            reconstruction_id: id,
            prediction_id: id,
            parent_reconstruction_id: None,
            parent_labels_sha256: None,
            retention_policy_version: POLICY_VERSION.into(),
            series_id: input.series_id.clone(),
            cine_grouping: e.record.exam.cine_grouping,
            cardiac_phase: series.cardiac_phase.clone(),
            mr_short_axis_cine: input.mr_short_axis_cine,
            source: e.record.exam.source.clone(),
            dicom_source_sha256: e
                .record
                .inputs
                .iter()
                .filter(|i| i.series_id == input.series_id)
                .map(|i| i.sha256.clone())
                .collect(),
            runtime: runtime.identity.clone(),
            status: Status::Processing,
            failure: None,
            labels_sha256: None,
            dimensions: None,
            parts: Vec::new(),
            artifacts: Vec::new(),
            anatomical_review_required: true,
            clinical_validation: false,
        };
        self.admit_reconstruction(e, exam, r, Some(runtime), None)
    }
    pub fn start_reconstruction_correction(
        &self,
        exam: Uuid,
        owner: Uuid,
        parent: Uuid,
        input: CorrectionInput,
        labels: Zeroizing<Vec<u8>>,
    ) -> Result<(Reconstruction, ReconstructionJob)> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        if e.active {
            return Err(Error::Busy);
        }
        let p = find(&e.record, parent)?;
        if p.status != Status::Ready {
            return Err(Error::Invalid(
                "ready reconstruction required for correction",
            ));
        }
        if p.labels_sha256.as_ref() != Some(&input.parent_labels_sha256) {
            return Err(Error::Invalid("correction parent label hash mismatch"));
        }
        if labels.is_empty()
            || labels.len() > self.0.options.input_bytes
            || labels.len() > self.0.options.artifact_bytes
            || input
                .source
                .reference
                .as_ref()
                .is_some_and(|s| s.len() > 512)
            || input.source.license.as_ref().is_some_and(|s| s.len() > 256)
        {
            return Err(Error::Invalid("correction input limits"));
        }
        let mut r = p.clone();
        r.reconstruction_id = Uuid::new_v4();
        r.parent_reconstruction_id = Some(parent);
        r.parent_labels_sha256 = Some(input.parent_labels_sha256);
        r.retention_policy_version = POLICY_VERSION.into();
        r.source = input.source;
        r.status = Status::Processing;
        r.failure = None;
        r.labels_sha256 = None;
        r.parts.clear();
        r.artifacts.clear();
        r.dimensions = None;
        r.anatomical_review_required = true;
        self.admit_reconstruction(e, exam, r, None, Some(labels))
    }
    fn admit_reconstruction(
        &self,
        e: &mut Entry,
        exam: Uuid,
        r: Reconstruction,
        runtime: Option<Runtime>,
        labels: Option<Zeroizing<Vec<u8>>>,
    ) -> Result<(Reconstruction, ReconstructionJob)> {
        if e.record.exam.reconstructions.len() >= MAX_RECONSTRUCTIONS {
            return Err(Error::Capacity);
        }
        let inputs = e
            .record
            .inputs
            .iter()
            .filter(|i| i.series_id == r.series_id)
            .cloned()
            .collect();
        let mut updated = e.record.clone();
        updated.exam.reconstructions.push(r.clone());
        save(&self.0.root, &updated)?;
        e.record = updated;
        e.active = true;
        e.active_reconstruction = Some(r.reconstruction_id);
        e.cancelled = Arc::new(AtomicBool::new(false));
        Ok((
            r.clone(),
            ReconstructionJob {
                store: self.clone(),
                exam,
                reconstruction: r,
                runtime,
                labels,
                inputs,
                cancelled: e.cancelled.clone(),
                finished: false,
            },
        ))
    }
    pub fn cancel_reconstruction(
        &self,
        exam: Uuid,
        owner: Uuid,
        id: Uuid,
    ) -> Result<Reconstruction> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        find(&e.record, id)?;
        if e.active_reconstruction == Some(id) {
            let mut updated = e.record.clone();
            find_mut(&mut updated, id)?.status = Status::CancelRequested;
            save(&self.0.root, &updated)?;
            e.record = updated;
            e.cancelled.store(true, Ordering::Release);
        }
        Ok(find(&e.record, id)?.clone())
    }
    pub fn delete_reconstruction(&self, exam: Uuid, owner: Uuid, id: Uuid) -> Result<()> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut s, exam, owner)?;
        find(&e.record, id)?;
        if e.active {
            return Err(Error::Busy);
        }
        if e.record
            .exam
            .reconstructions
            .iter()
            .any(|r| r.parent_reconstruction_id == Some(id))
        {
            return Err(Error::Invalid(
                "delete child corrections before their source reconstruction",
            ));
        }
        let mut updated = e.record.clone();
        updated
            .exam
            .reconstructions
            .retain(|r| r.reconstruction_id != id);
        save(&self.0.root, &updated)?;
        e.record = updated;
        let root = directory(&self.0.root, exam, id);
        if root.exists() {
            fs::remove_dir_all(root)?;
        }
        sync_dir(&self.0.root.join(exam.to_string()))?;
        Ok(())
    }
    pub fn reconstruction_artifact(
        &self,
        exam: Uuid,
        owner: Uuid,
        id: Uuid,
        name: &str,
    ) -> Result<(Zeroizing<Vec<u8>>, ArtifactInfo)> {
        let mut s = self.0.state.lock().map_err(|_| Error::State)?;
        let r = find(&Self::entry(&mut s, exam, owner)?.record, id)?;
        let info = r
            .artifacts
            .iter()
            .find(|a| a.artifact == name)
            .ok_or(Error::NotFound)?
            .clone();
        let bytes = read(
            &directory(&self.0.root, exam, id).join(&info.artifact),
            self.0.options.artifact_bytes,
        )?;
        if bytes.len() != info.bytes || digest(&bytes) != info.sha256 {
            return Err(Error::State);
        }
        Ok((bytes, info))
    }
    pub fn start_anatomy_from_reconstruction(
        &self,
        exam: Uuid,
        owner: Uuid,
        id: Uuid,
        label: u32,
    ) -> Result<(Exam, anatomy::AnatomyJob)> {
        let r = self.reconstruction(exam, owner, id)?;
        let structure = r
            .runtime
            .profile
            .structure(label)
            .ok_or(Error::Invalid("unsupported reconstruction label"))?;
        if r.status != Status::Ready
            || !r
                .parts
                .iter()
                .any(|p| p.label == label && p.status == PartStatus::Ready)
        {
            return Err(Error::Invalid("ready reconstruction surface required"));
        }
        let (labels, _) = self.reconstruction_artifact(exam, owner, id, "labels.nrrd")?;
        let origin = anatomy::ReconstructionOrigin {
            reconstruction_id: id,
            prediction_id: r.prediction_id,
            parent_reconstruction_id: r.parent_reconstruction_id,
            labels_sha256: r.labels_sha256.ok_or(Error::State)?,
            runtime: r.runtime,
        };
        self.start_anatomy_with_origin(
            exam,
            owner,
            anatomy::Import {
                series_id: r.series_id,
                label,
                scale_to_m: 0.001,
                structure,
                source: r.source,
            },
            labels,
            Some(origin),
        )
    }
}

struct GroupChild(Child);
impl Drop for GroupChild {
    fn drop(&mut self) {
        #[cfg(target_os = "linux")]
        let _ = Command::new("/bin/kill")
            .args(["-KILL", "--", &format!("-{}", self.0.id())])
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status();
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
pub struct ReconstructionJob {
    store: ExamStore,
    exam: Uuid,
    reconstruction: Reconstruction,
    runtime: Option<Runtime>,
    labels: Option<Zeroizing<Vec<u8>>>,
    inputs: Vec<super::Input>,
    cancelled: Arc<AtomicBool>,
    finished: bool,
}
struct Prepared {
    labels_sha256: String,
    dimensions: [usize; 3],
    parts: Vec<Part>,
}
impl ReconstructionJob {
    pub fn run(mut self) {
        let result = self.process();
        self.finish(result);
        self.finished = true;
    }
    fn check(&self, root: &Path) -> std::result::Result<(), Failure> {
        if self.cancelled.load(Ordering::Acquire) {
            return Err(Failure::Interrupted);
        }
        disk_bytes(root, self.store.0.options.artifact_bytes)
            .map_err(|_| Failure::ResourceLimit)?;
        Ok(())
    }
    fn execute(
        &self,
        runtime: &Runtime,
        root: &Path,
        work: &Path,
    ) -> std::result::Result<(), Failure> {
        runtime.verify().map_err(|_| Failure::RuntimeChanged)?;
        let log = private_file(&root.join("model.log")).map_err(|_| Failure::StorageFailed)?;
        let err = log.try_clone().map_err(|_| Failure::StorageFailed)?;
        let temp = work.join("tmp");
        private_dir(&temp).map_err(|_| Failure::StorageFailed)?;
        let mut command = Command::new("setpriv");
        command
            .args([
                "--pdeathsig",
                "KILL",
                "--",
                "/bin/sh",
                "-c",
                "[ \"$PPID\" = \"$1\" ] || exit 125; shift; exec \"$@\"",
                "heart-reconstruction-parent-guard",
            ])
            .arg(std::process::id().to_string())
            .arg("prlimit")
            .args([
                "--cpu=1800",
                "--as=12884901888",
                "--fsize=536870912",
                "--nofile=256",
                "--core=0",
                "--",
            ])
            .arg(&runtime.config.python)
            .arg("-u")
            .arg(&runtime.config.worker)
            .arg("--input")
            .arg(work.join("source-volume.nrrd"))
            .arg("--weights")
            .arg(&runtime.config.weights)
            .arg("--output")
            .arg(work.join("prediction"))
            .args([
                "--device",
                match runtime.config.device {
                    Device::Cpu => "cpu",
                    Device::Gpu => "gpu",
                },
                "--threads",
                &runtime.config.threads.to_string(),
                match runtime.config.profile {
                    Profile::CtWholeHeart => "--acknowledge-ct",
                    Profile::MrCineVentricles => "--acknowledge-mr-cine",
                    Profile::Mr3dWholeHeart => "--acknowledge-mr-3d",
                },
            ])
            .current_dir(work)
            .env_clear()
            .env("PATH", "/usr/bin:/bin")
            .env("LC_ALL", "C")
            .env("PYTHONDONTWRITEBYTECODE", "1")
            .env("OMP_NUM_THREADS", runtime.config.threads.to_string())
            .env("OPENBLAS_NUM_THREADS", "1")
            .env("TMPDIR", &temp)
            .env("MPLCONFIGDIR", work.join("matplotlib"))
            .stdin(Stdio::null())
            .stdout(Stdio::from(log))
            .stderr(Stdio::from(err));
        #[cfg(target_os = "linux")]
        {
            use std::os::unix::process::CommandExt;
            command.process_group(0);
        }
        let mut child = GroupChild(command.spawn().map_err(|_| Failure::LaunchFailed)?);
        let start = Instant::now();
        loop {
            self.check(root)?;
            if start.elapsed() >= Duration::from_secs(2400) {
                return Err(Failure::ResourceLimit);
            }
            if let Some(status) = child.0.try_wait().map_err(|_| Failure::LaunchFailed)? {
                runtime.verify().map_err(|_| Failure::RuntimeChanged)?;
                if !status.success() {
                    if let Ok(bytes) = read(&work.join("prediction/prediction.json"), 65536) {
                        let _ = write(&root.join("prediction.json"), &bytes);
                        if serde_json::from_slice::<serde_json::Value>(&bytes)
                            .ok()
                            .is_some_and(|r| r["status"] == "heart_not_detected")
                        {
                            return Err(Failure::HeartNotDetected);
                        }
                    }
                    return Err(Failure::ModelFailed);
                }
                break;
            }
            thread::sleep(Duration::from_millis(50));
        }
        Ok(())
    }
    fn process(&self) -> std::result::Result<Prepared, Failure> {
        let root = directory(
            &self.store.0.root,
            self.exam,
            self.reconstruction.reconstruction_id,
        );
        private_dir(&root).map_err(|_| Failure::StorageFailed)?;
        let work = root.join(".work");
        private_dir(&work).map_err(|_| Failure::StorageFailed)?;
        self.check(&root)?;
        let mut instances = Vec::new();
        for i in &self.inputs {
            let b = read(
                &self
                    .store
                    .0
                    .root
                    .join(self.exam.to_string())
                    .join("raw")
                    .join(&i.name),
                self.store.0.options.input_bytes,
            )
            .map_err(|_| Failure::StorageFailed)?;
            if b.len() != i.bytes || digest(&b) != i.sha256 {
                return Err(Failure::InvalidImage);
            }
            instances.push(b);
            self.check(&root)?;
        }
        let refs = instances.iter().map(|b| b.as_slice()).collect::<Vec<_>>();
        let volume = NativeDicomParser
            .parse_series_with_timing_policy(
                &refs,
                self.store.0.options.limits(),
                self.reconstruction.cine_grouping.timing_policy(),
            )
            .map_err(|_| Failure::InvalidImage)?;
        let expected_modality = match self.reconstruction.runtime.profile {
            Profile::CtWholeHeart => hemo_io::dicom::Modality::Ct,
            Profile::MrCineVentricles | Profile::Mr3dWholeHeart => hemo_io::dicom::Modality::Mr,
        };
        if !volume.biped_patient_coordinates() || volume.modality() != expected_modality {
            return Err(Failure::InvalidImage);
        }
        let mut source = json!({"schema":"heart-reconstruction-source-v1","exam_id":self.exam,"reconstruction_id":self.reconstruction.reconstruction_id,"series_id":self.reconstruction.series_id,"dicom_source_sha256":self.reconstruction.dicom_source_sha256,"cine_grouping":self.reconstruction.cine_grouping,"cardiac_phase":self.reconstruction.cardiac_phase,"mr_short_axis_cine":self.reconstruction.mr_short_axis_cine,"parent_reconstruction_id":self.reconstruction.parent_reconstruction_id,"parent_labels_sha256":self.reconstruction.parent_labels_sha256,"source":self.reconstruction.source,"runtime":self.reconstruction.runtime});
        let labels = if let Some(labels) = &self.labels {
            labels.clone()
        } else {
            let file = private_file(&work.join("source-volume.nrrd"))
                .map_err(|_| Failure::StorageFailed)?;
            let mut writer = BufWriter::new(file);
            hemo_viewer::nrrd::write_nrrd(&volume, &mut writer)
                .map_err(|_| Failure::InvalidImage)?;
            writer.flush().map_err(|_| Failure::StorageFailed)?;
            writer
                .get_ref()
                .sync_all()
                .map_err(|_| Failure::StorageFailed)?;
            drop(writer);
            let volume_hash = file_hash(
                &work.join("source-volume.nrrd"),
                self.store.0.options.artifact_bytes,
            )
            .map_err(|_| Failure::ResourceLimit)?
            .1;
            source["source_volume_sha256"] = json!(volume_hash);
            write(
                &root.join("source.json"),
                &serde_json::to_vec_pretty(&source).map_err(|_| Failure::StorageFailed)?,
            )
            .map_err(|_| Failure::StorageFailed)?;
            let runtime = self.runtime.as_ref().ok_or(Failure::RuntimeChanged)?;
            self.execute(runtime, &root, &work)?;
            let labels = read(
                &work.join("prediction/labels.nrrd"),
                self.store.0.options.artifact_bytes,
            )
            .map_err(|_| Failure::InvalidOutput)?;
            let receipt = read(&work.join("prediction/prediction.json"), 65536)
                .map_err(|_| Failure::InvalidOutput)?;
            let r: serde_json::Value =
                serde_json::from_slice(&receipt).map_err(|_| Failure::InvalidOutput)?;
            if r["schema"] != "heart-pretrained-cardiac-prediction-v1"
                || r["model"] != runtime.identity.model
                || r["status"] != "predicted_unvalidated"
                || r["labels_sha256"] != digest(&labels)
                || r["source_volume_sha256"] != volume_hash
                || r["medical_accuracy_verified"] != false
                || r["device"]
                    != match runtime.config.device {
                        Device::Cpu => "cpu",
                        Device::Gpu => "gpu",
                    }
            {
                return Err(Failure::InvalidOutput);
            }
            if runtime.config.profile == Profile::MrCineVentricles
                && (r["profile"] != "mr_cine_ventricles"
                    || r["input_mr_short_axis_cine_attested_by_caller"] != true)
            {
                return Err(Failure::InvalidOutput);
            }
            if runtime.config.profile == Profile::Mr3dWholeHeart
                && (r["profile"] != "mr_3d_whole_heart"
                    || r["input_mr_3d_whole_heart_attested_by_caller"] != true)
            {
                return Err(Failure::InvalidOutput);
            }
            write(&root.join("prediction.json"), &receipt).map_err(|_| Failure::StorageFailed)?;
            labels
        };
        if self.labels.is_some() {
            write(
                &root.join("source.json"),
                &serde_json::to_vec_pretty(&source).map_err(|_| Failure::StorageFailed)?,
            )
            .map_err(|_| Failure::StorageFailed)?;
        }
        self.check(&root)?;
        let map = hemo_viewer::labelmap::parse(&labels, 0.001, self.store.0.options.limits())
            .map_err(|_| Failure::InvalidOutput)?;
        hemo_viewer::labelmap::alignment(&map, &volume).map_err(|_| Failure::InvalidOutput)?;
        let dims = map.dims;
        let profile_labels = self.reconstruction.runtime.profile.labels();
        let mut counts = vec![0usize; profile_labels.len()];
        let mut boundary = vec![false; profile_labels.len()];
        for i in 0..dims.iter().product() {
            let value = map.value(i);
            if value == 0 {
                continue;
            }
            let at = profile_labels
                .iter()
                .position(|&l| i64::from(l) == value)
                .ok_or(Failure::InvalidOutput)?;
            if self.labels.is_none()
                && !self
                    .reconstruction
                    .runtime
                    .profile
                    .supports(profile_labels[at])
            {
                return Err(Failure::InvalidOutput);
            }
            counts[at] += 1;
            let p = [
                i % dims[0],
                (i / dims[0]) % dims[1],
                i / (dims[0] * dims[1]),
            ];
            boundary[at] |= (0..3).any(|a| p[a] == 0 || p[a] + 1 == dims[a]);
            if i % 65536 == 0 && self.cancelled.load(Ordering::Acquire) {
                return Err(Failure::Interrupted);
            }
        }
        if self.labels.is_none() && counts.iter().all(|&n| n == 0) {
            return Err(Failure::HeartNotDetected);
        }
        write(&root.join("labels.nrrd"), &labels).map_err(|_| Failure::StorageFailed)?;
        let mut parts = Vec::new();
        for (at, &label) in profile_labels.iter().enumerate() {
            self.check(&root)?;
            let mut part = Part {
                label,
                name: self
                    .reconstruction
                    .runtime
                    .profile
                    .label_name(label)
                    .ok_or(Failure::InvalidOutput)?
                    .into(),
                proposed_structure: self
                    .reconstruction
                    .runtime
                    .profile
                    .structure(label)
                    .ok_or(Failure::InvalidOutput)?,
                selected_voxels: counts[at],
                touches_image_boundary: boundary[at],
                status: if counts[at] == 0 && !self.reconstruction.runtime.profile.supports(label) {
                    PartStatus::NotPredicted
                } else if counts[at] == 0 {
                    PartStatus::Absent
                } else {
                    PartStatus::SurfaceRejected
                },
                surface_vertices: None,
                surface_triangles: None,
            };
            if counts[at] > 0
                && let Ok(imported) = hemo_viewer::labelmap::import_volume(&volume, &map, label)
                && imported.report["surface"]["closed"] == true
            {
                let mut report = imported.report;
                report["exam_id"] = json!(self.exam);
                report["reconstruction_id"] = json!(self.reconstruction.reconstruction_id);
                report["prediction_id"] = json!(self.reconstruction.prediction_id);
                report["source_labelmap_sha256"] = json!(digest(&labels));
                report["anatomical_review_required"] = json!(true);
                report["clinical_validation"] = json!(false);
                for (suffix, bytes) in [
                    ("mask.nrrd", imported.mask_nrrd.as_slice()),
                    ("surface.vtp", imported.surface_vtp.as_slice()),
                ] {
                    write(&root.join(format!("label-{label}-{suffix}")), bytes)
                        .map_err(|_| Failure::StorageFailed)?;
                }
                write(
                    &root.join(format!("label-{label}-anatomy.json")),
                    &serde_json::to_vec_pretty(&report).map_err(|_| Failure::StorageFailed)?,
                )
                .map_err(|_| Failure::StorageFailed)?;
                part.status = PartStatus::Ready;
                part.surface_vertices = report["surface"]["vertices"]
                    .as_u64()
                    .and_then(|n| usize::try_from(n).ok());
                part.surface_triangles = report["surface"]["triangles"]
                    .as_u64()
                    .and_then(|n| usize::try_from(n).ok());
            }
            parts.push(part);
            self.check(&root)?;
        }
        let labels_sha256 = digest(&labels);
        let report = json!({"schema":"heart-reconstruction-result-v1","status":"ready_unvalidated","exam_id":self.exam,"reconstruction_id":self.reconstruction.reconstruction_id,"prediction_id":self.reconstruction.prediction_id,"parent_reconstruction_id":self.reconstruction.parent_reconstruction_id,"parent_labels_sha256":self.reconstruction.parent_labels_sha256,"labels_sha256":labels_sha256,"dimensions":dims,"parts":parts,"anatomical_review_required":true,"clinical_validation":false});
        write(
            &root.join("reconstruction.json"),
            &serde_json::to_vec_pretty(&report).map_err(|_| Failure::StorageFailed)?,
        )
        .map_err(|_| Failure::StorageFailed)?;
        sync_dir(&root).map_err(|_| Failure::StorageFailed)?;
        Ok(Prepared {
            labels_sha256,
            dimensions: dims,
            parts,
        })
    }
    fn finish(&self, mut result: std::result::Result<Prepared, Failure>) {
        let root = directory(
            &self.store.0.root,
            self.exam,
            self.reconstruction.reconstruction_id,
        );
        let work = root.join(".work");
        if work.exists() && fs::remove_dir_all(&work).is_err() {
            result = Err(Failure::StorageFailed);
        }
        let mut artifacts = match file_inventory(&root, self.store.0.options.artifact_bytes) {
            Ok(a) => a,
            Err(_) => {
                result = Err(Failure::StorageFailed);
                Vec::new()
            }
        };
        if let Ok(mut s) = self.store.0.state.lock()
            && let Some(e) = s.entries.get_mut(&self.exam)
        {
            if e.active_reconstruction != Some(self.reconstruction.reconstruction_id) {
                return;
            }
            let cancelled = self.cancelled.load(Ordering::Acquire);
            if result.is_err() || cancelled {
                artifacts.retain(|a| {
                    matches!(
                        a.artifact.as_str(),
                        "source.json" | "model.log" | "prediction.json"
                    )
                });
            }
            if let Ok(r) = find_mut(&mut e.record, self.reconstruction.reconstruction_id) {
                r.status = if cancelled {
                    Status::Cancelled
                } else if result.is_ok() {
                    Status::Ready
                } else {
                    Status::Failed
                };
                r.failure = if cancelled {
                    None
                } else {
                    result.as_ref().err().copied()
                };
                r.artifacts = artifacts;
                if let Ok(p) = result
                    && !cancelled
                {
                    r.labels_sha256 = Some(p.labels_sha256);
                    r.dimensions = Some(p.dimensions);
                    r.parts = p.parts;
                }
            }
            if save(&self.store.0.root, &e.record).is_err() {
                if let Ok(r) = find_mut(&mut e.record, self.reconstruction.reconstruction_id) {
                    r.status = Status::Failed;
                    r.failure = Some(Failure::StorageFailed);
                    r.labels_sha256 = None;
                    r.parts.clear();
                    r.artifacts.clear();
                }
                let _ = save(&self.store.0.root, &e.record);
            }
            e.active = false;
            e.active_reconstruction = None;
        }
    }
}
impl Drop for ReconstructionJob {
    fn drop(&mut self) {
        if !self.finished {
            self.finish(Err(Failure::Interrupted));
        }
    }
}
pub(super) fn recover(root: &Path, record: &mut Record) -> Result<bool> {
    if record.exam.reconstructions.len() > MAX_RECONSTRUCTIONS {
        return Err(Error::State);
    }
    let ids = record
        .exam
        .reconstructions
        .iter()
        .map(|r| r.reconstruction_id)
        .collect::<std::collections::HashSet<_>>();
    if ids.len() != record.exam.reconstructions.len() {
        return Err(Error::State);
    }
    let mut changed = false;
    for r in &mut record.exam.reconstructions {
        if r.clinical_validation
            || !r.anatomical_review_required
            || !ids.contains(&r.prediction_id)
            || r.parent_reconstruction_id
                .is_some_and(|p| p == r.reconstruction_id || !ids.contains(&p))
        {
            return Err(Error::State);
        }
        if matches!(r.status, Status::Processing | Status::CancelRequested) {
            r.status = Status::Failed;
            r.failure = Some(Failure::Interrupted);
            r.labels_sha256 = None;
            r.parts.clear();
            let path = directory(root, record.exam.exam_id, r.reconstruction_id);
            let work = path.join(".work");
            if work.exists() {
                fs::remove_dir_all(work)?;
            }
            r.artifacts = file_inventory(&path, 500_000_000)
                .unwrap_or_default()
                .into_iter()
                .filter(|a| {
                    matches!(
                        a.artifact.as_str(),
                        "source.json" | "model.log" | "prediction.json"
                    )
                })
                .collect();
            changed = true;
        }
    }
    Ok(changed)
}
