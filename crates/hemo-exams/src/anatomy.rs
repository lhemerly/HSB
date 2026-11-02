//! Versioned caller-supplied labelmap preparation. Review is explicitly attested
//! by the authenticated owner; numerical alignment does not identify anatomy.
use super::*;

#[derive(Clone, Copy, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "AnatomyStructure")]
pub enum Structure {
    HeartMyocardium,
    LeftVentricleMyocardium,
    RightVentricleMyocardium,
    LeftVentricleBloodPool,
    RightVentricleBloodPool,
    LeftAtriumBloodPool,
    RightAtriumBloodPool,
    Aorta,
    PulmonaryArteryBloodPool,
    Other,
}
#[derive(Clone)]
pub struct Import {
    pub series_id: String,
    pub label: u32,
    pub scale_to_m: f64,
    pub structure: Structure,
    pub source: Source,
}
#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "AnatomyStatus")]
pub enum Status {
    Processing,
    Ready,
    Failed,
    CancelRequested,
    Cancelled,
}
#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum AnatomyReview {
    Pending,
    CallerAttested,
}
#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub enum AnatomyArtifact {
    #[serde(rename = "source-labelmap.nrrd")]
    Source,
    #[serde(rename = "mask.nrrd")]
    Mask,
    #[serde(rename = "surface.vtp")]
    Surface,
    #[serde(rename = "preview.html")]
    Preview,
    #[serde(rename = "anatomy.json")]
    Report,
}
impl AnatomyArtifact {
    pub fn filename(self) -> &'static str {
        match self {
            Self::Source => "source-labelmap.nrrd",
            Self::Mask => "mask.nrrd",
            Self::Surface => "surface.vtp",
            Self::Preview => "preview.html",
            Self::Report => "anatomy.json",
        }
    }
    pub fn media_type(self) -> &'static str {
        match self {
            Self::Report => "application/json",
            Self::Preview => "text/html; charset=utf-8",
            _ => "application/octet-stream",
        }
    }
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AnatomyArtifactInfo {
    pub artifact: AnatomyArtifact,
    pub bytes: usize,
    pub sha256: String,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AnatomySummary {
    pub selected_voxels: usize,
    pub mask_dimensions: [usize; 3],
    pub surface_vertices: usize,
    pub surface_triangles: usize,
    pub closed_surface: bool,
    pub geometry_max_corner_component_error_m: f64,
    pub geometry_tolerance_m: f64,
    #[serde(default)]
    pub surface_interfaces: Option<InterfaceSummary>,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InterfaceRegion {
    pub adjacent_label: i64,
    pub triangles: usize,
    pub area_m2: f64,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InterfaceSummary {
    pub regions: Vec<InterfaceRegion>,
    pub unclassified_triangles: usize,
    pub unclassified_area_m2: f64,
    pub total_area_m2: f64,
}
#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Anatomy {
    pub anatomy_id: Uuid,
    pub retention_policy_version: String,
    pub series_id: String,
    #[serde(default)]
    pub cine_grouping: CineGrouping,
    #[serde(default)]
    pub cardiac_phase: Option<CardiacPhase>,
    pub label: u32,
    pub labelmap_scale_to_m: f64,
    pub structure: Structure,
    pub source: Source,
    #[serde(default)]
    pub reconstruction_origin: Option<ReconstructionOrigin>,
    pub source_labelmap_sha256: String,
    pub dicom_source_sha256: Vec<String>,
    pub status: Status,
    pub review: AnatomyReview,
    pub summary: Option<AnatomySummary>,
    pub artifacts: Vec<AnatomyArtifactInfo>,
    pub failure: Option<Failure>,
}

#[derive(Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ReconstructionOrigin {
    pub reconstruction_id: Uuid,
    pub prediction_id: Uuid,
    pub parent_reconstruction_id: Option<Uuid>,
    pub labels_sha256: String,
    pub runtime: crate::reconstruction::RuntimeIdentity,
}

impl ExamStore {
    pub fn start_anatomy(
        &self,
        id: Uuid,
        owner: Uuid,
        input: Import,
        labelmap: Zeroizing<Vec<u8>>,
    ) -> Result<(Exam, AnatomyJob)> {
        self.start_anatomy_with_origin(id, owner, input, labelmap, None)
    }
    pub(super) fn start_anatomy_with_origin(
        &self,
        id: Uuid,
        owner: Uuid,
        input: Import,
        labelmap: Zeroizing<Vec<u8>>,
        origin: Option<ReconstructionOrigin>,
    ) -> Result<(Exam, AnatomyJob)> {
        let options = self.0.options;
        if labelmap.is_empty()
            || labelmap.len() > options.input_bytes
            || labelmap.len() > options.artifact_bytes
            || input.label == 0
            || !input.scale_to_m.is_finite()
            || input.scale_to_m <= 0.0
            || input
                .source
                .reference
                .as_ref()
                .is_some_and(|v| v.len() > 512)
            || input.source.license.as_ref().is_some_and(|v| v.len() > 256)
        {
            return Err(Error::Invalid("anatomy input limits"));
        }
        let mut state = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut state, id, owner)?;
        if e.active {
            return Err(Error::Busy);
        }
        if let Some(origin) = &origin {
            let r = e
                .record
                .exam
                .reconstructions
                .iter()
                .find(|r| r.reconstruction_id == origin.reconstruction_id)
                .ok_or(Error::NotFound)?;
            if r.status != reconstruction::Status::Ready
                || r.series_id != input.series_id
                || r.labels_sha256.as_ref() != Some(&origin.labels_sha256)
                || digest(&labelmap) != origin.labels_sha256
            {
                return Err(Error::Invalid("reconstruction anatomy snapshot mismatch"));
            }
        }
        if !e
            .record
            .exam
            .series
            .iter()
            .any(|s| s.series_id == input.series_id)
        {
            return Err(Error::Invalid("unknown anatomy source series"));
        }
        let inputs: Vec<_> = e
            .record
            .inputs
            .iter()
            .filter(|i| i.series_id == input.series_id)
            .cloned()
            .collect();
        let job = Uuid::new_v4();
        let anatomy = Anatomy {
            anatomy_id: job,
            retention_policy_version: POLICY_VERSION.into(),
            series_id: input.series_id.clone(),
            cine_grouping: e.record.exam.cine_grouping,
            cardiac_phase: e
                .record
                .exam
                .series
                .iter()
                .find(|s| s.series_id == input.series_id)
                .and_then(|s| s.cardiac_phase.clone()),
            label: input.label,
            labelmap_scale_to_m: input.scale_to_m,
            structure: input.structure,
            source: input.source,
            reconstruction_origin: origin,
            source_labelmap_sha256: digest(&labelmap),
            dicom_source_sha256: inputs.iter().map(|i| i.sha256.clone()).collect(),
            status: Status::Processing,
            review: AnatomyReview::Pending,
            summary: None,
            artifacts: Vec::new(),
            failure: None,
        };
        let previous = e.record.clone();
        e.record.exam.anatomy = Some(anatomy);
        e.record.exam.anatomical_review_required = true;
        e.record.exam.simulation_ready = false;
        if let Err(error) = save(&self.0.root, &e.record) {
            e.record = previous;
            return Err(error);
        }
        // Commit the new non-ready revision before removing old artifacts.
        let cleanup = (|| -> Result<()> {
            let directory = self.0.root.join(id.to_string());
            for child in fs::read_dir(&directory)? {
                let child = child?;
                let name = child.file_name();
                let name = name.to_string_lossy();
                if child.file_type()?.is_dir()
                    && (name.starts_with("anatomy-") || name.starts_with(".anatomy-job-"))
                {
                    fs::remove_dir_all(child.path())?;
                }
            }
            Ok(())
        })();
        if let Err(error) = cleanup {
            if let Some(a) = &mut e.record.exam.anatomy {
                a.status = Status::Failed;
                a.failure = Some(Failure::StorageFailed);
            }
            let _ = save(&self.0.root, &e.record);
            return Err(error);
        }
        e.active = true;
        e.active_anatomy = true;
        e.cancelled = Arc::new(AtomicBool::new(false));
        Ok((
            e.record.exam.clone(),
            AnatomyJob {
                store: self.clone(),
                id,
                job,
                inputs,
                labelmap,
                cancelled: e.cancelled.clone(),
                finished: false,
            },
        ))
    }
    pub fn cancel_anatomy(&self, id: Uuid, owner: Uuid, expected: Uuid) -> Result<Exam> {
        let mut state = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut state, id, owner)?;
        let a = e
            .record
            .exam
            .anatomy
            .as_mut()
            .filter(|a| a.anatomy_id == expected)
            .ok_or(Error::NotFound)?;
        if e.active_anatomy {
            e.cancelled.store(true, Ordering::Release);
            a.status = Status::CancelRequested;
            save(&self.0.root, &e.record)?;
        }
        Ok(e.record.exam.clone())
    }
    /// The adapter authenticates this caller; this attestation is not an expert
    /// identity check or a clinical suitability determination.
    pub fn review_anatomy(
        &self,
        id: Uuid,
        owner: Uuid,
        expected: Uuid,
        geometry_checked: bool,
        label_checked: bool,
        limitations_acknowledged: bool,
    ) -> Result<Exam> {
        if !geometry_checked || !label_checked || !limitations_acknowledged {
            return Err(Error::Invalid(
                "all anatomy review attestations are required",
            ));
        }
        let mut state = self.0.state.lock().map_err(|_| Error::State)?;
        let e = Self::entry(&mut state, id, owner)?;
        if e.active {
            return Err(Error::Busy);
        }
        let mut updated = e.record.clone();
        let a = updated
            .exam
            .anatomy
            .as_mut()
            .filter(|a| a.anatomy_id == expected)
            .ok_or(Error::NotFound)?;
        if a.status != Status::Ready {
            return Err(Error::Invalid("anatomy is not ready for review"));
        }
        a.review = AnatomyReview::CallerAttested;
        updated.exam.anatomical_review_required = false;
        save(&self.0.root, &updated)?;
        e.record = updated;
        Ok(e.record.exam.clone())
    }
    pub fn anatomy_artifact(
        &self,
        id: Uuid,
        owner: Uuid,
        expected: Uuid,
        artifact: AnatomyArtifact,
    ) -> Result<(Zeroizing<Vec<u8>>, AnatomyArtifactInfo)> {
        let (path, info) = {
            let mut state = self.0.state.lock().map_err(|_| Error::State)?;
            let e = Self::entry(&mut state, id, owner)?;
            let a = e
                .record
                .exam
                .anatomy
                .as_ref()
                .filter(|a| a.anatomy_id == expected && a.status == Status::Ready)
                .ok_or(Error::NotFound)?;
            let info = a
                .artifacts
                .iter()
                .find(|i| i.artifact == artifact)
                .cloned()
                .ok_or(Error::NotFound)?;
            (
                self.0
                    .root
                    .join(id.to_string())
                    .join(format!("anatomy-{expected}"))
                    .join(artifact.filename()),
                info,
            )
        };
        let mut bytes = Zeroizing::new(Vec::new());
        File::open(path)?
            .take(self.0.options.artifact_bytes as u64 + 1)
            .read_to_end(&mut bytes)?;
        if bytes.len() != info.bytes || digest(&bytes) != info.sha256 {
            return Err(Error::State);
        }
        Ok((bytes, info))
    }
}

pub struct AnatomyJob {
    store: ExamStore,
    id: Uuid,
    job: Uuid,
    inputs: Vec<Input>,
    labelmap: Zeroizing<Vec<u8>>,
    cancelled: Arc<AtomicBool>,
    finished: bool,
}
impl AnatomyJob {
    pub fn run(mut self) {
        let result = self.process();
        if let Ok(mut state) = self.store.0.state.lock()
            && let Some(e) = state.entries.get_mut(&self.id)
            && let Some(a) = e
                .record
                .exam
                .anatomy
                .as_mut()
                .filter(|a| a.anatomy_id == self.job)
        {
            if self.cancelled.load(Ordering::Acquire) {
                a.status = Status::Cancelled;
            } else {
                match result {
                    Ok((summary, artifacts)) => {
                        a.status = Status::Ready;
                        a.summary = Some(summary);
                        a.artifacts = artifacts;
                    }
                    Err(Error::Invalid(_) | Error::Model(_)) => {
                        a.status = Status::Failed;
                        a.failure = Some(Failure::ImageUnsupported);
                    }
                    _ => {
                        a.status = Status::Failed;
                        a.failure = Some(Failure::ProcessingFailed);
                    }
                }
            }
            if save(&self.store.0.root, &e.record).is_err() {
                if let Some(a) = &mut e.record.exam.anatomy {
                    a.status = Status::Failed;
                    a.failure = Some(Failure::StorageFailed);
                    a.artifacts.clear();
                    a.summary = None;
                }
                let _ = save(&self.store.0.root, &e.record);
            }
            e.active = false;
            e.active_anatomy = false;
        }
        self.cleanup();
        self.finished = true;
    }
    fn cleanup(&self) {
        let case = self.store.0.root.join(self.id.to_string());
        let _ = fs::remove_dir_all(case.join(format!(".anatomy-job-{}", self.job)));
        let keep = self.store.0.state.lock().ok().is_some_and(|s| {
            s.entries.get(&self.id).is_some_and(|e| {
                e.record
                    .exam
                    .anatomy
                    .as_ref()
                    .is_some_and(|a| a.anatomy_id == self.job && a.status == Status::Ready)
            })
        });
        if !keep {
            let _ = fs::remove_dir_all(case.join(format!("anatomy-{}", self.job)));
        }
    }
    fn process(&self) -> Result<(AnatomySummary, Vec<AnatomyArtifactInfo>)> {
        let case = self.store.0.root.join(self.id.to_string());
        let stage = case.join(format!(".anatomy-job-{}", self.job));
        private_dir(&stage)?;
        let anatomy = {
            let s = self.store.0.state.lock().map_err(|_| Error::State)?;
            s.entries
                .get(&self.id)
                .and_then(|e| e.record.exam.anatomy.clone())
                .filter(|a| a.anatomy_id == self.job)
                .ok_or(Error::State)?
        };
        let mut files = Vec::new();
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
            files.push(b);
        }
        let refs: Vec<_> = files.iter().map(|b| b.as_slice()).collect();
        let volume = NativeDicomParser.parse_series_with_timing_policy(
            &refs,
            self.store.0.options.limits(),
            anatomy.cine_grouping.timing_policy(),
        )?;
        if self.cancelled.load(Ordering::Acquire) {
            return Err(Error::Busy);
        }
        let map = hemo_viewer::labelmap::parse(
            &self.labelmap,
            anatomy.labelmap_scale_to_m,
            self.store.0.options.limits(),
        )
        .map_err(|_| Error::Invalid("unsupported labelmap"))?;
        let imported = hemo_viewer::labelmap::import_volume(&volume, &map, anatomy.label)
            .map_err(|_| Error::Invalid("labelmap does not produce an aligned valid surface"))?;
        if self.cancelled.load(Ordering::Acquire) {
            return Err(Error::Busy);
        }
        let r = &imported.report;
        let number = |value: &serde_json::Value| -> Result<usize> {
            usize::try_from(value.as_u64().ok_or(Error::State)?).map_err(|_| Error::State)
        };
        let summary = AnatomySummary {
            selected_voxels: number(&r["selected_voxels"])?,
            mask_dimensions: serde_json::from_value(r["mask"]["dimensions"].clone())?,
            surface_vertices: number(&r["surface"]["vertices"])?,
            surface_triangles: number(&r["surface"]["triangles"])?,
            closed_surface: r["surface"]["closed"].as_bool().ok_or(Error::State)?,
            geometry_max_corner_component_error_m: r["geometry_max_corner_component_error_m"]
                .as_f64()
                .ok_or(Error::State)?,
            geometry_tolerance_m: r["geometry_tolerance_m"].as_f64().ok_or(Error::State)?,
            surface_interfaces: if let Some(v) = r.get("surface_interfaces") {
                Some(InterfaceSummary {
                    regions: v["groups"]
                        .as_array()
                        .ok_or(Error::State)?
                        .iter()
                        .map(|group| -> Result<InterfaceRegion> {
                            Ok(InterfaceRegion {
                                adjacent_label: group["adjacent_label"]
                                    .as_i64()
                                    .ok_or(Error::State)?,
                                triangles: number(&group["triangles"])?,
                                area_m2: group["area_m2"].as_f64().ok_or(Error::State)?,
                            })
                        })
                        .collect::<Result<Vec<_>>>()?,
                    unclassified_triangles: number(&v["unclassified_triangles"])?,
                    unclassified_area_m2: v["unclassified_area_m2"].as_f64().ok_or(Error::State)?,
                    total_area_m2: v["total_area_m2"].as_f64().ok_or(Error::State)?,
                })
            } else {
                None
            },
        };
        if !summary.closed_surface {
            return Err(Error::Invalid("anatomy surface is not closed"));
        }
        let mut report = imported.report;
        report["exam_id"] = serde_json::json!(self.id);
        report["anatomy_id"] = serde_json::json!(self.job);
        report["dicom_source_sha256"] = serde_json::json!(anatomy.dicom_source_sha256);
        report["cine_grouping"] = serde_json::json!(anatomy.cine_grouping);
        report["cardiac_phase"] = serde_json::json!(anatomy.cardiac_phase);
        report["source_labelmap_sha256"] = serde_json::json!(anatomy.source_labelmap_sha256);
        report["structure_caller_asserted"] = serde_json::json!(anatomy.structure);
        report["source_provenance_caller_asserted"] = serde_json::json!(anatomy.source);
        report["reconstruction_origin"] = serde_json::json!(anatomy.reconstruction_origin);
        let report = Zeroizing::new(serde_json::to_vec_pretty(&report)?);
        let payloads = [
            (AnatomyArtifact::Source, self.labelmap.as_slice()),
            (AnatomyArtifact::Mask, imported.mask_nrrd.as_slice()),
            (AnatomyArtifact::Surface, imported.surface_vtp.as_slice()),
            (AnatomyArtifact::Preview, imported.preview_html.as_bytes()),
            (AnatomyArtifact::Report, report.as_slice()),
        ];
        let mut total = 0usize;
        let mut artifacts = Vec::new();
        for (artifact, bytes) in payloads {
            total = total
                .checked_add(bytes.len())
                .filter(|&n| n <= self.store.0.options.artifact_bytes)
                .ok_or(Error::Invalid("anatomy artifact limit"))?;
            let mut file = private_file(&stage.join(artifact.filename()))?;
            file.write_all(bytes)?;
            file.sync_all()?;
            artifacts.push(AnatomyArtifactInfo {
                artifact,
                bytes: bytes.len(),
                sha256: digest(bytes),
            });
        }
        sync_dir(&stage)?;
        fs::rename(&stage, case.join(format!("anatomy-{}", self.job)))?;
        sync_dir(&case)?;
        Ok((summary, artifacts))
    }
}
impl Drop for AnatomyJob {
    fn drop(&mut self) {
        if !self.finished {
            self.cancelled.store(true, Ordering::Release);
            if let Ok(mut s) = self.store.0.state.lock()
                && let Some(e) = s.entries.get_mut(&self.id)
                && let Some(a) = e
                    .record
                    .exam
                    .anatomy
                    .as_mut()
                    .filter(|a| a.anatomy_id == self.job)
            {
                a.status = Status::Failed;
                a.failure = Some(Failure::Interrupted);
                e.active = false;
                e.active_anatomy = false;
                let _ = save(&self.store.0.root, &e.record);
            }
            self.cleanup();
        }
    }
}
