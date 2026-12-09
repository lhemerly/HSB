//! Content-addressed storage and bounded regular-file I/O for heart models,
//! tetrahedral volume meshes, cardiac fibers, and 3D mechanics simulations
//! under `HEMO_DATA_DIRECTORY`.

use crate::service::{Result, ToolError};
use hemo_core::Error;
use hemo_geom::heart::{HeartValidationReport, TaggedTriangleMesh};
use hemo_geom::volume::TetrahedralMesh;
use hemo_io::Limits;
use hemo_io::tetgen;
use hemo_io::vtu_heart::TaggedBoundaryMap;
use hemo_sim::heart_adapter::{
    BoundaryFaceTag, HeartMechanicsFrame, HeartMechanicsOutput, MeshHeartVolumeOutput,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::fs::{self, File, OpenOptions};
use std::io::{self, Read as _, Write as _};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};
use uuid::Uuid;

static TMP_SEQ: AtomicU64 = AtomicU64::new(1);

const MAX_MANIFEST_BYTES: usize = 64 * 1024 * 1024;
const MAX_VOLUME_BYTES: usize = 128 * 1024 * 1024;

#[derive(Debug, Serialize, Deserialize)]
pub(crate) struct SimulationMeta {
    pub simulation_id: String,
    pub volume_id: String,
    pub frames: Vec<HeartMechanicsFrame>,
    pub maximum_displacement_m: f64,
    pub research_only: bool,
    pub clinical_validation: bool,
}

pub(crate) struct LoadedVolume {
    pub mesh_vtu_bytes: Vec<u8>,
    pub mesh_fibers_vtu_bytes: Option<Vec<u8>>,
    pub boundary_tags: Vec<BoundaryFaceTag>,
}

pub(crate) struct LoadedSimulationFrame {
    pub step: u32,
    pub ref_mesh_vtu_bytes: Vec<u8>,
    pub boundary_tags: Vec<BoundaryFaceTag>,
    pub result_vtu_bytes: Vec<u8>,
}

struct HeartStoreInner {
    explicit_root: Option<PathBuf>,
    ephemeral_root: OnceLock<PathBuf>,
}

impl Drop for HeartStoreInner {
    fn drop(&mut self) {
        if self.explicit_root.is_none()
            && let Some(dir) = self.ephemeral_root.get()
        {
            let _ = fs::remove_dir_all(dir);
        }
    }
}

/// Content-addressed storage handle for `models/`, `volumes/`, and `simulations/`
/// under `HEMO_DATA_DIRECTORY`.
#[derive(Clone)]
pub struct HeartStore {
    inner: Arc<HeartStoreInner>,
}

impl HeartStore {
    /// Open or initialize the heart storage subdirectories under `root`.
    pub fn open(root: impl AsRef<Path>) -> io::Result<Self> {
        let root = root.as_ref().to_path_buf();
        ensure_private_dir(&root)?;
        ensure_private_dir(&root.join("models"))?;
        ensure_private_dir(&root.join("volumes"))?;
        ensure_private_dir(&root.join("simulations"))?;
        Ok(Self {
            inner: Arc::new(HeartStoreInner {
                explicit_root: Some(root),
                ephemeral_root: OnceLock::new(),
            }),
        })
    }

    /// Create a lazily initialized ephemeral store for in-memory/test `Service::new` instances.
    /// No directories are created unless heart tools or helpers are invoked; cleaned up on drop.
    pub(crate) fn ephemeral() -> Self {
        Self {
            inner: Arc::new(HeartStoreInner {
                explicit_root: None,
                ephemeral_root: OnceLock::new(),
            }),
        }
    }

    fn root_dir(&self) -> Result<&Path> {
        if let Some(root) = &self.inner.explicit_root {
            return Ok(root.as_path());
        }
        if let Some(dir) = self.inner.ephemeral_root.get() {
            return Ok(dir.as_path());
        }
        let candidate = std::env::temp_dir().join(format!("hemo-mcp-heart-{}", Uuid::new_v4()));
        ensure_private_dir(&candidate).map_err(|_| storage_unavailable())?;
        ensure_private_dir(&candidate.join("models")).map_err(|_| storage_unavailable())?;
        ensure_private_dir(&candidate.join("volumes")).map_err(|_| storage_unavailable())?;
        ensure_private_dir(&candidate.join("simulations")).map_err(|_| storage_unavailable())?;
        let _ = self.inner.ephemeral_root.set(candidate);
        Ok(self
            .inner
            .ephemeral_root
            .get()
            .expect("ephemeral root initialized")
            .as_path())
    }

    pub(crate) fn dicom_jobs_dir(&self) -> Result<PathBuf> {
        let dir = self.root_dir()?.join("dicom-jobs");
        ensure_private_dir(&dir).map_err(|_| storage_unavailable())?;
        Ok(dir)
    }
    pub(crate) fn create_dicom_job_dir(&self, id: Uuid) -> Result<PathBuf> {
        let parent = self.dicom_jobs_dir()?;
        if fs::read_dir(&parent)
            .map_err(|_| storage_unavailable())?
            .take(128)
            .count()
            >= 128
        {
            return Err(ToolError {
                code: "resource_limit",
                message: "DICOM job directory limit reached (128); select another private storage root",
            });
        }
        let path = parent.join(id.to_string());
        ensure_private_dir(&path).map_err(|_| storage_unavailable())?;
        Ok(path)
    }

    fn models_dir(&self) -> Result<PathBuf> {
        let dir = self.root_dir()?.join("models");
        ensure_private_dir(&dir).map_err(|_| storage_unavailable())?;
        Ok(dir)
    }

    fn volumes_dir(&self) -> Result<PathBuf> {
        let dir = self.root_dir()?.join("volumes");
        ensure_private_dir(&dir).map_err(|_| storage_unavailable())?;
        Ok(dir)
    }

    fn simulations_dir(&self) -> Result<PathBuf> {
        let dir = self.root_dir()?.join("simulations");
        ensure_private_dir(&dir).map_err(|_| storage_unavailable())?;
        Ok(dir)
    }

    /// Persist a validated heart model revision under `models/<sha256_hex>/` atomically.
    pub(crate) fn persist_model(
        &self,
        mesh: &TaggedTriangleMesh,
        report: &HeartValidationReport,
        glb_bytes: &[u8],
    ) -> Result<HeartValidationReport> {
        let hex = parse_sha256_id(&report.model_id)?;
        let models_dir = self.models_dir()?;
        let dest = models_dir.join(hex);
        let manifest_path = dest.join("manifest.json");
        if manifest_path.is_file() {
            let existing_bytes = read_bounded_regular_file(&manifest_path, MAX_MANIFEST_BYTES)?;
            let existing: HeartValidationReport = serde_json::from_slice(&existing_bytes)
                .map_err(|_| storage_corrupt("corrupt persisted model manifest"))?;
            return Ok(existing);
        }

        let mut persisted_report = report.clone();
        persisted_report.persisted = true;

        let canonical_bytes = serde_json::to_vec(mesh).map_err(|_| internal_error())?;
        let manifest_bytes =
            serde_json::to_vec_pretty(&persisted_report).map_err(|_| internal_error())?;

        let stage = create_staging_dir(&models_dir, hex)?;
        let write_result = (|| -> Result<()> {
            write_private_file(&stage.join("surface.glb"), glb_bytes)?;
            write_private_file(&stage.join("canonical.json"), &canonical_bytes)?;
            write_private_file(&stage.join("manifest.json"), &manifest_bytes)?;
            Ok(())
        })();
        if let Err(err) = write_result {
            let _ = fs::remove_dir_all(&stage);
            return Err(err);
        }

        match fs::rename(&stage, &dest) {
            Ok(()) => Ok(persisted_report),
            Err(_) if manifest_path.is_file() => {
                let _ = fs::remove_dir_all(&stage);
                let existing_bytes = read_bounded_regular_file(&manifest_path, MAX_MANIFEST_BYTES)?;
                let existing: HeartValidationReport = serde_json::from_slice(&existing_bytes)
                    .map_err(|_| storage_corrupt("corrupt persisted model manifest"))?;
                Ok(existing)
            }
            Err(_) => {
                let _ = fs::remove_dir_all(&stage);
                Err(storage_unavailable())
            }
        }
    }

    /// Load a persisted heart model's validation report (`manifest.json`).
    pub(crate) fn load_model_manifest(&self, model_id: &str) -> Result<HeartValidationReport> {
        let hex = parse_sha256_id(model_id)?;
        let manifest_path = self.models_dir()?.join(hex).join("manifest.json");
        if !manifest_path.exists() {
            return Err(not_found("heart model not found"));
        }
        let bytes = read_bounded_regular_file(&manifest_path, MAX_MANIFEST_BYTES)?;
        let report: HeartValidationReport = serde_json::from_slice(&bytes)
            .map_err(|_| storage_corrupt("corrupt persisted model manifest"))?;
        if report.model_id != model_id {
            return Err(storage_corrupt("persisted model_id mismatch"));
        }
        Ok(report)
    }

    /// Load a persisted heart model's canonical mesh (`canonical.json`).
    pub(crate) fn load_model_mesh(&self, model_id: &str) -> Result<TaggedTriangleMesh> {
        let hex = parse_sha256_id(model_id)?;
        let canonical_path = self.models_dir()?.join(hex).join("canonical.json");
        if !canonical_path.exists() {
            return Err(not_found("heart model not found"));
        }
        let bytes = read_bounded_regular_file(&canonical_path, Limits::default().input_bytes)?;
        let mesh: TaggedTriangleMesh = serde_json::from_slice(&bytes)
            .map_err(|_| storage_corrupt("corrupt persisted canonical heart mesh"))?;
        if mesh.canonical_model_hash() != model_id {
            return Err(storage_corrupt("persisted canonical model hash mismatch"));
        }
        Ok(mesh)
    }

    /// Allocate a fresh staging directory under `volumes/` for bounded TetGen execution.
    pub(crate) fn create_volume_staging_dir(&self) -> Result<PathBuf> {
        let dir = self.volumes_dir()?;
        create_staging_dir(&dir, "meshing")
    }

    /// Persist a TetGen volume meshing result from its staging directory into `volumes/<hex>/`.
    pub(crate) fn persist_meshed_volume(
        &self,
        staging_dir: PathBuf,
        output: &MeshHeartVolumeOutput,
    ) -> Result<String> {
        let boundary_bytes =
            serde_json::to_vec_pretty(&output.boundary_tags).map_err(|_| internal_error())?;
        let volume_id = compute_volume_id(&output.mesh_vtu_bytes, &boundary_bytes);
        let hex = parse_sha256_id(&volume_id)?;
        let volumes_dir = self.volumes_dir()?;
        let dest = volumes_dir.join(hex);

        if let Err(err) =
            write_private_file(&staging_dir.join("boundary_tags.json"), &boundary_bytes)
        {
            let _ = fs::remove_dir_all(&staging_dir);
            return Err(err);
        }

        if dest.join("mesh.vtu").is_file() && dest.join("boundary_tags.json").is_file() {
            let _ = fs::remove_dir_all(&staging_dir);
            return Ok(volume_id);
        }

        match fs::rename(&staging_dir, &dest) {
            Ok(()) => Ok(volume_id),
            Err(_) if dest.join("mesh.vtu").is_file() => {
                let _ = fs::remove_dir_all(&staging_dir);
                Ok(volume_id)
            }
            Err(_) => {
                let _ = fs::remove_dir_all(&staging_dir);
                Err(storage_unavailable())
            }
        }
    }

    /// Stage a canonical tetrahedralized volume mesh and tagged boundary map directly into
    /// `volumes/<volume_id_hex>/` without invoking external TetGen.
    ///
    /// Intended for tests and Rust callers preparing volume fixtures for
    /// `generate_cardiac_fibers`, `run_mechanics_simulation`, and `export_simulation_frame_glb`.
    pub fn store_volume_mesh(
        &self,
        mesh: &TetrahedralMesh,
        boundary: &TaggedBoundaryMap,
    ) -> Result<String> {
        let mesh_faces = mesh.boundary_faces();
        if boundary.faces.len() != mesh_faces.len() {
            return Err(ToolError {
                code: "invalid_input",
                message: "boundary tag count must match tetrahedral mesh boundary face count",
            });
        }

        let mut lookup: HashMap<[u32; 3], (usize, [u32; 3])> =
            HashMap::with_capacity(mesh_faces.len());
        for (face_index, bf) in mesh_faces.iter().enumerate() {
            let verts = bf.vertices();
            lookup.insert(sorted_tri(verts), (face_index, verts));
        }

        let mut seen = HashSet::with_capacity(mesh_faces.len());
        let mut boundary_tags = Vec::with_capacity(mesh_faces.len());
        for face in &boundary.faces {
            let Some(&(face_index, verts)) = lookup.get(&sorted_tri(face.vertices)) else {
                return Err(ToolError {
                    code: "invalid_input",
                    message: "boundary face does not match tetrahedral mesh boundary",
                });
            };
            if !seen.insert(face_index) {
                return Err(ToolError {
                    code: "invalid_input",
                    message: "duplicate boundary face in boundary map",
                });
            }
            boundary_tags.push(BoundaryFaceTag {
                face_index,
                vertices: verts,
                tag: face.tag,
            });
        }
        boundary_tags.sort_by_key(|bt| bt.face_index);

        let mut mesh_vtu_bytes = Vec::new();
        tetgen::write_vtu(mesh, &mut mesh_vtu_bytes).map_err(|_| internal_error())?;
        let boundary_bytes =
            serde_json::to_vec_pretty(&boundary_tags).map_err(|_| internal_error())?;
        let volume_id = compute_volume_id(&mesh_vtu_bytes, &boundary_bytes);
        let hex = parse_sha256_id(&volume_id)?;

        let volumes_dir = self.volumes_dir()?;
        let dest = volumes_dir.join(hex);
        if dest.join("mesh.vtu").is_file() && dest.join("boundary_tags.json").is_file() {
            return Ok(volume_id);
        }

        let receipt = json!({
            "schema": "heart-staged-volume-v1",
            "status": "staged_unvalidated",
            "coordinate_units": "m",
            "volume_id": volume_id,
            "node_count": mesh.vertices_m().len(),
            "cell_count": mesh.cells().len(),
            "boundary_faces": boundary_tags.len(),
            "research_only": true,
            "clinical_validation": false,
        });
        let receipt_bytes = serde_json::to_vec_pretty(&receipt).map_err(|_| internal_error())?;

        let stage = create_staging_dir(&volumes_dir, hex)?;
        let write_result = (|| -> Result<()> {
            write_private_file(&stage.join("mesh.vtu"), &mesh_vtu_bytes)?;
            write_private_file(&stage.join("boundary_tags.json"), &boundary_bytes)?;
            write_private_file(&stage.join("meshing.json"), &receipt_bytes)?;
            Ok(())
        })();
        if let Err(err) = write_result {
            let _ = fs::remove_dir_all(&stage);
            return Err(err);
        }

        match fs::rename(&stage, &dest) {
            Ok(()) => Ok(volume_id),
            Err(_) if dest.join("mesh.vtu").is_file() => {
                let _ = fs::remove_dir_all(&stage);
                Ok(volume_id)
            }
            Err(_) => {
                let _ = fs::remove_dir_all(&stage);
                Err(storage_unavailable())
            }
        }
    }

    /// Load a persisted volume mesh (`mesh.vtu`, optional `mesh_fibers.vtu`, and `boundary_tags.json`).
    pub(crate) fn load_volume(&self, volume_id: &str) -> Result<LoadedVolume> {
        let hex = parse_sha256_id(volume_id)?;
        let dir = self.volumes_dir()?.join(hex);
        let mesh_path = dir.join("mesh.vtu");
        let tags_path = dir.join("boundary_tags.json");
        if !mesh_path.exists() || !tags_path.exists() {
            return Err(not_found("heart volume not found"));
        }
        let mesh_vtu_bytes = read_bounded_regular_file(&mesh_path, MAX_VOLUME_BYTES)?;
        let tags_bytes = read_bounded_regular_file(&tags_path, MAX_MANIFEST_BYTES)?;
        let boundary_tags: Vec<BoundaryFaceTag> = serde_json::from_slice(&tags_bytes)
            .map_err(|_| storage_corrupt("corrupt volume boundary tags"))?;
        let fibers_path = dir.join("mesh_fibers.vtu");
        let mesh_fibers_vtu_bytes = if fibers_path.exists() {
            Some(read_bounded_regular_file(&fibers_path, MAX_VOLUME_BYTES)?)
        } else {
            None
        };
        Ok(LoadedVolume {
            mesh_vtu_bytes,
            mesh_fibers_vtu_bytes,
            boundary_tags,
        })
    }

    pub(crate) fn verified_meshing_receipt(&self, volume_id: &str) -> Result<Vec<u8>> {
        let dir = self.volumes_dir()?.join(parse_sha256_id(volume_id)?);
        let mesh = read_bounded_regular_file(&dir.join("mesh.vtu"), MAX_VOLUME_BYTES)?;
        let tags = read_bounded_regular_file(&dir.join("boundary_tags.json"), MAX_MANIFEST_BYTES)?;
        if compute_volume_id(&mesh, &tags) != volume_id {
            return Err(storage_corrupt("volume content hash mismatch"));
        }
        read_bounded_regular_file(&dir.join("meshing.json"), MAX_MANIFEST_BYTES)
    }

    /// Persist generated cardiac fiber VTU (`mesh_fibers.vtu`) and metadata (`fibers.json`).
    pub(crate) fn persist_fibers(
        &self,
        volume_id: &str,
        mesh_fibers_vtu: &[u8],
        fibers_receipt: &Value,
    ) -> Result<()> {
        let hex = parse_sha256_id(volume_id)?;
        let dir = self.volumes_dir()?.join(hex);
        if !dir.join("mesh.vtu").is_file() {
            return Err(not_found("heart volume not found"));
        }
        let receipt_bytes =
            serde_json::to_vec_pretty(fibers_receipt).map_err(|_| internal_error())?;
        write_atomic_internal_file(&dir.join("mesh_fibers.vtu"), mesh_fibers_vtu)?;
        write_atomic_internal_file(&dir.join("fibers.json"), &receipt_bytes)?;
        Ok(())
    }

    /// Allocate a fresh staging directory under `simulations/` for bounded `svMultiPhysics` runs.
    pub(crate) fn create_simulation_staging_dir(&self) -> Result<PathBuf> {
        let dir = self.simulations_dir()?;
        create_staging_dir(&dir, "sim")
    }

    /// Persist a completed `svMultiPhysics` run under `simulations/<simulation_id_hex>/`.
    pub(crate) fn persist_simulation(
        &self,
        staging_dir: PathBuf,
        volume_id: &str,
        boundary_tags: &[BoundaryFaceTag],
        output: &HeartMechanicsOutput,
    ) -> Result<String> {
        let exec_bytes =
            serde_json::to_vec(&output.execution_json).map_err(|_| internal_error())?;
        let mut hasher = Sha256::new();
        hasher.update(b"hemo-heart-simulation-v1\0");
        hasher.update(volume_id.as_bytes());
        hasher.update(exec_bytes);
        hasher.update(Uuid::new_v4().as_bytes());
        let simulation_id = format_sha256_prefixed(hasher.finalize().into());
        let hex = parse_sha256_id(&simulation_id)?;

        let meta = SimulationMeta {
            simulation_id: simulation_id.clone(),
            volume_id: volume_id.to_string(),
            frames: output.frames.clone(),
            maximum_displacement_m: output.maximum_displacement_m,
            research_only: true,
            clinical_validation: false,
        };
        let meta_bytes = serde_json::to_vec_pretty(&meta).map_err(|_| internal_error())?;
        let boundary_bytes =
            serde_json::to_vec_pretty(boundary_tags).map_err(|_| internal_error())?;

        let write_result = (|| -> Result<()> {
            write_private_file(&staging_dir.join("boundary_tags.json"), &boundary_bytes)?;
            write_private_file(&staging_dir.join("simulation_meta.json"), &meta_bytes)?;
            Ok(())
        })();
        if let Err(err) = write_result {
            let _ = fs::remove_dir_all(&staging_dir);
            return Err(err);
        }

        let dest = self.simulations_dir()?.join(hex);
        if fs::rename(&staging_dir, &dest).is_err() {
            let _ = fs::remove_dir_all(&staging_dir);
            return Err(storage_unavailable());
        }
        Ok(simulation_id)
    }

    /// Load a persisted simulation's reference mesh, boundary tags, and requested frame VTU.
    pub(crate) fn load_simulation_frame(
        &self,
        simulation_id: &str,
        requested_step: Option<u32>,
    ) -> Result<LoadedSimulationFrame> {
        let hex = parse_sha256_id(simulation_id)?;
        let dir = self.simulations_dir()?.join(hex);
        if !dir.is_dir() {
            return Err(not_found("simulation not found"));
        }

        let meta_path = dir.join("simulation_meta.json");
        if !meta_path.exists() {
            return Err(not_found("simulation metadata not found"));
        }
        let meta_bytes = read_bounded_regular_file(&meta_path, MAX_MANIFEST_BYTES)?;
        let meta: SimulationMeta = serde_json::from_slice(&meta_bytes)
            .map_err(|_| storage_corrupt("corrupt simulation metadata"))?;

        let frame = match requested_step {
            Some(step) => meta
                .frames
                .iter()
                .find(|f| f.step == step)
                .ok_or_else(|| not_found("requested simulation step not found"))?,
            None => meta
                .frames
                .last()
                .ok_or_else(|| not_found("simulation has no saved frames"))?,
        };

        let ref_mesh_vtu_bytes =
            read_bounded_regular_file(&dir.join("mesh.vtu"), MAX_VOLUME_BYTES)?;
        let boundary_bytes =
            read_bounded_regular_file(&dir.join("boundary_tags.json"), MAX_MANIFEST_BYTES)?;
        let boundary_tags: Vec<BoundaryFaceTag> = serde_json::from_slice(&boundary_bytes)
            .map_err(|_| storage_corrupt("corrupt simulation boundary tags"))?;

        let rel_path = Path::new(&frame.vtu_rel_path);
        if rel_path.is_absolute()
            || rel_path
                .components()
                .any(|c| !matches!(c, std::path::Component::Normal(_)))
        {
            return Err(storage_corrupt("invalid stored frame relative path"));
        }
        let result_path = dir.join(rel_path);
        if !result_path.exists() {
            return Err(not_found("simulation result VTU file not found"));
        }
        let result_vtu_bytes = read_bounded_regular_file(&result_path, MAX_VOLUME_BYTES)?;

        Ok(LoadedSimulationFrame {
            step: frame.step,
            ref_mesh_vtu_bytes,
            boundary_tags,
            result_vtu_bytes,
        })
    }
}

/// Strictly validate `sha256:<64 lowercase hex>` identifier syntax, rejecting path traversal.
pub fn parse_sha256_id(id: &str) -> Result<&str> {
    let hex = id.strip_prefix("sha256:").ok_or_else(ToolError::invalid)?;
    if hex.len() != 64 || !hex.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f')) {
        return Err(ToolError::invalid());
    }
    Ok(hex)
}

/// Compute lowercase `"sha256:<64-hex>"` over `bytes`.
pub fn sha256_prefixed(bytes: &[u8]) -> String {
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    format_sha256_prefixed(hasher.finalize().into())
}

/// Read at most `max_bytes` from an existing non-symlink regular file.
pub fn read_bounded_regular_file(path: &Path, max_bytes: usize) -> Result<Vec<u8>> {
    if path.as_os_str().is_empty() {
        return Err(ToolError::invalid());
    }
    let sym_meta = fs::symlink_metadata(path).map_err(map_read_io_error)?;
    if !sym_meta.is_file() {
        return Err(ToolError {
            code: "invalid_input",
            message: "input path must be a regular non-symlink file",
        });
    }
    let file = File::open(path).map_err(map_read_io_error)?;
    let fmeta = file.metadata().map_err(map_read_io_error)?;
    if !fmeta.is_file() {
        return Err(ToolError {
            code: "invalid_input",
            message: "input path must refer to a regular file",
        });
    }
    let cap = (max_bytes as u64).saturating_add(1);
    let mut buf = Vec::new();
    file.take(cap)
        .read_to_end(&mut buf)
        .map_err(map_read_io_error)?;
    if buf.len() > max_bytes {
        return Err(Error::ResourceLimit("input bytes").into());
    }
    if buf.is_empty() {
        return Err(Error::InvalidInput("empty input").into());
    }
    Ok(buf)
}

/// Atomically write `bytes` to `path` via a sibling temporary file + `flush`/`sync_all` + `rename`.
/// Rejects existing directories, symlinks, or non-regular files.
pub fn write_atomic_regular_file(path: &Path, bytes: &[u8]) -> Result<()> {
    if path.as_os_str().is_empty() {
        return Err(ToolError::invalid());
    }
    let file_name = path
        .file_name()
        .and_then(|n| n.to_str())
        .ok_or_else(ToolError::invalid)?;
    if file_name.is_empty() || file_name == "." || file_name == ".." {
        return Err(ToolError::invalid());
    }
    let parent = match path.parent() {
        Some(p) if !p.as_os_str().is_empty() => p,
        _ => Path::new("."),
    };
    let parent_meta = fs::metadata(parent).map_err(map_write_io_error)?;
    if !parent_meta.is_dir() {
        return Err(ToolError {
            code: "invalid_input",
            message: "export parent path must be an existing directory",
        });
    }

    match fs::symlink_metadata(path) {
        Ok(meta) => {
            if !meta.is_file() {
                return Err(ToolError {
                    code: "invalid_input",
                    message: "export path cannot overwrite a directory, symlink, or special file",
                });
            }
        }
        Err(err) if err.kind() == io::ErrorKind::NotFound => {}
        Err(err) => return Err(map_write_io_error(err)),
    }

    let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let tmp_path = parent.join(format!(".{file_name}.tmp.{}.{seq}", std::process::id()));
    let mut opts = OpenOptions::new();
    opts.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        opts.mode(0o600);
    }
    let mut file = opts.open(&tmp_path).map_err(map_write_io_error)?;
    let write_res = (|| -> io::Result<()> {
        file.write_all(bytes)?;
        file.flush()?;
        file.sync_all()?;
        Ok(())
    })();
    if let Err(err) = write_res {
        drop(file);
        let _ = fs::remove_file(&tmp_path);
        return Err(map_write_io_error(err));
    }
    drop(file);
    if let Err(err) = fs::rename(&tmp_path, path) {
        let _ = fs::remove_file(&tmp_path);
        return Err(map_write_io_error(err));
    }
    Ok(())
}

fn write_atomic_internal_file(path: &Path, bytes: &[u8]) -> Result<()> {
    write_atomic_regular_file(path, bytes).map_err(|_| storage_unavailable())
}

fn write_private_file(path: &Path, bytes: &[u8]) -> Result<()> {
    let mut opts = OpenOptions::new();
    opts.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        opts.mode(0o600);
    }
    let mut file = opts.open(path).map_err(|_| storage_unavailable())?;
    file.write_all(bytes).map_err(|_| storage_unavailable())?;
    file.flush().map_err(|_| storage_unavailable())?;
    file.sync_all().map_err(|_| storage_unavailable())?;
    Ok(())
}

fn create_staging_dir(parent: &Path, tag: &str) -> Result<PathBuf> {
    let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let prefix = &tag[..tag.len().min(12)];
    let path = parent.join(format!(".tmp-{prefix}-{}-{seq}", std::process::id()));
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(0o700);
    }
    builder.create(&path).map_err(|_| storage_unavailable())?;
    Ok(path)
}

fn ensure_private_dir(path: &Path) -> io::Result<()> {
    if !path.exists() {
        fs::create_dir_all(path)?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            fs::set_permissions(path, fs::Permissions::from_mode(0o700))?;
        }
    } else if !path.is_dir() {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            "storage path exists and is not a directory",
        ));
    }
    Ok(())
}

fn compute_volume_id(mesh_vtu_bytes: &[u8], boundary_tags_bytes: &[u8]) -> String {
    let mut hasher = Sha256::new();
    hasher.update(b"hemo-heart-volume-v1\0");
    hasher.update((mesh_vtu_bytes.len() as u64).to_le_bytes());
    hasher.update(mesh_vtu_bytes);
    hasher.update((boundary_tags_bytes.len() as u64).to_le_bytes());
    hasher.update(boundary_tags_bytes);
    format_sha256_prefixed(hasher.finalize().into())
}

fn format_sha256_prefixed(digest: [u8; 32]) -> String {
    let mut out = String::with_capacity(7 + 64);
    out.push_str("sha256:");
    for b in digest {
        let _ = write!(&mut out, "{b:02x}");
    }
    out
}

#[inline]
fn sorted_tri(mut tri: [u32; 3]) -> [u32; 3] {
    tri.sort_unstable();
    tri
}

fn map_read_io_error(err: io::Error) -> ToolError {
    match err.kind() {
        io::ErrorKind::NotFound => ToolError {
            code: "not_found",
            message: "input file not found",
        },
        io::ErrorKind::PermissionDenied => ToolError {
            code: "permission_denied",
            message: "permission denied reading input file",
        },
        _ => ToolError {
            code: "io_error",
            message: "failed to read input file",
        },
    }
}

fn map_write_io_error(err: io::Error) -> ToolError {
    match err.kind() {
        io::ErrorKind::NotFound => ToolError {
            code: "not_found",
            message: "export directory not found",
        },
        io::ErrorKind::PermissionDenied => ToolError {
            code: "permission_denied",
            message: "permission denied writing export file",
        },
        _ => ToolError {
            code: "io_error",
            message: "failed to write export file",
        },
    }
}

fn not_found(message: &'static str) -> ToolError {
    ToolError {
        code: "not_found",
        message,
    }
}

fn storage_unavailable() -> ToolError {
    ToolError {
        code: "retention_unavailable",
        message: "heart model storage unavailable",
    }
}

fn storage_corrupt(message: &'static str) -> ToolError {
    ToolError {
        code: "internal",
        message,
    }
}

fn internal_error() -> ToolError {
    ToolError {
        code: "internal",
        message: "operation failed",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_geom::{Point3, heart::CardiacSurfaceTag, volume::VolumeLimits};

    #[test]
    fn rejects_invalid_and_traversal_sha256_ids() {
        assert!(parse_sha256_id("sha256:../etc/passwd").is_err());
        assert!(parse_sha256_id("sha256:ABCDEF").is_err());
        assert!(parse_sha256_id(&format!("sha256:{}", "A".repeat(64))).is_err());
        assert!(parse_sha256_id(&format!("sha256:{}", "a".repeat(63))).is_err());
        assert!(parse_sha256_id(&"a".repeat(64)).is_err());
        assert!(parse_sha256_id(&format!("sha256:{}", "0123456789abcdef".repeat(4))).is_ok());
    }

    #[test]
    fn bounded_read_rejects_oversized_empty_directory_and_symlink() {
        let dir = tempfile::tempdir().unwrap();
        let file_path = dir.path().join("ok.bin");
        fs::write(&file_path, b"hello").unwrap();
        assert_eq!(read_bounded_regular_file(&file_path, 5).unwrap(), b"hello");
        assert!(read_bounded_regular_file(&file_path, 4).is_err());

        let empty_path = dir.path().join("empty.bin");
        fs::write(&empty_path, b"").unwrap();
        assert!(read_bounded_regular_file(&empty_path, 16).is_err());

        assert!(read_bounded_regular_file(dir.path(), 16).is_err());

        #[cfg(unix)]
        {
            let link_path = dir.path().join("link.bin");
            std::os::unix::fs::symlink(&file_path, &link_path).unwrap();
            assert!(read_bounded_regular_file(&link_path, 16).is_err());
        }
    }

    #[test]
    fn atomic_write_rejects_directories_and_symlinks() {
        let dir = tempfile::tempdir().unwrap();
        let sub = dir.path().join("subdir");
        fs::create_dir(&sub).unwrap();
        assert!(write_atomic_regular_file(&sub, b"data").is_err());

        let target = dir.path().join("out.glb");
        write_atomic_regular_file(&target, b"first").unwrap();
        assert_eq!(fs::read(&target).unwrap(), b"first");
        write_atomic_regular_file(&target, b"second").unwrap();
        assert_eq!(fs::read(&target).unwrap(), b"second");

        #[cfg(unix)]
        {
            let link = dir.path().join("link.glb");
            std::os::unix::fs::symlink(&target, &link).unwrap();
            assert!(write_atomic_regular_file(&link, b"bad").is_err());
        }
    }

    #[test]
    fn store_volume_mesh_persists_and_loads_round_trip() {
        let dir = tempfile::tempdir().unwrap();
        let store = HeartStore::open(dir.path()).unwrap();
        let mesh = TetrahedralMesh::new(
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.02, 0.0, 0.0),
                Point3::new(0.0, 0.02, 0.0),
                Point3::new(0.0, 0.0, 0.02),
            ],
            vec![[0, 1, 2, 3]],
            VolumeLimits::unbounded(),
            || false,
        )
        .unwrap();
        let boundary = TaggedBoundaryMap::from_boundary_tags(
            &mesh,
            &[
                CardiacSurfaceTag::Base,
                CardiacSurfaceTag::LvEndo,
                CardiacSurfaceTag::Epi,
                CardiacSurfaceTag::Epi,
            ],
        )
        .unwrap();
        let vol_id = store.store_volume_mesh(&mesh, &boundary).unwrap();
        assert!(parse_sha256_id(&vol_id).is_ok());
        let loaded = store.load_volume(&vol_id).unwrap();
        assert!(!loaded.mesh_vtu_bytes.is_empty());
        assert_eq!(loaded.boundary_tags.len(), 4);
        assert!(loaded.mesh_fibers_vtu_bytes.is_none());
    }
}
