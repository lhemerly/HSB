//! Private, asynchronous local jobs on the existing MCP stdio service.
mod preview;
mod worker;

use crate::heart_store::{
    HeartStore, read_bounded_regular_file, sha256_prefixed, write_atomic_regular_file,
};
use crate::service::{Result, ToolError};
use hemo_io::dicom_workflow::{read_labels, read_series};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{
    Arc, Mutex,
    atomic::{AtomicBool, Ordering},
};
use std::time::Instant;
use uuid::Uuid;

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Ingest {
    pub dicom_dir: PathBuf,
    pub series_uid: Option<String>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Reconstruct {
    pub ingest_job_id: Uuid,
    pub labelmap_path: Option<PathBuf>,
    pub manifest_path: Option<PathBuf>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct JobId {
    pub job_id: Uuid,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Export {
    pub job_id: Uuid,
    pub path: PathBuf,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
pub struct Diagnostic {
    pub code: String,
    pub message: String,
}
impl Diagnostic {
    fn new(code: &str, message: &str) -> Self {
        Self {
            code: code.into(),
            message: message.into(),
        }
    }
}
type Work<T> = std::result::Result<T, Diagnostic>;
impl From<ToolError> for Diagnostic {
    fn from(e: ToolError) -> Self {
        Self::new(e.code, e.message)
    }
}
fn canceled(stop: &AtomicBool) -> Work<()> {
    if stop.load(Ordering::Acquire) {
        Err(Diagnostic::new("canceled", "Job canceled"))
    } else {
        Ok(())
    }
}

#[derive(Serialize, Deserialize, JsonSchema, Clone)]
pub struct Job {
    pub job_id: Uuid,
    pub kind: String,
    pub status: String,
    pub elapsed_ms: u64,
    pub diagnostic: Option<Diagnostic>,
    pub details: Value,
    pub research_only: bool,
    pub simulation_ready: bool,
}

#[derive(Serialize, JsonSchema)]
pub struct Exported {
    pub path: PathBuf,
    pub sha256: String,
    pub bytes: usize,
    pub job_id: Uuid,
}

/// Directory is private and server-exclusive. Active tokens live only within
/// one server process. A leftover running receipt after restart is interrupted.
#[derive(Default)]
pub struct Jobs {
    active: Arc<Mutex<HashMap<Uuid, Arc<AtomicBool>>>>,
}

fn lock_error() -> ToolError {
    ToolError {
        code: "internal",
        message: "Local job state is unavailable",
    }
}
fn state_error() -> ToolError {
    ToolError {
        code: "invalid_job_state",
        message: "The source job is not ready for this operation",
    }
}
fn receipt(dir: &Path) -> Result<Job> {
    let body = read_bounded_regular_file(&dir.join("job.json"), 4_000_000)?;
    serde_json::from_slice(&body).map_err(|_| ToolError {
        code: "storage_corrupt",
        message: "Unreadable DICOM job receipt",
    })
}
fn save(dir: &Path, view: &Job) -> Result<()> {
    write_atomic_regular_file(
        &dir.join("job.json"),
        &serde_json::to_vec(view).map_err(|_| lock_error())?,
    )
}
fn finish(status: &str, details: Value) -> (String, Value) {
    (status.to_owned(), details)
}
impl Jobs {
    fn launch<F>(&self, store: &HeartStore, kind: &str, run: F) -> Result<Job>
    where
        F: FnOnce(&Path, &AtomicBool) -> Work<(String, Value)> + Send + 'static,
    {
        let mut active = self.active.lock().map_err(|_| lock_error())?;
        if !active.is_empty() {
            return Err(ToolError {
                code: "worker_busy",
                message: "One DICOM job is already running in this server",
            });
        }
        let id = Uuid::new_v4();
        let dir = store.create_dicom_job_dir(id)?;
        let start = Job {
            job_id: id,
            kind: kind.to_owned(),
            status: "running".into(),
            elapsed_ms: 0,
            diagnostic: None,
            details: Value::Null,
            research_only: true,
            simulation_ready: false,
        };
        save(&dir, &start)?;
        let stop = Arc::new(AtomicBool::new(false));
        active.insert(id, stop.clone());
        let registry = self.active.clone();
        let mut view = start.clone();
        let work_dir = dir.clone();
        let keep_store_alive = store.clone();
        let spawned = std::thread::Builder::new()
            .name("heart-dicom-job".into())
            .spawn(move || {
                let _store = keep_store_alive;
                let timer = Instant::now();
                let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    run(&work_dir, &stop)
                }))
                .unwrap_or_else(|_| {
                    Err(Diagnostic::new(
                        "internal",
                        "The DICOM worker stopped unexpectedly",
                    ))
                });
                if let Ok(mut active) = registry.lock() {
                    view.elapsed_ms = timer.elapsed().as_millis() as u64;
                    match canceled(&stop).and(result) {
                        Ok((status, details)) => {
                            view.status = status;
                            view.details = details;
                        }
                        Err(problem) => {
                            view.status = match problem.code.as_str() {
                                "canceled" | "worker_unavailable" => problem.code.clone(),
                                _ => "failed".into(),
                            };
                            view.diagnostic = Some(problem);
                        }
                    }
                    let _ = save(&work_dir, &view);
                    active.remove(&id);
                }
            });
        if spawned.is_err() {
            active.remove(&id);
            let mut failed = start;
            failed.status = "worker_unavailable".into();
            failed.diagnostic = Some(Diagnostic::new(
                "worker_unavailable",
                "Local worker thread could not start",
            ));
            save(&dir, &failed)?;
            return Ok(failed);
        }
        Ok(start)
    }
    pub fn inspect(&self, store: &HeartStore, input: JobId) -> Result<Job> {
        let active = self.active.lock().map_err(|_| lock_error())?;
        let dir = store.dicom_jobs_dir()?.join(input.job_id.to_string());
        let mut view = receipt(&dir)?;
        if view.status == "running"
            && active
                .get(&view.job_id)
                .is_some_and(|flag| flag.load(Ordering::Acquire))
        {
            view.status = "cancel_requested".into();
        }
        if view.status == "running" && !active.contains_key(&view.job_id) {
            view.status = "interrupted".into();
            view.diagnostic = Some(Diagnostic::new(
                "interrupted",
                "Server stopped before it published a terminal receipt",
            ));
        }
        Ok(view)
    }
    pub fn cancel(&self, store: &HeartStore, input: JobId) -> Result<Job> {
        if let Some(stop) = self
            .active
            .lock()
            .map_err(|_| lock_error())?
            .get(&input.job_id)
        {
            stop.store(true, Ordering::Release);
        }
        self.inspect(store, input)
    }
    pub fn ingest(&self, store: &HeartStore, input: Ingest) -> Result<Job> {
        self.launch(store, "ingest", move |dir, stop| {
            canceled(stop)?;
            let source = input.dicom_dir.canonicalize().map_err(|_| {
                Diagnostic::new(
                    "invalid_dicom_directory",
                    "Source directory cannot be opened",
                )
            })?;
            let grid = read_series(&source, input.series_uid.as_deref())
                .map_err(|e| Diagnostic::new("invalid_dicom_series", &e.to_string()))?;
            canceled(stop)?;
            write_atomic_regular_file(
                &dir.join("source.json"),
                &serde_json::to_vec(&source).map_err(|_| lock_error())?,
            )?;
            Ok(finish("ingest_ready", json!({"grid":grid})))
        })
    }
    pub fn reconstruct(&self, store: &HeartStore, input: Reconstruct) -> Result<Job> {
        if input.labelmap_path.is_some() != input.manifest_path.is_some() {
            return Err(ToolError::invalid());
        }
        let ingest = self.inspect(
            store,
            JobId {
                job_id: input.ingest_job_id,
            },
        )?;
        if ingest.status != "ingest_ready" {
            return Err(state_error());
        }
        let source_file = store
            .dicom_jobs_dir()?
            .join(input.ingest_job_id.to_string())
            .join("source.json");
        let source: PathBuf =
            serde_json::from_slice(&read_bounded_regular_file(&source_file, 16_384)?)
                .map_err(|_| lock_error())?;
        self.launch(store, "reconstruction", move |dir, stop| {
            let previous = &ingest.details["grid"];
            let uid = previous["series_uid"].as_str().ok_or_else(lock_error)?;
            let checked_grid = || {
                let grid = read_series(&source, Some(uid))
                    .map_err(|e| Diagnostic::new("invalid_dicom_series", &e.to_string()))?;
                if json!(grid.source_sha256) != previous["source_sha256"] {
                    return Err(Diagnostic::new(
                        "source_changed", "DICOM grid or instance digests changed since ingest",
                    ));
                }
                Ok(grid)
            };
            let grid = checked_grid()?;
            canceled(stop)?;
            let offline = input.labelmap_path.is_none();
            let (nrrd, manifest) = match (input.labelmap_path, input.manifest_path) {
                (Some(nrrd), Some(manifest)) => (nrrd, manifest),
                _ => {
                    worker::segment(&source, uid, dir, stop)?;
                    checked_grid()?;
                    (dir.join("worker/labels.nrrd"), dir.join("worker/manifest.json"))
                }
            };
            let labels = read_labels(&grid, &nrrd, &manifest)
                .map_err(|e| Diagnostic::new("label_registration_failed", &e.to_string()))?;
            if offline && labels.review_status != "predicted_unvalidated" {
                return Err(Diagnostic::new(
                    "invalid_worker_result", "Offline predictions must declare predicted_unvalidated status",
                ));
            }
            let provenance = json!({
                "schema": "heart-dicom-preview-v1",
                "research_only": true,
                "simulation_ready": false,
                "ingest_job_id": ingest.job_id,
                "grid": grid,
                "labels": labels.labels,
                "labelmap_sha256": labels.labelmap_sha256,
                "review_status": labels.review_status,
                "provenance": labels.provenance,
                "geometry": "voxel_cell_boundary",
                "coordinate_frame": "DICOM LPS metres transformed to glTF Y-up",
                "diagnostics": [{
                    "code": "preview_only",
                    "message": "Review voxel boundaries in Blender. Tagged mechanics boundaries and meshing checks are required separately."
                }]
            });
            let glb = preview::build(&grid, &labels, provenance.clone(), stop)?;
            canceled(stop)?;
            let hash = sha256_prefixed(&glb);
            write_atomic_regular_file(&dir.join("preview.glb"), &glb)?;
            Ok(finish("preview_ready", json!({
                "preview_sha256": hash,
                "bytes": glb.len(),
                "provenance": provenance,
            })))
        })
    }
    pub fn export(&self, store: &HeartStore, input: Export) -> Result<Exported> {
        let view = self.inspect(
            store,
            JobId {
                job_id: input.job_id,
            },
        )?;
        if view.status != "preview_ready" {
            return Err(state_error());
        }
        if input.path.extension().and_then(|s| s.to_str()) != Some("glb") {
            return Err(ToolError::invalid());
        }
        let bytes = read_bounded_regular_file(
            &store
                .dicom_jobs_dir()?
                .join(input.job_id.to_string())
                .join("preview.glb"),
            preview::MAX_GLB_BYTES,
        )?;
        let hash = sha256_prefixed(&bytes);
        if view.details["preview_sha256"] != hash {
            return Err(ToolError {
                code: "storage_corrupt",
                message: "Preview content hash mismatch",
            });
        }
        write_atomic_regular_file(&input.path, &bytes)?;
        Ok(Exported {
            path: input.path,
            bytes: bytes.len(),
            sha256: hash,
            job_id: input.job_id,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cancel_is_terminal_and_restart_preserves_receipt() {
        let root = tempfile::tempdir().unwrap();
        let store = HeartStore::open(root.path()).unwrap();
        let jobs = Jobs::default();
        let (tx, rx) = std::sync::mpsc::channel();
        let initial = jobs
            .launch(&store, "fixture", move |_, _| {
                rx.recv().unwrap();
                Ok(finish("preview_ready", Value::Null))
            })
            .unwrap();
        let id = initial.job_id;
        assert_eq!(
            jobs.launch(&store, "fixture", |_, _| Ok(finish("noop", Value::Null)))
                .err()
                .unwrap()
                .code,
            "worker_busy"
        );
        jobs.cancel(&store, JobId { job_id: id }).unwrap();
        tx.send(()).unwrap();
        for _ in 0..100 {
            if jobs.inspect(&store, JobId { job_id: id }).unwrap().status == "canceled" {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        assert_eq!(
            Jobs::default()
                .inspect(&store, JobId { job_id: id })
                .unwrap()
                .status,
            "canceled"
        );
        let mut pending = initial;
        pending.status = "running".into();
        save(
            &store.dicom_jobs_dir().unwrap().join(id.to_string()),
            &pending,
        )
        .unwrap();
        assert_eq!(
            Jobs::default()
                .inspect(&store, JobId { job_id: id })
                .unwrap()
                .status,
            "interrupted"
        );
    }
}
