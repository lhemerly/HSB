//! HTTP adapter for the isolated numerical, lifecycle and scientific-storage
//! modules. Authentication, storage and monotonic time are injected interfaces.
pub mod auth;
mod comparison;
mod error;
mod exams;
pub mod inputs;
pub mod openapi;
mod outputs;
mod routes;
pub mod stream;
mod study;
mod transport;
mod workbench;

use hemo_core::Error;
use hemo_dataset::{CheckpointStore, DatasetRepository, PublicationOutbox};
use hemo_geom::extraction::CenterlineOptions;
use hemo_lifecycle::{Clock, CloseReason, SessionOptions, SessionRegistry, SessionStatus};
use hemo_twin_state::TwinLimits;
use std::{
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
    time::Duration,
};
use tokio::sync::{OwnedSemaphorePermit, Semaphore};

#[derive(Clone, Copy)]
pub struct ApiOptions {
    /// Entire multipart body including envelope, never greater than 500 MB.
    pub upload_bytes: usize,
    pub json_bytes: usize,
    pub signal_bytes: usize,
    pub export_bytes: usize,
    pub request_parallelism: usize,
    pub work_parallelism: usize,
    pub control_parallelism: usize,
    pub upload_timeout: Duration,
    pub sessions: SessionOptions,
    pub centerlines: CenterlineOptions,
    pub twins: TwinLimits,
    pub stream: stream::StreamOptions,
}
impl Default for ApiOptions {
    fn default() -> Self {
        Self {
            upload_bytes: 500_000_000,
            json_bytes: 65_536,
            signal_bytes: 8_000_000,
            export_bytes: 500_000_000,
            request_parallelism: 8,
            work_parallelism: 2,
            control_parallelism: 4,
            upload_timeout: Duration::from_secs(120),
            sessions: SessionOptions::default(),
            centerlines: CenterlineOptions::default(),
            twins: TwinLimits::default(),
            stream: stream::StreamOptions::default(),
        }
    }
}
struct Inner {
    registry: Arc<SessionRegistry>,
    repository: Arc<dyn DatasetRepository>,
    authenticator: Arc<dyn auth::Authenticator>,
    clock: Arc<dyn Clock>,
    options: ApiOptions,
    requests: Arc<Semaphore>,
    control_requests: Arc<Semaphore>,
    work: Arc<Semaphore>,
    control: Arc<Semaphore>,
    streams: Arc<Semaphore>,
    hub: Arc<stream::Hub>,
    tickets: stream::Tickets,
    openapi: axum::body::Bytes,
    comparisons_enabled: bool,
    exams: Option<Arc<hemo_exams::ExamStore>>,
    closing: AtomicBool,
}
#[derive(Clone)]
pub struct Api(Arc<Inner>);
impl Api {
    pub fn new(
        repository: Arc<dyn DatasetRepository>,
        outbox: Arc<dyn PublicationOutbox>,
        checkpoints: Arc<dyn CheckpointStore>,
        authenticator: Arc<dyn auth::Authenticator>,
        clock: Arc<dyn Clock>,
        options: ApiOptions,
    ) -> hemo_lifecycle::Result<Self> {
        Self::new_inner(
            repository,
            outbox,
            checkpoints,
            authenticator,
            clock,
            options,
            (None, None),
        )
    }

    /// Trusted host configuration for the optional private comparison journal.
    pub fn new_with_comparisons(
        repository: Arc<dyn DatasetRepository>,
        outbox: Arc<dyn PublicationOutbox>,
        checkpoints: Arc<dyn CheckpointStore>,
        authenticator: Arc<dyn auth::Authenticator>,
        clock: Arc<dyn Clock>,
        options: ApiOptions,
        publisher: Arc<hemo_lifecycle::comparison_recovery::ComparisonPublisher>,
    ) -> hemo_lifecycle::Result<Self> {
        Self::new_inner(
            repository,
            outbox,
            checkpoints,
            authenticator,
            clock,
            options,
            (Some(publisher), None),
        )
    }

    /// Trusted host configuration for shared pair and study recovery.
    pub fn new_with_studies(
        repository: Arc<dyn DatasetRepository>,
        outbox: Arc<dyn PublicationOutbox>,
        checkpoints: Arc<dyn CheckpointStore>,
        authenticator: Arc<dyn auth::Authenticator>,
        clock: Arc<dyn Clock>,
        options: ApiOptions,
        publishers: (
            Arc<hemo_lifecycle::comparison_recovery::ComparisonPublisher>,
            Arc<hemo_lifecycle::study_recovery::StudyPublisher>,
        ),
    ) -> hemo_lifecycle::Result<Self> {
        Self::new_inner(
            repository,
            outbox,
            checkpoints,
            authenticator,
            clock,
            options,
            (Some(publishers.0), Some(publishers.1)),
        )
    }

    fn new_inner(
        repository: Arc<dyn DatasetRepository>,
        outbox: Arc<dyn PublicationOutbox>,
        checkpoints: Arc<dyn CheckpointStore>,
        authenticator: Arc<dyn auth::Authenticator>,
        clock: Arc<dyn Clock>,
        options: ApiOptions,
        publishers: (
            Option<Arc<hemo_lifecycle::comparison_recovery::ComparisonPublisher>>,
            Option<Arc<hemo_lifecycle::study_recovery::StudyPublisher>>,
        ),
    ) -> hemo_lifecycle::Result<Self> {
        options.stream.validate()?;
        if !(1..=500_000_000).contains(&options.upload_bytes)
            || !(1..=1_000_000).contains(&options.json_bytes)
            || !(1..=16_000_000).contains(&options.signal_bytes)
            || !(1..=500_000_000).contains(&options.export_bytes)
            || !(1..=1024).contains(&options.request_parallelism)
            || !(1..=64).contains(&options.work_parallelism)
            || !(1..=64).contains(&options.control_parallelism)
            || options.upload_timeout.is_zero()
            || options.upload_timeout > Duration::from_secs(600)
        {
            return Err(Error::InvalidInput("invalid API limits").into());
        }
        let comparisons_enabled = publishers.0.is_some();
        let registry = Arc::new(match publishers {
            (Some(pairs), Some(studies)) => SessionRegistry::new_with_studies(
                repository.clone(),
                outbox,
                checkpoints,
                clock.clone(),
                options.sessions,
                pairs,
                studies,
            )?,
            (Some(publisher), None) => SessionRegistry::new_with_comparisons(
                repository.clone(),
                outbox,
                checkpoints,
                clock.clone(),
                options.sessions,
                publisher,
            )?,
            (None, None) => SessionRegistry::new(
                repository.clone(),
                outbox,
                checkpoints,
                clock.clone(),
                options.sessions,
            )?,
            (None, Some(_)) => {
                return Err(Error::InvalidInput("study pair publisher missing").into());
            }
        });
        let openapi = serde_json::to_vec(&openapi::document(options))
            .map_err(|_| Error::InvalidInput("OpenAPI contract serialization failed"))?
            .into();
        Ok(Self(Arc::new(Inner {
            registry,
            repository,
            authenticator,
            clock,
            options,
            requests: Arc::new(Semaphore::new(options.request_parallelism)),
            control_requests: Arc::new(Semaphore::new(options.request_parallelism)),
            work: Arc::new(Semaphore::new(options.work_parallelism)),
            closing: AtomicBool::new(false),
            control: Arc::new(Semaphore::new(options.control_parallelism)),
            streams: Arc::new(Semaphore::new(options.stream.maximum_connections)),
            hub: Arc::new(stream::Hub::new(options.stream.buffered_frames)),
            tickets: stream::Tickets::new(options.stream.maximum_connections * 4),
            openapi,
            comparisons_enabled,
            exams: None,
        })))
    }
    pub fn router(&self) -> axum::Router {
        transport::router(self.clone())
    }
    /// Install private exam storage during trusted host setup, before cloning.
    pub fn with_exam_store(
        mut self,
        store: Arc<hemo_exams::ExamStore>,
    ) -> hemo_lifecycle::Result<Self> {
        let inner = Arc::get_mut(&mut self.0).ok_or(Error::InvalidInput(
            "configure exam storage before cloning API",
        ))?;
        inner.openapi = serde_json::to_vec(&openapi::document_with_reconstruction_profiles(
            inner.options,
            true,
            store.native_enabled(),
            store.meshing_enabled(),
            store.reconstruction_for_modality("CT"),
            store.reconstruction_for_modality("MR"),
        ))
        .map_err(|_| Error::InvalidInput("OpenAPI contract serialization failed"))?
        .into();
        inner.exams = Some(store);
        Ok(self)
    }
    /// Trusted host interface, never exposed directly as an HTTP capability.
    pub fn registry(&self) -> &Arc<SessionRegistry> {
        &self.0.registry
    }
    fn permit(&self) -> error::Result<OwnedSemaphorePermit> {
        if self.0.closing.load(Ordering::Acquire) {
            return Err(error::ApiError::busy());
        }
        self.0
            .work
            .clone()
            .try_acquire_owned()
            .map_err(|_| error::ApiError::busy())
    }
    fn control_permit(&self) -> error::Result<OwnedSemaphorePermit> {
        if self.0.closing.load(Ordering::Acquire) {
            return Err(error::ApiError::busy());
        }
        self.0
            .control
            .clone()
            .try_acquire_owned()
            .map_err(|_| error::ApiError::busy())
    }
    /// Stop admission, drain admitted workers (including upload holders), then
    /// finalize every session. The host must also stop its listener/reaper.
    pub async fn shutdown(&self) -> hemo_lifecycle::Result<Vec<SessionStatus>> {
        self.0.closing.store(true, Ordering::Release);
        let streams = self
            .0
            .streams
            .clone()
            .acquire_many_owned(self.0.options.stream.maximum_connections as u32)
            .await
            .map_err(|_| hemo_lifecycle::SessionError::Lock)?;
        let permit = self
            .0
            .work
            .clone()
            .acquire_many_owned(self.0.options.work_parallelism as u32)
            .await
            .map_err(|_| hemo_lifecycle::SessionError::Lock)?;
        let control = self
            .0
            .control
            .clone()
            .acquire_many_owned(self.0.options.control_parallelism as u32)
            .await
            .map_err(|_| hemo_lifecycle::SessionError::Lock)?;
        let registry = self.0.registry.clone();
        tokio::task::spawn_blocking(move || {
            let _permit = permit;
            let _control = control;
            let _streams = streams;
            registry.close_all()
        })
        .await
        .map_err(|_| hemo_lifecycle::SessionError::Lock)?
    }
}
async fn blocking<T: Send + 'static>(
    permit: OwnedSemaphorePermit,
    task: impl FnOnce() -> error::Result<T> + Send + 'static,
) -> error::Result<T> {
    // Move the permit into the worker. Disconnecting the HTTP request cannot
    // free capacity while its blocking computation is still running.
    tokio::task::spawn_blocking(move || {
        let _permit = permit;
        task()
    })
    .await
    .map_err(|_| error::ApiError::internal())?
}

#[cfg(test)]
mod tests {
    use super::*;
    #[tokio::test]
    async fn disconnected_worker_keeps_capacity_until_its_actual_completion() {
        let capacity = Arc::new(Semaphore::new(1));
        let permit = capacity.clone().try_acquire_owned().unwrap();
        let (started, wait_started) = tokio::sync::oneshot::channel();
        let (finish, wait_finish) = std::sync::mpsc::channel();
        let request = tokio::spawn(blocking(permit, move || {
            started.send(()).unwrap();
            wait_finish.recv().unwrap();
            Ok(())
        }));
        wait_started.await.unwrap();
        request.abort();
        let _ = request.await;
        assert!(capacity.clone().try_acquire_owned().is_err());
        finish.send(()).unwrap();
        let permit = tokio::time::timeout(Duration::from_secs(2), capacity.acquire_owned())
            .await
            .unwrap()
            .unwrap();
        drop(permit);
    }
}
