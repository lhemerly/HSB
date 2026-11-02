//! Local server host; TLS and externally provisioned identities belong at the
//! deployment boundary. No uploaded body, credential or patient value is logged.
use hemo_api::{Api, ApiOptions, auth::StaticTokens};
use hemo_dataset::{DatasetRepository, FileDataset, FileOutbox};
use hemo_lifecycle::{MonotonicClock, OwnerId, SessionState};
use std::{path::PathBuf, sync::Arc, time::Duration};
use uuid::Uuid;

#[tokio::main]
async fn main() {
    if run().await.is_err() {
        eprintln!("hemo-api failed; check private configuration and storage availability");
        std::process::exit(1);
    }
}
async fn run() -> Result<(), Box<dyn std::error::Error>> {
    let arguments: Vec<_> = std::env::args_os().skip(1).collect();
    match arguments.as_slice() {
        [] => {}
        [arg] if arg == "--help" || arg == "-h" => {
            println!(
                "hemo-api [--help | --version | --print-openapi]\n\nStart without arguments to serve the research API and legacy /workbench.\nRequired environment:\n  HEMO_API_TOKEN        private bearer token (at least 32 characters)\n  HEMO_OWNER_ID         owner UUID\nOptional environment:\n  HEMO_DATA_DIRECTORY   private storage (direct host defaults to data/service)\n  HEMO_BIND_ADDRESS    defaults to 127.0.0.1:3000\n  HEMO_EXAM_NATIVE_CONFIG  trusted native runner/solver configuration\n  HEMO_EXAM_MESH_CONFIG    trusted runner/mesher configuration\n  HEMO_EXAM_RECONSTRUCTION_CONFIG  trusted CT model runtime configuration\n  HEMO_EXAM_MR_RECONSTRUCTION_CONFIG  trusted short-axis cine MR runtime configuration\n  HEMO_EXAM_MR_WHOLE_RECONSTRUCTION_CONFIG  trusted 3D whole-heart MR runtime configuration\n\nThe metadata commands do not open storage, read credentials or start a listener.\nNative 3D, pretrained workers and model weights remain separately installed.\nResearch use; no medical acceptance."
            );
            return Ok(());
        }
        [arg] if arg == "--version" => {
            println!("hemo-api {}", env!("CARGO_PKG_VERSION"));
            return Ok(());
        }
        [arg] if arg == "--print-openapi" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&hemo_api::openapi::document(Default::default()))?
            );
            return Ok(());
        }
        _ => {
            return Err(
                std::io::Error::other("use hemo-api --help for supported arguments").into(),
            );
        }
    }
    let token = zeroize::Zeroizing::new(std::env::var("HEMO_API_TOKEN")?);
    let owner = OwnerId::from_uuid(Uuid::parse_str(&std::env::var("HEMO_OWNER_ID")?)?);
    let auth = Arc::new(StaticTokens::new(vec![(token, owner)])?);
    let root = PathBuf::from(
        std::env::var("HEMO_DATA_DIRECTORY").unwrap_or_else(|_| "data/service".into()),
    );
    let repository: Arc<dyn DatasetRepository> = Arc::new(FileDataset::open(root.join("dataset"))?);
    let outbox = Arc::new(FileOutbox::open(root.join("outbox"))?);
    let checkpoints = Arc::new(hemo_dataset::FileCheckpoints::open(
        root.join("checkpoints"),
    )?);
    let flag = std::env::var_os("HEMO_COMPARISON_RECOVERY");
    let comparisons = hemo_lifecycle::comparison_host::configure(
        &root,
        repository.clone(),
        hemo_lifecycle::comparison_host::enabled(flag.as_deref())?,
    )?;
    let study_flag = std::env::var_os("HEMO_STUDY_RECOVERY");
    let studies = hemo_lifecycle::study_host::configure(
        &root,
        comparisons.clone(),
        hemo_lifecycle::comparison_host::enabled(study_flag.as_deref())?,
    )?;
    let clock = Arc::new(MonotonicClock::default());
    let api = match (&comparisons, &studies) {
        (Some(pairs), Some(studies)) => Api::new_with_studies(
            repository,
            outbox,
            checkpoints,
            auth,
            clock,
            ApiOptions::default(),
            (pairs.clone(), studies.clone()),
        )?,
        (Some(publisher), None) => Api::new_with_comparisons(
            repository,
            outbox,
            checkpoints,
            auth,
            clock,
            ApiOptions::default(),
            publisher.clone(),
        )?,
        (None, None) => Api::new(
            repository,
            outbox,
            checkpoints,
            auth,
            clock,
            ApiOptions::default(),
        )?,
        (None, Some(_)) => return Err(std::io::Error::other("study pair publisher missing").into()),
    };
    let exams = hemo_exams::ExamStore::open(root.join("exams"), hemo_exams::Options::default())?;
    let exams = if let Some(path) = std::env::var_os("HEMO_EXAM_NATIVE_CONFIG") {
        exams.with_native_runtime(hemo_exams::solid::NativeRuntime::load(path)?)?
    } else {
        exams
    };
    let exams = if let Some(path) = std::env::var_os("HEMO_EXAM_MESH_CONFIG") {
        exams.with_meshing_runtime(hemo_exams::meshing::MeshingRuntime::load(path)?)?
    } else {
        exams
    };
    let exams = if let Some(path) = std::env::var_os("HEMO_EXAM_RECONSTRUCTION_CONFIG") {
        exams.with_reconstruction_runtime(hemo_exams::reconstruction::Runtime::load(path)?)?
    } else {
        exams
    };
    let exams = if let Some(path) = std::env::var_os("HEMO_EXAM_MR_RECONSTRUCTION_CONFIG") {
        exams.with_reconstruction_runtime(hemo_exams::reconstruction::Runtime::load(path)?)?
    } else {
        exams
    };
    let exams = if let Some(path) = std::env::var_os("HEMO_EXAM_MR_WHOLE_RECONSTRUCTION_CONFIG") {
        exams.with_reconstruction_runtime(hemo_exams::reconstruction::Runtime::load(path)?)?
    } else {
        exams
    };
    let api = api.with_exam_store(Arc::new(exams))?;
    let recovery_api = api.clone();
    let startup_studies = studies.clone();
    tokio::task::spawn_blocking(move || -> hemo_lifecycle::Result<()> {
        let mut after = None;
        loop {
            let page = recovery_api
                .registry()
                .recover_pending(after, 100)
                .map_err(|_| hemo_lifecycle::SessionError::Lock)?;
            if page
                .iter()
                .any(|outcome| outcome.error.is_some() || outcome.cleanup_pending)
            {
                return Err(hemo_lifecycle::SessionError::Lock);
            }
            after = page.last().map(|outcome| outcome.case_id);
            if page.len() < 100 {
                break;
            }
        }
        if let Some(publisher) = comparisons {
            hemo_lifecycle::comparison_host::recover_before_serving(&publisher, 100)
                .map_err(|_| hemo_lifecycle::SessionError::Lock)?;
        }
        if let Some(publisher) = startup_studies {
            hemo_lifecycle::study_host::recover_before_serving(&publisher, 100)
                .map_err(|_| hemo_lifecycle::SessionError::Lock)?;
        }
        Ok(())
    })
    .await??;
    let reaper = api.registry().start_reaper(Duration::from_secs(1))?;
    let address = std::env::var("HEMO_BIND_ADDRESS").unwrap_or_else(|_| "127.0.0.1:3000".into());
    let listener = tokio::net::TcpListener::bind(&address).await?;
    eprintln!(
        "hemo-api listening on {}; retention policy: individual-cases-v1",
        listener.local_addr()?
    );
    let shutdown_api = api.clone();
    let shutdown = async move {
        shutdown_signal().await;
        let mut reported = false;
        loop {
            match shutdown_api.shutdown().await {
                Ok(statuses)
                    if statuses.iter().all(|s| {
                        matches!(
                            s.state,
                            SessionState::Published {
                                cleanup_pending: false,
                                ..
                            }
                        )
                    }) =>
                {
                    break;
                }
                _ => {
                    if !reported {
                        eprintln!(
                            "finalization pending; admission stopped, retaining memory and retrying storage before exit"
                        );
                        reported = true;
                    }
                }
            }
            tokio::time::sleep(Duration::from_secs(1)).await;
        }
    };
    let result = axum::serve(listener, api.router())
        .with_graceful_shutdown(shutdown)
        .await;
    reaper
        .stop()
        .map_err(|_| std::io::Error::other("reaper failed"))?;
    drop(studies);
    result?;
    Ok(())
}
async fn shutdown_signal() {
    #[cfg(unix)]
    {
        if let Ok(mut terminate) =
            tokio::signal::unix::signal(tokio::signal::unix::SignalKind::terminate())
        {
            tokio::select! { _ = tokio::signal::ctrl_c() => {}, _ = terminate.recv() => {} }
            return;
        }
    }
    let _ = tokio::signal::ctrl_c().await;
}
