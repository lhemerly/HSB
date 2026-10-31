//! Trusted local subprocess host. Stdout is exclusively MCP JSON-RPC.
use hemo_dataset::{DatasetRepository, FileDataset, FileOutbox};
use hemo_lifecycle::{MonotonicClock, OwnerId, SessionOptions, SessionRegistry, SessionState};
use hemo_mcp::{
    service::{Service, ServiceOptions},
    stdio,
};
use std::{path::PathBuf, sync::Arc, time::Duration};
fn main() {
    let runtime = tokio::runtime::Builder::new_multi_thread()
        .enable_all()
        .build()
        .expect("runtime");
    let result = runtime.block_on(run());
    // Tokio's stdin reader can remain blocked in a host read after SIGTERM.
    // All scientific workers/finalization have already been drained by run().
    runtime.shutdown_timeout(Duration::from_secs(1));
    if result.is_err() {
        eprintln!("hemo-mcp failed; check private configuration or transport/storage availability");
        std::process::exit(1);
    }
}
async fn run() -> Result<(), Box<dyn std::error::Error>> {
    let owner = OwnerId::from_uuid(uuid::Uuid::parse_str(&std::env::var("HEMO_OWNER_ID")?)?);
    let root = PathBuf::from(
        std::env::var("HEMO_DATA_DIRECTORY").unwrap_or_else(|_| "data/mcp-service".into()),
    );
    let clock = Arc::new(MonotonicClock::default());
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
    let registry = Arc::new(match (&comparisons, &studies) {
        (Some(pairs), Some(studies)) => SessionRegistry::new_with_studies(
            repository,
            outbox,
            checkpoints,
            clock.clone(),
            SessionOptions::default(),
            pairs.clone(),
            studies.clone(),
        )?,
        (Some(publisher), None) => SessionRegistry::new_with_comparisons(
            repository,
            outbox,
            checkpoints,
            clock.clone(),
            SessionOptions::default(),
            publisher.clone(),
        )?,
        (None, None) => SessionRegistry::new(
            repository,
            outbox,
            checkpoints,
            clock.clone(),
            SessionOptions::default(),
        )?,
        (None, Some(_)) => return Err(std::io::Error::other("study pair publisher missing").into()),
    });
    let recovering = registry.clone();
    let startup_studies = studies.clone();
    tokio::task::spawn_blocking(move || -> hemo_lifecycle::Result<()> {
        let mut after = None;
        loop {
            let page = recovering
                .recover_pending(after, 100)
                .map_err(|_| hemo_lifecycle::SessionError::Lock)?;
            if page.iter().any(|r| r.error.is_some() || r.cleanup_pending) {
                return Err(hemo_lifecycle::SessionError::Lock);
            }
            after = page.last().map(|r| r.case_id);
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
    let reaper = registry.start_reaper(Duration::from_secs(1))?;
    let service = Arc::new(
        Service::new(registry.clone(), owner, clock, ServiceOptions::default())
            .map_err(|_| std::io::Error::other("invalid service limits"))?,
    );
    let result = stdio::serve(
        tokio::io::stdin(),
        tokio::io::stdout(),
        service,
        stdio::Options::default(),
        shutdown_signal(),
    )
    .await;
    let mut reported = false;
    loop {
        let closing = registry.clone();
        let statuses = tokio::task::spawn_blocking(move || closing.close_all()).await?;
        if statuses.is_ok_and(|values| {
            values.iter().all(|s| {
                matches!(
                    s.state,
                    SessionState::Published {
                        cleanup_pending: false,
                        ..
                    }
                )
            })
        }) {
            break;
        }
        if !reported {
            eprintln!(
                "scientific finalization pending; retaining memory and retrying storage before exit"
            );
            reported = true;
        }
        tokio::time::sleep(Duration::from_secs(1)).await;
    }
    reaper
        .stop()
        .map_err(|_| std::io::Error::other("reaper failed"))?;
    drop(studies);
    result?;
    Ok(())
}
async fn shutdown_signal() {
    #[cfg(unix)]
    if let Ok(mut terminate) =
        tokio::signal::unix::signal(tokio::signal::unix::SignalKind::terminate())
    {
        tokio::select! {_ = tokio::signal::ctrl_c()=>{},_ = terminate.recv()=>{}}
        return;
    }
    let _ = tokio::signal::ctrl_c().await;
}
