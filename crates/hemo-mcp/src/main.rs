//! Trusted local subprocess host. Stdout is exclusively MCP JSON-RPC.
use hemo_dataset::{DatasetRepository, FileDataset, FileOutbox};
use hemo_lifecycle::{MonotonicClock, OwnerId, SessionOptions, SessionRegistry, SessionState};
use hemo_mcp::{
    service::{Service, ServiceOptions},
    stdio,
};
use std::{path::PathBuf, sync::Arc, time::Duration};
fn main() {
    match handle_arguments() {
        Ok(true) => return,
        Ok(false) => {}
        Err(_) => {
            eprintln!("use hemo-mcp --help for supported arguments");
            std::process::exit(2);
        }
    }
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
/// Metadata must not read private configuration, open stores or start workers.
fn handle_arguments() -> Result<bool, Box<dyn std::error::Error>> {
    let arguments: Vec<_> = std::env::args_os().skip(1).collect();
    match arguments.as_slice() {
        [] => Ok(false),
        [arg] if arg == "--stdio" => Ok(false),
        [arg] if arg == "--help" || arg == "-h" => {
            println!(
                "hemo-mcp [--stdio | --help | --version | --print-catalog]\n\nStart without arguments or with --stdio for the local MCP server.\nThe MCP client launches this process and owns stdin/stdout.\nRequired environment:\n  HEMO_OWNER_ID        stable owner UUID\nOptional environment:\n  HEMO_DATA_DIRECTORY  private storage (defaults to data/mcp-service)\n  HEMO_COMPARISON_RECOVERY  set to 1 to enable managed repair comparisons\n  HEMO_STUDY_RECOVERY       set to 1 alongside comparison recovery for studies\n  HEMO_SEGMENTATION_WORKER   absolute optional offline adapter path\n  HEMO_SEGMENTATION_MODEL    absolute preinstalled model path\n  HEMO_SEGMENTATION_PYTHON   optional absolute Python interpreter for adapter\n  HEMO_TETGEN_BIN           optional TetGen executable path for mesh_heart_volume\n  HEMO_SVMULTIPHYSICS_BIN   optional svMultiPhysics executable path for run_mechanics_simulation\n  HEMO_SVMP_RUNTIME_PREFIX  optional OpenMPI runtime prefix for svMultiPhysics\n  HEMO_SVMP_LIBRARY_DIRS    optional colon-separated library dirs for svMultiPhysics\n\nRun one server per storage root; stores hold exclusive leases.\nNo bearer token or network listener is used by the stdio transport.\nThe 42 tools cover local DICOM preview, twin/circulation, heart geometry, cardiac fiber, 3D mechanics, and synthetic research workflows.\nMCP protocol: 2025-06-18. Remote HTTP/SSE transport is not implemented.\nMetadata commands do not open storage or read private configuration.\nResearch use; no medical acceptance."
            );
            Ok(true)
        }
        [arg] if arg == "--version" => {
            println!("hemo-mcp {}", env!("CARGO_PKG_VERSION"));
            Ok(true)
        }
        [arg] if arg == "--print-catalog" => {
            println!(
                "{}",
                serde_json::to_string_pretty(
                    &serde_json::json!({"tools":hemo_mcp::catalog::tools()})
                )?
            );
            Ok(true)
        }
        _ => Err(std::io::Error::other("unsupported MCP host arguments").into()),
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
        Service::new_with_storage_root(
            registry.clone(),
            owner,
            clock,
            ServiceOptions::default(),
            &root,
        )
        .map_err(|_| std::io::Error::other("invalid service limits or storage"))?,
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
