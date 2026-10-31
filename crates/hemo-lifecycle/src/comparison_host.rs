//! Trusted host setup for optional private comparison-pair recovery.
use crate::comparison_recovery::{ComparisonPublisher, ComparisonPublisherError, RecoveryStatus};
use hemo_dataset::{DatasetRepository, StoreError, comparison::FilePairJournal};
use std::{ffi::OsStr, fs, path::Path, sync::Arc};

/// Parse explicit host configuration. Unknown or non-Unicode values fail closed.
pub fn enabled(value: Option<&OsStr>) -> Result<bool, StoreError> {
    match value {
        None => Ok(false),
        Some(v) if v == "0" => Ok(false),
        Some(v) if v == "1" => Ok(true),
        _ => Err(StoreError::InvalidRecord),
    }
}

/// Configure a private pair journal under `root`. Dataset, outbox and checkpoint
/// directories must already exist. Disabled startup rejects any pre-existing
/// journal path so previously staged records cannot be silently abandoned.
pub fn configure(
    root: &Path,
    repository: Arc<dyn DatasetRepository>,
    enabled: bool,
) -> Result<Option<Arc<ComparisonPublisher>>, StoreError> {
    let path = root.join("comparison-pairs");
    if !enabled {
        return match fs::symlink_metadata(&path) {
            Ok(_) => Err(StoreError::Conflict),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
            Err(e) => Err(e.into()),
        };
    }
    // Check aliases before opening the journal: opening it sweeps abandoned
    // temporary files, which must never occur in a public or checkpoint store.
    let private = match fs::symlink_metadata(&path) {
        Ok(_) => fs::canonicalize(&path)?,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            fs::canonicalize(root)?.join("comparison-pairs")
        }
        Err(e) => return Err(e.into()),
    };
    for name in ["dataset", "outbox", "checkpoints"] {
        let other = fs::canonicalize(root.join(name))?;
        if private.starts_with(&other) || other.starts_with(&private) {
            return Err(StoreError::Conflict);
        }
    }
    // The study directory may already exist when pair recovery starts. Reject
    // an alias before opening the pair journal, whose open performs cleanup.
    let study_path = root.join("comparison-studies");
    match fs::symlink_metadata(&study_path) {
        Ok(_) => {
            let other = fs::canonicalize(&study_path)?;
            if private.starts_with(&other) || other.starts_with(&private) {
                return Err(StoreError::Conflict);
            }
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
        Err(e) => return Err(e.into()),
    }
    let journal = Arc::new(FilePairJournal::open(&path)?);
    if fs::canonicalize(&path)? != private {
        return Err(StoreError::Conflict);
    }
    Ok(Some(Arc::new(ComparisonPublisher::new(
        journal, repository,
    )?)))
}

/// Recover all previously journaled pairs before serving. Each page is bounded;
/// the number of pages depends on journal size. Any failed pair fails startup.
pub fn recover_before_serving(
    publisher: &ComparisonPublisher,
    page_size: usize,
) -> Result<(), ComparisonPublisherError> {
    if !(1..=1000).contains(&page_size) {
        return Err(StoreError::SizeLimit.into());
    }
    loop {
        if publisher.status()? == RecoveryStatus::Ready {
            return Ok(());
        }
        let outcomes = publisher.recover_next(page_size)?;
        let mut progressed = false;
        for outcome in outcomes {
            outcome.result?;
            progressed = true;
        }
        if !progressed && publisher.status()? != RecoveryStatus::Ready {
            return Err(StoreError::InvalidRecord.into());
        }
    }
}
