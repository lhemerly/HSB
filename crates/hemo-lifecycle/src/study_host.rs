//! Trusted host setup for optional private comparison-study recovery.
use crate::{
    comparison_recovery::ComparisonPublisher,
    study_recovery::{StudyOperationError, StudyPublisher, StudyPublisherError},
};
use hemo_dataset::{StoreError, study::FileStudyJournal};
use std::{fs, path::Path, sync::Arc};

/// The study path must be private and separate from every existing store.
/// Disabled startup refuses an existing path so staged studies are not ignored.
pub fn configure(
    root: &Path,
    pairs: Option<Arc<ComparisonPublisher>>,
    enabled: bool,
) -> Result<Option<Arc<StudyPublisher>>, StoreError> {
    let path = root.join("comparison-studies");
    if !enabled {
        return match fs::symlink_metadata(&path) {
            Ok(_) => Err(StoreError::Conflict),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
            Err(e) => Err(e.into()),
        };
    }
    let pairs = pairs.ok_or(StoreError::InvalidRecord)?;
    let private = match fs::symlink_metadata(&path) {
        Ok(_) => fs::canonicalize(&path)?,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            fs::canonicalize(root)?.join("comparison-studies")
        }
        Err(e) => return Err(e.into()),
    };
    for name in ["dataset", "outbox", "checkpoints", "comparison-pairs"] {
        let other = fs::canonicalize(root.join(name))?;
        if private.starts_with(&other) || other.starts_with(&private) {
            return Err(StoreError::Conflict);
        }
    }
    let journal = Arc::new(FileStudyJournal::open(&path)?);
    if fs::canonicalize(&path)? != private {
        return Err(StoreError::Conflict);
    }
    Ok(Some(Arc::new(StudyPublisher::new(journal, pairs)?)))
}

/// Complete all bounded pages before admitting traffic. Any failed record or
/// non-progressing scan fails startup; individual cases may already be visible.
pub fn recover_before_serving(
    publisher: &StudyPublisher,
    page_size: usize,
) -> Result<(), StudyPublisherError> {
    if !(1..=1000).contains(&page_size) {
        return Err(StudyOperationError::Storage(StoreError::SizeLimit).into());
    }
    loop {
        if publisher.status()?.is_ready() {
            return Ok(());
        }
        let batch = publisher.recover_next(page_size)?;
        let progressed = !batch.pairs.is_empty() || !batch.studies.is_empty();
        for result in batch.pairs {
            result.result.map_err(StudyOperationError::Storage)?;
        }
        for result in batch.studies {
            result.result?;
        }
        if !progressed && !publisher.status()?.is_ready() {
            return Err(StudyOperationError::Storage(StoreError::InvalidRecord).into());
        }
    }
}
