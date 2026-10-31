#[allow(dead_code)]
mod common;
use common::{context, twin};
use hemo_dataset::{
    DatasetRepository, FileCheckpoints, FileDataset, FileOutbox, StoreError,
    comparison::{DeidentifiedPair, FilePairJournal, stage_pair_verified},
};
use hemo_lifecycle::{comparison_host, comparison_recovery::RecoveryStatus, projection};
use std::{ffi::OsStr, path::Path, sync::Arc};

fn dirs(root: &Path) -> Arc<dyn DatasetRepository> {
    let dataset = Arc::new(FileDataset::open(root.join("dataset")).unwrap());
    FileOutbox::open(root.join("outbox")).unwrap();
    FileCheckpoints::open(root.join("checkpoints")).unwrap();
    dataset
}
#[test]
fn host_configuration_is_opt_in_and_recovers_before_serving() {
    let root = tempfile::tempdir().unwrap();
    let repo = dirs(root.path());
    assert!(!comparison_host::enabled(None).unwrap());
    assert!(!comparison_host::enabled(Some(OsStr::new("0"))).unwrap());
    assert!(comparison_host::enabled(Some(OsStr::new("1"))).unwrap());
    assert!(comparison_host::enabled(Some(OsStr::new("yes"))).is_err());
    assert!(
        comparison_host::configure(root.path(), repo.clone(), false)
            .unwrap()
            .is_none()
    );
    assert!(!root.path().join("comparison-pairs").exists());
    let source = twin();
    let pair = DeidentifiedPair::new(
        projection::project(&source, context()).unwrap(),
        projection::project(&source, context()).unwrap(),
    )
    .unwrap();
    let journal = FilePairJournal::open(root.path().join("comparison-pairs")).unwrap();
    stage_pair_verified(&journal, &pair).unwrap();
    hemo_dataset::publish_verified(repo.as_ref(), pair.baseline()).unwrap();
    drop(journal);
    assert!(matches!(
        comparison_host::configure(root.path(), repo.clone(), false),
        Err(StoreError::Conflict)
    ));
    let publisher = comparison_host::configure(root.path(), repo.clone(), true)
        .unwrap()
        .unwrap();
    assert!(matches!(
        publisher.status().unwrap(),
        RecoveryStatus::Recovering { .. }
    ));
    assert!(comparison_host::recover_before_serving(&publisher, 0).is_err());
    comparison_host::recover_before_serving(&publisher, 1).unwrap();
    assert_eq!(publisher.status().unwrap(), RecoveryStatus::Ready);
    assert_eq!(repo.list(None, 10).unwrap().len(), 2);
    comparison_host::recover_before_serving(&publisher, 1).unwrap();
}
#[cfg(unix)]
#[test]
fn host_rejects_storage_aliases_before_journal_cleanup() {
    use std::os::unix::fs::symlink;
    for storage in ["dataset", "outbox", "checkpoints"] {
        let root = tempfile::tempdir().unwrap();
        let repo = dirs(root.path());
        let sentinel = root
            .path()
            .join(storage)
            .join(format!(".{}.tmp", uuid::Uuid::new_v4()));
        std::fs::write(&sentinel, b"do not remove").unwrap();
        symlink(
            root.path().join(storage),
            root.path().join("comparison-pairs"),
        )
        .unwrap();
        assert!(matches!(
            comparison_host::configure(root.path(), repo, true),
            Err(StoreError::Conflict)
        ));
        assert_eq!(std::fs::read(&sentinel).unwrap(), b"do not remove");
    }
}
#[test]
fn host_recovery_fails_closed_on_invalid_pair() {
    let root = tempfile::tempdir().unwrap();
    let repo = dirs(root.path());
    let source = twin();
    let pair = DeidentifiedPair::new(
        projection::project(&source, context()).unwrap(),
        projection::project(&source, context()).unwrap(),
    )
    .unwrap();
    let journal = FilePairJournal::open(root.path().join("comparison-pairs")).unwrap();
    stage_pair_verified(&journal, &pair).unwrap();
    drop(journal);
    std::fs::write(
        root.path()
            .join("comparison-pairs")
            .join(format!("{}.json", pair.id())),
        b"{}\n",
    )
    .unwrap();
    let publisher = comparison_host::configure(root.path(), repo.clone(), true)
        .unwrap()
        .unwrap();
    assert!(comparison_host::recover_before_serving(&publisher, 10).is_err());
    assert!(matches!(
        publisher.status().unwrap(),
        RecoveryStatus::Recovering { .. }
    ));
    assert!(repo.list(None, 10).unwrap().is_empty());
}
