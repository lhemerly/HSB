#[allow(dead_code)]
mod common;
use common::{context, twin};
use hemo_dataset::{
    DatasetRepository, FileCheckpoints, FileDataset, FileOutbox, StoreError,
    comparison::{DeidentifiedPair, FilePairJournal, publish_pair},
    study::{DeidentifiedStudy, FileStudyJournal, stage_study_verified},
};
use hemo_lifecycle::{comparison_host, projection, study_host};
use std::{path::Path, sync::Arc};

fn dirs(root: &Path) -> Arc<dyn DatasetRepository> {
    let dataset = Arc::new(FileDataset::open(root.join("dataset")).unwrap());
    FileOutbox::open(root.join("outbox")).unwrap();
    FileCheckpoints::open(root.join("checkpoints")).unwrap();
    dataset
}
fn study() -> DeidentifiedStudy {
    let source = twin();
    let pair = || {
        DeidentifiedPair::new(
            projection::project(&source, context()).unwrap(),
            projection::project(&source, context()).unwrap(),
        )
        .unwrap()
    };
    DeidentifiedStudy::new(vec![pair(), pair()]).unwrap()
}

#[test]
fn study_host_requires_opt_in_and_recovers_before_serving() {
    let root = tempfile::tempdir().unwrap();
    let repo = dirs(root.path());
    assert!(
        study_host::configure(root.path(), None, false)
            .unwrap()
            .is_none()
    );
    assert!(matches!(
        study_host::configure(root.path(), None, true),
        Err(StoreError::InvalidRecord)
    ));
    let input = study();
    let studies = FileStudyJournal::open(root.path().join("comparison-studies")).unwrap();
    let pairs = FilePairJournal::open(root.path().join("comparison-pairs")).unwrap();
    stage_study_verified(&studies, &input).unwrap();
    publish_pair(&pairs, repo.as_ref(), &input.pairs()[0]).unwrap();
    drop(studies);
    drop(pairs);
    assert!(matches!(
        study_host::configure(root.path(), None, false),
        Err(StoreError::Conflict)
    ));
    let pairs = comparison_host::configure(root.path(), repo.clone(), true)
        .unwrap()
        .unwrap();
    let publisher = study_host::configure(root.path(), Some(pairs), true)
        .unwrap()
        .unwrap();
    assert!(study_host::recover_before_serving(&publisher, 0).is_err());
    study_host::recover_before_serving(&publisher, 1).unwrap();
    assert!(publisher.status().unwrap().is_ready());
    assert_eq!(repo.list(None, 10).unwrap().len(), 4);
    study_host::recover_before_serving(&publisher, 1).unwrap();
}

#[cfg(unix)]
#[test]
fn study_host_rejects_aliases_before_journal_cleanup() {
    use std::os::unix::fs::symlink;
    for storage in ["dataset", "outbox", "checkpoints", "comparison-pairs"] {
        let root = tempfile::tempdir().unwrap();
        let repo = dirs(root.path());
        let pairs = comparison_host::configure(root.path(), repo, true)
            .unwrap()
            .unwrap();
        let sentinel = root
            .path()
            .join(storage)
            .join(format!(".{}.tmp", uuid::Uuid::new_v4()));
        std::fs::write(&sentinel, b"do not remove").unwrap();
        symlink(
            root.path().join(storage),
            root.path().join("comparison-studies"),
        )
        .unwrap();
        assert!(matches!(
            study_host::configure(root.path(), Some(pairs), true),
            Err(StoreError::Conflict)
        ));
        assert_eq!(std::fs::read(&sentinel).unwrap(), b"do not remove");
    }
}

#[cfg(unix)]
#[test]
fn pair_host_rejects_a_study_alias_before_cleanup() {
    use std::os::unix::fs::symlink;
    let root = tempfile::tempdir().unwrap();
    let repo = dirs(root.path());
    let studies = root.path().join("comparison-studies");
    std::fs::create_dir(&studies).unwrap();
    let sentinel = studies.join(format!(".{}.tmp", uuid::Uuid::new_v4()));
    std::fs::write(&sentinel, b"do not remove").unwrap();
    symlink(&studies, root.path().join("comparison-pairs")).unwrap();
    assert!(matches!(
        comparison_host::configure(root.path(), repo, true),
        Err(StoreError::Conflict)
    ));
    assert_eq!(std::fs::read(&sentinel).unwrap(), b"do not remove");
}

#[test]
fn study_host_fails_closed_on_corrupt_study() {
    let root = tempfile::tempdir().unwrap();
    let repo = dirs(root.path());
    let input = study();
    let journal = FileStudyJournal::open(root.path().join("comparison-studies")).unwrap();
    stage_study_verified(&journal, &input).unwrap();
    drop(journal);
    std::fs::write(
        root.path()
            .join("comparison-studies")
            .join(format!("{}.json", input.id())),
        b"{}\n",
    )
    .unwrap();
    let pairs = comparison_host::configure(root.path(), repo.clone(), true)
        .unwrap()
        .unwrap();
    let publisher = study_host::configure(root.path(), Some(pairs), true)
        .unwrap()
        .unwrap();
    assert!(study_host::recover_before_serving(&publisher, 10).is_err());
    assert!(!publisher.status().unwrap().is_ready());
    assert!(repo.list(None, 10).unwrap().is_empty());
}
