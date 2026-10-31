#[allow(dead_code)]
mod common;
use common::{context, twin};
use hemo_dataset::{
    DatasetRepository, FileDataset,
    comparison::{DeidentifiedPair, FilePairJournal, PairJournal, stage_pair_verified},
};
use hemo_lifecycle::{
    comparison_recovery::{ComparisonPublisher, RecoveryStatus},
    projection,
};
use std::{
    io::{BufRead, BufReader, Write},
    process::{Command, Stdio},
    sync::Arc,
};

#[test]
fn coordinator_recovery_child() {
    let Ok(root) = std::env::var("HEART_COORDINATOR_CRASH_DIR") else {
        return;
    };
    let root = std::path::Path::new(&root);
    let journal = FilePairJournal::open(root.join("private")).unwrap();
    let dataset = FileDataset::open(root.join("public")).unwrap();
    let source = twin();
    let pair = DeidentifiedPair::new(
        projection::project(&source, context()).unwrap(),
        projection::project(&source, context()).unwrap(),
    )
    .unwrap();
    stage_pair_verified(&journal, &pair).unwrap();
    hemo_dataset::publish_verified(&dataset, pair.baseline()).unwrap();
    println!("HEART_COORDINATOR_FIRST_CASE_DURABLE");
    std::io::stdout().flush().unwrap();
    let mut line = String::new();
    std::io::stdin().read_line(&mut line).unwrap();
    panic!("parent should kill this process");
}

#[test]
fn coordinator_reopens_after_kill_and_reconciles_partial_pair() {
    let root = tempfile::tempdir().unwrap();
    let mut child = Command::new(std::env::current_exe().unwrap())
        .args(["--exact", "coordinator_recovery_child", "--nocapture"])
        .env("HEART_COORDINATOR_CRASH_DIR", root.path())
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut reader = BufReader::new(child.stdout.take().unwrap());
    let mut line = String::new();
    loop {
        line.clear();
        assert_ne!(
            reader.read_line(&mut line).unwrap(),
            0,
            "child exited before staging"
        );
        if line.contains("HEART_COORDINATOR_FIRST_CASE_DURABLE") {
            break;
        }
    }
    child.kill().unwrap();
    assert!(!child.wait().unwrap().success());
    let journal = Arc::new(FilePairJournal::open(root.path().join("private")).unwrap());
    let dataset = Arc::new(FileDataset::open(root.path().join("public")).unwrap());
    let ids = journal.list(None, 10).unwrap();
    assert_eq!(ids.len(), 1);
    assert_eq!(dataset.list(None, 10).unwrap().len(), 1);
    let manager = ComparisonPublisher::new(journal, dataset.clone()).unwrap();
    assert_eq!(
        manager.status().unwrap(),
        RecoveryStatus::Recovering { after: None }
    );
    let recovered = manager.recover_next(1).unwrap();
    assert_eq!(recovered.len(), 1);
    assert_eq!(recovered[0].pair_id, ids[0]);
    assert!(recovered[0].result.is_ok());
    assert_eq!(manager.status().unwrap(), RecoveryStatus::Ready);
    assert_eq!(dataset.list(None, 10).unwrap().len(), 2);
}
