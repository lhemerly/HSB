#[allow(dead_code)]
mod common;
use common::{context, twin};
use hemo_dataset::{
    DatasetRepository, FileDataset,
    comparison::{DeidentifiedPair, FilePairJournal},
    study::{DeidentifiedStudy, FileStudyJournal, StudyJournal, stage_study_verified},
};
use hemo_lifecycle::{
    comparison_recovery::ComparisonPublisher, projection, study_recovery::StudyPublisher,
};
use std::sync::Arc;

fn pair() -> DeidentifiedPair {
    let source = twin();
    DeidentifiedPair::new(
        projection::project(&source, context()).unwrap(),
        projection::project(&source, context()).unwrap(),
    )
    .unwrap()
}

#[test]
fn study_publisher_crash_child() {
    use std::io::Write;
    let Ok(root) = std::env::var("HEART_STUDY_PUBLISHER_CRASH_DIR") else {
        return;
    };
    let root = std::path::Path::new(&root);
    let studies = FileStudyJournal::open(root.join("studies")).unwrap();
    let pair_journal = Arc::new(FilePairJournal::open(root.join("pairs")).unwrap());
    let dataset = Arc::new(FileDataset::open(root.join("public")).unwrap());
    let pairs = ComparisonPublisher::new(pair_journal, dataset).unwrap();
    let study = DeidentifiedStudy::new(vec![pair(), pair()]).unwrap();
    stage_study_verified(&studies, &study).unwrap();
    pairs.submit(&study.pairs()[0]).unwrap();
    println!("HEART_STUDY_COORDINATOR_PARTIAL");
    std::io::stdout().flush().unwrap();
    let mut line = String::new();
    std::io::stdin().read_line(&mut line).unwrap();
    panic!("parent should terminate this child before releasing stdin");
}

#[test]
fn study_publisher_recovers_after_process_kill() {
    use std::io::{BufRead, BufReader};
    use std::process::{Command, Stdio};
    let root = tempfile::tempdir().unwrap();
    let mut child = Command::new(std::env::current_exe().unwrap())
        .args(["--exact", "study_publisher_crash_child", "--nocapture"])
        .env("HEART_STUDY_PUBLISHER_CRASH_DIR", root.path())
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdout = BufReader::new(child.stdout.take().unwrap());
    let mut line = String::new();
    loop {
        line.clear();
        assert_ne!(
            stdout.read_line(&mut line).unwrap(),
            0,
            "child exited before staging"
        );
        if line.contains("HEART_STUDY_COORDINATOR_PARTIAL") {
            break;
        }
    }
    child.kill().unwrap();
    assert!(!child.wait().unwrap().success());
    let studies = Arc::new(FileStudyJournal::open(root.path().join("studies")).unwrap());
    let pair_journal = Arc::new(FilePairJournal::open(root.path().join("pairs")).unwrap());
    let dataset = Arc::new(FileDataset::open(root.path().join("public")).unwrap());
    assert_eq!(dataset.list(None, 10).unwrap().len(), 2);
    let ids = studies.list(None, 10).unwrap();
    assert_eq!(ids.len(), 1);
    let saved = studies.load(ids[0]).unwrap();
    let pairs = Arc::new(ComparisonPublisher::new(pair_journal, dataset.clone()).unwrap());
    let publisher = StudyPublisher::new(studies, pairs).unwrap();
    let mut observed = Vec::new();
    for _ in 0..10 {
        if publisher.status().unwrap().is_ready() {
            break;
        }
        let batch = publisher.recover_next(1).unwrap();
        assert!(batch.pairs.iter().all(|p| p.result.is_ok()));
        for result in batch.studies {
            observed.push(result.result.unwrap());
        }
    }
    assert!(publisher.status().unwrap().is_ready());
    assert_eq!(observed.len(), 1);
    assert_eq!(observed[0].study.study_id, saved.id());
    for (receipt, pair) in observed[0].pairs.iter().zip(saved.pairs()) {
        assert_eq!(receipt.pair.pair_id, pair.id());
        assert_eq!(receipt.baseline.case_id, pair.baseline().id());
        assert_eq!(receipt.candidate.case_id, pair.candidate().id());
    }
    assert_eq!(dataset.list(None, 10).unwrap().len(), 4);
}
