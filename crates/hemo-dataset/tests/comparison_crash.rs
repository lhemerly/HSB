use hemo_core::{boundary::CuffMeasurements, *};
use hemo_dataset::{record::*, *};
use uom::si::{length::meter, pressure::pascal, volume_rate::cubic_meter_per_second};

fn fixture() -> ScientificCase {
    ScientificCase {
        origin: DataOrigin::SyntheticFixture,
        cuff: CuffMeasurements::from_clinical(123.4, 81.2, 73.0).unwrap(),
        cardiac_output: VolumeRate::new::<cubic_meter_per_second>(5.12 / 60000.0),
        cardiac_output_origin: ValueOrigin::Estimated,
        branches: vec![BranchMeasurements {
            start_node: 987654321,
            end_node: 123456789,
            length: Length::new::<meter>(0.0312345),
            radii: vec![
                Length::new::<meter>(0.00112345),
                Length::new::<meter>(0.00234567),
            ],
        }],
        interventions: vec![InterventionMeasurements {
            kind: InterventionKind::Stent,
            branch_index: 0,
            start_s: 0.12,
            end_s: 0.69,
            target_radius: Some(Length::new::<meter>(0.0026)),
            stiffness_multiplier: Some(3.2),
        }],
        simulations: vec![SimulationMeasurements {
            solver: SolverKind::Wave1d,
            model_weights_sha256: None,
            hyperemic: false,
            window: Some(ObservationWindow {
                start_time: Time::new::<uom::si::time::second>(0.0),
                duration: Time::new::<uom::si::time::second>(1.0),
                samples: 101,
            }),
            mean_flow_location: MeanFlowLocation::Inlet,
            branch_results: vec![BranchResult {
                branch_index: 0,
                mean_inlet_pressure: pressure_from_mmhg(100.0),
                mean_outlet_pressure: pressure_from_mmhg(92.0),
                mean_flow: VolumeRate::new::<cubic_meter_per_second>(2.34e-6),
                peak_wss: Some(Pressure::new::<pascal>(4.2)),
                time_averaged_wss: Some(Pressure::new::<pascal>(2.3)),
                oscillatory_shear_index: Some(0.123),
            }],
        }],
    }
}

#[test]
fn study_journal_crash_child() {
    use hemo_dataset::{comparison::*, study::*};
    use std::io::Write;
    let Ok(root) = std::env::var("HEART_STUDY_CRASH_TEST_DIR") else {
        return;
    };
    let root = std::path::Path::new(&root);
    let studies = FileStudyJournal::open(root.join("studies")).unwrap();
    let pairs = FilePairJournal::open(root.join("pairs")).unwrap();
    let dataset = FileDataset::open(root.join("public")).unwrap();
    let new_pair = || {
        DeidentifiedPair::new(
            StructuredDeidentifier.deidentify(&fixture()).unwrap(),
            StructuredDeidentifier.deidentify(&fixture()).unwrap(),
        )
        .unwrap()
    };
    let study = DeidentifiedStudy::new(vec![new_pair(), new_pair()]).unwrap();
    stage_study_verified(&studies, &study).unwrap();
    publish_pair(&pairs, &dataset, &study.pairs()[0]).unwrap();
    println!("HEART_STUDY_STAGED_AND_FIRST_PAIR_PUBLISHED");
    std::io::stdout().flush().unwrap();
    let mut line = String::new();
    std::io::stdin().read_line(&mut line).unwrap();
    panic!("parent should terminate this child before releasing stdin");
}

#[test]
fn study_journal_recovers_after_process_kill_between_pairs() {
    use hemo_dataset::{comparison::*, study::*};
    use std::io::{BufRead, BufReader};
    use std::process::{Command, Stdio};
    let root = tempfile::tempdir().unwrap();
    let mut child = Command::new(std::env::current_exe().unwrap())
        .args(["--exact", "study_journal_crash_child", "--nocapture"])
        .env("HEART_STUDY_CRASH_TEST_DIR", root.path())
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
        if line.contains("HEART_STUDY_STAGED_AND_FIRST_PAIR_PUBLISHED") {
            break;
        }
    }
    child.kill().unwrap();
    assert!(!child.wait().unwrap().success());
    let studies = FileStudyJournal::open(root.path().join("studies")).unwrap();
    let pairs = FilePairJournal::open(root.path().join("pairs")).unwrap();
    let dataset = FileDataset::open(root.path().join("public")).unwrap();
    let ids = studies.list(None, 10).unwrap();
    assert_eq!(ids.len(), 1);
    assert_eq!(dataset.list(None, 10).unwrap().len(), 2);
    let stored = studies.load(ids[0]).unwrap();
    let receipt = recover_study(&studies, &pairs, &dataset, ids[0]).unwrap();
    assert_eq!(receipt.pairs.len(), 2);
    for (pair, saved) in receipt.pairs.iter().zip(stored.pairs()) {
        assert_eq!(pair.pair.pair_id, saved.id());
        assert_eq!(pair.baseline.case_id, saved.baseline().id());
        assert_eq!(pair.candidate.case_id, saved.candidate().id());
    }
    assert_eq!(dataset.list(None, 10).unwrap().len(), 4);
    assert_eq!(
        recover_study(&studies, &pairs, &dataset, ids[0]).unwrap(),
        receipt
    );
}

#[test]
fn pair_journal_crash_child() {
    use hemo_dataset::comparison::*;
    use std::io::Write;
    let Ok(root) = std::env::var("HEART_PAIR_CRASH_TEST_DIR") else {
        return;
    };
    let root = std::path::Path::new(&root);
    let journal = FilePairJournal::open(root.join("private")).unwrap();
    let dataset = FileDataset::open(root.join("public")).unwrap();
    let pair = DeidentifiedPair::new(
        StructuredDeidentifier.deidentify(&fixture()).unwrap(),
        StructuredDeidentifier.deidentify(&fixture()).unwrap(),
    )
    .unwrap();
    stage_pair_verified(&journal, &pair).unwrap();
    publish_verified(&dataset, pair.baseline()).unwrap();
    println!("HEART_PAIR_STAGED_AND_FIRST_PUBLISHED");
    std::io::stdout().flush().unwrap();
    let mut line = String::new();
    std::io::stdin().read_line(&mut line).unwrap();
    panic!("parent should terminate this child before releasing stdin");
}

#[test]
fn pair_journal_recovers_after_process_is_killed_between_publications() {
    use hemo_dataset::comparison::*;
    use std::io::{BufRead, BufReader};
    use std::process::{Command, Stdio};
    let root = tempfile::tempdir().unwrap();
    let mut child = Command::new(std::env::current_exe().unwrap())
        .args(["--exact", "pair_journal_crash_child", "--nocapture"])
        .env("HEART_PAIR_CRASH_TEST_DIR", root.path())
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
        if line.contains("HEART_PAIR_STAGED_AND_FIRST_PUBLISHED") {
            break;
        }
    }
    child.kill().unwrap();
    let status = child.wait().unwrap();
    assert!(!status.success());
    let journal = FilePairJournal::open(root.path().join("private")).unwrap();
    let dataset = FileDataset::open(root.path().join("public")).unwrap();
    let ids = journal.list(None, 10).unwrap();
    assert_eq!(ids.len(), 1);
    assert_eq!(dataset.list(None, 10).unwrap().len(), 1);
    let stored = journal.load(ids[0]).unwrap();
    let receipt = recover_pair(&journal, &dataset, ids[0]).unwrap();
    assert_eq!(receipt.baseline.case_id, stored.baseline().id());
    assert_eq!(receipt.candidate.case_id, stored.candidate().id());
    assert_eq!(dataset.list(None, 10).unwrap().len(), 2);
    assert_eq!(recover_pair(&journal, &dataset, ids[0]).unwrap(), receipt);
}
