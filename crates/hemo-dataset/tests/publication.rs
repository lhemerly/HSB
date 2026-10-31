use hemo_core::{boundary::CuffMeasurements, *};
use hemo_dataset::{policy::*, record::*, *};
use serde_json::Value;
use std::sync::Arc;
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
fn retains_individual_scientific_fields_without_source_references() {
    let case = StructuredDeidentifier.deidentify(&fixture()).unwrap();
    let value = serde_json::to_value(&case).unwrap();
    let text = value.to_string();
    for excluded in [
        "987654321",
        "123456789",
        "0.0312345",
        "0.00112345",
        "0.00234567",
    ] {
        assert!(!text.contains(excluded));
    }
    let keys: Vec<_> = value
        .as_object()
        .unwrap()
        .keys()
        .map(String::as_str)
        .collect();
    assert_eq!(
        keys,
        vec![
            "case_id",
            "engine_version",
            "inputs",
            "interventions",
            "origin",
            "policy_version",
            "schema_version",
            "simulations",
            "vessels"
        ]
    );
    assert_eq!(value["origin"], "synthetic_fixture");
    assert_eq!(value["inputs"]["systolic_mmhg"], 125);
    assert_eq!(value["inputs"]["heart_rate_bpm"], 75);
    assert_eq!(value["inputs"]["cardiac_output_l_min"], 5.0);
    assert_eq!(value["vessels"][0]["start_junction"], 0);
    assert_eq!(value["vessels"][0]["end_junction"], 1);
    assert_eq!(value["vessels"][0]["length_mm"], 32);
    assert_eq!(
        value["vessels"][0]["radius_profile_um"]
            .as_array()
            .unwrap()
            .len(),
        16
    );
    assert_eq!(value["interventions"][0]["start_percent"], 10);
    assert_eq!(value["interventions"][0]["end_percent"], 70);
    assert_eq!(value["simulations"][0]["hyperemic"], false);
    assert_eq!(
        value["simulations"][0]["branch_results"][0]["mean_flow_ml_s"],
        2.5
    );
    assert_ne!(
        case.id(),
        StructuredDeidentifier.deidentify(&fixture()).unwrap().id()
    );
}

#[test]
fn refuses_invalid_science_and_unproven_neural_provenance() {
    let mut source = fixture();
    source.simulations[0].solver = SolverKind::Neural3d;
    assert!(StructuredDeidentifier.deidentify(&source).is_err());
    source.simulations[0].model_weights_sha256 = Some([7; 32]);
    assert!(StructuredDeidentifier.deidentify(&source).is_ok());
    source.simulations[0].branch_results[0].oscillatory_shear_index = Some(0.8);
    assert!(StructuredDeidentifier.deidentify(&source).is_err());
    source.simulations.clear();
    source.branches[0].radii[0].value = f64::NAN;
    assert!(StructuredDeidentifier.deidentify(&source).is_err());
}

#[test]
fn repository_survives_restart_and_identical_retries() {
    let dir = tempfile::tempdir().unwrap();
    let case = StructuredDeidentifier.deidentify(&fixture()).unwrap();
    let receipt = FileDataset::open(dir.path()).unwrap().put(&case).unwrap();
    let store = FileDataset::open(dir.path()).unwrap();
    assert_eq!(receipt, store.put(&case).unwrap());
    assert_eq!(store.list(None, 100).unwrap(), vec![case.id()]);
    let bytes = store.get_json(case.id()).unwrap();
    assert_eq!(bytes, serde_json::to_vec(&case).unwrap());
    assert_eq!(receipt.bytes, bytes.len());
    assert_eq!(receipt.sha256.len(), 64);
    let public: Value = serde_json::from_slice(&bytes).unwrap();
    assert_eq!(public["policy_version"], POLICY_VERSION);
}

#[test]
fn concurrent_publication_is_atomic_and_idempotent() {
    let dir = tempfile::tempdir().unwrap();
    let store = Arc::new(FileDataset::open(dir.path()).unwrap());
    let case = Arc::new(StructuredDeidentifier.deidentify(&fixture()).unwrap());
    let workers: Vec<_> = (0..8)
        .map(|_| {
            let store = store.clone();
            let case = case.clone();
            std::thread::spawn(move || store.put(&case).unwrap())
        })
        .collect();
    for worker in workers {
        assert_eq!(worker.join().unwrap().case_id, case.id());
    }
    assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1);
    assert_eq!(
        store.get_json(case.id()).unwrap(),
        serde_json::to_vec(case.as_ref()).unwrap()
    );
    // An existing immutable record must never be overwritten, even after a
    // crash or operator corruption. A caller can reconcile by case ID/hash.
    std::fs::write(dir.path().join(format!("{}.json", case.id())), b"{}").unwrap();
    assert!(matches!(store.put(&case), Err(StoreError::Conflict)));
}

#[test]
fn policy_is_explicit_and_schema_has_no_extension_escape_hatch() {
    assert!(check_acknowledgment("zero-retention").is_err());
    assert!(check_acknowledgment(POLICY_VERSION).is_ok());
    let policy = current_policy();
    assert!(policy.disclosure.contains("individual cases"));
    assert!(!policy.raw_input_retained);
    let schema = serde_json::to_value(hemo_dataset::json_schema()).unwrap();
    assert_eq!(schema["additionalProperties"], false);
    for definition in schema["$defs"].as_object().unwrap().values() {
        if definition["type"] == "object" {
            assert_eq!(definition["additionalProperties"], false);
        }
    }
}

#[test]
fn outbox_recovery_validates_exact_generalized_schema_before_republication() {
    let d = tempfile::tempdir().unwrap();
    let case = StructuredDeidentifier.deidentify(&fixture()).unwrap();
    let outbox = FileOutbox::open(d.path()).unwrap();
    let initial = stage_verified(&outbox, &case).unwrap();
    let restarted = FileOutbox::open(d.path()).unwrap();
    assert_eq!(restarted.list(None, 100).unwrap(), vec![case.id()]);
    let recovered = restarted.load(case.id()).unwrap();
    assert_eq!(
        serde_json::to_vec(&case).unwrap(),
        serde_json::to_vec(&recovered).unwrap()
    );
    assert_eq!(stage_verified(&restarted, &recovered).unwrap(), initial);
    let valid = serde_json::to_value(&case).unwrap();
    let path = d.path().join(format!("{}.json", case.id()));
    for change in [0, 1, 2, 3, 4, 5] {
        let mut value = valid.clone();
        match change {
            0 => value["patient_name"] = "must never recover this".into(),
            1 => value["vessels"][0]["radius_profile_um"][0] = 1234.into(),
            2 => value["engine_version"] = "private-name".into(),
            3 => value["case_id"] = uuid::Uuid::new_v4().to_string().into(),
            4 => value["simulations"][0]["window"]["duration_ms"] = 1.into(),
            _ => value["inputs"]["cardiac_output_l_min"] = (5.0 + 1e-12).into(),
        }
        std::fs::write(&path, serde_json::to_vec(&value).unwrap()).unwrap();
        assert!(matches!(
            restarted.load(case.id()),
            Err(StoreError::InvalidRecord)
        ));
    }
    std::fs::write(&path, serde_json::to_vec(&case).unwrap()).unwrap();
    restarted.complete(case.id()).unwrap();
    restarted.complete(case.id()).unwrap();
    assert!(restarted.list(None, 100).unwrap().is_empty());
}

#[test]
fn observation_windows_are_generalized_and_invalid_windows_are_rejected() {
    let mut source = fixture();
    source.simulations[0].window = Some(ObservationWindow {
        start_time: Time::new::<uom::si::time::second>(1.23456),
        duration: Time::new::<uom::si::time::second>(0.56789),
        samples: 51,
    });
    let case = StructuredDeidentifier.deidentify(&source).unwrap();
    let window = case.simulations()[0].window.as_ref().unwrap();
    assert_eq!(window.start_time_ms, 1230);
    assert_eq!(window.duration_ms, 570);
    source.simulations[0]
        .window
        .as_mut()
        .unwrap()
        .duration
        .value = -1.0;
    assert!(StructuredDeidentifier.deidentify(&source).is_err());
}

#[test]
fn dataset_pagination_preserves_sorted_cursor_order() {
    let d = tempfile::tempdir().unwrap();
    let store = FileDataset::open(d.path()).unwrap();
    let mut ids = Vec::new();
    for _ in 0..13 {
        let case = StructuredDeidentifier.deidentify(&fixture()).unwrap();
        ids.push(case.id());
        store.put(&case).unwrap();
    }
    ids.sort();
    let mut actual = Vec::new();
    let mut cursor = None;
    loop {
        let page = store.list(cursor, 3).unwrap();
        if page.is_empty() {
            break;
        }
        cursor = page.last().copied();
        actual.extend(page);
    }
    assert_eq!(actual, ids);
}

#[test]
fn every_published_fraction_grid_value_survives_strict_outbox_recovery() {
    let d = tempfile::tempdir().unwrap();
    let outbox = FileOutbox::open(d.path()).unwrap();
    for i in 0..=40 {
        let mut source = fixture();
        let result = &mut source.simulations[0].branch_results[0];
        result.mean_outlet_pressure = pressure_from_mmhg(100.0 * i as f64 / 20.0);
        result.oscillatory_shear_index = Some((i % 11) as f64 / 20.0);
        let case = StructuredDeidentifier.deidentify(&source).unwrap();
        stage_verified(&outbox, &case).unwrap_or_else(|error| panic!("fraction grid {i}: {error}"));
        assert_eq!(
            serde_json::to_vec(&case).unwrap(),
            serde_json::to_vec(&outbox.load(case.id()).unwrap()).unwrap()
        );
    }
}

#[test]
fn checkpoints_compare_receipts_preserve_identity_and_resync_identical_retries() {
    let d = tempfile::tempdir().unwrap();
    let store = FileCheckpoints::open(d.path()).unwrap();
    assert!(matches!(
        FileCheckpoints::open(d.path()),
        Err(StoreError::Busy)
    ));
    let first = Checkpoint::new(StructuredDeidentifier.deidentify(&fixture()).unwrap());
    let r0 = checkpoint_verified(&store, &first, None).unwrap();
    let mut input = fixture();
    input.cuff = CuffMeasurements::from_clinical(140.0, 90.0, 80.0).unwrap();
    let next = first
        .next(StructuredDeidentifier.deidentify(&input).unwrap())
        .unwrap();
    assert_eq!(next.case().id(), first.case().id());
    let r1 = checkpoint_verified(&store, &next, Some(&r0)).unwrap();
    assert_eq!(r1.sequence, 1);
    assert_ne!(r0.case.sha256, r1.case.sha256);
    assert_eq!(checkpoint_verified(&store, &next, Some(&r0)).unwrap(), r1);
    assert!(matches!(
        store.save(&first, None),
        Err(StoreError::Conflict)
    ));
    let third = next
        .next(StructuredDeidentifier.deidentify(&fixture()).unwrap())
        .unwrap();
    assert!(matches!(
        store.save(&third, Some(&r0)),
        Err(StoreError::Conflict)
    ));
    drop(store);
    let store = FileCheckpoints::open(d.path()).unwrap();
    assert_eq!(
        store.load(first.case().id()).unwrap().receipt().unwrap(),
        r1
    );
    store.complete(first.case().id()).unwrap();
    store.complete(first.case().id()).unwrap();
    assert!(store.list(None, 100).unwrap().is_empty());
}

#[test]
fn concurrent_checkpoint_successors_cannot_overwrite_one_another() {
    let d = tempfile::tempdir().unwrap();
    let store = Arc::new(FileCheckpoints::open(d.path()).unwrap());
    let first = Checkpoint::new(StructuredDeidentifier.deidentify(&fixture()).unwrap());
    let initial = checkpoint_verified(store.as_ref(), &first, None).unwrap();
    let ready = Arc::new(std::sync::Barrier::new(3));
    let mut tasks = Vec::new();
    for systolic in [140.0, 180.0] {
        let mut input = fixture();
        input.cuff = CuffMeasurements::from_clinical(systolic, 90.0, 80.0).unwrap();
        let next = first
            .next(StructuredDeidentifier.deidentify(&input).unwrap())
            .unwrap();
        let (store, initial, ready) = (store.clone(), initial.clone(), ready.clone());
        tasks.push(std::thread::spawn(move || {
            ready.wait();
            checkpoint_verified(store.as_ref(), &next, Some(&initial))
        }));
    }
    ready.wait();
    let results: Vec<_> = tasks.into_iter().map(|t| t.join().unwrap()).collect();
    assert_eq!(results.iter().filter(|r| r.is_ok()).count(), 1);
    assert_eq!(
        results
            .iter()
            .filter(|r| matches!(r, Err(StoreError::Conflict)))
            .count(),
        1
    );
    assert_eq!(
        store.load(first.case().id()).unwrap().receipt().unwrap(),
        results.into_iter().find_map(|r| r.ok()).unwrap()
    );
}

#[test]
fn checkpoint_recovery_rejects_extra_fields_duplicate_keys_and_unquantized_values() {
    let d = tempfile::tempdir().unwrap();
    let first = Checkpoint::new(StructuredDeidentifier.deidentify(&fixture()).unwrap());
    let path = d.path().join(format!("{}.json", first.case().id()));
    let valid = serde_json::to_value(&first).unwrap();
    let store = FileCheckpoints::open(d.path()).unwrap();
    let mut bad = valid.clone();
    bad["patient_name"] = serde_json::json!("forbidden");
    let mut nested = valid.clone();
    nested["case"]["source_coordinates"] = serde_json::json!([1, 2, 3]);
    let mut precision = valid.clone();
    precision["case"]["inputs"]["cardiac_output_l_min"] = serde_json::json!(5.123);
    for value in [bad, nested, precision] {
        std::fs::write(&path, value.to_string()).unwrap();
        assert!(matches!(
            store.load(first.case().id()),
            Err(StoreError::InvalidRecord)
        ));
    }
    let duplicate = valid.to_string().replace(
        "\"engine_version\":",
        "\"engine_version\":\"forbidden\",\"engine_version\":",
    );
    std::fs::write(&path, duplicate).unwrap();
    assert!(matches!(
        store.load(first.case().id()),
        Err(StoreError::InvalidRecord)
    ));
    assert!(path.exists());
    drop(store);
    let orphan = d.path().join(format!(".{}.tmp", uuid::Uuid::new_v4()));
    std::fs::write(&orphan, b"partial de-identified write").unwrap();
    let store = FileCheckpoints::open(d.path()).unwrap();
    assert!(!orphan.exists());
    assert!(path.exists());
    assert!(matches!(
        store.load(first.case().id()),
        Err(StoreError::InvalidRecord)
    ));
}

#[test]
fn public_case_reads_validate_shape_identity_and_size_without_rewriting_bytes() {
    let dir = tempfile::tempdir().unwrap();
    let store = FileDataset::open(dir.path()).unwrap();
    let case = StructuredDeidentifier.deidentify(&fixture()).unwrap();
    let original = serde_json::to_vec(&case).unwrap();
    store.put(&case).unwrap();
    assert_eq!(store.get_json(case.id()).unwrap(), original);
    let valid: Value = serde_json::from_slice(&original).unwrap();
    let pretty = serde_json::to_vec_pretty(&valid).unwrap();
    let path = dir.path().join(format!("{}.json", case.id()));
    std::fs::write(&path, &pretty).unwrap();
    assert_eq!(store.get_json(case.id()).unwrap(), pretty);
    assert!(matches!(store.put(&case), Err(StoreError::Conflict)));
    let mut extra = valid.clone();
    extra["patient_name"] = "PRIVATE-SENTINEL".into();
    let mut wrong_id = valid.clone();
    wrong_id["case_id"] = uuid::Uuid::new_v4().to_string().into();
    let mut unrounded = valid.clone();
    unrounded["inputs"]["cardiac_output_l_min"] = 5.123.into();
    let mut wrong_schema = valid.clone();
    wrong_schema["schema_version"] = 1.into();
    let duplicate = String::from_utf8(original.clone()).unwrap().replace(
        "\"engine_version\":",
        "\"engine_version\":\"9.9.9\",\"engine_version\":",
    );
    let mut invalid = vec![b"not-json".to_vec(), duplicate.into_bytes()];
    invalid.extend(
        [extra, wrong_id, unrounded, wrong_schema]
            .iter()
            .map(|v| serde_json::to_vec(v).unwrap()),
    );
    for bytes in invalid {
        std::fs::write(&path, &bytes).unwrap();
        assert!(matches!(
            store.get_json(case.id()),
            Err(StoreError::InvalidRecord)
        ));
        assert!(matches!(
            validate_public_json(case.id(), &bytes),
            Err(StoreError::InvalidRecord)
        ));
        assert_eq!(std::fs::read(&path).unwrap(), bytes);
    }
    let oversized = vec![b' '; 16 * 1024 * 1024 + 1];
    assert!(matches!(
        validate_public_json(case.id(), &oversized),
        Err(StoreError::SizeLimit)
    ));
    std::fs::write(&path, &oversized).unwrap();
    assert!(matches!(
        store.get_json(case.id()),
        Err(StoreError::SizeLimit)
    ));
    std::fs::write(&path, &original).unwrap();
    assert_eq!(store.get_json(case.id()).unwrap(), original);
}

#[test]
fn open_existing_never_creates_missing_dataset() {
    let temp = tempfile::tempdir().unwrap();
    let absent = temp.path().join("missing").join("dataset");
    assert!(FileDataset::open_existing(&absent).is_err());
    assert!(!absent.exists());
    let regular = temp.path().join("file");
    std::fs::write(&regular, b"x").unwrap();
    assert!(matches!(
        FileDataset::open_existing(&regular),
        Err(StoreError::InvalidRecord)
    ));
    assert!(FileDataset::open_existing(temp.path()).is_ok());
}

#[test]
fn study_recovers_from_uncertain_pair_staging() {
    use hemo_dataset::{comparison::*, study::*};
    use std::sync::atomic::{AtomicBool, Ordering};
    struct FaultPairJournal {
        inner: FilePairJournal,
        id: uuid::Uuid,
        fail: AtomicBool,
        after_write: bool,
    }
    impl PairJournal for FaultPairJournal {
        fn claim_coordinator(&self) -> std::result::Result<PairJournalLease, StoreError> {
            self.inner.claim_coordinator()
        }
        fn stage(&self, pair: &DeidentifiedPair) -> std::result::Result<PairReceipt, StoreError> {
            if pair.id() == self.id && self.fail.swap(false, Ordering::SeqCst) {
                if self.after_write {
                    self.inner.stage(pair)?;
                }
                return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
            }
            self.inner.stage(pair)
        }
        fn load(&self, id: uuid::Uuid) -> std::result::Result<DeidentifiedPair, StoreError> {
            self.inner.load(id)
        }
        fn list(
            &self,
            after: Option<uuid::Uuid>,
            limit: usize,
        ) -> std::result::Result<Vec<uuid::Uuid>, StoreError> {
            self.inner.list(after, limit)
        }
    }
    for failure_index in 0..2 {
        for after_write in [false, true] {
            let root = tempfile::tempdir().unwrap();
            let new_pair = || {
                DeidentifiedPair::new(
                    StructuredDeidentifier.deidentify(&fixture()).unwrap(),
                    StructuredDeidentifier.deidentify(&fixture()).unwrap(),
                )
                .unwrap()
            };
            let study = DeidentifiedStudy::new(vec![new_pair(), new_pair()]).unwrap();
            let studies = FileStudyJournal::open(root.path().join("studies")).unwrap();
            let pairs = FaultPairJournal {
                inner: FilePairJournal::open(root.path().join("pairs")).unwrap(),
                id: study.pairs()[failure_index].id(),
                fail: AtomicBool::new(true),
                after_write,
            };
            let dataset = FileDataset::open(root.path().join("public")).unwrap();
            assert!(matches!(
                publish_study(&studies, &pairs, &dataset, &study),
                Err(StoreError::Io(_))
            ));
            assert_eq!(studies.list(None, 10).unwrap(), vec![study.id()]);
            assert_eq!(dataset.list(None, 10).unwrap().len(), 2 * failure_index);
            let receipt = recover_study(&studies, &pairs, &dataset, study.id()).unwrap();
            assert_eq!(receipt.pairs.len(), 2);
            assert_eq!(dataset.list(None, 10).unwrap().len(), 4);
            assert_eq!(
                recover_study(&studies, &pairs, &dataset, study.id()).unwrap(),
                receipt
            );
        }
    }
}

#[test]
fn study_recovers_after_staging_acknowledgment_is_lost() {
    use hemo_dataset::{comparison::*, study::*};
    use std::sync::atomic::{AtomicBool, Ordering};
    struct FaultStudyJournal {
        inner: FileStudyJournal,
        fail: AtomicBool,
    }
    impl StudyJournal for FaultStudyJournal {
        fn claim_coordinator(&self) -> std::result::Result<PairJournalLease, StoreError> {
            self.inner.claim_coordinator()
        }
        fn stage(
            &self,
            study: &DeidentifiedStudy,
        ) -> std::result::Result<StudyReceipt, StoreError> {
            let receipt = self.inner.stage(study)?;
            if self.fail.swap(false, Ordering::SeqCst) {
                return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
            }
            Ok(receipt)
        }
        fn load(&self, id: uuid::Uuid) -> std::result::Result<DeidentifiedStudy, StoreError> {
            self.inner.load(id)
        }
        fn list(
            &self,
            after: Option<uuid::Uuid>,
            limit: usize,
        ) -> std::result::Result<Vec<uuid::Uuid>, StoreError> {
            self.inner.list(after, limit)
        }
    }
    let root = tempfile::tempdir().unwrap();
    let pair = DeidentifiedPair::new(
        StructuredDeidentifier.deidentify(&fixture()).unwrap(),
        StructuredDeidentifier.deidentify(&fixture()).unwrap(),
    )
    .unwrap();
    let study = DeidentifiedStudy::new(vec![pair]).unwrap();
    let studies = FaultStudyJournal {
        inner: FileStudyJournal::open(root.path().join("study")).unwrap(),
        fail: AtomicBool::new(true),
    };
    let pairs = FilePairJournal::open(root.path().join("pairs")).unwrap();
    let dataset = FileDataset::open(root.path().join("public")).unwrap();
    assert!(matches!(
        publish_study(&studies, &pairs, &dataset, &study),
        Err(StoreError::Io(_))
    ));
    assert_eq!(dataset.list(None, 10).unwrap().len(), 0);
    assert_eq!(pairs.list(None, 10).unwrap().len(), 0);
    assert_eq!(studies.list(None, 10).unwrap(), vec![study.id()]);
    assert_eq!(
        recover_study(&studies, &pairs, &dataset, study.id())
            .unwrap()
            .study
            .study_id,
        study.id()
    );
}

#[test]
fn study_journal_recovers_after_every_uncertain_case_write() {
    use hemo_dataset::{comparison::*, study::*};
    use std::sync::atomic::{AtomicBool, Ordering};
    struct FaultDataset {
        inner: FileDataset,
        failed_id: uuid::Uuid,
        fail: AtomicBool,
        after_write: bool,
    }
    impl DatasetRepository for FaultDataset {
        fn put(&self, case: &DeidentifiedCase) -> std::result::Result<Receipt, StoreError> {
            if case.id() == self.failed_id && self.fail.swap(false, Ordering::SeqCst) {
                if self.after_write {
                    self.inner.put(case)?;
                }
                return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
            }
            self.inner.put(case)
        }
        fn get_json(&self, id: uuid::Uuid) -> std::result::Result<Vec<u8>, StoreError> {
            self.inner.get_json(id)
        }
        fn list(
            &self,
            after: Option<uuid::Uuid>,
            limit: usize,
        ) -> std::result::Result<Vec<uuid::Uuid>, StoreError> {
            self.inner.list(after, limit)
        }
    }
    for fail_index in 0..4 {
        for after_write in [false, true] {
            let root = tempfile::tempdir().unwrap();
            let new_pair = || {
                DeidentifiedPair::new(
                    StructuredDeidentifier.deidentify(&fixture()).unwrap(),
                    StructuredDeidentifier.deidentify(&fixture()).unwrap(),
                )
                .unwrap()
            };
            let study = DeidentifiedStudy::new(vec![new_pair(), new_pair()]).unwrap();
            let ids: Vec<_> = study
                .pairs()
                .iter()
                .flat_map(|p| [p.baseline().id(), p.candidate().id()])
                .collect();
            let studies = FileStudyJournal::open(root.path().join("studies")).unwrap();
            let pairs = FilePairJournal::open(root.path().join("pairs")).unwrap();
            let dataset = FaultDataset {
                inner: FileDataset::open(root.path().join("public")).unwrap(),
                failed_id: ids[fail_index],
                fail: AtomicBool::new(true),
                after_write,
            };
            assert!(matches!(
                publish_study(&studies, &pairs, &dataset, &study),
                Err(StoreError::Io(_))
            ));
            assert_eq!(studies.list(None, 10).unwrap(), vec![study.id()]);
            assert_eq!(
                dataset.list(None, 10).unwrap().len(),
                fail_index + usize::from(after_write)
            );
            assert_eq!(studies.load(study.id()).unwrap().pairs().len(), 2);
            drop(studies);
            drop(pairs);
            let studies = FileStudyJournal::open(root.path().join("studies")).unwrap();
            let pairs = FilePairJournal::open(root.path().join("pairs")).unwrap();
            let receipt = recover_study(&studies, &pairs, &dataset, study.id()).unwrap();
            assert_eq!(receipt.study.study_id, study.id());
            assert_eq!(receipt.pairs.len(), 2);
            for (i, pair) in receipt.pairs.iter().enumerate() {
                assert_eq!(pair.pair.pair_id, study.pairs()[i].id());
                assert_eq!(pair.baseline.case_id, ids[2 * i]);
                assert_eq!(pair.candidate.case_id, ids[2 * i + 1]);
            }
            assert_eq!(
                recover_study(&studies, &pairs, &dataset, study.id()).unwrap(),
                receipt
            );
            assert_eq!(dataset.list(None, 10).unwrap().len(), 4);
        }
    }
}

#[test]
fn study_journal_rejects_collisions_and_corrupt_records() {
    use hemo_dataset::{comparison::*, study::*};
    let root = tempfile::tempdir().unwrap();
    let a = StructuredDeidentifier.deidentify(&fixture()).unwrap();
    let b = StructuredDeidentifier.deidentify(&fixture()).unwrap();
    let c = StructuredDeidentifier.deidentify(&fixture()).unwrap();
    let pair = DeidentifiedPair::new(a.clone(), b).unwrap();
    assert!(matches!(
        DeidentifiedStudy::new(vec![]),
        Err(StoreError::InvalidRecord)
    ));
    assert!(matches!(
        DeidentifiedStudy::new(vec![pair.clone(), pair.clone()]),
        Err(StoreError::InvalidRecord)
    ));
    assert!(matches!(
        DeidentifiedStudy::new(vec![pair.clone(), DeidentifiedPair::new(a, c).unwrap()]),
        Err(StoreError::InvalidRecord)
    ));
    assert!(matches!(
        DeidentifiedStudy::new(vec![pair.clone(); MAX_STUDY_PAIRS + 1]),
        Err(StoreError::InvalidRecord)
    ));
    let study = DeidentifiedStudy::new(vec![pair]).unwrap();
    let journal = FileStudyJournal::open(root.path()).unwrap();
    assert!(matches!(
        FileStudyJournal::open(root.path()),
        Err(StoreError::Busy)
    ));
    let lease = journal.claim_coordinator().unwrap();
    assert!(matches!(journal.claim_coordinator(), Err(StoreError::Busy)));
    drop(lease);
    let receipt = stage_study_verified(&journal, &study).unwrap();
    assert_eq!(stage_study_verified(&journal, &study).unwrap(), receipt);
    let path = root.path().join(format!("{}.json", study.id()));
    let original = std::fs::read(&path).unwrap();
    let mut altered: Value = serde_json::from_slice(&original).unwrap();
    altered["unexpected"] = serde_json::json!(true);
    std::fs::write(&path, serde_json::to_vec(&altered).unwrap()).unwrap();
    assert!(matches!(
        journal.load(study.id()),
        Err(StoreError::InvalidRecord)
    ));
    assert!(matches!(journal.stage(&study), Err(StoreError::Conflict)));
    std::fs::write(&path, &original).unwrap();
    let mut many: Value = serde_json::from_slice(&original).unwrap();
    let single = many["pairs"][0].clone();
    many["pairs"] = Value::Array(vec![single; MAX_STUDY_PAIRS + 1]);
    std::fs::write(&path, serde_json::to_vec(&many).unwrap()).unwrap();
    assert!(matches!(
        journal.load(study.id()),
        Err(StoreError::InvalidRecord)
    ));
    std::fs::OpenOptions::new()
        .write(true)
        .open(&path)
        .unwrap()
        .set_len(16 * 1024 * 1024 + 1)
        .unwrap();
    assert!(matches!(
        journal.load(study.id()),
        Err(StoreError::SizeLimit)
    ));
    std::fs::write(&path, original).unwrap();
    assert_eq!(stage_study_verified(&journal, &study).unwrap(), receipt);
    assert!(matches!(journal.list(None, 0), Err(StoreError::SizeLimit)));
    let maximum = DeidentifiedStudy::new(
        (0..MAX_STUDY_PAIRS)
            .map(|_| {
                DeidentifiedPair::new(
                    StructuredDeidentifier.deidentify(&fixture()).unwrap(),
                    StructuredDeidentifier.deidentify(&fixture()).unwrap(),
                )
                .unwrap()
            })
            .collect(),
    )
    .unwrap();
    stage_study_verified(&journal, &maximum).unwrap();
    assert_eq!(
        journal.load(maximum.id()).unwrap().pairs().len(),
        MAX_STUDY_PAIRS
    );
}

#[cfg(unix)]
#[test]
fn study_journal_rejects_symlinks_and_uses_private_permissions() {
    use hemo_dataset::{comparison::*, study::*};
    use std::os::unix::fs::{PermissionsExt, symlink};
    let root = tempfile::tempdir().unwrap();
    let study = DeidentifiedStudy::new(vec![
        DeidentifiedPair::new(
            StructuredDeidentifier.deidentify(&fixture()).unwrap(),
            StructuredDeidentifier.deidentify(&fixture()).unwrap(),
        )
        .unwrap(),
    ])
    .unwrap();
    let journal = FileStudyJournal::open(root.path()).unwrap();
    stage_study_verified(&journal, &study).unwrap();
    let path = root.path().join(format!("{}.json", study.id()));
    assert_eq!(
        std::fs::metadata(&path).unwrap().permissions().mode() & 0o777,
        0o600
    );
    std::fs::remove_file(&path).unwrap();
    symlink(root.path().join("missing"), &path).unwrap();
    assert!(matches!(journal.list(None, 10), Err(StoreError::Conflict)));
    assert!(matches!(
        journal.load(study.id()),
        Err(StoreError::Conflict)
    ));
    assert!(matches!(journal.stage(&study), Err(StoreError::Conflict)));
}

#[test]
fn pair_journal_recovers_partial_or_uncertain_publication_without_changing_ids() {
    use hemo_dataset::comparison::*;
    use std::sync::atomic::{AtomicBool, Ordering};
    struct FaultDataset {
        inner: FileDataset,
        failed_id: uuid::Uuid,
        fail: AtomicBool,
        after_write: bool,
    }
    impl DatasetRepository for FaultDataset {
        fn put(&self, case: &DeidentifiedCase) -> std::result::Result<Receipt, StoreError> {
            if case.id() == self.failed_id && self.fail.swap(false, Ordering::SeqCst) {
                if self.after_write {
                    self.inner.put(case)?;
                }
                return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
            }
            self.inner.put(case)
        }
        fn get_json(&self, id: uuid::Uuid) -> std::result::Result<Vec<u8>, StoreError> {
            self.inner.get_json(id)
        }
        fn list(
            &self,
            after: Option<uuid::Uuid>,
            limit: usize,
        ) -> std::result::Result<Vec<uuid::Uuid>, StoreError> {
            self.inner.list(after, limit)
        }
    }
    for (fail_candidate, after_write) in
        [(false, false), (false, true), (true, false), (true, true)]
    {
        let root = tempfile::tempdir().unwrap();
        let journal_dir = root.path().join("private-pairs");
        let public_dir = root.path().join("public-cases");
        let baseline = StructuredDeidentifier.deidentify(&fixture()).unwrap();
        let candidate = StructuredDeidentifier.deidentify(&fixture()).unwrap();
        let pair = DeidentifiedPair::new(baseline.clone(), candidate.clone()).unwrap();
        let journal = FilePairJournal::open(&journal_dir).unwrap();
        assert!(matches!(
            FilePairJournal::open(&journal_dir),
            Err(StoreError::Busy)
        ));
        let dataset = FaultDataset {
            inner: FileDataset::open(&public_dir).unwrap(),
            failed_id: if fail_candidate {
                candidate.id()
            } else {
                baseline.id()
            },
            fail: AtomicBool::new(true),
            after_write,
        };
        assert!(matches!(
            publish_pair(&journal, &dataset, &pair),
            Err(StoreError::Io(_))
        ));
        assert_eq!(journal.list(None, 10).unwrap(), vec![pair.id()]);
        assert_eq!(
            dataset.list(None, 10).unwrap().len(),
            usize::from(fail_candidate) + usize::from(after_write)
        );
        assert_eq!(
            journal.load(pair.id()).unwrap().candidate().id(),
            candidate.id()
        );
        drop(journal);
        let journal = FilePairJournal::open(&journal_dir).unwrap();
        let recovered = recover_pair(&journal, &dataset, pair.id()).unwrap();
        assert_eq!(recovered.baseline.case_id, baseline.id());
        assert_eq!(recovered.candidate.case_id, candidate.id());
        assert_eq!(
            recover_pair(&journal, &dataset, pair.id()).unwrap(),
            recovered
        );
        assert_eq!(
            dataset.get_json(baseline.id()).unwrap(),
            serde_json::to_vec(&baseline).unwrap()
        );
        assert_eq!(
            dataset.get_json(candidate.id()).unwrap(),
            serde_json::to_vec(&candidate).unwrap()
        );
        assert_eq!(journal.list(None, 10).unwrap(), vec![pair.id()]);
    }
}

#[test]
fn pair_journal_rejects_invalid_identity_corrupt_envelopes_and_conflicts() {
    use hemo_dataset::comparison::*;
    let root = tempfile::tempdir().unwrap();
    let case = StructuredDeidentifier.deidentify(&fixture()).unwrap();
    assert!(matches!(
        DeidentifiedPair::new(case.clone(), case.clone()),
        Err(StoreError::InvalidRecord)
    ));
    let candidate = StructuredDeidentifier.deidentify(&fixture()).unwrap();
    let pair = DeidentifiedPair::new(case, candidate).unwrap();
    let journal = FilePairJournal::open(root.path()).unwrap();
    let receipt = stage_pair_verified(&journal, &pair).unwrap();
    assert_eq!(stage_pair_verified(&journal, &pair).unwrap(), receipt);
    let path = root.path().join(format!("{}.json", pair.id()));
    let original = std::fs::read(&path).unwrap();
    let mut malformed: serde_json::Value = serde_json::from_slice(&original).unwrap();
    malformed["unexpected"] = serde_json::json!(true);
    std::fs::write(&path, serde_json::to_vec(&malformed).unwrap()).unwrap();
    assert!(matches!(
        journal.load(pair.id()),
        Err(StoreError::InvalidRecord)
    ));
    assert!(matches!(journal.stage(&pair), Err(StoreError::Conflict)));
    std::fs::write(&path, original).unwrap();
    assert_eq!(stage_pair_verified(&journal, &pair).unwrap(), receipt);
    assert!(matches!(
        journal.load(uuid::Uuid::new_v4()),
        Err(StoreError::NotFound)
    ));
    assert!(matches!(journal.list(None, 0), Err(StoreError::SizeLimit)));
}

#[cfg(unix)]
#[test]
fn pair_journal_rejects_symlinked_records_and_uses_private_file_permissions() {
    use hemo_dataset::comparison::*;
    use std::os::unix::fs::{PermissionsExt, symlink};
    let root = tempfile::tempdir().unwrap();
    let pair = DeidentifiedPair::new(
        StructuredDeidentifier.deidentify(&fixture()).unwrap(),
        StructuredDeidentifier.deidentify(&fixture()).unwrap(),
    )
    .unwrap();
    let journal = FilePairJournal::open(root.path()).unwrap();
    let path = root.path().join(format!("{}.json", pair.id()));
    stage_pair_verified(&journal, &pair).unwrap();
    assert_eq!(
        std::fs::metadata(&path).unwrap().permissions().mode() & 0o777,
        0o600
    );
    std::fs::remove_file(&path).unwrap();
    symlink(root.path().join("missing"), &path).unwrap();
    assert!(matches!(journal.list(None, 10), Err(StoreError::Conflict)));
    assert!(matches!(journal.load(pair.id()), Err(StoreError::Conflict)));
    assert!(matches!(journal.stage(&pair), Err(StoreError::Conflict)));
}

#[test]
fn pair_journal_recovers_when_staging_succeeds_but_acknowledgment_fails() {
    use hemo_dataset::comparison::*;
    use std::sync::atomic::{AtomicBool, Ordering};
    struct FaultJournal {
        inner: FilePairJournal,
        fail: AtomicBool,
    }
    impl PairJournal for FaultJournal {
        fn claim_coordinator(&self) -> std::result::Result<PairJournalLease, StoreError> {
            self.inner.claim_coordinator()
        }
        fn stage(&self, pair: &DeidentifiedPair) -> std::result::Result<PairReceipt, StoreError> {
            let receipt = self.inner.stage(pair)?;
            if self.fail.swap(false, Ordering::SeqCst) {
                return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
            }
            Ok(receipt)
        }
        fn load(&self, id: uuid::Uuid) -> std::result::Result<DeidentifiedPair, StoreError> {
            self.inner.load(id)
        }
        fn list(
            &self,
            after: Option<uuid::Uuid>,
            limit: usize,
        ) -> std::result::Result<Vec<uuid::Uuid>, StoreError> {
            self.inner.list(after, limit)
        }
    }
    let root = tempfile::tempdir().unwrap();
    let pair = DeidentifiedPair::new(
        StructuredDeidentifier.deidentify(&fixture()).unwrap(),
        StructuredDeidentifier.deidentify(&fixture()).unwrap(),
    )
    .unwrap();
    let journal = FaultJournal {
        inner: FilePairJournal::open(root.path().join("private")).unwrap(),
        fail: AtomicBool::new(true),
    };
    let dataset = FileDataset::open(root.path().join("public")).unwrap();
    assert!(matches!(
        publish_pair(&journal, &dataset, &pair),
        Err(StoreError::Io(_))
    ));
    assert!(dataset.list(None, 10).unwrap().is_empty());
    assert_eq!(journal.list(None, 10).unwrap(), vec![pair.id()]);
    let receipt = recover_pair(&journal, &dataset, pair.id()).unwrap();
    assert_eq!(receipt.pair.pair_id, pair.id());
    assert_eq!(dataset.list(None, 10).unwrap().len(), 2);
}
