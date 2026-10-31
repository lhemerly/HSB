use hemo_core::{
    Length, VolumeRate,
    boundary::CuffMeasurements,
    uom::si::{length::meter, volume_rate::cubic_meter_per_second},
};
use hemo_dataset::{
    CaseDeidentifier, FileDataset, StructuredDeidentifier,
    comparison::{DeidentifiedPair, FilePairJournal, stage_pair_verified},
    record::{BranchMeasurements, DataOrigin, ScientificCase, ValueOrigin},
};
use std::path::Path;

pub fn stage(root: &Path) -> (uuid::Uuid, uuid::Uuid) {
    let source = ScientificCase {
        origin: DataOrigin::SyntheticFixture,
        cuff: CuffMeasurements::from_clinical(120., 80., 70.).unwrap(),
        cardiac_output: VolumeRate::new::<cubic_meter_per_second>(5. / 60000.),
        cardiac_output_origin: ValueOrigin::Estimated,
        branches: vec![BranchMeasurements {
            start_node: 0,
            end_node: 1,
            length: Length::new::<meter>(0.03),
            radii: vec![Length::new::<meter>(0.002), Length::new::<meter>(0.002)],
        }],
        interventions: vec![],
        simulations: vec![],
    };
    let pair = DeidentifiedPair::new(
        StructuredDeidentifier.deidentify(&source).unwrap(),
        StructuredDeidentifier.deidentify(&source).unwrap(),
    )
    .unwrap();
    let public = FileDataset::open(root.join("dataset")).unwrap();
    let journal = FilePairJournal::open(root.join("comparison-pairs")).unwrap();
    stage_pair_verified(&journal, &pair).unwrap();
    hemo_dataset::publish_verified(&public, pair.baseline()).unwrap();
    (pair.baseline().id(), pair.candidate().id())
}
