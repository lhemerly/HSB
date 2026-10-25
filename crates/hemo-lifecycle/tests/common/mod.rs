#[path = "../../../hemo-intervene/tests/common/mod.rs"]
mod mesh;
use hemo_core::uom::si::{
    length::meter, pressure::pascal, time::second, volume_rate::cubic_meter_per_second,
};
use hemo_core::{
    boundary::{Compliance, CuffMeasurements, Resistance, WindkesselRcr},
    wall::ElasticWall,
    waveform::Waveform,
    *,
};
use hemo_dataset::{
    policy::POLICY_VERSION,
    record::{DataOrigin, ValueOrigin},
};
use hemo_geom::{
    Vector3,
    extraction::{CenterlineOptions, CenterlineRequest},
};
use hemo_intervene::revision::AnatomyRevision;
use hemo_lifecycle::{Clock, projection::CaseContext};
use hemo_solver_1d::coupling::VesselEnd;
use hemo_twin_state::{DigitalTwin, SimulationRequest, assembly::*};
use std::{
    sync::{
        OnceLock,
        atomic::{AtomicU64, Ordering},
    },
    time::Duration,
};
pub fn twin() -> DigitalTwin {
    static ROOT: OnceLock<AnatomyRevision> = OnceLock::new();
    let root = ROOT
        .get_or_init(|| {
            let (surface, _, _) = mesh::fixture(25, 16, 1, Vector3::zeros());
            let request = CenterlineRequest::from_inlet_boundary(&surface, 0).unwrap();
            AnatomyRevision::extract(
                surface,
                request,
                ElasticWall::new(
                    Pressure::new::<pascal>(300_000.0),
                    Length::new::<meter>(0.0002),
                    0.5,
                )
                .unwrap(),
                CenterlineOptions {
                    sample_spacing_m: 0.002,
                    ..Default::default()
                },
            )
            .unwrap()
        })
        .clone();
    let config = NetworkConfiguration {
        boundaries: BoundaryConditions::new(vec![
            (
                BranchPort {
                    branch_id: 0,
                    end: VesselEnd::Start,
                },
                TerminalCondition::Flow(
                    Waveform::new(
                        vec![0.0, 0.005, 0.01, 0.03],
                        vec![0.0, 5e-8, 0.0, 0.0],
                        true,
                    )
                    .unwrap(),
                ),
            ),
            (
                BranchPort {
                    branch_id: 0,
                    end: VesselEnd::End,
                },
                TerminalCondition::Rcr {
                    parameters: WindkesselRcr {
                        proximal: Resistance::from_si(1e9).unwrap(),
                        distal: Resistance::from_si(4e9).unwrap(),
                        compliance: Compliance::from_si(2e-10).unwrap(),
                        venous_pressure: Pressure::new::<pascal>(10_000.0),
                    },
                    initial_capacitor_pressure: Pressure::new::<pascal>(10_000.0),
                },
            ),
        ])
        .unwrap(),
        assembly: AssemblyOptions::default(),
    };
    DigitalTwin::new(root, config, POLICY_VERSION, Default::default()).unwrap()
}
pub fn context() -> CaseContext {
    CaseContext {
        origin: DataOrigin::SyntheticFixture,
        cuff: CuffMeasurements::from_clinical(123.4, 81.2, 73.0).unwrap(),
        cardiac_output: VolumeRate::new::<cubic_meter_per_second>(5.12 / 60000.0),
        cardiac_output_origin: ValueOrigin::Estimated,
    }
}
pub fn request() -> SimulationRequest {
    SimulationRequest {
        duration: Time::new::<second>(0.01),
        sample_interval: Time::new::<second>(0.002),
    }
}
#[derive(Default)]
pub struct ManualClock(AtomicU64);
impl ManualClock {
    pub fn set_ms(&self, value: u64) {
        self.0.store(value, Ordering::SeqCst);
    }
}
impl Clock for ManualClock {
    fn now(&self) -> Duration {
        Duration::from_millis(self.0.load(Ordering::SeqCst))
    }
}
