#[allow(dead_code)]
#[path = "../../hemo-lifecycle/tests/common/mod.rs"]
mod common;

use hemo_core::{Time, uom::si::time::second};
use hemo_service::{
    cardiac::ClosedCirculationInput,
    configuration::{describe, parse},
};
use hemo_twin_state::{
    SimulationRequest,
    assembly::{BoundaryConditions, NetworkConfiguration},
};
use serde_json::{Value, json};

fn closed() -> NetworkConfiguration {
    let mut config = common::twin().configuration().clone();
    let input: ClosedCirculationInput =
        serde_json::from_str(include_str!("fixtures/closed-circuit.json")).unwrap();
    let (circuit, inlet, outlet) = input.convert(Time::new::<second>(0.8)).unwrap();
    let ports = config
        .boundaries
        .entries()
        .keys()
        .enumerate()
        .map(|(i, &p)| (p, if i == 0 { inlet } else { outlet }))
        .collect();
    config.boundaries = BoundaryConditions::closed_circulation(circuit, ports).unwrap();
    config
}

fn parse_value(v: &Value) -> hemo_core::Result<NetworkConfiguration> {
    parse(&serde_json::to_vec(v).unwrap())
}

#[test]
fn exported_open_and_closed_configurations_round_trip_exactly() {
    for config in [common::twin().configuration().clone(), closed()] {
        let value = describe(&config).unwrap();
        assert_eq!(describe(&parse_value(&value).unwrap()).unwrap(), value);
    }
    let mut open = common::twin().configuration().clone();
    let entries = open
        .boundaries
        .entries()
        .iter()
        .enumerate()
        .map(|(i, (&port, _))| {
            let changed = if i == 0 {
                hemo_twin_state::assembly::TerminalCondition::Pressure(
                    hemo_core::waveform::Waveform::new(
                        vec![0.0, 1.0],
                        vec![10000.0, 10000.0],
                        true,
                    )
                    .unwrap(),
                )
            } else {
                hemo_twin_state::assembly::TerminalCondition::Transmissive
            };
            (port, changed)
        })
        .collect();
    open.boundaries = BoundaryConditions::new(entries).unwrap();
    let value = describe(&open).unwrap();
    assert_eq!(describe(&parse_value(&value).unwrap()).unwrap(), value);
}

#[test]
fn asymmetric_chamber_configuration_round_trips_and_rejects_bad_timing() {
    let mut value = describe(&closed()).unwrap();
    let compartments = value["circuit"]["compartments"].as_array_mut().unwrap();
    let chamber = compartments
        .iter_mut()
        .find(|c| c["pressure_law"]["kind"] == "chamber")
        .unwrap();
    let old = &chamber["pressure_law"];
    chamber["pressure_law"] = json!({"kind":"asymmetric_chamber",
        "minimum_elastance_pa_per_m3":old["minimum_elastance_pa_per_m3"],
        "maximum_elastance_pa_per_m3":old["maximum_elastance_pa_per_m3"],
        "period_seconds":0.8,"start_seconds":0.08,"contraction_seconds":0.12,"relaxation_seconds":0.28});
    let restored = parse_value(&value).unwrap();
    assert_eq!(describe(&restored).unwrap(), value);
    let mut invalid = value.clone();
    let compartments = invalid["circuit"]["compartments"].as_array_mut().unwrap();
    let chamber = compartments
        .iter_mut()
        .find(|c| c["pressure_law"]["kind"] == "asymmetric_chamber")
        .unwrap();
    chamber["pressure_law"]["relaxation_seconds"] = json!(0.7);
    assert!(parse_value(&invalid).is_err());
}

#[test]
fn restored_configuration_runs_the_same_open_and_closed_models() {
    for config in [common::twin().configuration().clone(), closed()] {
        let mut original = common::twin();
        let mut restored = common::twin();
        let saved = describe(&config).unwrap();
        original.reconfigure(config).unwrap();
        restored.reconfigure(parse_value(&saved).unwrap()).unwrap();
        let request = SimulationRequest {
            duration: Time::new::<second>(0.01),
            sample_interval: Time::new::<second>(0.002),
        };
        let job = original.prepare_simulation().unwrap().execute(request);
        let a = original.commit_simulation(job).unwrap();
        let job = restored.prepare_simulation().unwrap().execute(request);
        let b = restored.commit_simulation(job).unwrap();
        assert_eq!(a.frames.len(), b.frames.len());
        for (a, b) in a.frames.iter().zip(&b.frames) {
            assert_eq!(a.time_seconds, b.time_seconds);
            assert_eq!(a.branches.len(), b.branches.len());
            for (a, b) in a.branches.iter().zip(&b.branches) {
                assert_eq!(a.inlet_pressure.value, b.inlet_pressure.value);
                assert_eq!(a.outlet_flow.value, b.outlet_flow.value);
            }
            if let (Some(a), Some(b)) = (&a.circuit, &b.circuit) {
                assert_eq!(
                    a.volumes.iter().map(|v| v.value).collect::<Vec<_>>(),
                    b.volumes.iter().map(|v| v.value).collect::<Vec<_>>()
                );
            } else {
                assert!(a.circuit.is_none() && b.circuit.is_none());
            }
        }
    }
}

#[test]
fn malformed_or_incompatible_records_fail_without_partial_interpretation() {
    let open = describe(common::twin().configuration()).unwrap();
    let circuit = describe(&closed()).unwrap();
    let mut invalid = open.clone();
    invalid["version"] = json!(2);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = open.clone();
    invalid["unknown"] = json!(true);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = open.clone();
    invalid["assembly"]["network"]["cfl"] = json!(1.0);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = open.clone();
    invalid["boundaries"][1] = invalid["boundaries"][0].clone();
    assert!(parse_value(&invalid).is_err());
    let mut invalid = open.clone();
    invalid["boundaries"][0]["condition"]["times_seconds"] = json!([0.0, 0.0]);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = circuit.clone();
    invalid["circuit"]["initial_volumes_m3"] = json!([0.0001]);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = circuit.clone();
    invalid["boundaries"][0]["condition"]["compartment"] = json!(999);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = circuit.clone();
    invalid["boundaries"][0]["condition"] = json!({"kind":"closed"});
    invalid["boundaries"][1]["condition"] = json!({"kind":"transmissive"});
    assert!(parse_value(&invalid).is_err());
    assert!(parse(&vec![b' '; 16_000_001]).is_err());
    let mut invalid = open;
    invalid["boundaries"][0]["branch_id"] = json!(u32::MAX);
    let config = parse_value(&invalid).unwrap();
    let mut twin = common::twin();
    let generation = twin.generation();
    assert!(twin.reconfigure(config).is_err());
    assert_eq!(twin.generation(), generation);
}

#[test]
fn imported_limits_cannot_exceed_target_or_change_circulation_mode() {
    let base = common::twin().configuration().clone();
    let mut enlarged = base.clone();
    enlarged.assembly.network.maximum_cells += 1;
    assert!(hemo_service::configuration::check_limits(&base, &enlarged).is_err());
    assert!(hemo_service::configuration::check_limits(&base, &closed()).is_err());
    let base = closed();
    let mut enlarged = base.clone();
    let mut circuit = enlarged.boundaries.circuit().unwrap().clone();
    circuit.options.maximum_steps += 1;
    circuit.options.maximum_attempts += 1;
    let ports = enlarged
        .boundaries
        .entries()
        .iter()
        .map(|(&p, c)| match c {
            hemo_twin_state::assembly::TerminalCondition::Circuit(c) => (p, *c),
            _ => unreachable!(),
        })
        .collect();
    enlarged.boundaries = BoundaryConditions::closed_circulation(circuit, ports).unwrap();
    assert!(hemo_service::configuration::check_limits(&base, &enlarged).is_err());
}

#[test]
fn anatomy_fingerprint_is_stable_across_identity_and_rejects_changed_wall() {
    use hemo_core::{
        Length, Pressure,
        uom::si::{length::meter, pressure::pascal},
        wall::ElasticWall,
    };
    use hemo_geom::extraction::{CenterlineOptions, CenterlineRequest};
    use hemo_intervene::revision::AnatomyRevision;
    let twin = common::twin();
    let original = twin.active_revision();
    let fresh = |young| {
        let surface = original.surface().clone();
        let request = CenterlineRequest::from_inlet_boundary(&surface, 0).unwrap();
        let wall = ElasticWall::new(
            Pressure::new::<pascal>(young),
            Length::new::<meter>(0.0002),
            0.5,
        )
        .unwrap();
        AnatomyRevision::extract(
            surface,
            request,
            wall,
            CenterlineOptions {
                sample_spacing_m: 0.002,
                ..Default::default()
            },
        )
        .unwrap()
    };
    let equivalent = fresh(300_000.0);
    let changed = fresh(600_000.0);
    assert_ne!(original.id(), equivalent.id());
    let digest = original.model_fingerprint_v1();
    assert_eq!(digest.len(), 64);
    assert_eq!(digest, equivalent.model_fingerprint_v1());
    assert_ne!(digest, changed.model_fingerprint_v1());
    assert!(hemo_service::configuration::check_anatomy(&equivalent, Some(&digest)).is_ok());
    assert!(hemo_service::configuration::check_anatomy(&changed, Some(&digest)).is_err());
    assert!(hemo_service::configuration::check_anatomy(&changed, Some("not-a-digest")).is_err());
    assert!(hemo_service::configuration::check_anatomy(&changed, None).is_ok());
}

#[test]
fn anatomy_fingerprint_changes_for_a_restriction_without_a_mesh_change() {
    use hemo_core::boundary::FlowRestriction;
    use hemo_geom::extraction::VoronoiCenterlines;
    use hemo_intervene::{
        CpuDeformer,
        revision::{Intervention, InterventionEngine, RevisionOptions},
    };
    let mut twin = common::twin();
    let before = twin.active_revision().model_fingerprint_v1();
    let mesh = twin.active_revision().surface().mesh().vertices().to_vec();
    let engine = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions::default(),
    )
    .unwrap();
    twin.apply_interventions(
        &engine,
        &[Intervention::Occlude {
            branch_id: 0,
            restriction: FlowRestriction::ResistanceMultiplier(2.0),
        }],
    )
    .unwrap();
    assert_eq!(mesh, twin.active_revision().surface().mesh().vertices());
    assert_ne!(before, twin.active_revision().model_fingerprint_v1());
}

#[test]
fn anatomy_fingerprint_tracks_a_resection_and_its_retained_revision() {
    use hemo_geom::{Point3, Vector3, extraction::VoronoiCenterlines, surface_ops::ClipPlane};
    use hemo_intervene::{
        CpuDeformer,
        revision::{Intervention, InterventionEngine, RevisionOptions},
    };
    let mut twin = common::twin();
    let root = twin.active_revision().id();
    let before = twin.active_revision().model_fingerprint_v1();
    let engine = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions::default(),
    )
    .unwrap();
    let cut = Intervention::Resection {
        planes: vec![ClipPlane::new(Point3::new(0.0, 0.0, 0.02513), Vector3::z()).unwrap()],
    };
    let revised = twin.apply_interventions(&engine, &[cut]).unwrap();
    assert!(twin.active_revision().lumen().is_some());
    let after = twin.active_revision().model_fingerprint_v1();
    assert_ne!(before, after);
    twin.select_revision(root).unwrap();
    assert_eq!(before, twin.active_revision().model_fingerprint_v1());
    twin.select_revision(revised).unwrap();
    assert_eq!(after, twin.active_revision().model_fingerprint_v1());
}
