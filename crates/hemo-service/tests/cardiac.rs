use hemo_core::{Time, uom::si::time::second};
use hemo_service::{
    cardiac::ClosedCirculationInput,
    inputs::{self, CreateOptions},
    records,
};
use hemo_twin_state::{SimulationRequest, assembly::ModelKind};
use serde_json::{Value, json};
fn circuit() -> Value {
    serde_json::from_str(include_str!("fixtures/closed-circuit.json")).unwrap()
}
#[test]
fn study_closed_circuit_rejects_prescribed_boundary_changes() {
    use hemo_service::study::{ScenarioSpec, build_scenarios};
    let (twin, _) = create(options(), 5.0, None).unwrap();
    let baseline: ScenarioSpec =
        serde_json::from_value(json!({"name":"baseline", "density_factor":1.1})).unwrap();
    assert!(build_scenarios(vec![baseline], twin.configuration()).is_ok());
    let changed: ScenarioSpec =
        serde_json::from_value(json!({"name":"unsupported", "flow_factor":1.1})).unwrap();
    assert!(matches!(
        build_scenarios(vec![changed], twin.configuration()),
        Err(hemo_core::Error::Unsupported(_))
    ));
}
fn options() -> Value {
    json!({"mesh_format":"stl","geometry_units":"metres","inlet_boundary":0,"data_origin":"synthetic_fixture","wall":{"young_modulus_pa":300000,"thickness_mm":0.2,"poisson_ratio":0.5},"inflow":{"kind":"closed_circulation","circuit":circuit()}})
}
fn create(
    options: Value,
    co: f64,
    signal: Option<&[u8]>,
) -> hemo_twin_state::twin::Result<(
    hemo_twin_state::DigitalTwin,
    hemo_lifecycle::projection::CaseContext,
)> {
    let clinical = json!({"systolic_bp_mmhg":120,"diastolic_bp_mmhg":80,"heart_rate_bpm":75,"cardiac_output_l_min":co,"cardiac_output_origin":"measured"}).to_string();
    inputs::create(
        serde_json::from_value(options).unwrap(),
        include_bytes!("../../hemo-mcp/tests/fixtures/stenosed-tube.stl"),
        clinical.as_bytes(),
        signal,
        Default::default(),
        Default::default(),
        Default::default(),
    )
}
#[test]
fn explicit_closed_input_generates_flow_independent_of_provided_cardiac_output() {
    let mut outputs = Vec::new();
    for co in [0.5, 5.0] {
        let (mut twin, context) = create(options(), co, None).unwrap();
        assert_eq!(twin.network().model_kind(), ModelKind::Coupled0d1d);
        assert!((context.cardiac_output.value * 60000.0 - co).abs() < 1e-12);
        let run = twin
            .prepare_simulation()
            .unwrap()
            .execute(SimulationRequest {
                duration: Time::new::<second>(0.8),
                sample_interval: Time::new::<second>(0.01),
            });
        let result = twin.commit_simulation(run).unwrap();
        let info = serde_json::to_value(records::run_info(&result)).unwrap();
        assert_eq!(info["solver"], "coupled0d1d");
        assert!(result.total_circulation_volume_change_m3.unwrap().abs() < 1e-15);
        assert!(
            result
                .frames
                .iter()
                .any(|f| f.branches[0].inlet_flow.value.abs() > 1e-9)
        );
        assert!(result.frames.iter().all(|f| {
            f.circuit
                .as_ref()
                .unwrap()
                .volumes
                .iter()
                .all(|v| v.value > 0.0)
        }));
        outputs.push(
            serde_json::to_value(
                result
                    .frames
                    .iter()
                    .map(records::frame_info)
                    .collect::<Vec<_>>(),
            )
            .unwrap(),
        );
    }
    assert_eq!(outputs[0], outputs[1]);
}
#[test]
fn closed_inputs_reject_mixed_reservoirs_signals_and_malformed_circuits() {
    for (field, value) in [
        ("venous_pressure_mmhg", json!(5)),
        ("proximal_resistance_fraction", json!(0.1)),
    ] {
        let mut input = options();
        input[field] = value;
        assert!(create(input, 0.5, None).is_err());
    }
    assert!(create(options(), 0.5, Some(b"ignored signal must fail")).is_err());
    for path in ["compartment", "vessel_to_compartment_mmhg_s_per_ml"] {
        let mut input = circuit();
        input["inlet"][path] = json!(if path == "compartment" { 999.0 } else { -1.0 });
        // An invalid integer encoding may fail the DTO before domain validation.
        let result = serde_json::from_value::<ClosedCirculationInput>(input);
        assert!(result.is_err() || result.unwrap().convert(Time::new::<second>(0.8)).is_err());
    }
    let mut input = circuit();
    input["connections"] = json!([]);
    assert!(
        serde_json::from_value::<ClosedCirculationInput>(input)
            .unwrap()
            .convert(Time::new::<second>(0.8))
            .is_err()
    );
    let mut input = options();
    input["inflow"]["circuit"]["patient_name"] = json!("forbidden");
    assert!(serde_json::from_value::<CreateOptions>(input).is_err());
}
