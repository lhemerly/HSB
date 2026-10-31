#![cfg(feature = "tetra-stokes")]
use hemo_solver_3d::tetra_p2::pressure_estimate::estimate_endpoint;
use serde_json::Value;

#[test]
fn rust_estimator_reproduces_independently_audited_fixture_results() {
    let input: Value = serde_json::from_str(include_str!(
        "../../../docs/evidence/objective-midpoint-pressure-estimate-input.json"
    ))
    .unwrap();
    let result: Value = serde_json::from_str(include_str!(
        "../../../docs/evidence/objective-midpoint-pressure-estimate-result.json"
    ))
    .unwrap();
    let initial: Vec<f64> = serde_json::from_value(input["initial_pressure_pa"].clone()).unwrap();
    let cases = input["cases"].as_array().unwrap();
    let reports = result["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 3);
    assert_eq!(reports.len(), 3);
    for (case, report) in cases.iter().zip(reports) {
        assert_eq!(case["name"], report["name"]);
        let level = case["levels"].as_array().unwrap().last().unwrap();
        let pressures: Vec<Vec<f64>> =
            serde_json::from_value(level["endpoint_pressures_pa"].clone()).unwrap();
        let sequence: Vec<&[f64]> = std::iter::once(initial.as_slice())
            .chain(pressures.iter().map(Vec::as_slice))
            .collect();
        let stage = |a: &[f64], b: &[f64]| {
            a.iter()
                .zip(b)
                .map(|(x, y)| 0.5 * (x + y))
                .collect::<Vec<_>>()
        };
        let previous = stage(sequence[sequence.len() - 3], sequence[sequence.len() - 2]);
        let current = stage(sequence[sequence.len() - 2], sequence[sequence.len() - 1]);
        let dt = level["dt_s"].as_f64().unwrap();
        let estimated = estimate_endpoint(&previous, dt, &current, dt).unwrap();
        let expected: Vec<f64> =
            serde_json::from_value(report["final_estimate_pa"].clone()).unwrap();
        assert_eq!(estimated.len(), 64);
        assert_eq!(expected.len(), 64);
        for (a, b) in estimated.iter().zip(expected) {
            assert!((a - b).abs() <= 1e-14);
        }
    }
}
