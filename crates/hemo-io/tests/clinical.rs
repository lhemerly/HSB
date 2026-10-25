use hemo_core::{
    uom::si::{area::square_meter, time::second},
    *,
};
use hemo_io::{clinical::*, *};

#[test]
fn clinical_json_requires_cardiac_output_provenance_and_retains_optional_lvef() {
    let input =
        br#"{"systolic_bp_mmhg":120,"diastolic_bp_mmhg":80,"heart_rate_bpm":72,"lvef_percent":55}"#;
    let parsed = parse_clinical_json(input, Limits::default()).unwrap();
    assert_eq!(parsed.left_ventricular_ejection_fraction, Some(0.55));
    assert!(parsed.cardiac_output.is_none());
    let no_provenance=br#"{"systolic_bp_mmhg":120,"diastolic_bp_mmhg":80,"heart_rate_bpm":72,"cardiac_output_l_min":5}"#;
    assert!(parse_clinical_json(no_provenance, Limits::default()).is_err());
    let provenance=br#"{"systolic_bp_mmhg":120,"diastolic_bp_mmhg":80,"heart_rate_bpm":72,"cardiac_output_l_min":5,"cardiac_output_origin":"measured"}"#;
    let parsed = parse_clinical_json(provenance, Limits::default()).unwrap();
    assert!((parsed.cardiac_output.unwrap().0.value - 5.0 / 60000.0).abs() < 1e-14);
    let unknown=br#"{"systolic_bp_mmhg":120,"diastolic_bp_mmhg":80,"heart_rate_bpm":72,"patient_name":"private"}"#;
    let error = parse_clinical_json(unknown, Limits::default())
        .err()
        .unwrap();
    assert!(!error.to_string().contains("private"));
}

#[test]
fn signals_preserve_time_units_profile_assumptions_and_periodicity() {
    let signal = parse_signal_csv(
        b"time_s,velocity_m_s\n0,0\n0.5,1\n1,0\n",
        true,
        Limits::default(),
    )
    .unwrap();
    let inflow = signal
        .doppler_to_inflow(Area::new::<square_meter>(1e-4), 0.5)
        .unwrap();
    assert!((inflow.sample(Time::new::<second>(1.5)).unwrap() - 5e-5).abs() < 1e-15);
    let nonperiodic = parse_signal_csv(
        b"time_s,velocity_m_s\n0,0\n0.5,1\n1,0\n",
        false,
        Limits::default(),
    )
    .unwrap();
    assert!(
        nonperiodic
            .doppler_to_inflow(Area::new::<square_meter>(1e-4), 1.0)
            .unwrap()
            .sample(Time::new::<second>(1.5))
            .is_err()
    );
    let pressure = parse_signal_csv(
        b"time_s,pressure_mmhg\n0,80\n1,120\n",
        false,
        Limits::default(),
    )
    .unwrap();
    assert!((pressure.waveform.values_si()[0] - 80.0 * PA_PER_MMHG).abs() < 1e-9);
    assert!(
        pressure
            .doppler_to_inflow(Area::new::<square_meter>(1e-4), 1.0)
            .is_err()
    );
    assert!(parse_signal_csv(b"time_s,flow_m3_s\n0,1\n0,2\n", false, Limits::default()).is_err());
    assert!(
        parse_signal_csv(
            b"time_s,flow_m3_s\n0,1\n1,2\n",
            false,
            Limits {
                waveform_samples: 1,
                ..Default::default()
            }
        )
        .is_err()
    );
}
