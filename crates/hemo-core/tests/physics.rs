use hemo_core::{blood::ViscosityModel, boundary::*, metrics::*, waveform::Waveform, *};
use uom::si::{
    dynamic_viscosity::pascal_second, frequency::hertz, length::meter, time::second,
    volume_rate::cubic_meter_per_second,
};

#[test]
fn calibration_preserves_total_resistance_compliance_and_murray_flow() {
    let cuff = CuffMeasurements::from_clinical(120.0, 80.0, 60.0).unwrap();
    let co = VolumeRate::new::<cubic_meter_per_second>(5e-3 / 60.0);
    let venous = pressure_from_mmhg(5.0);
    let outlets = calibrate_outlets(
        cuff,
        co,
        venous,
        &[Length::new::<meter>(0.001), Length::new::<meter>(0.002)],
        0.1,
    )
    .unwrap();
    let total_r = 1.0
        / outlets
            .iter()
            .map(|r| 1.0 / (r.proximal.si() + r.distal.si()))
            .sum::<f64>();
    let total_c: f64 = outlets.iter().map(|r| r.compliance.si()).sum();
    assert!(
        (total_r / ((cuff.mean_arterial_pressure() - venous).value / co.value) - 1.0).abs() < 1e-12
    );
    assert!((total_c / (co.value / (cuff.systolic - cuff.diastolic).value) - 1.0).abs() < 1e-12);
    assert!((outlets[0].distal.si() / outlets[1].distal.si() - 8.0).abs() < 1e-12);
    assert!(calibrate_outlets(cuff, co, venous, &[], 0.1).is_err());
    assert!(CuffMeasurements::from_clinical(80.0, 120.0, 70.0).is_err());
}

#[test]
fn carreau_yasuda_recovers_low_and_high_shear_limits() {
    let model = ViscosityModel::CarreauYasuda {
        mu_zero: DynamicViscosity::new::<pascal_second>(0.056),
        mu_infinity: DynamicViscosity::new::<pascal_second>(0.0035),
        relaxation: Time::new::<second>(3.313),
        transition: 2.0,
        power: 0.3568,
    };
    assert!((model.evaluate(Frequency::new::<hertz>(0.0)).unwrap().value - 0.056).abs() < 1e-14);
    assert!((model.evaluate(Frequency::new::<hertz>(1e15)).unwrap().value - 0.0035).abs() < 1e-10);
    assert!(model.evaluate(Frequency::new::<hertz>(f64::NAN)).is_err());
}

#[test]
fn shear_integration_handles_nonuniform_times_and_reversal() {
    let forward = shear_metrics(&[0.0, 0.1, 1.0], &[[2.0, 0.0, 0.0]; 3]).unwrap();
    assert_eq!(forward.time_averaged_wss_pa, 2.0);
    assert_eq!(forward.oscillatory_shear_index, Some(0.0));
    let reversing = shear_metrics(
        &[0.0, 0.5, 1.0],
        &[[2.0, 0.0, 0.0], [-2.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
    )
    .unwrap();
    assert_eq!(reversing.oscillatory_shear_index, Some(0.5));
    assert_eq!(
        shear_metrics(&[0.0, 1.0], &[[0.0; 3]; 2])
            .unwrap()
            .oscillatory_shear_index,
        None
    );
    let weighted = shear_metrics(
        &[0.0, 0.1, 1.0],
        &[[1.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 0.0, 0.0]],
    )
    .unwrap();
    assert!((weighted.time_averaged_wss_pa - 2.9).abs() < 1e-12);
}

#[test]
fn cauchy_stress_removes_pressure_from_tangential_traction() {
    let stress = cauchy_stress(
        pressure_from_mmhg(100.0),
        DynamicViscosity::new::<pascal_second>(0.004),
        [[0.0, 500.0, 0.0], [0.0; 3], [0.0; 3]],
    )
    .unwrap();
    assert_eq!(
        wall_shear_stress(stress, [0.0, 1.0, 0.0]).unwrap(),
        [2.0, 0.0, 0.0]
    );
    assert!(wall_shear_stress(stress, [0.0, 2.0, 0.0]).is_err());
}

#[test]
fn waveform_interpolates_periodically_and_rejects_bad_input() {
    let waveform = Waveform::new(vec![0.0, 0.25, 1.0], vec![0.0, 2.0, 0.0], true).unwrap();
    assert_eq!(waveform.sample(Time::new::<second>(1.125)).unwrap(), 1.0);
    assert!(waveform.sample(Time::new::<second>(-1.0)).is_err());
    assert!(Waveform::new(vec![0.0, 0.0], vec![1.0, 1.0], false).is_err());
    assert!(Waveform::new(vec![0.0, 1.0], vec![0.0, 1.0], true).is_err());
}
