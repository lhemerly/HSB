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
fn rcr_input_ranges_match_all_corners_and_reject_invalid_boxes() {
    fn choose<T: Copy>(lo: T, hi: T, mask: u32, bit: u32) -> T {
        if mask & (1 << bit) == 0 { lo } else { hi }
    }
    fn range<T>(minimum: T, maximum: T) -> ClosedRange<T> {
        ClosedRange { minimum, maximum }
    }
    let cuff = CuffMeasurementRanges {
        systolic: range(pressure_from_mmhg(115.), pressure_from_mmhg(125.)),
        diastolic: range(pressure_from_mmhg(75.), pressure_from_mmhg(85.)),
        heart_rate: range(Frequency::new::<hertz>(0.9), Frequency::new::<hertz>(1.1)),
    };
    let co = range(
        VolumeRate::new::<cubic_meter_per_second>(7e-5),
        VolumeRate::new::<cubic_meter_per_second>(9e-5),
    );
    let venous = range(pressure_from_mmhg(3.), pressure_from_mmhg(7.));
    let radii = [
        range(Length::new::<meter>(0.001), Length::new::<meter>(0.0012)),
        range(Length::new::<meter>(0.0018), Length::new::<meter>(0.0022)),
        range(Length::new::<meter>(0.0007), Length::new::<meter>(0.0009)),
    ];
    let fraction = range(0.08, 0.12);
    let bounds = calibrate_outlet_ranges(cuff, co, venous, &radii, fraction).unwrap();
    let mut minima = [[f64::INFINITY; 3]; 3];
    let mut maxima = [[f64::NEG_INFINITY; 3]; 3];
    for mask in 0..512 {
        let point_cuff = CuffMeasurements {
            systolic: choose(cuff.systolic.minimum, cuff.systolic.maximum, mask, 0),
            diastolic: choose(cuff.diastolic.minimum, cuff.diastolic.maximum, mask, 1),
            heart_rate: choose(cuff.heart_rate.minimum, cuff.heart_rate.maximum, mask, 2),
        };
        let point = calibrate_outlets(
            point_cuff,
            choose(co.minimum, co.maximum, mask, 3),
            choose(venous.minimum, venous.maximum, mask, 4),
            &[
                choose(radii[0].minimum, radii[0].maximum, mask, 5),
                choose(radii[1].minimum, radii[1].maximum, mask, 6),
                choose(radii[2].minimum, radii[2].maximum, mask, 7),
            ],
            choose(fraction.minimum, fraction.maximum, mask, 8),
        )
        .unwrap();
        for i in 0..3 {
            let values = [
                point[i].proximal.si(),
                point[i].distal.si(),
                point[i].compliance.si(),
            ];
            for (j, value) in values.into_iter().enumerate() {
                minima[i][j] = minima[i][j].min(value);
                maxima[i][j] = maxima[i][j].max(value);
            }
        }
    }
    for i in 0..3 {
        let lo = [
            bounds[i].proximal.minimum.si(),
            bounds[i].distal.minimum.si(),
            bounds[i].compliance.minimum.si(),
        ];
        let hi = [
            bounds[i].proximal.maximum.si(),
            bounds[i].distal.maximum.si(),
            bounds[i].compliance.maximum.si(),
        ];
        for j in 0..3 {
            assert!((lo[j] / minima[i][j] - 1.).abs() < 1e-12);
            assert!((hi[j] / maxima[i][j] - 1.).abs() < 1e-12);
        }
    }

    let fixed_cuff = CuffMeasurementRanges {
        systolic: range(cuff.systolic.minimum, cuff.systolic.minimum),
        diastolic: range(cuff.diastolic.minimum, cuff.diastolic.minimum),
        heart_rate: range(cuff.heart_rate.minimum, cuff.heart_rate.minimum),
    };
    let fixed_radii = radii.map(|r| range(r.minimum, r.minimum));
    let fixed = calibrate_outlet_ranges(
        fixed_cuff,
        range(co.minimum, co.minimum),
        range(venous.minimum, venous.minimum),
        &fixed_radii,
        range(fraction.minimum, fraction.minimum),
    )
    .unwrap();
    let point = calibrate_outlets(
        CuffMeasurements {
            systolic: cuff.systolic.minimum,
            diastolic: cuff.diastolic.minimum,
            heart_rate: cuff.heart_rate.minimum,
        },
        co.minimum,
        venous.minimum,
        &[radii[0].minimum, radii[1].minimum, radii[2].minimum],
        fraction.minimum,
    )
    .unwrap();
    for i in 0..3 {
        for (lo, actual, hi) in [
            (
                fixed[i].proximal.minimum.si(),
                point[i].proximal.si(),
                fixed[i].proximal.maximum.si(),
            ),
            (
                fixed[i].distal.minimum.si(),
                point[i].distal.si(),
                fixed[i].distal.maximum.si(),
            ),
            (
                fixed[i].compliance.minimum.si(),
                point[i].compliance.si(),
                fixed[i].compliance.maximum.si(),
            ),
        ] {
            assert!((lo / actual - 1.).abs() < 1e-12 && (hi / actual - 1.).abs() < 1e-12);
        }
    }

    let mut overlapping = cuff;
    overlapping.systolic.minimum = cuff.diastolic.maximum;
    assert!(calibrate_outlet_ranges(overlapping, co, venous, &radii, fraction).is_err());
    assert!(
        calibrate_outlet_ranges(
            cuff,
            co,
            range(pressure_from_mmhg(200.), pressure_from_mmhg(200.)),
            &radii,
            fraction
        )
        .is_err()
    );
    assert!(calibrate_outlet_ranges(cuff, co, venous, &radii, range(0.1, 1.)).is_err());
    assert!(calibrate_outlet_ranges(cuff, co, venous, &radii, range(f64::NAN, 0.2)).is_err());
    assert!(calibrate_outlet_ranges(cuff, co, venous, &radii, range(0.2, 0.1)).is_err());
    assert!(
        calibrate_outlet_ranges(
            cuff,
            range(VolumeRate::new::<cubic_meter_per_second>(0.), co.maximum),
            venous,
            &radii,
            fraction
        )
        .is_err()
    );
    assert!(calibrate_outlet_ranges(cuff, co, venous, &[], fraction).is_err());
    assert!(calibrate_outlet_ranges(cuff, co, venous, &vec![radii[0]; 100_001], fraction).is_err());
    let reversed = [range(radii[0].maximum, radii[0].minimum)];
    assert!(calibrate_outlet_ranges(cuff, co, venous, &reversed, fraction).is_err());
    let bad_radii = [
        range(Length::new::<meter>(1e-200), Length::new::<meter>(1e-200)),
        radii[1],
    ];
    assert!(calibrate_outlet_ranges(cuff, co, venous, &bad_radii, fraction).is_err());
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
