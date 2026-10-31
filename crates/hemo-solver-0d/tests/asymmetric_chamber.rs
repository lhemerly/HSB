use hemo_core::{
    Time, Volume,
    boundary::Resistance,
    uom::si::{time::second, volume::cubic_meter},
};
use hemo_solver_0d::{
    IntegratorOptions,
    circuit::{AsymmetricElastance, ClosedLoop, Compartment, Connection, Elastance, PressureLaw},
};

fn law() -> AsymmetricElastance {
    AsymmetricElastance {
        minimum_pa_per_m3: 1e7,
        maximum_pa_per_m3: 3e8,
        period: Time::new::<second>(0.8),
        start_seconds: 0.08,
        contraction_seconds: 0.12,
        relaxation_seconds: 0.28,
    }
}

#[test]
fn timing_validation_waveform_and_derivative() {
    let e = law();
    e.validate().unwrap();
    assert_eq!(e.at(0.), e.minimum_pa_per_m3);
    assert_eq!(e.at(0.08), e.minimum_pa_per_m3);
    assert!((e.at(0.2) - e.maximum_pa_per_m3).abs() < 1e-6);
    assert!((e.at(0.48) - e.minimum_pa_per_m3).abs() < 1e-6);
    for t in [0.02, 0.1, 0.15, 0.24, 0.37, 0.55, 0.85] {
        let h = 1e-7;
        let derivative = (e.at(t + h) - e.at(t - h)) / (2. * h);
        assert!((derivative - e.rate(t)).abs() < 2.0);
        assert!((e.at(t) - e.at(t + e.period.value)).abs() < 1e-6);
    }
    for invalid in [
        AsymmetricElastance {
            start_seconds: -0.1,
            ..e
        },
        AsymmetricElastance {
            contraction_seconds: 0.,
            ..e
        },
        AsymmetricElastance {
            relaxation_seconds: f64::NAN,
            ..e
        },
        AsymmetricElastance {
            relaxation_seconds: 0.7,
            ..e
        },
        AsymmetricElastance {
            maximum_pa_per_m3: 1.,
            ..e
        },
    ] {
        assert!(invalid.validate().is_err());
    }
    let symmetric = Elastance {
        minimum_pa_per_m3: e.minimum_pa_per_m3,
        maximum_pa_per_m3: e.maximum_pa_per_m3,
        period: e.period,
        active_fraction: 0.3,
        phase: 0.1,
    };
    let equal = AsymmetricElastance {
        contraction_seconds: 0.12,
        relaxation_seconds: 0.12,
        ..e
    };
    for i in 0..1000 {
        let t = i as f64 * 0.001;
        assert!((symmetric.at(t) - equal.at(t)).abs() < 1e-6);
    }
}

#[test]
fn active_energy_and_volume_balance_across_cycles() {
    let chamber = |e| Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-5),
        pressure_law: PressureLaw::AsymmetricChamber { elastance: e },
    };
    let e = law();
    let model = ClosedLoop::new(
        vec![
            chamber(e),
            chamber(AsymmetricElastance {
                maximum_pa_per_m3: e.minimum_pa_per_m3,
                ..e
            }),
        ],
        vec![Connection {
            from: 0,
            to: 1,
            forward_resistance: Resistance::from_si(1e8).unwrap(),
            reverse_resistance: Resistance::from_si(3e8).unwrap(),
        }],
    )
    .unwrap();
    let initial = [
        Volume::new::<cubic_meter>(1e-4),
        Volume::new::<cubic_meter>(1.2e-4),
    ];
    let times: Vec<_> = (0..=400).map(|i| i as f64 * 0.004).collect();
    let trajectory = model
        .simulate_with_energy(
            &initial,
            &times,
            IntegratorOptions {
                absolute_tolerance: 1e-15,
                relative_tolerance: 1e-9,
                ..Default::default()
            },
            1e4,
        )
        .unwrap();
    let initial_energy: f64 = trajectory.stored_energy_j[0].iter().sum();
    for i in 0..times.len() {
        let volume: f64 = trajectory.volumes_m3[i].iter().sum();
        let energy: f64 = trajectory.stored_energy_j[i].iter().sum();
        let work: f64 = trajectory.cumulative_activation_j[i].iter().sum();
        let dissipation = trajectory.cumulative_dissipation_j[i][0];
        assert!((volume - 2.2e-4).abs() < 1e-17);
        assert!((energy - initial_energy - work + dissipation).abs() < 1e-7);
    }
    let scaled = model.with_scaled_chamber_elastance(0, 2., 3.).unwrap();
    let PressureLaw::AsymmetricChamber { elastance } = scaled.compartments()[0].pressure_law else {
        panic!("wrong law")
    };
    assert_eq!(elastance.minimum_pa_per_m3, 2. * e.minimum_pa_per_m3);
    assert_eq!(elastance.maximum_pa_per_m3, 3. * e.maximum_pa_per_m3);
}
