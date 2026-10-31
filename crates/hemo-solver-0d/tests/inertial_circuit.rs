use hemo_core::{
    Pressure, Volume,
    boundary::{Compliance, Resistance},
    uom::si::{pressure::pascal, volume::cubic_meter},
};
use hemo_solver_0d::{
    IntegratorOptions,
    circuit::{Compartment, PressureLaw},
    inertial_circuit::{InertialCircuit, InertialEdge, JunctionArm, ResistiveJunction},
};

fn chamber() -> Compartment {
    Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(0.),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(1.).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    }
}

#[test]
fn directional_massless_junction_balances_flow_and_connects_graph() {
    let arm = |compartment, forward, reverse| JunctionArm {
        compartment,
        toward_junction: Resistance::from_si(forward).unwrap(),
        from_junction: Resistance::from_si(reverse).unwrap(),
    };
    let junction = ResistiveJunction {
        arms: vec![arm(0, 1., 2.), arm(1, 2., 4.), arm(2, 4., 8.)],
    };
    let model = InertialCircuit::new_with_junctions(
        vec![chamber(); 3],
        vec![],
        vec![],
        vec![junction.clone()],
        1.,
    )
    .unwrap();
    let s = model.junction_states(0., &[3., 1., 2.]).unwrap();
    assert!((s[0].pressure_pa - 28. / 11.).abs() < 1e-13);
    for (actual, expected) in s[0]
        .flows_m3_s
        .iter()
        .zip([5. / 11., -17. / 44., -3. / 44.])
    {
        assert!((actual - expected).abs() < 1e-13);
    }
    assert!(s[0].flows_m3_s.iter().sum::<f64>().abs() < 1e-13);
    let reversed = model.junction_states(0., &[1., 3., 2.]).unwrap();
    assert!(reversed[0].flows_m3_s[0] < 0. && reversed[0].flows_m3_s[1] > 0.);
    assert!(reversed[0].flows_m3_s.iter().sum::<f64>().abs() < 1e-13);
    let initial = [3., 1., 2.].map(Volume::new::<cubic_meter>);
    let result = model
        .simulate(&initial, &[], &[0., 0.1, 0.2], Default::default())
        .unwrap();
    for volumes in result.volumes_m3 {
        assert!((volumes.iter().sum::<f64>() - 6.).abs() < 1e-12);
    }
    let duplicate = ResistiveJunction {
        arms: vec![junction.arms[0], junction.arms[0]],
    };
    assert!(
        InertialCircuit::new_with_junctions(
            vec![chamber(); 3],
            vec![],
            vec![],
            vec![duplicate],
            1.
        )
        .is_err()
    );
    assert!(
        InertialCircuit::new_with_junctions(vec![chamber(); 4], vec![], vec![], vec![junction], 1.)
            .is_err()
    );
}

#[test]
fn lossless_inertance_preserves_analytic_energy() {
    let model = InertialCircuit::new(
        vec![chamber(); 2],
        vec![],
        vec![InertialEdge {
            resistance: None,
            ..edge()
        }],
        1.,
    )
    .unwrap();
    let initial = [2., 1.].map(Volume::new::<cubic_meter>);
    let times: Vec<_> = (0..=400).map(|i| i as f64 * 0.02).collect();
    let result = model
        .simulate(
            &initial,
            &[0.],
            &times,
            IntegratorOptions {
                relative_tolerance: 1e-11,
                absolute_tolerance: 1e-12,
                maximum_step_seconds: 0.01,
                ..Default::default()
            },
        )
        .unwrap();
    for (i, t) in times.iter().enumerate() {
        let v = &result.volumes_m3[i];
        let q = result.inertial_flows_m3_s[i][0];
        assert!((v[0] + v[1] - 3.).abs() < 1e-12);
        assert!((v[0] - v[1] - (2_f64.sqrt() * t).cos()).abs() < 2e-9);
        assert!((q - (2_f64.sqrt() * t).sin() / 2_f64.sqrt()).abs() < 2e-9);
        assert!((0.5 * (v[0] * v[0] + v[1] * v[1] + q * q) - 2.5).abs() < 2e-9);
    }
}
fn edge() -> InertialEdge {
    InertialEdge {
        from: 0,
        to: 1,
        resistance: Some(Resistance::from_si(2.).unwrap()),
        inertance_pa_s2_per_m3: 1.,
    }
}

#[test]
fn damped_solution_conserves_volume_and_dissipates_energy() {
    let model = InertialCircuit::new(vec![chamber(); 2], vec![], vec![edge()], 1.).unwrap();
    let times: Vec<_> = (0..=400).map(|i| i as f64 * 0.02).collect();
    let initial = [
        Volume::new::<cubic_meter>(2.),
        Volume::new::<cubic_meter>(1.),
    ];
    let result = model
        .simulate(
            &initial,
            &[0.],
            &times,
            IntegratorOptions {
                relative_tolerance: 1e-11,
                absolute_tolerance: 1e-12,
                maximum_step_seconds: 0.01,
                ..Default::default()
            },
        )
        .unwrap();
    let mut previous_energy = 2.5;
    let mut minimum_flow: f64 = 0.;
    for (i, t) in times.iter().enumerate() {
        let v = &result.volumes_m3[i];
        let q = result.inertial_flows_m3_s[i][0];
        let decay = (-t).exp();
        let expected_delta = decay * (t.cos() + t.sin());
        let expected_flow = decay * t.sin();
        assert!((v[0] + v[1] - 3.).abs() < 2e-12);
        assert!((v[0] - v[1] - expected_delta).abs() < 2e-9);
        assert!((q - expected_flow).abs() < 2e-9);
        let energy = 0.5 * (v[0] * v[0] + v[1] * v[1] + q * q);
        assert!(energy <= previous_energy + 1e-11);
        let dissipated = 0.25 + (-2. * t).exp() * (-2. + (2. * t).cos() - (2. * t).sin()) / 4.;
        assert!((energy - 2.5 + dissipated).abs() < 2e-9);
        previous_energy = energy;
        minimum_flow = minimum_flow.min(q);
    }
    assert!(minimum_flow < -0.01);
}

#[test]
fn invalid_graphs_states_and_work_are_rejected() {
    assert!(InertialCircuit::new(vec![chamber(); 2], vec![], vec![], 1.).is_err());
    assert!(
        InertialCircuit::new(
            vec![chamber(); 2],
            vec![],
            vec![InertialEdge { from: 2, ..edge() }],
            1.
        )
        .is_err()
    );
    assert!(
        InertialCircuit::new(
            vec![chamber(); 2],
            vec![],
            vec![InertialEdge {
                inertance_pa_s2_per_m3: 0.,
                ..edge()
            }],
            1.
        )
        .is_err()
    );
    assert!(InertialCircuit::new(vec![chamber(); 2], vec![], vec![edge()], f64::NAN).is_err());
    let model = InertialCircuit::new(vec![chamber(); 2], vec![], vec![edge()], 1.).unwrap();
    let volumes = [
        Volume::new::<cubic_meter>(2.),
        Volume::new::<cubic_meter>(1.),
    ];
    assert!(
        model
            .simulate(&volumes, &[], &[0., 1.], Default::default())
            .is_err()
    );
    assert!(
        model
            .simulate(&volumes, &[f64::NAN], &[0., 1.], Default::default())
            .is_err()
    );
    assert!(
        model
            .simulate(
                &volumes,
                &[0.],
                &[0., 1.],
                IntegratorOptions {
                    maximum_attempts: 1,
                    ..Default::default()
                }
            )
            .is_err()
    );
}

#[test]
fn different_flow_state_scales_preserve_physical_trajectory() {
    let a = InertialCircuit::new(vec![chamber(); 2], vec![], vec![edge()], 1.).unwrap();
    let b = InertialCircuit::new(vec![chamber(); 2], vec![], vec![edge()], 0.1).unwrap();
    let volumes = [
        Volume::new::<cubic_meter>(2.),
        Volume::new::<cubic_meter>(1.),
    ];
    let times: Vec<_> = (0..=100).map(|i| i as f64 * 0.01).collect();
    let options = IntegratorOptions {
        relative_tolerance: 1e-11,
        absolute_tolerance: 1e-12,
        ..Default::default()
    };
    let a = a.simulate(&volumes, &[0.2], &times, options).unwrap();
    let b = b.simulate(&volumes, &[0.2], &times, options).unwrap();
    for i in 0..times.len() {
        assert!((a.volumes_m3[i][0] - b.volumes_m3[i][0]).abs() < 2e-9);
        assert!((a.inertial_flows_m3_s[i][0] - b.inertial_flows_m3_s[i][0]).abs() < 2e-9);
    }
}
