use hemo_core::Error;
use hemo_electrophysiology::beeler_reuter::{self as br, State};

fn rows(data: &str, columns: usize) -> Vec<Vec<f64>> {
    data.lines()
        .map(|line| {
            let row: Vec<f64> = line.split(',').map(|x| x.parse().unwrap()).collect();
            assert_eq!(row.len(), columns);
            assert!(row.iter().all(|x| x.is_finite()));
            row
        })
        .collect()
}

fn state(x: &[f64]) -> State {
    State {
        voltage_mv: x[0],
        m: x[1],
        h: x[2],
        j: x[3],
        calcium: x[4],
        d: x[5],
        f: x[6],
        x1: x[7],
    }
}

#[test]
fn generated_cellml_rate_probes_and_removable_singularities() {
    let probes = rows(include_str!("data/br77-rates.csv"), 17);
    assert_eq!(probes.len(), 6);
    for p in probes {
        let actual = br::rates(state(&p[1..9]), p[0]).unwrap().0;
        for (i, (&actual, expected)) in actual.iter().zip(&p[9..]).enumerate() {
            let tolerance = 1e-8 * expected.abs().max(1.0);
            assert!(
                (actual - expected).abs() <= tolerance,
                "rate {i}: {actual} vs {expected}"
            );
        }
    }
    for (v, i) in [(-47., 1), (-23., 0)] {
        let mut s = State {
            voltage_mv: v,
            ..State::default()
        };
        let at = br::rates(s, 0.).unwrap().0[i];
        s.voltage_mv = v - 1e-7;
        let left = br::rates(s, 0.).unwrap().0[i];
        s.voltage_mv = v + 1e-7;
        let right = br::rates(s, 0.).unwrap().0[i];
        assert!(at.is_finite() && (at - left).abs() < 1e-6 && (at - right).abs() < 1e-6);
    }
}

#[test]
fn single_cell_euler_refinement_against_cellml_reference() {
    let expected = rows(include_str!("data/br77-trajectory.csv"), 9);
    assert_eq!(
        expected.iter().map(|r| r[0]).collect::<Vec<_>>(),
        [0., 10., 11., 20., 50., 100., 200., 300.]
    );
    let evaluate = |dt: f64| {
        let mut value = State::default();
        let mut max_error = [0_f64; 8];
        for (index, row) in expected.iter().enumerate() {
            if index > 0 {
                let start = expected[index - 1][0];
                let steps = ((row[0] - start) / dt).round() as usize;
                let stimulus = if start == 10. { 0.5 } else { 0.0 };
                for _ in 0..steps {
                    value = br::step(value, dt, stimulus).unwrap();
                }
            }
            for (j, (actual, reference)) in value.values().iter().zip(&row[1..]).enumerate() {
                max_error[j] = max_error[j].max((actual - reference).abs());
            }
        }
        max_error
    };
    let coarse = evaluate(0.001);
    let fine = evaluate(0.0005);
    eprintln!("Beeler–Reuter Euler 0.001 ms maximum errors: {coarse:?}");
    eprintln!("Beeler–Reuter Euler 0.0005 ms maximum errors: {fine:?}");
    let limits = [0.1, 0.001, 0.001, 0.001, 1e-6, 0.001, 0.001, 0.001];
    for i in 0..8 {
        assert!(
            fine[i] < limits[i] && fine[i] < 0.6 * coarse[i],
            "component={i} coarse={coarse:?} fine={fine:?}"
        );
    }
}

#[test]
fn invalid_states_and_unstable_candidates_are_rejected() {
    let initial = State::default();
    assert!(matches!(
        br::rates(
            State {
                calcium: 0.,
                ..initial
            },
            0.
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        br::rates(State { m: 1.1, ..initial }, 0.),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        br::rates(initial, f64::NAN),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        br::step(initial, -1., 0.),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        br::step(initial, 1000., 0.),
        Err(Error::Numerical(_))
    ));
    assert_eq!(initial, State::default());
}

#[test]
fn ceps_rounded_gate_variant_matches_upstream_equations_at_a_probe() {
    let cell = State {
        voltage_mv: -20.0,
        m: 0.7,
        h: 0.2,
        j: 0.3,
        calcium: 0.0005,
        d: 0.2,
        f: 0.6,
        x1: 0.3,
    };
    // Evaluated independently using the pinned CEPS-distributed BR77.py.
    let expected = [
        15.645265896467025,
        7.161311922589874,
        -0.18736416628689834,
        -0.06916721109770456,
        0.00010886726500414337,
        0.011685071113168011,
        -0.0017702294846928764,
        0.00044471585772683285,
    ];
    let ceps = br::rates_with_variant(cell, 0.123, br::EquationVariant::CepsRoundedRates)
        .unwrap()
        .0;
    for (actual, reference) in ceps.iter().zip(expected) {
        assert!((actual - reference).abs() < 1e-11);
    }
    let default = br::rates(cell, 0.123).unwrap().0;
    let explicit_default = br::rates_with_variant(cell, 0.123, br::EquationVariant::Cellml)
        .unwrap()
        .0;
    assert_eq!(default, explicit_default);
    assert_ne!(default[5], ceps[5]);
    assert_ne!(default[6], ceps[6]);
    assert_ne!(default[7], ceps[7]);
}
