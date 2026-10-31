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
