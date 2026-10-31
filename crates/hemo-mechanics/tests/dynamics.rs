use hemo_core::Error;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material, Options,
    dynamics::{Acceptance, DynamicBody, FixedDof},
};
use std::cell::Cell;
fn mesh() -> TetrahedralMesh {
    TetrahedralMesh::new(
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(0., 0., 1.),
        ],
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap()
}
fn material() -> Material {
    Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    }
}
fn options() -> Options {
    Options {
        relative_tolerance: 1e-12,
        absolute_tolerance_n: 1e-12,
        ..Options::default()
    }
}
fn acceptance() -> Acceptance {
    Acceptance {
        relative_energy_residual: 1e-9,
        absolute_energy_residual_j: 1e-15,
    }
}
fn constraints() -> Vec<FixedDof> {
    (0..4)
        .flat_map(|vertex| {
            (0..3).filter_map(move |axis| {
                if vertex == 1 && axis == 0 {
                    None
                } else {
                    Some(FixedDof { vertex, axis })
                }
            })
        })
        .collect()
}
fn advance<'body, 'mesh>(
    mut state: hemo_mechanics::dynamics::State<'body, 'mesh>,
    n: usize,
    force: &[[f64; 3]],
) -> hemo_mechanics::dynamics::State<'body, 'mesh> {
    for _ in 0..n {
        state = state
            .trial_step(0.001, force, || false)
            .unwrap()
            .commit(acceptance())
            .unwrap();
    }
    state
}
fn run_oscillator(steps: usize) -> (f64, f64) {
    let mesh = mesh();
    let b = DynamicBody::new(&mesh, material(), 1000., &constraints(), options(), || {
        false
    })
    .unwrap();
    let mut u = vec![[0.; 3]; 4];
    u[1][0] = 0.001;
    let zero = vec![[0.; 3]; 4];
    let mut s = b.initial_state(&u, &zero, &zero, || false).unwrap();
    let start = s.kinetic_energy_j() + s.strain_energy_j();
    let dt = 0.05 / steps as f64;
    let mut max_drift: f64 = 0.;
    for _ in 0..steps {
        s = s
            .trial_step(dt, &zero, || false)
            .unwrap()
            .commit(acceptance())
            .unwrap();
        max_drift =
            max_drift.max(((s.kinetic_energy_j() + s.strain_energy_j()) / start - 1.).abs());
    }
    let e = 1e6;
    let nu = 0.3;
    let lambda = e * nu / ((1. + nu) * (1. - 2. * nu));
    let mu = e / (2. * (1. + nu));
    let omega: f64 = ((lambda + 2. * mu) * 4. / 1000_f64).sqrt();
    (
        ((s.displacement_m()[1][0] - 0.001 * (omega * 0.05).cos()) / 0.001).abs(),
        max_drift,
    )
}
#[test]
fn oscillator_converges_and_conserves_energy() {
    let a = run_oscillator(100);
    let b = run_oscillator(200);
    let c = run_oscillator(400);
    assert!(
        a.0 / b.0 > 3.5 && b.0 / c.0 > 3.5 && c.0 < 1e-4,
        "{a:?} {b:?} {c:?}"
    );
    assert!(c.1 < 1e-9, "{c:?}");
}

#[test]
fn frequency_bound_covers_stiffness_and_checks_work() {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, material(), 1000., &constraints(), options(), || {
        false
    })
    .unwrap();
    let bound = body
        .angular_frequency_upper_bound_rad_s(144, || false)
        .unwrap();
    let nu = 0.3;
    let lambda = 1e6 * nu / ((1. + nu) * (1. - 2. * nu));
    let mu = 1e6 / (2. * (1. + nu));
    let exact = ((lambda + 2. * mu) * 4. / 1000_f64).sqrt();
    assert!((bound / exact - 1.).abs() < 1e-12);
    assert!(matches!(
        body.angular_frequency_upper_bound_rad_s(143, || false),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        body.angular_frequency_upper_bound_rad_s(144, || true),
        Err(Error::Cancelled)
    ));
    let calls = Cell::new(0);
    assert!(matches!(
        body.angular_frequency_upper_bound_rad_s(144, || {
            calls.set(calls.get() + 1);
            calls.get() > 1
        }),
        Err(Error::Cancelled)
    ));
    let heavier = DynamicBody::new(&mesh, material(), 4000., &constraints(), options(), || {
        false
    })
    .unwrap();
    assert!(
        (heavier
            .angular_frequency_upper_bound_rad_s(144, || false)
            .unwrap()
            / bound
            - 0.5)
            .abs()
            < 1e-12
    );
    let all_fixed: Vec<_> = (0..4)
        .flat_map(|vertex| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let fixed =
        DynamicBody::new(&mesh, material(), 1000., &all_fixed, options(), || false).unwrap();
    assert_eq!(
        fixed
            .angular_frequency_upper_bound_rad_s(144, || false)
            .unwrap(),
        0.
    );

    let free = DynamicBody::new(&mesh, material(), 1000., &[], options(), || false).unwrap();
    let upper = free
        .angular_frequency_upper_bound_rad_s(144, || false)
        .unwrap();
    for seed in 1..=12 {
        let u: Vec<[f64; 3]> = (0..4)
            .map(|v| std::array::from_fn(|i| ((seed * (v * 3 + i + 1)) as f64).sin() * 1e-5))
            .collect();
        let evaluation =
            hemo_mechanics::evaluate(&mesh, material(), &u, options(), || false).unwrap();
        let energy: f64 = u
            .iter()
            .zip(evaluation.internal_force_n)
            .flat_map(|(u, f)| u.iter().zip(f).map(|(a, b)| a * b))
            .sum();
        let mass: f64 = u
            .iter()
            .zip(free.lumped_mass_kg())
            .map(|(u, m)| m * u.iter().map(|x| x * x).sum::<f64>())
            .sum();
        assert!(energy <= upper * upper * mass * (1. + 1e-12));
    }
}
#[test]
fn forced_work_and_reactions_obey_discrete_balance() {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, material(), 1000., &constraints(), options(), || {
        false
    })
    .unwrap();
    let zero = vec![[0.; 3]; 4];
    let mut state = body.initial_state(&zero, &zero, &zero, || false).unwrap();
    let mut cumulative_work = 0.;
    for step in 1..101 {
        let mut force = zero.clone();
        force[1][0] = step as f64 / 100.;
        let trial = state.trial_step(0.0005, &force, || false).unwrap();
        let d = trial.diagnostics();
        cumulative_work += d.external_work_j;
        assert!(d.energy_residual_j.abs() < 1e-12);
        let acceleration = trial.commit(acceptance()).unwrap();
        let total_reaction: f64 = dummy_reaction(&acceleration, &body, &mesh, &force);
        assert!(total_reaction.abs() < 1e-7);
        state = acceleration;
    }
    let energy = state.kinetic_energy_j() + state.strain_energy_j();
    assert!((energy - cumulative_work).abs() < 1e-9 * energy);
}
// Independently check global momentum via a separate elastic-force evaluation.
fn dummy_reaction(
    s: &hemo_mechanics::dynamics::State<'_, '_>,
    body: &DynamicBody<'_>,
    mesh: &TetrahedralMesh,
    load: &[[f64; 3]],
) -> f64 {
    let e = hemo_mechanics::evaluate(mesh, material(), s.displacement_m(), options(), || false)
        .unwrap();
    let mut sum = 0.;
    for (i, applied) in load.iter().enumerate() {
        let reaction = if i == 1 {
            0.
        } else {
            e.internal_force_n[i][0] - applied[0]
        };
        sum += body.lumped_mass_kg()[i] * s.acceleration_m_s2()[i][0] - applied[0] - reaction;
    }
    sum
}
#[test]
fn free_rigid_translation_and_split_replay() {
    let mesh = mesh();
    let b = DynamicBody::new(&mesh, material(), 1000., &[], options(), || false).unwrap();
    let zero = vec![[0.; 3]; 4];
    let vel = vec![[0.03, -0.01, 0.02]; 4];
    let start = b.initial_state(&zero, &vel, &zero, || false).unwrap();
    let full = advance(start.clone(), 20, &zero);
    let split = advance(advance(start.clone(), 7, &zero), 13, &zero);
    assert_eq!(full.displacement_m(), split.displacement_m());
    assert_eq!(full.velocity_m_s(), split.velocity_m_s());
    for u in full.displacement_m() {
        for (component, speed) in u.iter().zip(vel[0]) {
            assert!((*component - speed * 0.02).abs() < 1e-12);
        }
    }
    assert!(full.strain_energy_j() < 1e-20);
    assert_eq!(start.time_s(), 0.);
}
#[test]
fn rejects_inputs_work_and_cancellation_atomically() {
    let mesh = mesh();
    let fixed = constraints();
    let b = DynamicBody::new(&mesh, material(), 1000., &fixed, options(), || false).unwrap();
    let zero = vec![[0.; 3]; 4];
    let s = b.initial_state(&zero, &zero, &zero, || false).unwrap();
    let equilibrium = s
        .trial_step(0.001, &zero, || false)
        .unwrap()
        .commit(acceptance())
        .unwrap();
    assert_eq!(equilibrium.displacement_m(), zero);
    assert_eq!(equilibrium.velocity_m_s(), zero);
    assert!(matches!(
        DynamicBody::new(&mesh, material(), 0., &fixed, options(), || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        DynamicBody::new(
            &mesh,
            material(),
            1000.,
            &[fixed[0], fixed[0]],
            options(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let mut u = zero.clone();
    u[0][0] = 1e-4;
    assert!(matches!(
        b.initial_state(&u, &zero, &zero, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        s.trial_step(0., &zero, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        s.trial_step(0.1, &[], || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        s.trial_step(0.001, &zero, || true),
        Err(Error::Cancelled)
    ));
    let calls = Cell::new(0);
    assert!(matches!(
        s.trial_step(0.001, &zero, || {
            calls.set(calls.get() + 1);
            calls.get() > 3
        }),
        Err(Error::Cancelled)
    ));
    let mut limited = options();
    limited.maximum_cell_applications = 1;
    assert!(matches!(
        DynamicBody::new(&mesh, material(), 1000., &fixed, limited, || false),
        Err(Error::ResourceLimit(_))
    ));
    let t = s.trial_step(0.001, &zero, || false).unwrap();
    assert!(matches!(
        t.commit(Acceptance {
            relative_energy_residual: f64::NAN,
            absolute_energy_residual_j: 0.
        }),
        Err(Error::InvalidInput(_))
    ));
    assert_eq!(s.time_s(), 0.);
    assert_eq!(s.displacement_m(), zero);
    assert_eq!(s.velocity_m_s(), zero);
}

#[test]
fn insufficient_iteration_budget_rejects_nontrivial_system_without_mutation() {
    let points = vec![
        Point3::new(0., 0., 0.),
        Point3::new(1., 0., 0.),
        Point3::new(0., 1., 0.),
        Point3::new(0., 0., 1.),
        Point3::new(1., 1., 1.),
    ];
    let mesh = TetrahedralMesh::new(
        points,
        vec![[0, 1, 2, 3], [1, 2, 3, 4]],
        Default::default(),
        || false,
    )
    .unwrap();
    let options = Options {
        maximum_iterations: 1,
        ..options()
    };
    let body = DynamicBody::new(&mesh, material(), 1000., &[], options, || false).unwrap();
    let zero = vec![[0.; 3]; 5];
    let state = body.initial_state(&zero, &zero, &zero, || false).unwrap();
    let mut force = zero.clone();
    force[1] = [3., 1., -2.];
    force[4] = [-1., 4., 0.5];
    assert!(matches!(
        state.trial_step(0.01, &force, || false),
        Err(Error::ResourceLimit(_))
    ));
    assert_eq!(state.time_s(), 0.);
    assert_eq!(state.displacement_m(), zero);
    assert_eq!(state.velocity_m_s(), zero);
}
