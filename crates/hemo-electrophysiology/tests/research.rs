use hemo_core::Error;
use hemo_electrophysiology::{Conductivity, DiffusionTensor, Model, Reaction, Reactivation};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::hyperelastic::{Limits as SolidLimits, Material, active};

fn tetra() -> TetrahedralMesh {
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

fn conductivity(longitudinal: f64, transverse: f64) -> Conductivity {
    Conductivity {
        fiber: [1., 0., 0.],
        longitudinal_m2_s: longitudinal,
        transverse_m2_s: transverse,
    }
}

fn close(a: f64, b: f64, tolerance: f64) {
    assert!(
        (a - b).abs() < tolerance,
        "{a} != {b} with tolerance {tolerance}"
    );
}

#[test]
fn anisotropic_tetra_operator_matches_hand_calculation_and_conserves_mass() {
    let mesh = tetra();
    let model = Model::new(
        &mesh,
        &[conductivity(3., 1.)],
        None,
        Default::default(),
        || false,
    )
    .unwrap();
    let old = model
        .initial_state(&[0., 1., 0., 0.], &[0.; 4], 2.)
        .unwrap();
    let next = model.step(&old, 0.001, &[0.; 4], || false).unwrap();
    for (observed, expected) in next.voltage().iter().zip([0.012, 0.988, 0., 0.]) {
        close(*observed, expected, 1e-14);
    }
    let total = |v: &[f64]| {
        v.iter()
            .zip(model.lumped_volumes_m3())
            .map(|(x, m)| x * m)
            .sum::<f64>()
    };
    close(total(old.voltage()), total(next.voltage()), 1e-15);
    assert_eq!(old.time_s(), 0.);
}

#[test]
fn full_tensor_diffusion_matches_hand_calculation_and_rejects_invalid_tensors() {
    let mesh = tetra();
    let tensor = DiffusionTensor {
        tensor_m2_s: [[2., 0.5, 0.], [0.5, 1., 0.], [0., 0., 0.4]],
    };
    let model =
        Model::new_with_tensors(&mesh, &[tensor], None, Default::default(), || false).unwrap();
    let old = model
        .initial_state(&[0., 1., 0., 0.], &[0.; 4], 2.)
        .unwrap();
    let next = model.step(&old, 0.001, &[0.; 4], || false).unwrap();
    for (observed, expected) in next.voltage().iter().zip([0.010, 0.992, -0.002, 0.]) {
        close(*observed, expected, 1e-14);
    }
    close(
        next.voltage()
            .iter()
            .zip(model.lumped_volumes_m3())
            .map(|(v, m)| v * m)
            .sum(),
        1. / 24.,
        1e-15,
    );
    for invalid in [
        [[2., 0.5, 0.], [0.4, 1., 0.], [0., 0., 0.4]],
        [[1., 2., 0.], [2., 1., 0.], [0., 0., 1.]],
        [[1., 0., 0.], [0., 0., 0.], [0., 0., 1.]],
        [[f64::NAN, 0., 0.], [0., 1., 0.], [0., 0., 1.]],
    ] {
        assert!(matches!(
            Model::new_with_tensors(
                &mesh,
                &[DiffusionTensor {
                    tensor_m2_s: invalid
                }],
                None,
                Default::default(),
                || false
            ),
            Err(Error::InvalidInput(_))
        ));
    }
    assert!(matches!(
        Model::new_with_tensors(&mesh, &[], None, Default::default(), || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        Model::new_with_tensors(&mesh, &[tensor], None, Default::default(), || true),
        Err(Error::Cancelled)
    ));
}

#[test]
fn activation_time_drives_bounded_cell_tension_and_existing_mechanics() {
    let mesh = tetra();
    let fibers = [[1., 0., 0.]];
    let model = Model::new(
        &mesh,
        &[conductivity(1e-12, 1e-12)],
        None,
        Default::default(),
        || false,
    )
    .unwrap();
    let mut state = model.initial_state(&[0.; 4], &[0.; 4], 0.5).unwrap();
    for _ in 0..6 {
        state = model.step(&state, 0.1, &[1.; 4], || false).unwrap();
    }
    for t in state.activation_times_s() {
        close(t.unwrap(), 0.5, 1e-12);
    }
    let tension = model.cell_tension_pa(&state, 0.4, 100.).unwrap();
    close(tension[0], 50., 1e-11);
    let solid = active::evaluate(
        &mesh,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        &[[0.; 3]; 4],
        active::Field {
            reference_fibers: &fibers,
            tension_pa: &tension,
        },
        SolidLimits::default(),
        || false,
    )
    .unwrap();
    close(solid.internal_force_n[0][0], -50. / 6., 1e-10);
    close(solid.internal_force_n[1][0], 50. / 6., 1e-10);
}

#[test]
fn repeated_activation_requires_reset_and_refractory_and_restarts_tension() {
    let mesh = tetra();
    let model = Model::new(
        &mesh,
        &[conductivity(1e-12, 1e-12)],
        None,
        Default::default(),
        || false,
    )
    .unwrap();
    let mut state = model
        .initial_state_repeating(
            &[0.; 4],
            &[0.; 4],
            0.5,
            Reactivation {
                reset_below: 0.2,
                refractory_s: 0.8,
            },
        )
        .unwrap();
    state = model.step(&state, 0.1, &[10.; 4], || false).unwrap(); // accepted crossing at 0.05 s
    assert_eq!(state.activation_counts(), &[1; 4]);
    state = model.step(&state, 0.1, &[-10.; 4], || false).unwrap(); // reset
    state = model.step(&state, 0.1, &[10.; 4], || false).unwrap(); // refractory crossing at 0.25 s
    assert_eq!(state.activation_counts(), &[1; 4]);
    state = model.step(&state, 0.1, &[-10.; 4], || false).unwrap(); // reset again
    for _ in 0..6 {
        state = model.step(&state, 0.1, &[0.; 4], || false).unwrap();
    }
    state = model.step(&state, 0.1, &[10.; 4], || false).unwrap(); // accepted crossing at 1.05 s
    assert_eq!(state.activation_counts(), &[2; 4]);
    for t in state.activation_times_s() {
        close(t.unwrap(), 0.05, 1e-12);
    }
    for t in state.last_activation_times_s() {
        close(t.unwrap(), 1.05, 1e-12);
    }
    state = model.step(&state, 0.05, &[0.; 4], || false).unwrap();
    close(
        model.cell_tension_pa(&state, 0.4, 100.).unwrap()[0],
        50.,
        1e-10,
    );
    let saved_last = state.last_activation_times_s().to_vec();
    assert!(matches!(
        model.step(&state, 0.1, &[0.; 4], || true),
        Err(Error::Cancelled)
    ));
    assert_eq!(state.activation_counts(), &[2; 4]);
    assert_eq!(state.last_activation_times_s(), saved_last);

    // The existing constructor remains one-shot even after the signal resets.
    let mut once = model.initial_state(&[0.; 4], &[0.; 4], 0.5).unwrap();
    for current in [10., -10., 10.] {
        once = model.step(&once, 0.1, &[current; 4], || false).unwrap();
    }
    assert_eq!(once.activation_counts(), &[1; 4]);
    assert!(
        model
            .initial_state_repeating(
                &[0.; 4],
                &[0.; 4],
                0.5,
                Reactivation {
                    reset_below: 0.5,
                    refractory_s: 0.0
                }
            )
            .is_err()
    );
    assert!(
        model
            .initial_state_repeating(
                &[0.; 4],
                &[0.; 4],
                0.5,
                Reactivation {
                    reset_below: 0.2,
                    refractory_s: -1.0
                }
            )
            .is_err()
    );
}

#[test]
fn threshold_noise_does_not_rearm_before_reset() {
    let mesh = tetra();
    let model = Model::new(
        &mesh,
        &[conductivity(1e-12, 1e-12)],
        None,
        Default::default(),
        || false,
    )
    .unwrap();
    let mut state = model
        .initial_state_repeating(
            &[0.; 4],
            &[0.; 4],
            0.5,
            Reactivation {
                reset_below: 0.2,
                refractory_s: 0.0,
            },
        )
        .unwrap();
    for current in [10., -6., 2.] {
        state = model.step(&state, 0.1, &[current; 4], || false).unwrap();
    }
    assert_eq!(state.activation_counts(), &[1; 4]); // 1 -> 0.4 -> 0.6, no reset
    for current in [-5., 6.] {
        state = model.step(&state, 0.1, &[current; 4], || false).unwrap();
    }
    assert_eq!(state.activation_counts(), &[2; 4]); // reset to 0.1, then cross
}

#[test]
fn initially_active_nodes_count_once_then_can_rearm() {
    let mesh = tetra();
    let model = Model::new(
        &mesh,
        &[conductivity(1e-12, 1e-12)],
        None,
        Default::default(),
        || false,
    )
    .unwrap();
    let initial = model
        .initial_state_repeating(
            &[0.6; 4],
            &[0.; 4],
            0.5,
            Reactivation {
                reset_below: 0.2,
                refractory_s: 0.15,
            },
        )
        .unwrap();
    assert_eq!(initial.activation_counts(), &[1; 4]);
    assert_eq!(initial.activation_times_s(), &[Some(0.); 4]);
    let reset = model.step(&initial, 0.1, &[-5.; 4], || false).unwrap();
    let next = model.step(&reset, 0.1, &[5.; 4], || false).unwrap();
    assert_eq!(next.activation_counts(), &[2; 4]);
    for time in next.last_activation_times_s() {
        close(time.unwrap(), 0.18, 1e-12);
    }
}

#[test]
fn rejection_and_cancellation_do_not_mutate_the_original_state() {
    let mesh = tetra();
    let model = Model::new(
        &mesh,
        &[conductivity(1., 1.)],
        None,
        Default::default(),
        || false,
    )
    .unwrap();
    let other = Model::new(
        &mesh,
        &[conductivity(1., 1.)],
        None,
        Default::default(),
        || false,
    )
    .unwrap();
    let state = model.initial_state(&[0.; 4], &[0.; 4], 0.5).unwrap();
    assert!(matches!(
        model.step(
            &state,
            model.diffusion_step_limit_s() * 1.01,
            &[0.; 4],
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        model.step(&state, 0.001, &[0.; 3], || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        other.step(&state, 0.001, &[0.; 4], || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        model.step(&state, 0.001, &[0.; 4], || true),
        Err(Error::Cancelled)
    ));
    assert_eq!(state.voltage(), &[0.; 4]);
    assert_eq!(state.time_s(), 0.);
    assert!(
        Model::new(
            &mesh,
            &[conductivity(-1., 1.)],
            None,
            Default::default(),
            || false
        )
        .is_err()
    );
}

#[test]
fn homogeneous_reaction_refines_toward_independent_rk4() {
    let mesh = tetra();
    let reaction = Reaction {
        rate_per_s: 1.,
        epsilon: 0.08,
        a: 0.7,
        b: 0.8,
    };
    let model = Model::new(
        &mesh,
        &[conductivity(0.01, 0.01)],
        Some(reaction),
        Default::default(),
        || false,
    )
    .unwrap();
    let solve = |steps: usize| {
        let mut state = model.initial_state(&[-1.; 4], &[0.1; 4], 2.).unwrap();
        for _ in 0..steps {
            state = model
                .step(&state, 0.2 / steps as f64, &[0.; 4], || false)
                .unwrap();
        }
        [state.voltage()[0], state.recovery()[0]]
    };
    let mut y = [-1.0_f64, 0.1_f64];
    let h = 0.2 / 10_000.;
    let f = |v: [f64; 2]| {
        [
            v[0] - v[0].powi(3) / 3. - v[1],
            0.08 * (v[0] + 0.7 - 0.8 * v[1]),
        ]
    };
    for _ in 0..10_000 {
        let k1 = f(y);
        let k2 = f([y[0] + h * k1[0] / 2., y[1] + h * k1[1] / 2.]);
        let k3 = f([y[0] + h * k2[0] / 2., y[1] + h * k2[1] / 2.]);
        let k4 = f([y[0] + h * k3[0], y[1] + h * k3[1]]);
        for i in 0..2 {
            y[i] += h * (k1[i] + 2. * k2[i] + 2. * k3[i] + k4[i]) / 6.;
        }
    }
    let coarse = solve(100);
    let fine = solve(200);
    let error = |a: [f64; 2]| (a[0] - y[0]).abs().max((a[1] - y[1]).abs());
    assert!(error(fine) < 0.6 * error(coarse));
}

fn cube(n: usize) -> TetrahedralMesh {
    let idx = |i: usize, j: usize, k: usize| -> u32 { ((i * (n + 1) + j) * (n + 1) + k) as u32 };
    let mut points = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            for k in 0..=n {
                points.push(Point3::new(
                    i as f64 / n as f64,
                    j as f64 / n as f64,
                    k as f64 / n as f64,
                ));
            }
        }
    }
    let mut cells = Vec::new();
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let (a, b, c, d, e, f, g, h) = (
                    idx(i, j, k),
                    idx(i + 1, j, k),
                    idx(i, j + 1, k),
                    idx(i + 1, j + 1, k),
                    idx(i, j, k + 1),
                    idx(i + 1, j, k + 1),
                    idx(i, j + 1, k + 1),
                    idx(i + 1, j + 1, k + 1),
                );
                cells.extend([
                    [a, b, d, h],
                    [a, d, c, h],
                    [a, c, g, h],
                    [a, g, e, h],
                    [a, e, f, h],
                    [a, f, b, h],
                ]);
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}

// Shared experimental harness. The cell variables are advanced externally to
// the electrical model and are not a production ionic-model implementation.
fn solve_fda_3d(n: usize, steps: usize) -> ([f64; 3], Vec<[f64; 3]>, Vec<f64>) {
    use std::f64::consts::PI;
    let mesh = cube(n);
    let scale = 1. / (6. * PI * PI);
    let tensor = DiffusionTensor {
        tensor_m2_s: [
            [1.1 * scale, 0., 0.],
            [0., 1.2 * scale, 0.],
            [0., 0., 0.3 * scale],
        ],
    };
    let model = Model::new_with_tensors(
        &mesh,
        &vec![tensor; mesh.cells().len()],
        None,
        Default::default(),
        || false,
    )
    .unwrap();
    let f: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| (PI * p.x).cos() * (2. * PI * p.y).cos() * (3. * PI * p.z).cos())
        .collect();
    let g: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| 1. + p.x * p.y.powi(2) * p.z.powi(3))
        .collect();
    let mut u1: Vec<_> = f.iter().zip(&g).map(|(f, g)| f + g).collect();
    let mut u2: Vec<_> = g.iter().map(|g| 1. / g.sqrt()).collect();
    let zeros = vec![0.; f.len()];
    let mut state = model.initial_state(&f, &zeros, 2.).unwrap();
    let final_time = 0.05;
    let dt = final_time / steps as f64;
    assert!(dt <= model.diffusion_step_limit_s());
    let mut ionic_rate = vec![0.; f.len()];
    let mut next_u1 = u1.clone();
    let mut next_u2 = u2.clone();
    for _ in 0..steps {
        for i in 0..f.len() {
            let v = state.voltage()[i];
            let gap = u1[i] - v;
            let u2_squared = u2[i] * u2[i];
            // -I_ion/Cm with u3 = 0 and beta/(chi*Cm) = -8.6/6.
            ionic_rate[i] = 0.5 * gap * u2_squared * v + (8.6 / 6.) * v;
            next_u1[i] = u1[i] + dt * (gap * gap * u2_squared + 0.5 * gap * u2_squared * v);
            next_u2[i] = u2[i] - dt * gap * u2_squared * u2[i];
        }
        let next = model.step(&state, dt, &ionic_rate, || false).unwrap();
        std::mem::swap(&mut u1, &mut next_u1);
        std::mem::swap(&mut u2, &mut next_u2);
        state = next;
    }
    let root_t = (1. + final_time).sqrt();
    let mut error = [0.; 3];
    for i in 0..f.len() {
        let exact = [
            root_t * f[i],
            (1. + final_time) * g[i] + root_t * f[i],
            1. / ((1. + final_time) * g[i].sqrt()),
        ];
        let actual = [state.voltage()[i], u1[i], u2[i]];
        for j in 0..3 {
            error[j] += model.lumped_volumes_m3()[i] * (actual[j] - exact[j]).powi(2);
        }
    }
    let fields = (0..f.len())
        .map(|i| [state.voltage()[i], u1[i], u2[i]])
        .collect();
    (
        error.map(f64::sqrt),
        fields,
        model.lumped_volumes_m3().to_vec(),
    )
}

// Run explicitly in release mode: see docs/fda-monodomain-3d-plan.md.
#[test]
#[ignore = "3D convergence study; run explicitly in release mode"]
fn fda_three_dimensional_monodomain_exact_solution() {
    let errors = [
        solve_fda_3d(6, 36).0,
        solve_fda_3d(12, 144).0,
        solve_fda_3d(24, 576).0,
    ];
    for (n, error) in [6, 12, 24].iter().zip(errors) {
        eprintln!(
            "FDA 3D n={n} V={:.12e} u1={:.12e} u2={:.12e}",
            error[0], error[1], error[2]
        );
    }
    for i in 0..3 {
        assert!(errors.iter().all(|e| e[i].is_finite()));
        assert!(
            errors[1][i] < 0.6 * errors[0][i],
            "component={i} errors={errors:?}"
        );
        assert!(
            errors[2][i] < 0.6 * errors[1][i],
            "component={i} errors={errors:?}"
        );
    }
}

// See docs/fda-monodomain-refinement-plan.md for prespecified gates.
#[test]
#[ignore = "separate 3D space/time convergence study; run in release mode"]
fn fda_three_dimensional_separate_refinement() {
    fn difference(a: &[[f64; 3]], b: &[[f64; 3]], mass: &[f64]) -> [f64; 3] {
        assert_eq!(a.len(), b.len());
        assert_eq!(a.len(), mass.len());
        let mut result = [0.; 3];
        for ((a, b), m) in a.iter().zip(b).zip(mass) {
            for j in 0..3 {
                result[j] += m * (a[j] - b[j]).powi(2);
            }
        }
        result.map(f64::sqrt)
    }
    let times: Vec<_> = [36, 72, 144, 288, 576]
        .iter()
        .map(|&steps| solve_fda_3d(12, steps))
        .collect();
    let delta: Vec<_> = times
        .windows(2)
        .map(|w| difference(&w[0].1, &w[1].1, &w[0].2))
        .collect();
    for (label, d) in ["36-72", "72-144", "144-288", "288-576"].iter().zip(&delta) {
        eprintln!(
            "FDA temporal {label}: V={:.12e} u1={:.12e} u2={:.12e}",
            d[0], d[1], d[2]
        );
    }
    let ratios: Vec<[f64; 3]> = delta
        .windows(2)
        .map(|w| std::array::from_fn(|i| w[0][i] / w[1][i]))
        .collect();
    for (i, r) in ratios.iter().enumerate() {
        eprintln!(
            "FDA temporal ratio {i}: V={:.9} u1={:.9} u2={:.9}",
            r[0], r[1], r[2]
        );
    }
    let grids = [6, 12, 24, 48];
    let mut errors = Vec::new();
    for n in grids {
        let e = solve_fda_3d(n, 2304).0;
        eprintln!(
            "FDA fixed-time-step spatial n={n}: V={:.12e} u1={:.12e} u2={:.12e}",
            e[0], e[1], e[2]
        );
        errors.push(e);
    }
    for i in 0..3 {
        let orders: Vec<_> = errors
            .windows(2)
            .map(|e| (e[0][i] / e[1][i]).log2())
            .collect();
        eprintln!("FDA spatial component {i} adjacent observed orders: {orders:?}");
    }
    assert!(errors.iter().flatten().all(|e| e.is_finite() && *e > 0.));
    assert!(
        (errors[2][0] / errors[3][0]).log2() >= 1.8,
        "prespecified voltage spatial rate < 1.8: {errors:?}"
    );
    for ratio in &ratios[1..] {
        for value in ratio {
            assert!(
                (1.8..=2.2).contains(value),
                "prespecified first-order temporal ratio failed: {ratios:?}"
            );
        }
    }
}

#[test]
fn manufactured_no_flux_diffusion_refines_in_space_and_time() {
    // u(x,t)=cos(pi*x)*exp(-0.1*pi^2*t) on [0,1]^3 has zero
    // normal gradient on every face and a closed-form diffusion solution.
    let error = |n| {
        let mesh = cube(n);
        let coefficients = vec![conductivity(0.1, 0.1); mesh.cells().len()];
        let model = Model::new(&mesh, &coefficients, None, Default::default(), || false).unwrap();
        let initial: Vec<_> = mesh
            .vertices_m()
            .iter()
            .map(|p| (std::f64::consts::PI * p.x).cos())
            .collect();
        let zeros = vec![0.; initial.len()];
        let mut state = model.initial_state(&initial, &zeros, 2.).unwrap();
        let final_time = 0.05;
        let steps = (final_time / (0.5 * model.diffusion_step_limit_s())).ceil() as usize;
        for _ in 0..steps {
            state = model
                .step(&state, final_time / steps as f64, &zeros, || false)
                .unwrap();
        }
        let decay = (-0.1 * std::f64::consts::PI.powi(2) * final_time).exp();
        let weighted_error = state
            .voltage()
            .iter()
            .zip(&initial)
            .zip(model.lumped_volumes_m3())
            .map(|((actual, base), mass)| mass * (actual - base * decay).powi(2))
            .sum::<f64>();
        weighted_error.sqrt()
    };
    let coarse = error(4);
    let medium = error(8);
    let fine = error(16);
    eprintln!(
        "manufactured diffusion L2 coarse={coarse:.12e} medium={medium:.12e} fine={fine:.12e}"
    );
    assert!(medium < 0.6 * coarse, "coarse={coarse} medium={medium}");
    assert!(fine < 0.6 * medium, "medium={medium} fine={fine}");
}

#[test]
fn manufactured_coupled_reaction_diffusion_refines() {
    // Prescribed source cancels reaction in the voltage equation. Recovery has
    // its own nonzero analytic trajectory and influences that source.
    let error = |n| {
        let mesh = cube(n);
        let coefficients = vec![conductivity(0.1, 0.1); mesh.cells().len()];
        let model = Model::new(
            &mesh,
            &coefficients,
            Some(Reaction {
                rate_per_s: 2.,
                epsilon: 0.2,
                a: 0.,
                b: 0.,
            }),
            Default::default(),
            || false,
        )
        .unwrap();
        let base: Vec<_> = mesh
            .vertices_m()
            .iter()
            .map(|p| (std::f64::consts::PI * p.x).cos())
            .collect();
        let zeros = vec![0.; base.len()];
        let mut state = model.initial_state(&base, &zeros, 2.).unwrap();
        let lambda = 0.1 * std::f64::consts::PI.powi(2);
        let final_time = 0.05;
        let steps = (final_time / (0.5 * model.diffusion_step_limit_s())).ceil() as usize;
        let dt = final_time / steps as f64;
        for i in 0..steps {
            let t = i as f64 * dt;
            let decay = (-lambda * t).exp();
            let current: Vec<_> = base
                .iter()
                .map(|b| {
                    let u = b * decay;
                    let w = 0.4 * b * (1. - decay) / lambda;
                    -2. * (u - u.powi(3) / 3. - w)
                })
                .collect();
            state = model.step(&state, dt, &current, || false).unwrap();
        }
        let decay = (-lambda * final_time).exp();
        state
            .voltage()
            .iter()
            .zip(state.recovery())
            .zip(&base)
            .zip(model.lumped_volumes_m3())
            .map(|(((u, w), b), mass)| {
                let expected_u = b * decay;
                let expected_w = 0.4 * b * (1. - decay) / lambda;
                mass * ((u - expected_u).powi(2) + (w - expected_w).powi(2))
            })
            .sum::<f64>()
            .sqrt()
    };
    let coarse = error(4);
    let medium = error(8);
    let fine = error(16);
    eprintln!("manufactured coupled L2 coarse={coarse:.12e} medium={medium:.12e} fine={fine:.12e}");
    assert!(
        medium < 0.6 * coarse && fine < 0.6 * medium,
        "coarse={coarse} medium={medium} fine={fine}"
    );
}

#[test]
fn local_stimulus_produces_delayed_activation_in_reduced_excitable_tissue() {
    let mesh = cube(8);
    let coefficients = vec![conductivity(0.05, 0.05); mesh.cells().len()];
    let model = Model::new(
        &mesh,
        &coefficients,
        Some(Reaction {
            rate_per_s: 20.,
            epsilon: 0.08,
            a: 0.7,
            b: 0.8,
        }),
        Default::default(),
        || false,
    )
    .unwrap();
    let n = mesh.vertices_m().len();
    let mut state = model
        .initial_state(&vec![-1.2; n], &vec![-0.625; n], 0.)
        .unwrap();
    let source: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| if p.x < 0.26 { 100. } else { 0. })
        .collect();
    let zero = vec![0.; n];
    let final_time = 2.0;
    let steps = (final_time / (model.diffusion_step_limit_s() * 0.5).min(0.002)).ceil() as usize;
    let dt = final_time / steps as f64;
    for i in 0..steps {
        let current = if i as f64 * dt < 0.04 { &source } else { &zero };
        state = model.step(&state, dt, current, || false).unwrap();
    }
    let near = mesh
        .vertices_m()
        .iter()
        .zip(state.activation_times_s())
        .filter(|(p, _)| p.x == 0.)
        .filter_map(|(_, t)| *t)
        .fold(f64::INFINITY, f64::min);
    let far = mesh
        .vertices_m()
        .iter()
        .zip(state.activation_times_s())
        .filter(|(p, _)| p.x == 1.)
        .filter_map(|(_, t)| *t)
        .fold(f64::INFINITY, f64::min);
    eprintln!(
        "activation near={near} far={far}; final range={:?}",
        state
            .voltage()
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), u| (
                lo.min(*u),
                hi.max(*u)
            ))
    );
    assert!(
        near.is_finite() && far.is_finite() && far > near + 0.01,
        "near={near} far={far}"
    );
}

#[test]
fn separated_stimuli_produce_two_activation_waves_in_reduced_tissue() {
    let mesh = cube(8);
    let coefficients = vec![conductivity(0.05, 0.05); mesh.cells().len()];
    let model = Model::new(
        &mesh,
        &coefficients,
        Some(Reaction {
            rate_per_s: 20.,
            epsilon: 0.08,
            a: 0.7,
            b: 0.8,
        }),
        Default::default(),
        || false,
    )
    .unwrap();
    let n = mesh.vertices_m().len();
    let mut state = model
        .initial_state_repeating(
            &vec![-1.2; n],
            &vec![-0.625; n],
            0.,
            Reactivation {
                reset_below: -0.3,
                refractory_s: 0.4,
            },
        )
        .unwrap();
    let source: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| if p.x < 0.26 { 100. } else { 0. })
        .collect();
    let zero = vec![0.; n];
    let steps = (4.0 / (model.diffusion_step_limit_s() * 0.5).min(0.002)).ceil() as usize;
    let dt = 4.0 / steps as f64;
    for i in 0..steps {
        let t = i as f64 * dt;
        let current = if t < 0.04 || (2.0..2.04).contains(&t) {
            &source
        } else {
            &zero
        };
        state = model.step(&state, dt, current, || false).unwrap();
    }
    for x in [0., 1.] {
        let face: Vec<_> = mesh
            .vertices_m()
            .iter()
            .enumerate()
            .filter(|(_, p)| p.x == x)
            .collect();
        let twice = face
            .iter()
            .filter(|(i, _)| state.activation_counts()[*i] == 2)
            .count();
        assert_eq!(
            twice,
            face.len(),
            "x={x}, activated twice={twice}/{}",
            face.len()
        );
    }
    let near = mesh
        .vertices_m()
        .iter()
        .zip(state.last_activation_times_s())
        .filter(|(p, _)| p.x == 0.)
        .filter_map(|(_, t)| *t)
        .fold(f64::INFINITY, f64::min);
    let far = mesh
        .vertices_m()
        .iter()
        .zip(state.last_activation_times_s())
        .filter(|(p, _)| p.x == 1.)
        .filter_map(|(_, t)| *t)
        .fold(f64::INFINITY, f64::min);
    eprintln!("second synthetic activation near={near} far={far}");
    assert!(near.is_finite() && far > near + 0.01);
}
