#![cfg(feature = "elastic-cavity")]
use hemo_core::Error;
use hemo_coupling::elastic_cavity::inertial::{Model, Options};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material, Options as SolidOptions,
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
fn face(mesh: &TetrahedralMesh) -> usize {
    mesh.boundary_faces()
        .iter()
        .position(|f| {
            let mut v = f.vertices();
            v.sort_unstable();
            v == [1, 2, 3]
        })
        .unwrap()
}
fn fixed() -> Vec<FixedDof> {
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
fn solid_options() -> SolidOptions {
    SolidOptions {
        relative_tolerance: 1e-12,
        absolute_tolerance_n: 1e-12,
        ..SolidOptions::default()
    }
}
fn options() -> Options {
    Options {
        maximum_pressure_evaluations: 8,
        pressure_perturbation_pa: 1.,
        maximum_absolute_pressure_pa: 1e6,
        pressure_tolerance_pa: 1e-10,
        inventory_tolerance_m3: 1e-12,
        relative_energy_tolerance: 1e-9,
        absolute_energy_tolerance_j: 1e-12,
        solid_acceptance: Acceptance {
            relative_energy_residual: 1e-9,
            absolute_energy_residual_j: 1e-13,
        },
    }
}
fn material() -> Material {
    Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    }
}
fn advance<'model, 'body, 'mesh>(
    model: &'model Model<'body, 'mesh>,
    mut state: hemo_coupling::elastic_cavity::inertial::State<'model, 'body, 'mesh>,
    steps: usize,
) -> hemo_coupling::elastic_cavity::inertial::State<'model, 'body, 'mesh> {
    for _ in 0..steps {
        state = model
            .trial_step(&state, 0.001, options(), || false)
            .unwrap()
            .commit();
    }
    state
}
fn run(steps: usize, p0: f64, v0: f64) -> (f64, f64, f64) {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, material(), 1000., &fixed(), solid_options(), || {
        false
    })
    .unwrap();
    let model = Model::new(&body, &[face(&mesh)], 1., 1e-6, || false).unwrap();
    let g = model.volume_gradient_m2()[1][0];
    assert!((g + 1. / 6.).abs() < 1e-14);
    let zero = vec![[0.; 3]; 4];
    assert!(matches!(
        model.initialize(&zero, &zero, -1e6, || false),
        Err(Error::InvalidInput(_))
    ));
    let mut vel = zero.clone();
    vel[1][0] = v0;
    let mut s = model.initialize(&zero, &vel, p0, || false).unwrap();
    let initial = s.fluid_energy_j() + s.solid().kinetic_energy_j() + s.solid().strain_energy_j();
    let mut drift: f64 = 0.;
    for _ in 0..steps {
        let t = model
            .trial_step(&s, 0.05 / steps as f64, options(), || false)
            .unwrap_or_else(|e| panic!("{:?} {:?}", e.cause, e.last_pressure_residual_pa));
        let r = t.report();
        assert!(
            r.pressure_evaluations <= 8
                && r.pressure_residual_pa.abs() <= 1e-10
                && r.fluid_inventory_residual_m3.abs() <= 1e-12
                && r.pressure_work_residual_j.abs() < 1e-12
                && r.combined_energy_residual_j.abs() < 1e-12
        );
        s = t.commit();
        drift = drift.max(
            ((s.fluid_energy_j() + s.solid().kinetic_energy_j() + s.solid().strain_energy_j())
                / initial
                - 1.)
                .abs(),
        );
    }
    let nu = 0.3;
    let e = 1e6;
    let lambda = e * nu / ((1. + nu) * (1. - 2. * nu));
    let mu = e / (2. * (1. + nu));
    let k = (lambda + 2. * mu) / 6.;
    let m = 1000. / 24.;
    let omega: f64 = ((k + g * g / 1e-6) / m).sqrt();
    let equilibrium = g * p0 / (k + g * g / 1e-6);
    let exact = equilibrium * (1. - (omega * 0.05).cos()) + v0 / omega * (omega * 0.05).sin();
    let exact_p = p0 - g * exact / 1e-6;
    (
        (s.solid().displacement_m()[1][0] - exact).abs() / equilibrium.abs(),
        (s.pressure_pa() - exact_p).abs() / p0.abs(),
        drift,
    )
}
#[test]
fn sealed_pressure_and_inertial_wall_converge_and_conserve() {
    let a = run(100, 100., 0.);
    let b = run(200, 100., 0.);
    let c = run(400, 100., 0.);
    assert!(
        a.0 / b.0 > 3.5
            && b.0 / c.0 > 3.5
            && a.1 / b.1 > 3.5
            && b.1 / c.1 > 3.5
            && c.0 < 1e-4
            && c.2 < 1e-8,
        "{a:?} {b:?} {c:?}"
    );
    let d = run(400, -100., 0.0002);
    assert!(d.0 < 1e-4 && d.2 < 1e-8, "{d:?}");
}
#[test]
fn equilibrium_split_and_invalid_states_are_atomic() {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, material(), 1000., &fixed(), solid_options(), || {
        false
    })
    .unwrap();
    let f = face(&mesh);
    assert!(matches!(
        Model::new(&body, &[f, f], 1., 1e-6, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        Model::new(&body, &[usize::MAX], 1., 1e-6, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        Model::new(&body, &[f], 1., 0., || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        Model::new(&body, &[f], 1., 1e-6, || true),
        Err(Error::Cancelled)
    ));
    let model = Model::new(&body, &[f], 1., 1e-6, || false).unwrap();
    let second = Model::new(&body, &[f], 1., 1e-6, || false).unwrap();
    let zero = vec![[0.; 3]; 4];
    let equilibrium = model.initialize(&zero, &zero, 0., || false).unwrap();
    let t = model
        .trial_step(&equilibrium, 0.001, options(), || false)
        .unwrap();
    assert_eq!(t.report().pressure_evaluations, 1);
    let t = t.commit();
    assert_eq!(t.pressure_pa(), 0.);
    assert_eq!(t.solid().displacement_m(), zero);
    let initial = model.initialize(&zero, &zero, 100., || false).unwrap();
    assert!(
        matches!(second.trial_step(&initial,0.001,options(),||false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
    );
    let mut limited = options();
    limited.maximum_pressure_evaluations = 2;
    assert!(
        matches!(model.trial_step(&initial,0.001,limited,||false),Err(e) if matches!(e.cause,Error::ResourceLimit(_)) && e.completed_pressure_evaluations==2)
    );
    let mut invalid = options();
    invalid.pressure_perturbation_pa = 0.;
    assert!(
        matches!(model.trial_step(&initial,0.001,invalid,||false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
    );
    assert!(
        matches!(model.trial_step(&initial,-1.,options(),||false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
    );
    assert!(
        matches!(model.trial_step(&initial,0.001,options(),||true),Err(e) if matches!(e.cause,Error::Cancelled))
    );
    let calls = Cell::new(0);
    assert!(
        matches!(model.trial_step(&initial,0.001,options(),||{calls.set(calls.get()+1);calls.get()>6}),Err(e) if matches!(e.cause,Error::Cancelled))
    );
    assert_eq!(initial.time_s(), 0.);
    assert_eq!(initial.pressure_pa(), 100.);
    assert_eq!(initial.solid().displacement_m(), zero);
    let full = advance(&model, initial.clone(), 12);
    let split = advance(&model, advance(&model, initial.clone(), 5), 7);
    assert_eq!(full.pressure_pa().to_bits(), split.pressure_pa().to_bits());
    assert_eq!(
        full.solid().displacement_m(),
        split.solid().displacement_m()
    );
}

#[test]
fn coupled_work_limit_and_solid_iteration_failure_reject_without_commit() {
    let mut points = Vec::new();
    for z in 0..=3 {
        for y in 0..=3 {
            for x in 0..=3 {
                points.push(Point3::new(x as f64, y as f64, z as f64));
            }
        }
    }
    let idx = |x: usize, y: usize, z: usize| -> u32 { (z * 16 + y * 4 + x) as u32 };
    let mut cells = Vec::new();
    for z in 0..3 {
        for y in 0..3 {
            for x in 0..3 {
                for order in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut p = [x, y, z];
                    let a = idx(p[0], p[1], p[2]);
                    p[order[0]] += 1;
                    let b = idx(p[0], p[1], p[2]);
                    p[order[1]] += 1;
                    let c = idx(p[0], p[1], p[2]);
                    p[order[2]] += 1;
                    let d = idx(p[0], p[1], p[2]);
                    cells.push([a, b, c, d]);
                }
            }
        }
    }
    let mesh = TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap();
    let solid = SolidOptions {
        maximum_iterations: 10_000,
        ..solid_options()
    };
    let body = DynamicBody::new(&mesh, material(), 1000., &[], solid, || false).unwrap();
    let model = Model::new(&body, &[0], 1., 1e-6, || false).unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let state = model.initialize(&zero, &zero, 10., || false).unwrap();
    let mut limits = options();
    limits.maximum_pressure_evaluations = 128;
    assert!(
        matches!(model.trial_step(&state,0.001,limits,||false),Err(e) if matches!(e.cause,Error::ResourceLimit(_)) && e.completed_pressure_evaluations==0)
    );
    assert_eq!(state.time_s(), 0.);
    assert_eq!(state.solid().displacement_m(), zero);
    let short = SolidOptions {
        maximum_iterations: 1,
        ..solid_options()
    };
    let body = DynamicBody::new(&mesh, material(), 1000., &[], short, || false).unwrap();
    let model = Model::new(&body, &[0], 1., 1e-6, || false).unwrap();
    let state = model.initialize(&zero, &zero, 10., || false).unwrap();
    assert!(
        matches!(model.trial_step(&state,0.01,options(),||false),Err(e) if matches!(e.cause,Error::ResourceLimit(_)) && e.completed_pressure_evaluations==0)
    );
    assert_eq!(state.time_s(), 0.);
    assert_eq!(state.solid().displacement_m(), zero);
}
