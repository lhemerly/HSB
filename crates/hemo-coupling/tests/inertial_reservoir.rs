#![cfg(feature = "elastic-cavity")]
use hemo_core::Error;
use hemo_coupling::elastic_cavity::inertial::{
    Model as Cavity, Options,
    reservoir::{Model, State},
};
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
fn mat() -> Material {
    Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    }
}
fn solid_opts() -> SolidOptions {
    SolidOptions {
        relative_tolerance: 1e-12,
        absolute_tolerance_n: 1e-12,
        ..SolidOptions::default()
    }
}
fn opts() -> Options {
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
fn energy(s: &State<'_, '_, '_, '_>) -> f64 {
    s.cavity().solid().kinetic_energy_j()
        + s.cavity().solid().strain_energy_j()
        + s.cavity().fluid_energy_j()
        + s.reservoir_energy_j()
}
fn advance<'a, 'b, 'c, 'd>(
    model: &'a Model<'b, 'c, 'd>,
    mut state: State<'a, 'b, 'c, 'd>,
    steps: usize,
) -> State<'a, 'b, 'c, 'd> {
    for _ in 0..steps {
        state = model
            .trial_step(&state, 0.001, opts(), || false)
            .unwrap()
            .commit();
    }
    state
}
#[test]
fn forward_and_reverse_flows_conserve_inventory_and_energy() {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, mat(), 1000., &fixed(), solid_opts(), || false).unwrap();
    let cavity = Cavity::new(&body, &[face(&mesh)], 1., 1e-6, || false).unwrap();
    let model = Model::new(&cavity, 1., 1e-6, 1e5).unwrap();
    let zero = vec![[0.; 3]; 4];
    for (pc, pr, sign) in [(100., 200., 1.), (100., 0., -1.)] {
        let mut vel = zero.clone();
        vel[1][0] = 0.0002;
        let mut s = model.initialize(&zero, &vel, pc, pr, || false).unwrap();
        let e0 = energy(&s);
        let mut diss = 0.;
        for i in 0..100 {
            let trial = model.trial_step(&s, 0.0005, opts(), || false).unwrap();
            let r = *trial.report();
            if i == 0 {
                assert!(sign * r.mean_flow_m3_s > 0.);
            }
            assert!(
                r.total_inventory_residual_m3.abs() < 1e-12
                    && r.cavity_balance_residual_m3.abs() < 1e-12
                    && r.reservoir_balance_residual_m3.abs() < 1e-12
                    && r.total_energy_residual_j.abs() < 1e-10
                    && r.pressure_work_residual_j.abs() < 1e-10
                    && r.resistor_dissipation_j >= 0.
            );
            diss += r.resistor_dissipation_j;
            s = trial.commit();
        }
        assert!((energy(&s) + diss - e0).abs() / e0 < 1e-8);
    }
}
#[test]
fn equilibrium_split_and_failure_preserve_joint_state() {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, mat(), 1000., &fixed(), solid_opts(), || false).unwrap();
    let cavity = Cavity::new(&body, &[face(&mesh)], 1., 1e-6, || false).unwrap();
    assert!(matches!(
        Model::new(&cavity, 1., 1e-6, 0.),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        Model::new(&cavity, 1., 0., 1e5),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        Model::new(&cavity, 0., 1e-6, 1e5),
        Err(Error::InvalidInput(_))
    ));
    let model = Model::new(&cavity, 1., 1e-6, 1e5).unwrap();
    let other = Model::new(&cavity, 1., 1e-6, 1e5).unwrap();
    let zero = vec![[0.; 3]; 4];
    assert!(matches!(
        model.initialize(&zero, &zero, 0., -1e6, || false),
        Err(Error::InvalidInput(_))
    ));
    let eq = model.initialize(&zero, &zero, 0., 0., || false).unwrap();
    let t = model.trial_step(&eq, 0.001, opts(), || false).unwrap();
    assert_eq!(t.report().mean_flow_m3_s, 0.);
    let eq = t.commit();
    assert_eq!(eq.reservoir_pressure_pa(), 0.);
    assert_eq!(eq.cavity().solid().displacement_m(), zero);
    let young = 1e6;
    let nu = 0.3;
    let lambda = young * nu / ((1. + nu) * (1. - 2. * nu));
    let mu = young / (2. * (1. + nu));
    let mut equilibrium_displacement = zero.clone();
    equilibrium_displacement[1][0] = (-1. / 6.) * 100. / ((lambda + 2. * mu) / 6.);
    let equilibrium = model
        .initialize(&equilibrium_displacement, &zero, 100., 100., || false)
        .unwrap();
    let stationary = model
        .trial_step(&equilibrium, 0.001, opts(), || false)
        .unwrap();
    assert!(stationary.report().mean_flow_m3_s.abs() < 1e-15);
    let stationary = stationary.commit();
    assert!(
        (stationary.cavity().solid().displacement_m()[1][0] - equilibrium_displacement[1][0]).abs()
            < 1e-14
    );
    let state = model
        .initialize(&zero, &zero, 100., 200., || false)
        .unwrap();
    let mut limited = opts();
    limited.maximum_pressure_evaluations = 2;
    assert!(
        matches!(model.trial_step(&state,0.001,limited,||false),Err(e) if matches!(e.cause,Error::ResourceLimit(_)) && e.completed_pressure_evaluations==2)
    );
    assert!(
        matches!(other.trial_step(&state,0.001,opts(),||false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
    );
    assert!(
        matches!(model.trial_step(&state,-1.,opts(),||false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
    );
    assert!(
        matches!(model.trial_step(&state,0.001,opts(),||true),Err(e) if matches!(e.cause,Error::Cancelled))
    );
    let calls = Cell::new(0);
    assert!(
        matches!(model.trial_step(&state,0.001,opts(),||{calls.set(calls.get()+1);calls.get()>8}),Err(e) if matches!(e.cause,Error::Cancelled))
    );
    let full = advance(&model, state.clone(), 12);
    let split = advance(&model, advance(&model, state.clone(), 5), 7);
    assert_eq!(
        full.reservoir_pressure_pa().to_bits(),
        split.reservoir_pressure_pa().to_bits()
    );
    assert_eq!(
        full.cavity().pressure_pa().to_bits(),
        split.cavity().pressure_pa().to_bits()
    );
    assert_eq!(
        full.cavity().solid().displacement_m(),
        split.cavity().solid().displacement_m()
    );
    assert_eq!(state.time_s(), 0.);
    assert_eq!(state.reservoir_pressure_pa(), 200.);
    assert_eq!(state.cavity().solid().displacement_m(), zero);
}

#[test]
fn aggregate_work_budget_rejects_before_any_candidate() {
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
        ..solid_opts()
    };
    let body = DynamicBody::new(&mesh, mat(), 1000., &[], solid, || false).unwrap();
    let cavity = Cavity::new(&body, &[0], 1., 1e-6, || false).unwrap();
    let model = Model::new(&cavity, 1., 1e-6, 1e5).unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let state = model.initialize(&zero, &zero, 10., 20., || false).unwrap();
    let mut limits = opts();
    limits.maximum_pressure_evaluations = 128;
    assert!(
        matches!(model.trial_step(&state,0.001,limits,||false),Err(e) if matches!(e.cause,Error::ResourceLimit(_)) && e.completed_pressure_evaluations==0)
    );
    assert_eq!(state.time_s(), 0.);
    assert_eq!(state.cavity().solid().displacement_m(), zero);
}
