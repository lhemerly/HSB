#![cfg(feature = "elastic-cavity")]
use hemo_core::{Error, Time, uom::si::time::second};
use hemo_coupling::elastic_cavity::{
    inertial::{
        Model as Cavity, Options as PressureOptions,
        network::{Model, Options},
    },
    network_cavity::WorkBudget,
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material, Options as SolidOptions,
    dynamics::{Acceptance, DynamicBody, FixedDof},
};
use std::cell::Cell;
#[allow(dead_code)]
#[path = "../examples/support/elastic_cavity_circulation.rs"]
mod fixture;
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
fn opts() -> Options {
    Options {
        pressure: PressureOptions {
            maximum_pressure_evaluations: 8,
            pressure_perturbation_pa: 1.,
            maximum_absolute_pressure_pa: 1e6,
            pressure_tolerance_pa: 1e-8,
            inventory_tolerance_m3: 1e-12,
            relative_energy_tolerance: 1e-9,
            absolute_energy_tolerance_j: 1e-12,
            solid_acceptance: Acceptance {
                relative_energy_residual: 1e-9,
                absolute_energy_residual_j: 1e-13,
            },
        },
        network: WorkBudget {
            maximum_network_steps: 100_000,
            maximum_network_attempts: 200_000,
        },
        interface_energy_tolerance_j: 1e-9,
    }
}
fn advance<'a, 'b, 'c, 'd>(
    model: &'a Model<'b, 'c, 'd>,
    mut state: hemo_coupling::elastic_cavity::inertial::network::State<'a, 'b, 'c, 'd>,
    steps: usize,
) -> hemo_coupling::elastic_cavity::inertial::network::State<'a, 'b, 'c, 'd> {
    for _ in 0..steps {
        state = model
            .trial_step(&state, 0.002, opts(), || false)
            .unwrap_or_else(|e| panic!("{:?}, {:?}", e.cause, e.last_pressure_residual_pa))
            .commit();
    }
    state
}
#[test]
fn coupled_network_orientation_flow_and_conservation() {
    let mesh = mesh();
    let body = DynamicBody::new(
        &mesh,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1000.,
        &fixed(),
        SolidOptions {
            relative_tolerance: 1e-12,
            absolute_tolerance_n: 1e-12,
            ..SolidOptions::default()
        },
        || false,
    )
    .unwrap();
    let cavity = Cavity::new(&body, &[face(&mesh)], 1., 1e-6, || false).unwrap();
    let model = Model::new(&cavity, 1, 5e6).unwrap();
    let zero = vec![[0.; 3]; 4];
    for (pc, sign) in [(0.6, -1.), (0.1, 1.)] {
        let state = model
            .initialize(
                fixture::circulation(0.000125, false, [0.069, 0.531]),
                &zero,
                &zero,
                pc,
                || false,
            )
            .unwrap();
        let t = model
            .trial_step(&state, 0.002, opts(), || false)
            .unwrap_or_else(|e| panic!("{:?} {:?}", e.cause, e.last_pressure_residual_pa));
        let r = t.report();
        assert!(r.mean_flow_m3_s * sign > 0.);
        assert!(
            r.pressure_residual_pa.abs() <= 1e-8
                && r.circulation_source_residual_m3.abs() <= 1e-12
                && r.combined_inventory_residual_m3.abs() <= 1e-12
                && r.interface_energy_residual_j.abs() <= 1e-9
        );
        assert!(
            r.coupling_resistor_dissipation_j >= 0.
                && r.network.vessel_energy.is_some()
                && r.completed_network_steps >= r.network.steps
        );
    }
    let one = model
        .initialize(
            fixture::circulation(0.000125, false, [0.069, 0.531]),
            &zero,
            &zero,
            0.1,
            || false,
        )
        .unwrap();
    let reversed = model
        .initialize(
            fixture::circulation(0.000125, true, [0.069, 0.531]),
            &zero,
            &zero,
            0.1,
            || false,
        )
        .unwrap();
    let a = advance(&model, one, 6);
    let b = advance(&model, reversed, 6);
    assert!((a.cavity().pressure_pa() - b.cavity().pressure_pa()).abs() < 1e-8);
    assert!(
        (a.cavity().solid().displacement_m()[1][0] - b.cavity().solid().displacement_m()[1][0])
            .abs()
            < 1e-12
    );
}
#[test]
fn trials_are_atomic_and_bounded() {
    let mesh = mesh();
    let body = DynamicBody::new(
        &mesh,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1000.,
        &fixed(),
        SolidOptions {
            relative_tolerance: 1e-12,
            absolute_tolerance_n: 1e-12,
            ..SolidOptions::default()
        },
        || false,
    )
    .unwrap();
    let cavity = Cavity::new(&body, &[face(&mesh)], 1., 1e-6, || false).unwrap();
    assert!(matches!(
        Model::new(&cavity, 1, 0.),
        Err(Error::InvalidInput(_))
    ));
    let model = Model::new(&cavity, 1, 5e6).unwrap();
    let other = Model::new(&cavity, 1, 5e6).unwrap();
    let invalid = Model::new(&cavity, 2, 5e6).unwrap();
    let zero = vec![[0.; 3]; 4];
    assert!(matches!(
        invalid.initialize(
            fixture::circulation(0.000125, false, [0.069, 0.531]),
            &zero,
            &zero,
            0.1,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let mut late = fixture::circulation(0.000125, false, [0.069, 0.531]);
    late.advance(Time::new::<second>(0.001)).unwrap();
    assert!(matches!(
        model.initialize(late, &zero, &zero, 0.1, || false),
        Err(Error::InvalidInput(_))
    ));
    let state = model
        .initialize(
            fixture::circulation(0.000125, false, [0.069, 0.531]),
            &zero,
            &zero,
            0.1,
            || false,
        )
        .unwrap();
    let before = state
        .circulation()
        .network()
        .closed_checkpoint_state()
        .unwrap();
    let discarded = model.trial_step(&state, 0.002, opts(), || false).unwrap();
    assert!(discarded.report().pressure_evaluations >= 2);
    drop(discarded);
    assert_eq!(
        before,
        state
            .circulation()
            .network()
            .closed_checkpoint_state()
            .unwrap()
    );
    assert!(
        matches!(other.trial_step(&state,0.002,opts(),||false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
    );
    let mut no = opts();
    no.pressure.maximum_pressure_evaluations = 2;
    assert!(
        matches!(model.trial_step(&state,0.002,no,||false),Err(e) if matches!(e.cause,Error::ResourceLimit(_)) && e.completed_pressure_evaluations==2)
    );
    let mut budget = opts();
    budget.network.maximum_network_steps = 1;
    assert!(
        matches!(model.trial_step(&state,0.002,budget,||false),Err(e) if matches!(e.cause,Error::ResourceLimit(_)))
    );
    assert!(
        matches!(model.trial_step(&state,-0.1,opts(),||false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
    );
    assert!(
        matches!(model.trial_step(&state,0.002,opts(),||true),Err(e) if matches!(e.cause,Error::Cancelled))
    );
    let calls = Cell::new(0);
    assert!(
        matches!(model.trial_step(&state,0.002,opts(),||{calls.set(calls.get()+1);calls.get()>12}),Err(e) if matches!(e.cause,Error::Cancelled))
    );
    assert_eq!(state.time_s(), 0.);
    assert_eq!(
        before,
        state
            .circulation()
            .network()
            .closed_checkpoint_state()
            .unwrap()
    );
    assert_eq!(state.cavity().solid().displacement_m(), zero);
    let full = advance(&model, state.clone(), 6);
    let split = advance(&model, advance(&model, state.clone(), 2), 4);
    assert_eq!(
        full.cavity().pressure_pa().to_bits(),
        split.cavity().pressure_pa().to_bits()
    );
    assert_eq!(
        full.cavity().solid().displacement_m(),
        split.cavity().solid().displacement_m()
    );
    assert_eq!(
        full.circulation()
            .network()
            .closed_checkpoint_state()
            .unwrap(),
        split
            .circulation()
            .network()
            .closed_checkpoint_state()
            .unwrap()
    );
}
#[test]
fn equal_pressure_equilibrium_is_stationary() {
    let mesh = mesh();
    let body = DynamicBody::new(
        &mesh,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1000.,
        &fixed(),
        SolidOptions::default(),
        || false,
    )
    .unwrap();
    let cavity = Cavity::new(&body, &[face(&mesh)], 1., 1e-6, || false).unwrap();
    let model = Model::new(&cavity, 1, 5e6).unwrap();
    let zero = vec![[0.; 3]; 4];
    let young = 1e6;
    let nu = 0.3;
    let lambda = young * nu / ((1. + nu) * (1. - 2. * nu));
    let mu = young / (2. * (1. + nu));
    let mut displacement = zero.clone();
    displacement[1][0] = (-1. / 6.) * 0.3 / ((lambda + 2. * mu) / 6.);
    let state = model
        .initialize(
            fixture::circulation(0.000125, false, [0.3, 0.3]),
            &displacement,
            &zero,
            0.3,
            || false,
        )
        .unwrap();
    let t = model.trial_step(&state, 0.002, opts(), || false).unwrap();
    assert!(t.report().mean_flow_m3_s.abs() < 1e-14);
    let next = t.commit();
    assert!((next.cavity().pressure_pa() - 0.3).abs() < 1e-9);
}

#[test]
fn aggregate_solid_work_limit_rejects_before_network_advance() {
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
    let so = SolidOptions {
        maximum_iterations: 10_000,
        ..SolidOptions::default()
    };
    let body = DynamicBody::new(
        &mesh,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1000.,
        &[],
        so,
        || false,
    )
    .unwrap();
    let cavity = Cavity::new(&body, &[0], 1., 1e-6, || false).unwrap();
    let model = Model::new(&cavity, 1, 5e6).unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let state = model
        .initialize(
            fixture::circulation(0.000125, false, [0.069, 0.531]),
            &zero,
            &zero,
            0.1,
            || false,
        )
        .unwrap();
    let mut options = opts();
    options.pressure.maximum_pressure_evaluations = 128;
    assert!(
        matches!(model.trial_step(&state,0.002,options,||false),Err(e) if matches!(e.cause,Error::ResourceLimit(_)) && e.completed_network_steps==0 && e.completed_pressure_evaluations==0)
    );
    assert_eq!(state.time_s(), 0.);
    assert_eq!(state.cavity().solid().displacement_m(), zero);
}
