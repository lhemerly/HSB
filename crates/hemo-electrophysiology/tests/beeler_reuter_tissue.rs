use hemo_core::Error;
use hemo_electrophysiology::{
    Conductivity, Model as DiffusionModel, Reaction,
    beeler_reuter::{self as br, State as CellState},
    beeler_reuter_tissue::{Model as TissueModel, WorkLimits},
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use std::cell::Cell;

fn box_mesh(nx: usize, ny: usize, nz: usize, h: f64) -> TetrahedralMesh {
    let idx = |i: usize, j: usize, k: usize| ((i * (ny + 1) + j) * (nz + 1) + k) as u32;
    let mut vertices = Vec::new();
    for i in 0..=nx {
        for j in 0..=ny {
            for k in 0..=nz {
                vertices.push(Point3::new(i as f64 * h, j as f64 * h, k as f64 * h));
            }
        }
    }
    let mut cells = Vec::new();
    for i in 0..nx {
        for j in 0..ny {
            for k in 0..nz {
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
    TetrahedralMesh::new(vertices, cells, Default::default(), || false).unwrap()
}

fn single_tetra() -> TetrahedralMesh {
    TetrahedralMesh::new(
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(0.001, 0., 0.),
            Point3::new(0., 0.001, 0.),
            Point3::new(0., 0., 0.001),
        ],
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap()
}
fn conductivity() -> Conductivity {
    Conductivity {
        fiber: [1., 0., 0.],
        longitudinal_m2_s: 1.15e-4,
        transverse_m2_s: 1.5e-5,
    }
}
fn limits(mesh: &TetrahedralMesh) -> WorkLimits {
    WorkLimits {
        maximum_nodal_updates: mesh.vertices_m().len(),
        maximum_cell_applications: mesh.cells().len(),
    }
}
fn data(data: &str) -> Vec<Vec<f64>> {
    data.lines()
        .map(|line| line.split(',').map(|x| x.parse().unwrap()).collect())
        .collect()
}

#[test]
fn uniform_single_step_and_transactional_guards() {
    let mesh = single_tetra();
    let diffusion =
        DiffusionModel::new(&mesh, &[conductivity()], None, Default::default(), || false).unwrap();
    let tissue = TissueModel::new(&diffusion).unwrap();
    let initial_cells = [CellState::default(); 4];
    let old = tissue
        .initial_state(&initial_cells, -40., None, || false)
        .unwrap();
    let result = tissue
        .step(&old, 5e-7, &[0.5; 4], limits(&mesh), || false)
        .unwrap();
    let expected = br::step(CellState::default(), 0.0005, 0.5)
        .unwrap()
        .values();
    for cell in result.cells() {
        for (i, (a, b)) in cell.values().iter().zip(expected).enumerate() {
            assert!((a - b).abs() < if i == 0 { 1e-11 } else { 1e-12 });
        }
    }
    assert_eq!(old.time_s(), 0.);
    assert_eq!(old.cells(), &initial_cells);
    let other = TissueModel::new(&diffusion).unwrap();
    assert!(matches!(
        other.step(&old, 5e-7, &[0.; 4], limits(&mesh), || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        tissue.step(&old, 5e-7, &[0.; 3], limits(&mesh), || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        tissue.step(
            &old,
            diffusion.diffusion_step_limit_s() * 2.,
            &[0.; 4],
            limits(&mesh),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        tissue.step(
            &old,
            5e-7,
            &[0.; 4],
            WorkLimits {
                maximum_nodal_updates: 3,
                ..limits(&mesh)
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        tissue.step(
            &old,
            5e-7,
            &[0.; 4],
            WorkLimits {
                maximum_cell_applications: 0,
                ..limits(&mesh)
            },
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        tissue.initial_state(&[CellState::default(); 3], -40., None, || false),
        Err(Error::InvalidInput(_))
    ));
    let mut invalid = initial_cells;
    invalid[1].calcium = 0.;
    assert!(matches!(
        tissue.initial_state(&invalid, -40., None, || false),
        Err(Error::InvalidInput(_))
    ));
    let polls = Cell::new(0usize);
    let cancelled = || {
        polls.set(polls.get() + 1);
        polls.get() >= 3
    };
    assert!(matches!(
        tissue.step(&old, 5e-7, &[0.; 4], limits(&mesh), cancelled),
        Err(Error::Cancelled)
    ));
    let late_polls = Cell::new(0usize);
    let late_cancelled = || {
        late_polls.set(late_polls.get() + 1);
        late_polls.get() >= 7
    };
    assert!(matches!(
        tissue.step(&old, 5e-7, &[0.; 4], limits(&mesh), late_cancelled),
        Err(Error::Cancelled)
    ));
    assert!(late_polls.get() >= 7);
    assert_eq!(old.time_s(), 0.);
    assert_eq!(old.cells(), &initial_cells);
    assert!(
        old.electrical()
            .activation_times_s()
            .iter()
            .all(Option::is_none)
    );
    let larger_mesh = box_mesh(1, 1, 1, 0.0005);
    let larger_diffusion = DiffusionModel::new(
        &larger_mesh,
        &vec![conductivity(); larger_mesh.cells().len()],
        None,
        Default::default(),
        || false,
    )
    .unwrap();
    let larger_tissue = TissueModel::new(&larger_diffusion).unwrap();
    let larger_cells = vec![CellState::default(); larger_mesh.vertices_m().len()];
    let larger_old = larger_tissue
        .initial_state(&larger_cells, -40., None, || false)
        .unwrap();
    assert!(matches!(
        larger_tissue.step(
            &larger_old,
            5e-7,
            &vec![0.; larger_cells.len()],
            WorkLimits {
                maximum_cell_applications: larger_mesh.cells().len() - 1,
                ..limits(&larger_mesh)
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert_eq!(larger_old.cells(), larger_cells);
    let diffusion_reaction = DiffusionModel::new(
        &mesh,
        &[conductivity()],
        Some(Reaction {
            rate_per_s: 1.,
            epsilon: 1.,
            a: 0.,
            b: 1.,
        }),
        Default::default(),
        || false,
    )
    .unwrap();
    assert!(matches!(
        TissueModel::new(&diffusion_reaction),
        Err(Error::InvalidInput(_))
    ));
}

#[test]
#[ignore = "300 ms reference trajectory; run explicitly in release mode"]
fn homogeneous_tissue_matches_cellml_reference() {
    let mesh = single_tetra();
    let diffusion =
        DiffusionModel::new(&mesh, &[conductivity()], None, Default::default(), || false).unwrap();
    let tissue = TissueModel::new(&diffusion).unwrap();
    let mut state = tissue
        .initial_state(&[CellState::default(); 4], -40., None, || false)
        .unwrap();
    let rows = data(include_str!("data/br77-trajectory.csv"));
    let mut max = [0_f64; 8];
    let dt_ms = 0.0005;
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.len(), 9);
        if i > 0 {
            let start = rows[i - 1][0];
            let steps = ((row[0] - start) / dt_ms).round() as usize;
            let pulse = if start == 10. { 0.5 } else { 0. };
            for _ in 0..steps {
                state = tissue
                    .step(&state, dt_ms / 1000., &[pulse; 4], limits(&mesh), || false)
                    .unwrap();
            }
        }
        for c in state.cells() {
            for (j, (actual, reference)) in c.values().iter().zip(&row[1..]).enumerate() {
                max[j] = max[j].max((actual - reference).abs());
            }
        }
    }
    eprintln!("BR77 uniform tissue max CellML reference errors: {max:?}");
    for (error, limit) in max
        .iter()
        .zip([0.1, 0.001, 0.001, 0.001, 1e-6, 0.001, 0.001, 0.001])
    {
        assert!(*error < limit, "{max:?}");
    }
}

#[test]
#[ignore = "synthetic 3D tissue propagation refinement; run explicitly in release mode"]
fn paced_slab_wave_propagation_and_temporal_refinement() {
    let mesh = box_mesh(12, 2, 2, 0.0005);
    let diffusion = DiffusionModel::new(
        &mesh,
        &vec![conductivity(); mesh.cells().len()],
        None,
        Default::default(),
        || false,
    )
    .unwrap();
    let tissue = TissueModel::new(&diffusion).unwrap();
    let initial = vec![CellState::default(); mesh.vertices_m().len()];
    let pulse: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| if p.x <= 0.0015 + 1e-14 { 0.5 } else { 0. })
        .collect();
    let no_pulse = vec![0.; pulse.len()];
    let solve = |dt_ms: f64| {
        let mut state = tissue
            .initial_state(&initial, -40., None, || false)
            .unwrap();
        let steps = (35. / dt_ms).round() as usize;
        let pulse_steps = (1. / dt_ms).round() as usize;
        for i in 0..steps {
            state = tissue
                .step(
                    &state,
                    dt_ms / 1000.,
                    if i < pulse_steps { &pulse } else { &no_pulse },
                    limits(&mesh),
                    || false,
                )
                .unwrap();
        }
        let mut near = Vec::new();
        let mut far = Vec::new();
        for (p, t) in mesh
            .vertices_m()
            .iter()
            .zip(state.electrical().activation_times_s())
        {
            if p.x == 0. {
                near.push(*t);
            }
            if (p.x - 0.006).abs() < 1e-14 {
                far.push(*t);
            }
        }
        (near, far)
    };
    let coarse = solve(0.0005);
    let fine = solve(0.00025);
    eprintln!("BR77 slab coarse near={:?} far={:?}", coarse.0, coarse.1);
    eprintln!("BR77 slab fine near={:?} far={:?}", fine.0, fine.1);
    let mean = |v: &[Option<f64>]| -> f64 {
        assert_eq!(v.len(), 9);
        assert!(v.iter().all(Option::is_some), "unactivated face: {v:?}");
        v.iter().map(|t| t.unwrap()).sum::<f64>() / v.len() as f64
    };
    let (cn, cf, fn_, ff) = (
        mean(&coarse.0),
        mean(&coarse.1),
        mean(&fine.0),
        mean(&fine.1),
    );
    assert!(
        cf - cn >= 0.002 && ff - fn_ >= 0.002,
        "coarse {cn} {cf}; fine {fn_} {ff}"
    );
    assert!(
        (cn - fn_).abs() < 0.001 && (cf - ff).abs() < 0.001,
        "coarse {cn} {cf}; fine {fn_} {ff}"
    );
}
