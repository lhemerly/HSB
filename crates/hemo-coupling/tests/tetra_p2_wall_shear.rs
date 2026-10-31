#![cfg(feature = "p2-surface-traction")]
use hemo_core::Error;
use hemo_coupling::tetra_p2_wall_shear::{WallShearFrame, wall_shear_history};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::tetra_p2::{Model, Options};

fn mesh(shift: f64, reordered: bool) -> TetrahedralMesh {
    TetrahedralMesh::new(
        vec![
            Point3::new(shift, 0., 0.),
            Point3::new(shift + 1., 0., 0.),
            Point3::new(shift, 1., 0.),
            Point3::new(shift, 0., 1.),
        ],
        vec![if reordered {
            [0, 2, 1, 3]
        } else {
            [0, 1, 2, 3]
        }],
        Default::default(),
        || false,
    )
    .unwrap()
}
fn bottom(mesh: &TetrahedralMesh) -> usize {
    mesh.boundary_faces()
        .iter()
        .position(|face| {
            face.vertices()
                .iter()
                .all(|&v| mesh.vertices_m()[v as usize].z == 0.)
        })
        .unwrap()
}
fn frame(mesh: &TetrahedralMesh, shift: f64, sign: f64, time: f64) -> WallShearFrame {
    let model = Model::new(mesh, 0, Options::default(), || false).unwrap();
    let velocity: Vec<_> = model
        .nodes_m()
        .iter()
        .map(|p| {
            [
                sign * p.z * (2. + p.x - shift),
                0.,
                sign * 3. * (p.x - shift),
            ]
        })
        .collect();
    let state = model
        .initialize_with_pressure(&velocity, &[0., 1000., 2000., 3000.], time)
        .unwrap();
    WallShearFrame::evaluate(&state, &[bottom(mesh)], || false).unwrap()
}
#[test]
fn quadratic_gradients_and_symmetric_wall_shear_are_sampled_on_moving_mesh() {
    let m = mesh(0., false);
    let f = frame(&m, 0., 1., 0.);
    assert_eq!(f.samples().len(), 3);
    for sample in f.samples() {
        let x = sample.position_m[0];
        let g = sample.velocity_gradient_per_second;
        assert!((g[0][2] - (2. + x)).abs() < 1e-12);
        assert!((g[2][0] - 3.).abs() < 1e-12);
        assert!((sample.fluid_on_wall_tangential_traction_pa[0] - 0.004 * (5. + x)).abs() < 1e-12);
        assert!(sample.fluid_on_wall_tangential_traction_pa[1].abs() < 1e-12);
        assert!(sample.fluid_on_wall_tangential_traction_pa[2].abs() < 1e-12);
    }
    let shifted = mesh(2., false);
    let g = frame(&shifted, 2., -1., 2.);
    let metrics = wall_shear_history(&[&f, &g], 6, || false).unwrap();
    for (sample, metric) in f.samples().iter().zip(metrics) {
        let expected = 0.004 * (5. + sample.position_m[0]);
        assert!((metric.metrics.time_averaged_wss_pa - expected).abs() < 1e-12);
        assert!((metric.metrics.oscillatory_shear_index.unwrap() - 0.5).abs() < 1e-12);
        assert!((metric.metrics.peak_wss_pa - expected).abs() < 1e-12);
    }
}
#[test]
fn rejects_invalid_selection_time_topology_budget_and_cancellation() {
    let m = mesh(0., false);
    let f = frame(&m, 0., 1., 0.);
    let g = frame(&m, 0., 1., 1.);
    let model = Model::new(&m, 0, Options::default(), || false).unwrap();
    let state = model
        .initialize(&vec![[0.; 3]; model.nodes_m().len()], 0.)
        .unwrap();
    let face = bottom(&m);
    assert!(WallShearFrame::evaluate(&state, &[face, face], || false).is_err());
    assert!(WallShearFrame::evaluate(&state, &[999], || false).is_err());
    assert!(matches!(
        WallShearFrame::evaluate(&state, &[face], || true),
        Err(Error::Cancelled)
    ));
    assert!(wall_shear_history(&[&f], 100, || false).is_err());
    assert!(wall_shear_history(&[&f, &f], 100, || false).is_err());
    assert!(matches!(
        wall_shear_history(&[&f, &g], 5, || false),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        wall_shear_history(&[&f, &g], 100, || true),
        Err(Error::Cancelled)
    ));
    let reordered = mesh(0., true);
    let h = frame(&reordered, 0., 1., 2.);
    assert!(wall_shear_history(&[&f, &h], 100, || false).is_err());
    let zero = frame(&m, 0., 0., 2.);
    let zero2 = frame(&m, 0., 0., 3.);
    assert!(
        wall_shear_history(&[&zero, &zero2], 100, || false)
            .unwrap()
            .iter()
            .all(|x| x.metrics.oscillatory_shear_index.is_none())
    );
}
