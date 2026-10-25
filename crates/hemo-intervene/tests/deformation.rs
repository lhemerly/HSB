mod common;
use hemo_core::Error;
use hemo_geom::{
    Point3, Vector3,
    centerline::{Branch, CenterlineGraph, CenterlineNode},
};
use hemo_intervene::{
    Capsule, CpuDeformer, DeformationOptions, ExpansionField, MeshDeformer, VertexWeights,
};

#[test]
fn capsule_distance_gradient_and_rounded_ends() {
    let field = ExpansionField::new(
        vec![Capsule::new(Point3::origin(), Point3::new(0.0, 0.0, 0.01), 0.003).unwrap()],
        0.0,
    )
    .unwrap();
    let middle = field.sample(Point3::new(0.004, 0.0, 0.005)).unwrap();
    assert!((middle.distance_m - 0.001).abs() < 1e-15);
    assert!((middle.gradient - Vector3::x()).norm() < 1e-15);
    let end = field.sample(Point3::new(0.0, 0.003, 0.014)).unwrap();
    assert!((end.distance_m - 0.002).abs() < 1e-15);
    assert!((end.gradient - Vector3::new(0.0, 0.6, 0.8)).norm() < 1e-15);
    assert_eq!(
        field.sample(Point3::new(0.0, 0.0, 0.005)).unwrap().gradient,
        Vector3::zeros()
    );
    assert!(field.sample(Point3::new(f64::NAN, 0.0, 0.0)).is_err());
}

#[test]
fn smooth_union_analytic_gradient_matches_finite_differences() {
    let capsules = [-0.001, 0.001]
        .map(|x| Capsule::new(Point3::new(x, 0.0, 0.0), Point3::new(x, 0.0, 0.01), 0.003).unwrap());
    for blend in [0.0, 0.002] {
        let field = ExpansionField::new(capsules.to_vec(), blend).unwrap();
        for p in [
            Point3::new(0.0004, 0.001, 0.005),
            Point3::new(0.003, 0.004, 0.012),
        ] {
            let result = field.sample(p).unwrap();
            for axis in 0..3 {
                let mut plus = p;
                plus[axis] += 1e-8;
                let mut minus = p;
                minus[axis] -= 1e-8;
                let derivative = (field.sample(plus).unwrap().distance_m
                    - field.sample(minus).unwrap().distance_m)
                    / 2e-8;
                assert!((derivative - result.gradient[axis]).abs() < 1e-7);
            }
        }
    }
}

#[test]
fn branch_interval_preserves_corners_and_uses_arc_length() {
    let graph = CenterlineGraph::new(
        vec![
            CenterlineNode {
                position_m: Point3::origin(),
                radius_m: 0.001,
            },
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.01),
                radius_m: 0.001,
            },
            CenterlineNode {
                position_m: Point3::new(0.02, 0.0, 0.01),
                radius_m: 0.001,
            },
        ],
        vec![Branch {
            id: 7,
            nodes: vec![0, 1, 2],
        }],
    )
    .unwrap();
    let field = ExpansionField::from_branch(&graph, 7, 0.2, 0.8, 0.002, 0.0001).unwrap();
    assert_eq!(field.capsules().len(), 2);
    assert!((field.capsules()[0].a() - Point3::new(0.0, 0.0, 0.006)).norm() < 1e-15);
    assert_eq!(field.capsules()[0].b(), graph.nodes()[1].position_m);
    assert!((field.capsules()[1].b() - Point3::new(0.014, 0.0, 0.01)).norm() < 1e-15);
    assert!(ExpansionField::from_branch(&graph, 8, 0.0, 1.0, 0.002, 0.0).is_err());
    assert!(ExpansionField::from_branch(&graph, 7, 0.8, 0.2, 0.002, 0.0).is_err());
}

#[test]
fn radial_projection_retention_and_topology_preserve_baseline() {
    let (surface, field, weights) = common::fixture(17, 32, 1, Vector3::zeros());
    let baseline = surface.mesh().vertices().to_vec();
    for retained_fraction in [0.0, 0.4, 1.0] {
        let options = DeformationOptions {
            retained_fraction,
            tolerance_m: 1e-10,
            ..Default::default()
        };
        let output = CpuDeformer
            .deform(&surface, &field, &weights, options)
            .unwrap();
        assert_eq!(
            output.surface.mesh().triangles(),
            surface.mesh().triangles()
        );
        assert_eq!(output.surface.boundary_loops(), surface.boundary_loops());
        for (before, after) in baseline.iter().zip(output.surface.mesh().vertices()) {
            let radius = before.x.hypot(before.y);
            let gain = if before.z == 0.0 || before.z == 0.04 {
                0.0
            } else {
                retained_fraction
            };
            let expected = radius + (0.0025 - radius) * gain;
            assert!((after.x.hypot(after.y) - expected).abs() < 1e-12);
            assert!((after.z - before.z).abs() < 1e-15);
        }
        assert_eq!(
            output.stats.moved_vertices,
            if retained_fraction == 0.0 { 0 } else { 15 * 32 }
        );
    }
    assert_eq!(surface.mesh().vertices(), baseline);
}

#[test]
fn fractional_influence_and_exterior_vertices() {
    let (surface, field, weights) = common::fixture(5, 16, 1, Vector3::zeros());
    let full = CpuDeformer
        .deform(&surface, &field, &weights, Default::default())
        .unwrap();
    let half = VertexWeights::new(weights.values().iter().map(|w| w * 0.5).collect()).unwrap();
    let partial = CpuDeformer
        .deform(&surface, &field, &half, Default::default())
        .unwrap();
    for ((a, b), c) in surface
        .mesh()
        .vertices()
        .iter()
        .zip(full.surface.mesh().vertices())
        .zip(partial.surface.mesh().vertices())
    {
        assert!((c - (a + (b - a) * 0.5)).norm() < 1e-15);
    }
    let small = ExpansionField::new(
        vec![
            Capsule::new(
                Point3::new(0.0, 0.0, -0.01),
                Point3::new(0.0, 0.0, 0.05),
                0.0005,
            )
            .unwrap(),
        ],
        0.0,
    )
    .unwrap();
    let exterior = CpuDeformer
        .deform(&surface, &small, &weights, Default::default())
        .unwrap();
    assert_eq!(
        exterior.surface.mesh().vertices(),
        surface.mesh().vertices()
    );
}

#[test]
fn failure_is_atomic_and_work_and_controls_are_bounded() {
    let (surface, field, weights) = common::fixture(17, 32, 8, Vector3::zeros());
    let baseline = surface.mesh().vertices().to_vec();
    let options = DeformationOptions {
        maximum_displacement_m: 1e-5,
        ..Default::default()
    };
    assert!(
        CpuDeformer
            .deform(&surface, &field, &weights, options)
            .is_err()
    );
    let options = DeformationOptions {
        maximum_work: 1,
        ..Default::default()
    };
    assert!(matches!(
        CpuDeformer.deform(&surface, &field, &weights, options),
        Err(Error::ResourceLimit(_))
    ));
    let options = DeformationOptions {
        retained_fraction: f64::NAN,
        ..Default::default()
    };
    assert!(
        CpuDeformer
            .deform(&surface, &field, &weights, options)
            .is_err()
    );
    assert!(
        CpuDeformer
            .deform(
                &surface,
                &field,
                &VertexWeights::uniform(3).unwrap(),
                Default::default()
            )
            .is_err()
    );
    assert!(VertexWeights::new(vec![-0.1]).is_err());
    assert!(VertexWeights::new(vec![f64::NAN]).is_err());
    assert!(Capsule::new(Point3::origin(), Point3::origin(), 0.001).is_err());
    assert_eq!(surface.mesh().vertices(), baseline);
}

#[test]
fn shader_parses_and_validates_without_a_gpu() {
    let module =
        naga::front::wgsl::parse_str(include_str!("../src/virtual_stent_deform.wgsl")).unwrap();
    naga::valid::Validator::new(
        naga::valid::ValidationFlags::all(),
        naga::valid::Capabilities::empty(),
    )
    .validate(&module)
    .unwrap();
}

#[test]
fn dense_surface_rejects_folded_smooth_union_projection() {
    let (surface, field, weights) = common::fixture(781, 8, 32, Vector3::zeros());
    let baseline = surface.mesh().vertices().to_vec();
    assert!(matches!(
        CpuDeformer.deform(&surface, &field, &weights, Default::default()),
        Err(Error::Numerical(
            "deformation degenerates or reverses a face"
        ))
    ));
    assert_eq!(surface.mesh().vertices(), baseline);
}
