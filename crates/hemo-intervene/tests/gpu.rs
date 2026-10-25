#![cfg(feature = "gpu")]
mod common;
use hemo_geom::{HalfEdgeMesh, Point3, TriangleMesh, Vector3};
use hemo_intervene::{
    Capsule, CpuDeformer, DeformationOptions, ExpansionField, MeshDeformer, VertexWeights,
    gpu::GpuDeformer,
};

#[test]
#[ignore = "requires an actual hardware GPU; run explicitly with --ignored --nocapture"]
fn hardware_projection_matches_cpu_and_preserves_locked_vertices() {
    let gpu = GpuDeformer::new().expect("hardware GPU required, no silent skip");
    println!("{}", serde_json::to_string(gpu.identity()).unwrap());
    for offset in [
        Vector3::zeros(),
        Vector3::new(10_000.0, -20_000.0, 30_000.0),
    ] {
        for segments in [1, 16] {
            let (surface, field, weights) = common::fixture(65, 48, segments, offset);
            let baseline = surface.mesh().vertices().to_vec();
            let prepared = gpu.prepare(&surface, &weights).unwrap();
            for retained_fraction in [0.0, 0.4, 1.0] {
                let options = DeformationOptions {
                    retained_fraction,
                    tolerance_m: 1e-6,
                    ..Default::default()
                };
                let cpu = CpuDeformer
                    .deform(&surface, &field, &weights, options)
                    .unwrap();
                let actual = gpu.deform_prepared(&prepared, &field, options).unwrap();
                let maximum_error = cpu
                    .surface
                    .mesh()
                    .vertices()
                    .iter()
                    .zip(actual.surface.mesh().vertices())
                    .map(|(a, b)| (a - b).norm())
                    .fold(0.0_f64, f64::max);
                assert!(maximum_error < options.tolerance_m, "{maximum_error}");
                assert_eq!(actual.stats.moved_vertices, cpu.stats.moved_vertices);
                for (i, &weight) in weights.values().iter().enumerate() {
                    if weight == 0.0 {
                        assert_eq!(actual.surface.mesh().vertices()[i], baseline[i]);
                    }
                }
                assert_eq!(surface.mesh().vertices(), baseline);
                if gpu.identity().timestamp_queries {
                    assert!(actual.stats.gpu_compute_seconds.unwrap() > 0.0);
                }
            }
            let too_precise = DeformationOptions {
                tolerance_m: 1e-12,
                ..Default::default()
            };
            assert!(gpu.deform_prepared(&prepared, &field, too_precise).is_err());
            let too_far = DeformationOptions {
                maximum_displacement_m: 1e-5,
                ..Default::default()
            };
            assert!(gpu.deform_prepared(&prepared, &field, too_far).is_err());
            // A rejected operation does not poison the device or baseline.
            gpu.deform_prepared(&prepared, &field, Default::default())
                .unwrap();
            assert_eq!(surface.mesh().vertices(), baseline);
        }
    }
    let (dense, field, weights) = common::fixture(781, 8, 32, Vector3::zeros());
    assert!(matches!(
        gpu.deform(&dense, &field, &weights, Default::default()),
        Err(hemo_core::Error::Numerical(
            "deformation degenerates or reverses a face"
        ))
    ));
    let singular = HalfEdgeMesh::new(
        TriangleMesh::new(
            vec![
                Point3::origin(),
                Point3::new(0.001, 0.0, 0.0),
                Point3::new(0.0, 0.001, 0.0),
            ],
            vec![[0, 1, 2]],
        )
        .unwrap(),
    )
    .unwrap();
    let field = ExpansionField::new(
        vec![
            Capsule::new(
                Point3::new(0.0, 0.0, -0.01),
                Point3::new(0.0, 0.0, 0.01),
                0.002,
            )
            .unwrap(),
        ],
        0.0,
    )
    .unwrap();
    assert!(matches!(
        gpu.deform(
            &singular,
            &field,
            &VertexWeights::uniform(3).unwrap(),
            Default::default()
        ),
        Err(hemo_core::Error::Numerical(
            "undefined GPU expansion gradient"
        ))
    ));
}

#[test]
#[ignore = "requires hardware GPU plus actual centerline extraction"]
fn hardware_revision_refreshes_geometry_and_wall_state_atomically() {
    use hemo_core::{
        Length, Pressure,
        uom::si::{length::meter, pressure::pascal},
        wall::ElasticWall,
    };
    use hemo_geom::extraction::{CenterlineOptions, CenterlineRequest, VoronoiCenterlines};
    use hemo_intervene::revision::*;
    let gpu = GpuDeformer::new().expect("hardware GPU required");
    let wall = |e| {
        ElasticWall::new(
            Pressure::new::<pascal>(e),
            Length::new::<meter>(0.0002),
            0.5,
        )
        .unwrap()
    };
    let (surface, _, _) = common::fixture(25, 16, 1, Vector3::zeros());
    let request = CenterlineRequest::from_inlet_boundary(&surface, 0).unwrap();
    let opts = RevisionOptions {
        centerlines: CenterlineOptions {
            sample_spacing_m: 0.002,
            ..Default::default()
        },
        ..Default::default()
    };
    let root =
        AnatomyRevision::extract(surface, request, wall(300_000.0), opts.centerlines).unwrap();
    let action = Intervention::Stent {
        interval: BranchInterval::new(0, 0.3, 0.7).unwrap(),
        target_radius: Length::new::<meter>(0.0018),
        blend: Length::new::<meter>(0.0),
        effective_wall: wall(1_200_000.0),
    };
    let cpu = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, opts)
        .unwrap()
        .apply_batch(&root, std::slice::from_ref(&action))
        .unwrap();
    let revised = InterventionEngine::new(&gpu, &VoronoiCenterlines, opts)
        .unwrap()
        .apply_batch(&root, &[action])
        .unwrap();
    assert_eq!(revised.parent_id(), Some(root.id()));
    assert_eq!(revised.section(0, 0.5).unwrap().wall, wall(1_200_000.0));
    assert!(
        (revised.section(0, 0.5).unwrap().radius.value - cpu.section(0, 0.5).unwrap().radius.value)
            .abs()
            < 2e-6
    );
    let record = &revised.history()[0];
    assert!(
        record
            .deformation
            .as_ref()
            .unwrap()
            .gpu_compute_seconds
            .unwrap()
            > 0.0
    );
    assert!(
        record
            .centerline_refresh
            .as_ref()
            .unwrap()
            .extraction
            .delaunay_tetrahedra
            > 100
    );
    assert_eq!(root.generation(), 0);
    println!(
        "{}",
        serde_json::json!({"kind":"hardware_revision", "gpu":gpu.identity(), "vertices":root.surface().mesh().vertices().len(), "deformation":record.deformation,"centerline_refresh":record.centerline_refresh})
    );
    use hemo_intervene::graft::{BypassPlan, LandingSite};
    let graft = Intervention::BypassGraft {
        plan: BypassPlan {
            proximal: LandingSite {
                branch_id: 0,
                normalized_s: 0.25,
            },
            distal: LandingSite {
                branch_id: 0,
                normalized_s: 0.75,
            },
            control_points_m: [Point3::new(0.012, 0.0, 0.01), Point3::new(0.012, 0.0, 0.03)],
            lumen_radius: Length::new::<meter>(0.0005),
        },
        effective_wall: wall(600_000.0),
    };
    let looped = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, opts)
        .unwrap()
        .apply_batch(&root, &[graft])
        .unwrap();
    let branch = looped.history()[0].bypass.as_ref().unwrap().graft_branch_id;
    let action = Intervention::Stent {
        interval: BranchInterval::new(branch, 0.2, 0.8).unwrap(),
        target_radius: Length::new::<meter>(0.0008),
        blend: Length::new::<meter>(0.0),
        effective_wall: wall(900_000.0),
    };
    let cpu = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, opts)
        .unwrap()
        .apply_batch(&looped, std::slice::from_ref(&action))
        .unwrap();
    let actual = InterventionEngine::new(&gpu, &VoronoiCenterlines, opts)
        .unwrap()
        .apply_batch(&looped, &[action])
        .unwrap();
    assert_eq!(actual.centerlines().branches().len(), 4);
    let radius_error = (actual.section(branch, 0.5).unwrap().radius.value
        - cpu.section(branch, 0.5).unwrap().radius.value)
        .abs();
    assert!(radius_error < 2e-6, "{radius_error}");
    let surface_error = actual
        .surface()
        .mesh()
        .vertices()
        .iter()
        .zip(cpu.surface().mesh().vertices())
        .map(|(a, b)| (a - b).norm())
        .fold(0.0_f64, f64::max);
    assert!(
        surface_error < opts.deformation.tolerance_m,
        "maximum surface error {surface_error}, residual tolerance {}, radius error {radius_error}",
        opts.deformation.tolerance_m
    );
    let record = &actual.history()[1];
    assert!(record.deformation.as_ref().unwrap().cpu_refined_vertices > 0);
    assert!(
        record.deformation.as_ref().unwrap().cpu_refined_vertices
            < record.deformation.as_ref().unwrap().moved_vertices
    );
    assert!(
        record
            .centerline_refresh
            .as_ref()
            .unwrap()
            .topology
            .is_some()
    );
    assert!(
        record
            .deformation
            .as_ref()
            .unwrap()
            .gpu_compute_seconds
            .unwrap()
            > 0.0
    );
    println!(
        "{}",
        serde_json::json!({"kind":"hardware_post_bypass_stent","gpu":gpu.identity(),"maximum_surface_error_m":surface_error,"midpoint_radius_error_m":radius_error,"deformation":record.deformation,"centerline_refresh":record.centerline_refresh})
    );
}

#[test]
#[ignore = "requires an actual hardware GPU; run explicitly with --ignored --nocapture"]
fn hardware_expansion_after_resection_preserves_nonplanar_caps() {
    use hemo_core::{
        Length, Pressure,
        uom::si::{length::meter, pressure::pascal},
        wall::ElasticWall,
    };
    use hemo_geom::{extraction::*, surface_ops::ClipPlane};
    use hemo_intervene::revision::*;
    let gpu = GpuDeformer::new().expect("hardware GPU required");
    let wall = ElasticWall::new(
        Pressure::new::<pascal>(600_000.0),
        Length::new::<meter>(0.0002),
        0.5,
    )
    .unwrap();
    let (surface, _, _) = common::fixture(25, 16, 1, Vector3::zeros());
    let request = CenterlineRequest::from_inlet_boundary(&surface, 0).unwrap();
    let root = AnatomyRevision::extract(surface, request, wall, Default::default()).unwrap();
    let engine =
        InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, Default::default()).unwrap();
    let source = engine
        .apply_batch(
            &root,
            &[Intervention::Resection {
                planes: vec![
                    ClipPlane::new(Point3::new(0.0, 0.0, 0.031), Vector3::z()).unwrap(),
                    ClipPlane::new(Point3::new(0.0, 0.0, 0.0315), Vector3::new(1.0, 0.0, 1.0))
                        .unwrap(),
                ],
            }],
        )
        .unwrap();
    let action = Intervention::Stent {
        interval: BranchInterval::new(0, 0.0, 1.0).unwrap(),
        target_radius: Length::new::<meter>(0.0018),
        blend: Length::new::<meter>(0.0),
        effective_wall: wall,
    };
    let cpu = engine
        .apply_batch(&source, std::slice::from_ref(&action))
        .unwrap();
    let actual = InterventionEngine::new(&gpu, &VoronoiCenterlines, Default::default())
        .unwrap()
        .apply_batch(&source, &[action])
        .unwrap();
    let a = actual.lumen().unwrap();
    let b = cpu.lumen().unwrap();
    assert_eq!(a.face_roles(), source.lumen().unwrap().face_roles());
    assert_eq!(a.solid().mesh().triangles(), b.solid().mesh().triangles());
    for (i, fixed) in source
        .lumen()
        .unwrap()
        .fixed_boundary_vertices()
        .into_iter()
        .enumerate()
    {
        if fixed {
            assert_eq!(
                a.solid().mesh().vertices()[i],
                source.lumen().unwrap().solid().mesh().vertices()[i]
            );
        }
    }
    let error = a
        .solid()
        .mesh()
        .vertices()
        .iter()
        .zip(b.solid().mesh().vertices())
        .map(|(a, b)| (a - b).norm())
        .fold(0.0_f64, f64::max);
    let radius_error = (actual.section(0, 0.5).unwrap().radius.value
        - cpu.section(0, 0.5).unwrap().radius.value)
        .abs();
    assert!(error < 1e-6, "{error}");
    assert!(radius_error < 2e-6, "{radius_error}");
    let record = actual.history().last().unwrap();
    assert!(
        record
            .deformation
            .as_ref()
            .unwrap()
            .gpu_compute_seconds
            .unwrap()
            > 0.0
    );
    assert!(
        record
            .centerline_refresh
            .as_ref()
            .unwrap()
            .topology
            .is_some()
    );
    println!(
        "{}",
        serde_json::json!({"kind":"hardware_post_resection_stent","gpu":gpu.identity(),"maximum_surface_error_m":error,"midpoint_radius_error_m":radius_error,"deformation":record.deformation,"refresh":record.centerline_refresh})
    );
}
