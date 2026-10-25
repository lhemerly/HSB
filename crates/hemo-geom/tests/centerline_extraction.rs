use hemo_core::Error;
use hemo_geom::{extraction::*, *};
use std::f64::consts::{PI, TAU};

fn tube(
    stations: usize,
    around: usize,
    center: impl Fn(f64) -> (Point3<f64>, Vector3<f64>, f64),
) -> HalfEdgeMesh {
    let mut vertices = Vec::new();
    for j in 0..stations {
        let (p, tangent, radius) = center(j as f64 / (stations - 1) as f64);
        let normal = Vector3::y();
        let binormal = tangent.normalize().cross(&normal);
        for i in 0..around {
            let theta = TAU * i as f64 / around as f64;
            vertices.push(p + radius * (normal * theta.cos() + binormal * theta.sin()));
        }
    }
    let mut faces = Vec::new();
    for j in 0..stations - 1 {
        for i in 0..around {
            let a = (j * around + i) as u32;
            let b = (j * around + (i + 1) % around) as u32;
            let c = b + around as u32;
            let d = a + around as u32;
            faces.extend([[a, b, c], [a, c, d]]);
        }
    }
    HalfEdgeMesh::new(TriangleMesh::new(vertices, faces).unwrap()).unwrap()
}
fn extract(surface: &HalfEdgeMesh) -> CenterlineExtraction {
    VoronoiCenterlines
        .extract(
            surface,
            &CenterlineRequest::from_inlet_boundary(surface, 0).unwrap(),
            CenterlineOptions::default(),
        )
        .unwrap()
}

#[test]
fn straight_cylinder_voronoi_path_has_wall_radius_and_port_endpoints() {
    let radius = 0.003;
    let length = 0.04;
    let surface = tube(21, 24, |s| {
        (Point3::new(0.0, 0.0, length * s), Vector3::z(), radius)
    });
    let result = extract(&surface);
    assert!(result.stats.delaunay_tetrahedra > 100);
    assert!(result.stats.interior_voronoi_nodes >= 10);
    assert!(!result.voronoi.edges().is_empty());
    assert_eq!(result.graph.branches().len(), 1);
    assert!(result.graph.bifurcations().is_empty());
    assert!((result.graph.branch_length_m(0).unwrap() - length).abs() < 1e-8);
    assert!(
        result.graph.nodes()[result.terminals.source]
            .position_m
            .z
            .abs()
            < 1e-12
    );
    assert!(
        (result.graph.nodes()[result.terminals.targets[0]]
            .position_m
            .z
            - length)
            .abs()
            < 1e-12
    );
    let wall_radius = radius * (PI / 24.0).cos();
    for node in result.graph.nodes() {
        assert!(
            node.position_m.x.hypot(node.position_m.y) < 1e-8,
            "{:?}",
            node.position_m
        );
        assert!((node.radius_m - wall_radius).abs() < 1e-8);
    }
    for f in result.graph.frames(0).unwrap() {
        assert!(f.tangent.z > 0.999);
    }
    // Temporary port caps must not shrink terminal radii to zero.
    assert!(result.graph.nodes()[result.terminals.source].radius_m > radius * 0.98);
    assert_eq!(surface.boundary_loops().len(), 2);
}

#[test]
fn stenosis_radius_and_arc_sampling_follow_the_lumen() {
    let surface = tube(31, 28, |s| {
        let radius = 0.003 - 0.0015 * (-((s - 0.5) / 0.12).powi(2)).exp();
        (Point3::new(0.0, 0.0, 0.04 * s), Vector3::z(), radius)
    });
    let result = extract(&surface);
    let middle = result.graph.sample(0, 0.5).unwrap();
    assert!(
        (middle.radius_m / 0.0015 - 1.0).abs() < 0.04,
        "{}",
        middle.radius_m
    );
    assert!(result.graph.sample(0, 0.05).unwrap().radius_m > 0.0028);
    assert!((result.graph.branch_length_m(0).unwrap() / 0.04 - 1.0).abs() < 0.01);
}

#[test]
fn curved_vessel_path_stays_inside_and_recovers_arc_length() {
    let bend = 0.02;
    let angle = PI * 0.75;
    let surface = tube(33, 24, |s| {
        let a = s * angle;
        (
            Point3::new(bend * a.cos(), 0.0, bend * a.sin()),
            Vector3::new(-a.sin(), 0.0, a.cos()),
            0.002,
        )
    });
    let result = extract(&surface);
    assert!((result.graph.branch_length_m(0).unwrap() / (bend * angle) - 1.0).abs() < 0.025);
    let closed = hemo_geom::surface_ops::cap_boundaries(&surface, Default::default()).unwrap();
    let index = SurfaceIndex::new(closed.mesh());
    for n in result.graph.nodes() {
        assert!(index.contains(&closed, n.position_m).unwrap());
        assert!((n.position_m.x.hypot(n.position_m.z) / bend - 1.0).abs() < 0.015);
        assert!((n.radius_m / 0.002 - 1.0).abs() < 0.07);
    }
    for branch in result.graph.branches() {
        for pair in branch.nodes.windows(2) {
            let a = result.graph.nodes()[pair[0]].position_m;
            let b = result.graph.nodes()[pair[1]].position_m;
            for t in [0.25, 0.5, 0.75] {
                assert!(index.contains(&closed, a + (b - a) * t).unwrap());
            }
        }
    }
}

#[test]
fn extraction_rejects_invalid_seeds_and_honors_element_budgets() {
    let surface = tube(5, 8, |s| {
        (Point3::new(0.0, 0.0, 0.02 * s), Vector3::z(), 0.002)
    });
    let request = CenterlineRequest::from_inlet_boundary(&surface, 0).unwrap();
    for limits in [
        ExtractionLimits {
            surface_points: 4,
            ..ExtractionLimits::default()
        },
        ExtractionLimits {
            tetrahedra: 1,
            ..ExtractionLimits::default()
        },
        ExtractionLimits {
            insertion_work: 0,
            ..ExtractionLimits::default()
        },
        ExtractionLimits {
            voronoi_edges: 0,
            ..ExtractionLimits::default()
        },
        ExtractionLimits {
            degeneracy_work: 0,
            ..ExtractionLimits::default()
        },
        ExtractionLimits {
            output_nodes: 2,
            ..ExtractionLimits::default()
        },
    ] {
        assert!(matches!(
            VoronoiCenterlines.extract(
                &surface,
                &request,
                CenterlineOptions {
                    limits,
                    ..CenterlineOptions::default()
                }
            ),
            Err(Error::ResourceLimit(_))
        ));
    }
    let bad = CenterlineRequest {
        source: TerminalSeed::BoundaryLoop(0),
        targets: vec![TerminalSeed::BoundaryLoop(0)],
    };
    assert!(matches!(
        VoronoiCenterlines.extract(&surface, &bad, CenterlineOptions::default()),
        Err(Error::InvalidInput(_))
    ));
    let outside = CenterlineRequest {
        source: TerminalSeed::BoundaryLoop(0),
        targets: vec![TerminalSeed::Interior(Point3::new(1.0, 1.0, 1.0))],
    };
    assert!(matches!(
        VoronoiCenterlines.extract(&surface, &outside, CenterlineOptions::default()),
        Err(Error::InvalidInput(_))
    ));
}

#[test]
fn segmented_bifurcation_extracts_one_shared_trunk_and_two_outlets() {
    use hemo_geom::segmentation::*;
    let n = 33;
    let geometry = GridGeometry::new(
        [n; 3],
        Point3::new(-0.0096, -0.0096, -0.0096),
        [Vector3::x(), Vector3::y(), Vector3::z()].map(|v| v * 0.0006),
    )
    .unwrap();
    let ends = [
        Point3::new(0.0, 0.0, -0.007),
        Point3::new(-0.004, 0.0, 0.006),
        Point3::new(0.004, 0.0, 0.006),
    ];
    let mut values = Vec::new();
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let p = geometry.voxel_position([x, y, z]).unwrap();
                let value = ends
                    .iter()
                    .map(|end| {
                        let t =
                            (p.coords.dot(&end.coords) / end.coords.norm_squared()).clamp(0.0, 1.0);
                        0.0018 - (p.coords - end.coords * t).norm()
                    })
                    .fold(f64::NEG_INFINITY, f64::max);
                values.push(value as f32);
            }
        }
    }
    let surface = MarchingTetrahedra
        .extract(
            ScalarGrid::new(geometry, &values).unwrap(),
            IsoOptions {
                level: 0.0,
                outside_padding: None,
                ..IsoOptions::default()
            },
        )
        .unwrap();
    let result = VoronoiCenterlines
        .extract(
            &surface,
            &CenterlineRequest {
                source: TerminalSeed::Interior(ends[0]),
                targets: ends[1..]
                    .iter()
                    .copied()
                    .map(TerminalSeed::Interior)
                    .collect(),
            },
            CenterlineOptions::default(),
        )
        .unwrap();
    assert_eq!(result.graph.branches().len(), 3);
    assert_eq!(result.graph.bifurcations().len(), 1);
    let junction = result.graph.nodes()[result.graph.bifurcations()[0]].position_m;
    assert!(junction.coords.norm() < 0.0025, "junction: {junction:?}");
    for (id, p) in std::iter::once(result.terminals.source)
        .chain(result.terminals.targets.iter().copied())
        .zip(ends)
    {
        assert!((result.graph.nodes()[id].position_m - p).norm() < 1e-9);
    }
    let index = SurfaceIndex::new(surface.mesh());
    for node in result.graph.nodes() {
        assert!(index.contains(&surface, node.position_m).unwrap());
        assert!(
            (index.closest_point(node.position_m).unwrap().distance_m - node.radius_m).abs()
                < 1e-12
        );
    }
    let ids: Vec<_> = result.graph.branches().iter().map(|b| b.id).collect();
    for id in ids {
        assert!(result.graph.frames(id).is_ok());
    }
}

#[test]
fn cospherical_two_ring_tube_can_use_one_medial_vertex() {
    let surface = tube(2, 8, |s| {
        (Point3::new(0.0, 0.0, 0.01 * s), Vector3::z(), 0.002)
    });
    let result = extract(&surface);
    assert_eq!(result.graph.branches().len(), 1);
    assert!((result.graph.branch_length_m(0).unwrap() - 0.01).abs() < 1e-10);
    assert!(result.graph.nodes().iter().all(|n| n.radius_m > 0.0018));
}

#[test]
fn centerlines_are_repeatable_and_translation_does_not_change_metrics() {
    let source = tube(9, 12, |s| {
        (Point3::new(0.0, 0.0, 0.03 * s), Vector3::z(), 0.002)
    });
    let first = extract(&source);
    let repeated = extract(&source);
    assert_eq!(first.graph.nodes().len(), repeated.graph.nodes().len());
    for (a, b) in first.graph.nodes().iter().zip(repeated.graph.nodes()) {
        assert_eq!(a.position_m, b.position_m);
        assert_eq!(a.radius_m, b.radius_m);
    }
    let offset = Vector3::new(0.123, -0.456, 0.789);
    let translated = HalfEdgeMesh::new(
        source
            .mesh()
            .with_vertices(
                source
                    .mesh()
                    .vertices()
                    .iter()
                    .map(|p| p + offset)
                    .collect(),
            )
            .unwrap(),
    )
    .unwrap();
    let moved = extract(&translated);
    assert_eq!(first.graph.branches().len(), moved.graph.branches().len());
    assert!(
        (first.graph.branch_length_m(0).unwrap() - moved.graph.branch_length_m(0).unwrap()).abs()
            < 1e-10
    );
    for s in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let a = first.graph.sample(0, s).unwrap();
        let b = moved.graph.sample(0, s).unwrap();
        assert!((a.position_m + offset - b.position_m).norm() < 1e-9);
        assert!((a.radius_m - b.radius_m).abs() < 1e-9);
    }
}

#[test]
fn finite_precision_oblique_ports_project_within_explicit_cap_tolerance() {
    let original = tube(9, 12, |s| {
        let a = 0.3 + 1.1 * s;
        (
            Point3::new(0.1 + 0.02 * a.cos(), -0.2, 0.3 + 0.02 * a.sin()),
            Vector3::new(-a.sin(), 0.0, a.cos()),
            0.003,
        )
    });
    let surface = HalfEdgeMesh::new(
        original
            .mesh()
            .with_vertices(
                original
                    .mesh()
                    .vertices()
                    .iter()
                    .map(|p| Point3::new(p.x as f32 as f64, p.y as f32 as f64, p.z as f32 as f64))
                    .collect(),
            )
            .unwrap(),
    )
    .unwrap();
    let request = CenterlineRequest::from_inlet_boundary(&surface, 0).unwrap();
    assert!(
        VoronoiCenterlines
            .extract(&surface, &request, CenterlineOptions::default())
            .is_err()
    );
    let mut options = CenterlineOptions::default();
    options.caps.tolerance_m = 1e-7;
    let result = VoronoiCenterlines
        .extract(&surface, &request, options)
        .unwrap();
    assert_eq!(result.graph.branches().len(), 1);
    assert!((result.graph.branch_length_m(0).unwrap() / 0.022 - 1.0).abs() < 0.03);
    let capped = hemo_geom::surface_ops::cap_boundaries(&surface, options.caps).unwrap();
    let index = SurfaceIndex::new(capped.mesh());
    for id in [result.terminals.source, result.terminals.targets[0]] {
        let p = result.graph.nodes()[id].position_m;
        assert!(index.contains(&capped, p).unwrap());
        assert!(index.closest_point(p).unwrap().distance_m < 1e-12);
    }
}

#[test]
fn cocircular_ring_dual_edges_survive_vertex_permutations() {
    let base = tube(25, 16, |s| {
        (Point3::new(0.0, 0.0, 0.04 * s), Vector3::z(), 0.0018)
    });
    for shift in [0, 13, 137] {
        let original = base.mesh();
        let count = original.vertices().len();
        let mut inverse = vec![0; count];
        let vertices = (0..count)
            .map(|i| {
                let old = (count - 1 - i + shift) % count;
                inverse[old] = i as u32;
                original.vertices()[old]
            })
            .collect();
        let triangles = original
            .triangles()
            .iter()
            .map(|face| face.map(|i| inverse[i as usize]))
            .collect();
        let surface = HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles).unwrap()).unwrap();
        let result = VoronoiCenterlines
            .extract(
                &surface,
                &CenterlineRequest {
                    source: TerminalSeed::Interior(Point3::new(0.0, 0.0, 0.0)),
                    targets: vec![TerminalSeed::Interior(Point3::new(0.0, 0.0, 0.04))],
                },
                CenterlineOptions::default(),
            )
            .unwrap();
        assert!((result.graph.branch_length_m(0).unwrap() - 0.04).abs() < 1e-9);
        // An analytic cylinder provides an independent geometric oracle for
        // every retained dual edge under differing degenerate triangulations.
        for edge in result.voronoi.edges() {
            for &i in edge {
                let n = result.voronoi.nodes()[i as usize];
                assert!(n.position_m.x.hypot(n.position_m.y) < 1e-9);
                assert!((n.radius_m - 0.0018 * (PI / 16.0).cos()).abs() < 1e-9);
            }
        }
    }
}
