use hemo_geom::{centerline::*, extraction::*, lumen::*, surface_ops::*, *};

fn fixture() -> (LumenSurface, CenterlineGraph) {
    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    let mut nodes = Vec::new();
    let mut branches = Vec::new();
    for (component, x) in [0.0, 0.01].into_iter().enumerate() {
        let base = vertices.len() as u32;
        let (rings, sides) = (17, 16);
        for j in 0..rings {
            for i in 0..sides {
                let t = std::f64::consts::TAU * i as f64 / sides as f64;
                vertices.push(Point3::new(
                    x + 0.002 * t.cos(),
                    0.002 * t.sin(),
                    0.0025 * j as f64,
                ));
            }
        }
        for j in 0..rings - 1 {
            for i in 0..sides {
                let a = base + j * sides + i;
                let b = base + j * sides + (i + 1) % sides;
                triangles.extend([[a, b, b + sides], [a, b + sides, a + sides]]);
            }
        }
        let first = nodes.len();
        for i in 0..=5 {
            nodes.push(CenterlineNode {
                position_m: Point3::new(
                    x,
                    if i == 0 || i == 5 { 0.0 } else { 0.0002 },
                    0.005 * i as f64,
                ),
                radius_m: 0.0001,
            });
        }
        branches.push(Branch {
            id: 11 + component as u32,
            nodes: (first..nodes.len()).collect(),
        });
    }
    let surface = HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles).unwrap()).unwrap();
    let lumen = LumenSurface::from_surface(&surface, Default::default())
        .unwrap()
        .clip(
            ClipPlane::new(Point3::new(0.0, 0.0, 0.025), Vector3::z()).unwrap(),
            0,
            Default::default(),
        )
        .unwrap()
        .clip(
            ClipPlane::new(Point3::new(0.0, 0.0, 0.0255), Vector3::new(0.0, 1.0, 1.0)).unwrap(),
            1,
            Default::default(),
        )
        .unwrap();
    (lumen, CenterlineGraph::new(nodes, branches).unwrap())
}

#[test]
fn tagged_refresh_recovers_two_components_with_nonplanar_caps_and_fixed_terminals() {
    let (lumen, reference) = fixture();
    assert_eq!(connected_components(lumen.solid()).len(), 2);
    assert_eq!(
        lumen
            .boundary_patches()
            .iter()
            .filter(|p| p.kind == BoundaryKind::Cut { planes: vec![0, 1] })
            .count(),
        2
    );
    let wall = HalfEdgeMesh::new(lumen.wall_mesh().unwrap()).unwrap();
    assert!(cap_boundaries(&wall, Default::default()).is_err());
    let result = VoronoiCenterlines
        .refresh_lumen(&lumen, &reference, Default::default(), Default::default())
        .unwrap();
    assert_eq!(result.graph.branches().len(), 2);
    assert_eq!(result.junctions.len(), 4);
    assert!(result.diagnostics.extraction.voronoi_edges > 0);
    for (&old, &new) in &result.junctions {
        assert_eq!(
            reference.nodes()[old].position_m,
            result.graph.nodes()[new].position_m
        );
        assert!(result.graph.nodes()[new].radius_m > 0.0019);
    }
    for branch in reference.branches() {
        let middle = result.graph.sample(branch.id, 0.4).unwrap();
        assert!(middle.position_m.y.abs() < 1e-7, "{middle:?}");
        assert!(middle.radius_m > 0.0019);
    }
    assert!(result.diagnostics.maximum_guide_sample_distance_m > 0.0001);
    assert!(
        VoronoiCenterlines
            .refresh_lumen(
                &lumen,
                &reference,
                Default::default(),
                TopologyRefreshOptions {
                    maximum_projection_work: 1,
                    ..Default::default()
                }
            )
            .is_err()
    );
}

#[test]
fn wall_deformation_preserves_cap_coordinates_roles_and_rejects_cap_motion() {
    let (lumen, reference) = fixture();
    let fixed = lumen.fixed_boundary_vertices();
    let mut vertices = lumen.solid().mesh().vertices().to_vec();
    let old = vertices.clone();
    for (i, p) in vertices.iter_mut().enumerate() {
        if !fixed[i] && p.z > 0.005 && p.z < 0.02 {
            let x = if p.x < 0.005 { 0.0 } else { 0.01 };
            p.x = x + (p.x - x) * 1.3;
            p.y *= 1.3;
        }
    }
    let changed = lumen.with_wall_vertices(vertices.clone()).unwrap();
    assert_eq!(changed.face_roles(), lumen.face_roles());
    assert_eq!(
        changed.solid().mesh().triangles(),
        lumen.solid().mesh().triangles()
    );
    assert_eq!(lumen.solid().mesh().vertices(), old);
    let result = VoronoiCenterlines
        .refresh_lumen(&changed, &reference, Default::default(), Default::default())
        .unwrap();
    for branch in reference.branches() {
        assert!(result.graph.sample(branch.id, 0.5).unwrap().radius_m > 0.0024);
    }
    let i = fixed.iter().position(|&v| v).unwrap();
    vertices[i].z += 1e-12;
    assert!(lumen.with_wall_vertices(vertices).is_err());
    assert!(lumen.with_wall_vertices(Vec::new()).is_err());
}
