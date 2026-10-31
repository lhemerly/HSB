use hemo_core::Error;
use hemo_geom::{
    Point3,
    tetra_conforming_cut::{BoundarySource, CutDomain, CutLimits, VertexSource, cut_mesh},
    tetra_plane_split::SplitOptions,
    volume::TetrahedralMesh,
};

fn cube() -> TetrahedralMesh {
    let points = [
        [0., 0., 0.],
        [1., 0., 0.],
        [1., 1., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [1., 0., 1.],
        [1., 1., 1.],
        [0., 1., 1.],
    ];
    let cells = vec![
        [0, 1, 2, 6],
        [0, 2, 3, 6],
        [0, 3, 7, 6],
        [0, 7, 4, 6],
        [0, 4, 5, 6],
        [0, 5, 1, 6],
    ];
    TetrahedralMesh::new(
        points.map(|p| Point3::new(p[0], p[1], p[2])).to_vec(),
        cells,
        Default::default(),
        || false,
    )
    .unwrap()
}

fn volume(domain: &CutDomain) -> f64 {
    domain
        .mesh()
        .cell_geometry()
        .iter()
        .map(|g| g.volume_m3())
        .sum()
}

fn field(p: &Point3<f64>) -> f64 {
    2. + 3. * p.x - 5. * p.y + 7. * p.z
}

fn from_source(source: VertexSource, input: &TetrahedralMesh) -> (Point3<f64>, f64) {
    match source {
        VertexSource::Original(i) => (
            input.vertices_m()[i as usize],
            field(&input.vertices_m()[i as usize]),
        ),
        VertexSource::Edge { vertices, fraction } => {
            let a = input.vertices_m()[vertices[0] as usize];
            let b = input.vertices_m()[vertices[1] as usize];
            (
                a + (b - a) * fraction,
                field(&a) * (1. - fraction) + field(&b) * fraction,
            )
        }
        VertexSource::CellInterior { cell, weights } => {
            let ids = input.cells()[cell as usize];
            let p = (0..4).fold(hemo_geom::Vector3::zeros(), |x, i| {
                x + input.vertices_m()[ids[i] as usize].coords * weights[i]
            });
            let v = (0..4)
                .map(|i| field(&input.vertices_m()[ids[i] as usize]) * weights[i])
                .sum();
            assert!((weights.iter().sum::<f64>() - 1.).abs() < 1e-14);
            assert!(weights.iter().all(|w| *w >= 0.));
            (Point3::from(p), v)
        }
    }
}

fn validate(input: &TetrahedralMesh, domains: [&CutDomain; 2]) {
    let mut by_parent = vec![0.; input.cells().len()];
    let mut boundary_area = vec![0.; input.boundary_faces().len()];
    let mut integral = 0.;
    for domain in domains {
        assert_eq!(
            domain.vertex_sources().len(),
            domain.mesh().vertices_m().len()
        );
        assert_eq!(domain.source_cells().len(), domain.mesh().cells().len());
        assert_eq!(
            domain.boundary_sources().len(),
            domain.mesh().boundary_faces().len()
        );
        for (i, (source, face)) in domain
            .boundary_sources()
            .iter()
            .zip(domain.mesh().boundary_faces())
            .enumerate()
        {
            match source {
                BoundarySource::OriginalFace(id) => {
                    boundary_area[*id as usize] += face.area_m2();
                    assert_eq!(
                        domain.source_cells()[face.cell() as usize],
                        input.boundary_faces()[*id as usize].cell()
                    );
                    assert!(!domain.cap_faces().contains(&(i as u32)));
                }
                BoundarySource::CutCap => assert!(domain.cap_faces().contains(&(i as u32))),
            }
        }
        let values: Vec<_> = domain
            .vertex_sources()
            .iter()
            .enumerate()
            .map(|(i, &source)| {
                let (p, value) = from_source(source, input);
                assert!((p - domain.mesh().vertices_m()[i]).norm() < 1e-14);
                assert!((value - field(&p)).abs() < 1e-13);
                value
            })
            .collect();
        for (i, (&cell, geometry)) in domain
            .mesh()
            .cells()
            .iter()
            .zip(domain.mesh().cell_geometry())
            .enumerate()
        {
            let v = geometry.volume_m3();
            by_parent[domain.source_cells()[i] as usize] += v;
            integral += v * cell.iter().map(|&j| values[j as usize]).sum::<f64>() / 4.;
        }
    }
    for (sum, g) in by_parent.iter().zip(input.cell_geometry()) {
        assert!((sum - g.volume_m3()).abs() < 1e-13);
    }
    for (area, face) in boundary_area.iter().zip(input.boundary_faces()) {
        assert!((area - face.area_m2()).abs() < 1e-13);
    }
    let original: f64 = input
        .cells()
        .iter()
        .zip(input.cell_geometry())
        .map(|(c, g)| {
            g.volume_m3()
                * c.iter()
                    .map(|&i| field(&input.vertices_m()[i as usize]))
                    .sum::<f64>()
                / 4.
        })
        .sum();
    assert!((integral - original).abs() < 1e-12);
}

#[test]
fn oblique_cut_respects_cell_order_and_plane_reversal() {
    let input = cube();
    let n = 1. / 3_f64.sqrt();
    let normal = [n, n, n];
    let origin = [1.37, 0., 0.];
    let cut = cut_mesh(
        &input,
        origin,
        normal,
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let expected_negative = (1.37_f64.powi(3) - 3. * 0.37_f64.powi(3)) / 6.;
    assert!((volume(&cut.negative) - expected_negative).abs() < 1e-13);
    assert!((volume(&cut.positive) - (1. - expected_negative)).abs() < 1e-13);
    validate(&input, [&cut.positive, &cut.negative]);
    assert_eq!(cap_triangles(&cut.positive), cap_triangles(&cut.negative));
    let permuted = TetrahedralMesh::new(
        input.vertices_m().to_vec(),
        input
            .cells()
            .iter()
            .map(|c| [c[3], c[1], c[0], c[2]])
            .collect(),
        Default::default(),
        || false,
    )
    .unwrap();
    let permuted_cut = cut_mesh(
        &permuted,
        origin,
        normal,
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    validate(&permuted, [&permuted_cut.positive, &permuted_cut.negative]);
    assert_eq!(
        cap_triangles(&cut.positive),
        cap_triangles(&permuted_cut.positive)
    );
    let reverse = cut_mesh(
        &input,
        origin,
        normal.map(|x| -x),
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    assert_eq!(
        cap_triangles(&cut.positive),
        cap_triangles(&reverse.negative)
    );
    assert!((volume(&cut.positive) - volume(&reverse.negative)).abs() < 1e-13);
    validate(&input, [&reverse.positive, &reverse.negative]);
}

#[test]
fn cube_slice_sweep_has_analytic_volume_and_boundary_area() {
    let input = cube();
    for axis in 0..3 {
        for step in 1..20 {
            let t = step as f64 / 20.;
            let mut origin = [0.; 3];
            origin[axis] = t;
            let mut normal = [0.; 3];
            normal[axis] = 1.;
            let cut = cut_mesh(
                &input,
                origin,
                normal,
                Default::default(),
                Default::default(),
                || false,
            )
            .unwrap();
            assert!(
                (volume(&cut.positive) - (1. - t)).abs() < 1e-12,
                "axis {axis} t {t}"
            );
            assert!(
                (volume(&cut.negative) - t).abs() < 1e-12,
                "axis {axis} t {t}"
            );
            assert_eq!(cap_triangles(&cut.positive), cap_triangles(&cut.negative));
            validate(&input, [&cut.positive, &cut.negative]);
        }
    }
}

fn cap_triangles(domain: &CutDomain) -> Vec<[[u64; 3]; 3]> {
    let mut result: Vec<_> = domain
        .cap_faces()
        .iter()
        .map(|&i| {
            let mut p = domain.mesh().boundary_faces()[i as usize]
                .vertices()
                .map(|v| {
                    let q = domain.mesh().vertices_m()[v as usize];
                    [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()]
                });
            p.sort_unstable();
            p
        })
        .collect();
    result.sort_unstable();
    result
}

#[test]
fn cube_cut_is_conforming_and_preserves_affine_fields() {
    let input = cube();
    let result = cut_mesh(
        &input,
        [0.3, 0., 0.],
        [1., 0., 0.],
        SplitOptions::default(),
        CutLimits::default(),
        || false,
    )
    .unwrap();
    assert!((volume(&result.positive) - 0.7).abs() < 1e-13);
    assert!((volume(&result.negative) - 0.3).abs() < 1e-13);
    assert_eq!(
        cap_triangles(&result.positive),
        cap_triangles(&result.negative)
    );
    for (domain, sign) in [(&result.positive, -1.), (&result.negative, 1.)] {
        let mut area = 0.;
        for &id in domain.cap_faces() {
            let face = &domain.mesh().boundary_faces()[id as usize];
            area += face.area_m2();
            assert!((face.outward_normal()[0] - sign).abs() < 1e-13);
            for &v in &face.vertices() {
                assert!((domain.mesh().vertices_m()[v as usize].x - 0.3).abs() < 1e-15);
            }
        }
        assert!((area - 1.).abs() < 1e-13);
    }
    validate(&input, [&result.positive, &result.negative]);
    let repeated = cut_mesh(
        &input,
        [0.3, 0., 0.],
        [1., 0., 0.],
        SplitOptions::default(),
        CutLimits::default(),
        || false,
    )
    .unwrap();
    assert_eq!(
        result.positive.mesh().cells(),
        repeated.positive.mesh().cells()
    );
    assert_eq!(
        result.negative.mesh().cells(),
        repeated.negative.mesh().cells()
    );
    assert_eq!(
        result.positive.mesh().vertices_m(),
        repeated.positive.mesh().vertices_m()
    );
    assert_eq!(
        result.negative.mesh().vertices_m(),
        repeated.negative.mesh().vertices_m()
    );
}

#[test]
fn mixed_uncut_and_cut_neighbors_share_faces() {
    let points = [
        [0., 0., 0.],
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [-1., 0., 0.],
    ];
    let input = TetrahedralMesh::new(
        points.map(|p| Point3::new(p[0], p[1], p[2])).to_vec(),
        vec![[0, 1, 2, 3], [3, 2, 0, 4]],
        Default::default(),
        || false,
    )
    .unwrap();
    let result = cut_mesh(
        &input,
        [0.3, 0., 0.],
        [1., 0., 0.],
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    assert_eq!(
        result
            .negative
            .source_cells()
            .iter()
            .filter(|&&p| p == 1)
            .count(),
        1
    );
    assert!(!result.positive.source_cells().contains(&1));
    validate(&input, [&result.positive, &result.negative]);
    assert_eq!(
        cap_triangles(&result.positive),
        cap_triangles(&result.negative)
    );
}

#[test]
fn sequential_cuts_preserve_prior_cap_correspondence() {
    let input = cube();
    let first = cut_mesh(
        &input,
        [0.3, 0., 0.],
        [1., 0., 0.],
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let second = cut_mesh(
        first.positive.mesh(),
        [0., 0.413297, 0.],
        [0., 1., 0.],
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    assert!((volume(&second.negative) - 0.7 * 0.413297).abs() < 1e-12);
    assert!((volume(&second.positive) - 0.7 * (1. - 0.413297)).abs() < 1e-12);
    validate(first.positive.mesh(), [&second.positive, &second.negative]);
    assert_eq!(
        cap_triangles(&second.positive),
        cap_triangles(&second.negative)
    );
    let mut inherited_area = 0.;
    for domain in [&second.positive, &second.negative] {
        for (face, source) in domain
            .mesh()
            .boundary_faces()
            .iter()
            .zip(domain.boundary_sources())
        {
            if matches!(source, BoundarySource::OriginalFace(id) if first.positive.boundary_sources()[*id as usize] == BoundarySource::CutCap)
            {
                inherited_area += face.area_m2();
            }
        }
    }
    assert!((inherited_area - 1.).abs() < 1e-12);
}

#[test]
fn rejects_ambiguous_planes_limits_and_cancellation() {
    let input = cube();
    let saved = input.cells().to_vec();
    assert!(
        cut_mesh(
            &input,
            [0., 0., 0.],
            [1., 0., 0.],
            Default::default(),
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(
        cut_mesh(
            &input,
            [2., 0., 0.],
            [1., 0., 0.],
            Default::default(),
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(matches!(
        cut_mesh(
            &input,
            [0.3, 0., 0.],
            [1., 0., 0.],
            Default::default(),
            CutLimits {
                maximum_input_cells: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        cut_mesh(
            &input,
            [0.3, 0., 0.],
            [1., 0., 0.],
            Default::default(),
            CutLimits {
                output: hemo_geom::volume::VolumeLimits {
                    maximum_cells: 1,
                    ..Default::default()
                },
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        cut_mesh(
            &input,
            [0.3, 0., 0.],
            [1., 0., 0.],
            Default::default(),
            Default::default(),
            || true
        ),
        Err(Error::Cancelled)
    ));
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        cut_mesh(
            &input,
            [0.3, 0., 0.],
            [1., 0., 0.],
            Default::default(),
            Default::default(),
            || {
                calls.set(calls.get() + 1);
                calls.get() >= 6
            }
        ),
        Err(Error::Cancelled)
    ));
    assert!(calls.get() >= 6);
    assert_eq!(input.cells(), saved);
}
