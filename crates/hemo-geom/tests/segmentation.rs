use hemo_core::Error;
use hemo_geom::{segmentation::*, *};

fn geometry(n: usize, axes: [Vector3<f64>; 3]) -> GridGeometry {
    GridGeometry::new([n; 3], Point3::new(-0.01, -0.02, -0.03), axes).unwrap()
}

#[test]
fn labelled_surfaces_preserve_geometry_and_distinguish_cavity_from_exterior() {
    for axes in [
        [
            Vector3::x() * 0.001,
            Vector3::y() * 0.002,
            Vector3::z() * 0.003,
        ],
        [
            Vector3::new(-0.001, 0., 0.),
            Vector3::new(0.0002, 0.002, 0.),
            Vector3::new(0., 0.0003, 0.003),
        ],
    ] {
        let g = geometry(5, axes);
        let mut labels = vec![0i64; 125];
        for z in 1..4 {
            for y in 1..4 {
                for x in 1..4 {
                    labels[x + 5 * (y + 5 * z)] = 1;
                }
            }
        }
        labels[2 + 5 * (2 + 5 * 2)] = 2;
        let tagged = MarchingTetrahedra
            .extract_labels(g, &labels, 1, ExtractionLimits::default())
            .unwrap();
        let binary: Vec<_> = labels.iter().map(|&n| f32::from(n == 1)).collect();
        let original = MarchingTetrahedra
            .extract(ScalarGrid::new(g, &binary).unwrap(), IsoOptions::default())
            .unwrap();
        assert_eq!(tagged.surface.mesh().vertices(), original.mesh().vertices());
        assert_eq!(
            tagged.surface.mesh().triangles(),
            original.mesh().triangles()
        );
        assert_eq!(
            tagged.adjacent_labels.len(),
            original.mesh().triangles().len()
        );
        assert!(
            tagged.adjacent_labels.contains(&Some(0)) && tagged.adjacent_labels.contains(&Some(2))
        );
        assert!(tagged.adjacent_labels.iter().all(Option::is_some));
        let center = g.voxel_position([2; 3]).unwrap();
        for (face, label) in tagged
            .surface
            .mesh()
            .triangles()
            .iter()
            .zip(tagged.adjacent_labels)
        {
            let [a, b, c] = face.map(|i| tagged.surface.mesh().vertices()[i as usize]);
            let normal = (b - a).cross(&(c - a));
            let midpoint = Point3::from((a.coords + b.coords + c.coords) / 3.);
            assert_eq!(normal.dot(&(center - midpoint)) > 0., label == Some(2));
        }
    }
}

#[test]
fn mixed_region_stencils_and_artificial_padding_stay_unclassified() {
    let g = geometry(
        3,
        [
            Vector3::x() * 0.001,
            Vector3::y() * 0.001,
            Vector3::z() * 0.001,
        ],
    );
    let mut labels = vec![0i64; 27];
    for z in 0..3 {
        for y in 0..3 {
            labels[2 + 3 * (y + 3 * z)] = 2;
        }
    }
    labels[13] = 1;
    let tagged = MarchingTetrahedra
        .extract_labels(g, &labels, 1, ExtractionLimits::default())
        .unwrap();
    assert!(tagged.adjacent_labels.contains(&None));
    assert!(tagged.adjacent_labels.contains(&Some(2)));
    let mut edge = vec![0i64; 27];
    edge[0] = 1;
    let tagged = MarchingTetrahedra
        .extract_labels(g, &edge, 1, ExtractionLimits::default())
        .unwrap();
    assert!(tagged.surface.is_closed());
    assert!(tagged.adjacent_labels.contains(&None));
    assert!(
        MarchingTetrahedra
            .extract_labels(g, &edge[..26], 1, ExtractionLimits::default())
            .is_err()
    );
}

#[test]
fn kd_queries_match_exhaustive_search_with_ties_and_duplicates() {
    let mut points: Vec<_> = (0..301)
        .map(|i| {
            Point3::new(
                (i as f64 * 0.319).sin(),
                (i as f64 * 0.271).cos(),
                (i as f64 * 0.827).sin(),
            )
        })
        .collect();
    points.extend([
        Point3::origin(),
        Point3::origin(),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(-1.0, 0.0, 0.0),
    ]);
    let index = PointIndex::new(&points).unwrap();
    for q in (0..40)
        .map(|i| Point3::new(i as f64 * 0.119, (i as f64 * 0.431).cos(), 0.0))
        .chain([Point3::origin()])
    {
        let mut expected: Vec<_> = points
            .iter()
            .enumerate()
            .map(|(i, p)| (i, (p - q).norm_squared()))
            .collect();
        expected.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
        for k in [1, 7, 100, 1000] {
            let got = index.nearest_k(q, k).unwrap();
            assert_eq!(
                got.iter().map(|n| n.index).collect::<Vec<_>>(),
                expected.iter().take(k).map(|v| v.0).collect::<Vec<_>>()
            );
            for (g, e) in got.iter().zip(&expected) {
                assert!((g.distance_m.powi(2) - e.1).abs() < 1e-12);
            }
        }
        let got = index.within_radius(q, 0.7, points.len()).unwrap();
        assert_eq!(
            got.iter().map(|n| n.index).collect::<Vec<_>>(),
            expected
                .iter()
                .filter(|v| v.1 <= 0.7_f64.powi(2))
                .map(|v| v.0)
                .collect::<Vec<_>>()
        );
    }
    assert_eq!(
        index.within_radius(Point3::origin(), 0.0, 2).unwrap().len(),
        2
    );
    assert!(matches!(
        index.within_radius(Point3::origin(), 0.0, 1),
        Err(Error::ResourceLimit(_))
    ));
    assert!(index.nearest_k(Point3::origin(), 0).is_err());
    assert!(PointIndex::new(&[Point3::new(f64::NAN, 0.0, 0.0)]).is_err());
}

#[test]
fn seeded_components_threshold_boundaries_and_connectivity_are_explicit() {
    let geom = geometry(
        5,
        [Vector3::x(), Vector3::y(), Vector3::z()].map(|v| v * 0.001),
    );
    let mut values = vec![0.0; 125];
    for [x, y, z] in [[1, 1, 1], [1, 1, 2], [2, 2, 3], [4, 4, 4]] {
        values[x + 5 * (y + 5 * z)] = 100.0;
    }
    let grid = ScalarGrid::new(geom, &values).unwrap();
    let mut options = ThresholdOptions {
        lower: 100.0,
        upper: 100.0,
        seeds: vec![[1, 1, 1]],
        connectivity: Connectivity::Faces6,
        max_selected_voxels: 125,
    };
    let mask = SeededThreshold.segment(grid, &options).unwrap();
    assert_eq!(mask.selected_voxels(), 2);
    assert_eq!(mask.grid().value([4, 4, 4]).unwrap(), 0.0);
    options.connectivity = Connectivity::Full26;
    assert_eq!(
        SeededThreshold
            .segment(grid, &options)
            .unwrap()
            .selected_voxels(),
        3
    );
    options.seeds.push([4, 4, 4]);
    assert_eq!(
        SeededThreshold
            .segment(grid, &options)
            .unwrap()
            .selected_voxels(),
        4
    );
    options.max_selected_voxels = 3;
    assert!(matches!(
        SeededThreshold.segment(grid, &options),
        Err(Error::ResourceLimit(_))
    ));
    options.seeds = vec![[0, 0, 0]];
    assert!(SeededThreshold.segment(grid, &options).is_err());
    options.seeds = vec![[5, 0, 0]];
    assert!(SeededThreshold.segment(grid, &options).is_err());
}

fn sphere(n: usize) -> HalfEdgeMesh {
    let h = 0.024 / (n - 1) as f64;
    let geom = GridGeometry::new(
        [n; 3],
        Point3::new(-0.012, -0.012, -0.012),
        [Vector3::x(), Vector3::y(), Vector3::z()].map(|v| v * h),
    )
    .unwrap();
    let mut values = Vec::new();
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                values.push((0.01 - geom.voxel_position([x, y, z]).unwrap().coords.norm()) as f32);
            }
        }
    }
    MarchingTetrahedra
        .extract(
            ScalarGrid::new(geom, &values).unwrap(),
            IsoOptions {
                level: 0.0,
                outside_padding: None,
                ..IsoOptions::default()
            },
        )
        .unwrap()
}

#[test]
fn sphere_surface_converges_in_physical_area_volume_and_radius() {
    let volume = 4.0 / 3.0 * std::f64::consts::PI * 0.01_f64.powi(3);
    let area = 4.0 * std::f64::consts::PI * 0.01_f64.powi(2);
    let mut errors = Vec::new();
    for n in [13, 25] {
        let s = sphere(n);
        assert!(s.is_closed());
        let ve = (s.signed_volume_m3().unwrap() / volume - 1.0).abs();
        let ae = (s.mesh().surface_area_m2() / area - 1.0).abs();
        assert!(ve < 0.04 && ae < 0.03, "{n}: {ve} {ae}");
        let distance = SurfaceIndex::new(s.mesh())
            .closest_point(Point3::origin())
            .unwrap()
            .distance_m;
        assert!((distance / 0.01 - 1.0).abs() < 0.02);
        errors.push((ve, ae));
    }
    assert!(errors[1].0 < errors[0].0 * 0.4);
    assert!(errors[1].1 < errors[0].1 * 0.4);
}

#[test]
fn affine_shear_reflection_and_exact_level_samples_preserve_topology() {
    // The exact x=1 plane cuts through original grid vertices and cube diagonals.
    let axes = [
        Vector3::new(-0.002, 0.0, 0.0),
        Vector3::new(0.0004, 0.003, 0.0),
        Vector3::new(0.0002, 0.0, 0.004),
    ];
    let geom = geometry(3, axes);
    let values: Vec<_> = (0..27).map(|i| (i % 3) as f32).collect();
    let surface = MarchingTetrahedra
        .extract(
            ScalarGrid::new(geom, &values).unwrap(),
            IsoOptions {
                level: 1.0,
                outside_padding: None,
                ..IsoOptions::default()
            },
        )
        .unwrap();
    assert_eq!(surface.boundary_loops().len(), 1);
    let normal = axes[1].cross(&axes[2]).normalize();
    let origin = geom.voxel_position([1, 0, 0]).unwrap();
    for p in surface.mesh().vertices() {
        assert!((p - origin).dot(&normal).abs() < 1e-15);
    }
    // Inside is x >= 1; the negative x affine makes outward point toward +x.
    for n in surface.mesh().vertex_normals().unwrap() {
        assert!(n.dot(&normal) > 0.999999);
    }
    let expected_area = axes[1].cross(&axes[2]).norm() * 4.0;
    assert!((surface.mesh().surface_area_m2() / expected_area - 1.0).abs() < 1e-12);
}

#[test]
fn binary_mask_padding_closes_boundary_without_changing_input() {
    let geom = geometry(
        3,
        [Vector3::x(), Vector3::y(), Vector3::z()].map(|v| v * 0.001),
    );
    let values = vec![50.0; 27];
    let mask = SeededThreshold
        .segment(
            ScalarGrid::new(geom, &values).unwrap(),
            &ThresholdOptions {
                lower: 40.0,
                upper: 60.0,
                seeds: vec![[0, 0, 0]],
                connectivity: Connectivity::Faces6,
                max_selected_voxels: 27,
            },
        )
        .unwrap();
    let surface = MarchingTetrahedra
        .extract(mask.grid(), IsoOptions::default())
        .unwrap();
    assert!(surface.is_closed());
    assert!(surface.signed_volume_m3().unwrap() > 0.0);
    assert!(
        SurfaceIndex::new(surface.mesh())
            .contains(&surface, geom.voxel_position([0, 0, 0]).unwrap())
            .unwrap()
    );
    assert_eq!(mask.selected_voxels(), 27);
    assert!(values.iter().all(|v| *v == 50.0));
    assert!(
        MarchingTetrahedra
            .extract(
                mask.grid(),
                IsoOptions {
                    outside_padding: None,
                    ..IsoOptions::default()
                }
            )
            .is_err()
    );
}

#[test]
fn volume_and_extraction_limits_fail_without_partial_output() {
    assert!(
        GridGeometry::new(
            [usize::MAX; 3],
            Point3::origin(),
            [Vector3::x(), Vector3::y(), Vector3::z()]
        )
        .is_err()
    );
    assert!(GridGeometry::new([2; 3], Point3::origin(), [Vector3::x(); 3]).is_err());
    let geom = geometry(
        2,
        [Vector3::x(), Vector3::y(), Vector3::z()].map(|v| v * 0.001),
    );
    assert!(ScalarGrid::new(geom, &[0.0; 7]).is_err());
    assert!(ScalarGrid::new(geom, &[f32::NAN; 8]).is_err());
    let grid = ScalarGrid::new(geom, &[1.0; 8]).unwrap();
    for limits in [
        ExtractionLimits {
            cells: 1,
            ..ExtractionLimits::default()
        },
        ExtractionLimits {
            vertices: 2,
            ..ExtractionLimits::default()
        },
        ExtractionLimits {
            triangles: 1,
            ..ExtractionLimits::default()
        },
    ] {
        assert!(matches!(
            MarchingTetrahedra.extract(
                grid,
                IsoOptions {
                    limits,
                    ..IsoOptions::default()
                }
            ),
            Err(Error::ResourceLimit(_))
        ));
    }
    assert!(
        MarchingTetrahedra
            .extract(
                grid,
                IsoOptions {
                    outside_padding: Some(0.5),
                    ..IsoOptions::default()
                }
            )
            .is_err()
    );
}

#[test]
fn branching_lumen_stays_connected_and_reflected_affine_scales_volume() {
    let n = 31;
    let geom = GridGeometry::new(
        [n; 3],
        Point3::new(-0.0075, -0.0075, -0.0075),
        [Vector3::x(), Vector3::y(), Vector3::z()].map(|v| v * 0.0005),
    )
    .unwrap();
    let ends = [
        Point3::new(0.0, 0.0, -0.006),
        Point3::new(-0.004, 0.0, 0.006),
        Point3::new(0.004, 0.0, 0.006),
    ];
    let mut values = Vec::new();
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let p = geom.voxel_position([x, y, z]).unwrap();
                let vessel = ends
                    .iter()
                    .map(|end| {
                        let t =
                            (p.coords.dot(&end.coords) / end.coords.norm_squared()).clamp(0.0, 1.0);
                        0.0015 - (p.coords - end.coords * t).norm()
                    })
                    .fold(f64::NEG_INFINITY, f64::max);
                let unrelated = 0.001 - (p - Point3::new(0.0, 0.005, 0.0)).norm();
                values.push(vessel.max(unrelated) as f32);
            }
        }
    }
    let options = ThresholdOptions {
        lower: 0.0,
        upper: 1.0,
        seeds: vec![[15, 15, 7]],
        connectivity: Connectivity::Faces6,
        max_selected_voxels: n.pow(3),
    };
    let original = SeededThreshold
        .segment(ScalarGrid::new(geom, &values).unwrap(), &options)
        .unwrap();
    assert_eq!(original.grid().value([15, 25, 15]).unwrap(), 0.0);
    let surface = MarchingTetrahedra
        .extract(original.grid(), IsoOptions::default())
        .unwrap();
    assert!(surface.is_closed());
    assert_eq!(
        hemo_geom::surface_ops::connected_components(&surface).len(),
        1
    );
    let index = SurfaceIndex::new(surface.mesh());
    for end in ends {
        assert!(index.contains(&surface, end).unwrap());
    }
    let transformed = GridGeometry::new(
        [n; 3],
        Point3::new(0.123, 0.234, 0.345),
        [
            Vector3::new(-0.001, 0.0, 0.0),
            Vector3::new(0.0002, 0.0005, 0.0),
            Vector3::new(0.0001, 0.0, 0.0015),
        ],
    )
    .unwrap();
    let mask = SeededThreshold
        .segment(ScalarGrid::new(transformed, &values).unwrap(), &options)
        .unwrap();
    let reflected = MarchingTetrahedra
        .extract(mask.grid(), IsoOptions::default())
        .unwrap();
    assert!(
        (reflected.signed_volume_m3().unwrap() / surface.signed_volume_m3().unwrap() - 6.0).abs()
            < 1e-10
    );
}

#[test]
fn large_valid_grids_have_no_fixed_voxel_ceiling_and_overflow_still_fails() {
    let axes = [
        Vector3::x() * 0.001,
        Vector3::y() * 0.001,
        Vector3::z() * 0.001,
    ];
    let grid = GridGeometry::new([501; 3], Point3::origin(), axes).unwrap();
    assert_eq!(grid.voxel_count(), 125_751_501);
    assert!(GridGeometry::new([usize::MAX, 2, 2], Point3::origin(), axes).is_err());
}
