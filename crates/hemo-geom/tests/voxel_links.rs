use hemo_core::Error;
use hemo_geom::{
    Point3, SurfaceIndex, TriangleMesh,
    spatial::SegmentOptions,
    volume::TetrahedralMesh,
    voxel_links::{self, Classification, FaceLabel},
    voxel_map::{Grid, Options as MapOptions, VoxelMap},
};
use std::cell::Cell;

fn cube() -> TetrahedralMesh {
    let idx = |p: [usize; 3]| (p[2] * 4 + p[1] * 2 + p[0]) as u32;
    let mut points = Vec::new();
    for z in 0..=1 {
        for y in 0..=1 {
            for x in 0..=1 {
                points.push(Point3::new(x as f64, y as f64, z as f64));
            }
        }
    }
    let mut cells = Vec::new();
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let mut p = [0; 3];
        let a = idx(p);
        p[order[0]] += 1;
        let b = idx(p);
        p[order[1]] += 1;
        let c = idx(p);
        p[order[2]] += 1;
        cells.push([a, b, c, idx(p)]);
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn labels(mesh: &TetrahedralMesh) -> Vec<FaceLabel> {
    mesh.boundary_faces()
        .iter()
        .map(|f| {
            let p = f.vertices().map(|i| mesh.vertices_m()[i as usize]);
            if p.iter().all(|v| v.x == 0.) {
                FaceLabel::Port(2)
            } else if p.iter().all(|v| v.x == 1.) {
                FaceLabel::Port(3)
            } else {
                FaceLabel::Wall
            }
        })
        .collect()
}
fn grid() -> Grid {
    Grid {
        origin_m: [-0.25; 3],
        spacing_m: 0.25,
        dimensions: [6; 3],
    }
}
fn map(mesh: &TetrahedralMesh) -> VoxelMap<'_> {
    VoxelMap::build(mesh, grid(), MapOptions::default(), || false).unwrap()
}
#[test]
fn all_cube_links_match_independent_analytic_plane_intersections() {
    let mesh = cube();
    let map = map(&mesh);
    let labels = labels(&mesh);
    let result = voxel_links::trace_links(&map, &labels, Default::default(), || false).unwrap();
    let mut seen = [false; 4];
    for link in &result.links {
        let i = link.voxel_index;
        let xyz = [i % 6, (i / 6) % 6, i / 36];
        let p = grid().center(xyz).unwrap();
        let mut crossings = Vec::new();
        // The six planes give an independent cube oracle without triangles or BVH.
        for axis in 0..3 {
            for side in [0., 1.] {
                let delta = link.direction[axis] as f64 * 0.25;
                if delta == 0. {
                    continue;
                }
                let t = (side - p[axis]) / delta;
                if !(0. ..=1.).contains(&t) {
                    continue;
                }
                if (0..3).all(|j| {
                    let v = p[j] + t * link.direction[j] as f64 * 0.25;
                    (-1e-12..=1. + 1e-12).contains(&v)
                }) {
                    let label = if axis == 0 {
                        if side == 0. {
                            FaceLabel::Port(2)
                        } else {
                            FaceLabel::Port(3)
                        }
                    } else {
                        FaceLabel::Wall
                    };
                    crossings.push((t, label));
                }
            }
        }
        assert!(!crossings.is_empty());
        let expected = if crossings.iter().any(|v| v.1 != crossings[0].1) {
            Classification::ConflictingLabels
        } else {
            Classification::Label(crossings[0].1)
        };
        assert_eq!(
            link.classification, expected,
            "voxel {xyz:?}, direction {:?}",
            link.direction
        );
        match expected {
            Classification::Label(FaceLabel::Wall) => seen[0] = true,
            Classification::Label(FaceLabel::Port(2)) => seen[1] = true,
            Classification::Label(FaceLabel::Port(3)) => seen[2] = true,
            Classification::ConflictingLabels => seen[3] = true,
            _ => panic!("unexpected"),
        }
        if let Some(t) = link.fraction {
            assert!((t - crossings[0].0).abs() < 1e-12);
        }
        assert_eq!(link.face.is_some(), link.fraction.is_some());
    }
    assert!(seen.into_iter().all(|x| x));
    // Verify enumeration independently, including all 18 diagonals and axes.
    let mut expected = 0;
    for (i, &fluid) in map.mask().iter().enumerate() {
        if fluid == 0 {
            continue;
        }
        let xyz = [i % 6, (i / 6) % 6, i / 36];
        for dz in -1..=1 {
            for dy in -1..=1 {
                for dx in -1..=1 {
                    let d: [i32; 3] = [dx, dy, dz];
                    let n = d.iter().map(|v| v.abs()).sum::<i32>();
                    if n == 0 || n > 2 {
                        continue;
                    }
                    let q = std::array::from_fn::<_, 3, _>(|j| (xyz[j] as i32 + d[j]) as usize);
                    if map.mask()[(q[2] * 6 + q[1]) * 6 + q[0]] == 0 {
                        expected += 1;
                    }
                }
            }
        }
    }
    assert_eq!(result.links.len(), expected);
}

#[test]
fn surface_queries_retain_coincident_hits_and_report_uncertainty() {
    let mesh = cube();
    let surface = mesh.boundary_surface().unwrap();
    let index = SurfaceIndex::new(&surface.mesh);
    let o = SegmentOptions {
        relative_tolerance: 1e-10,
        maximum_work: 10_000,
        maximum_hits: 64,
    };
    let get = |a, b| index.segment_hits(a, b, o, || false).unwrap();
    let both = get(Point3::new(-0.5, 0.37, 0.29), Point3::new(1.5, 0.37, 0.29));
    assert_eq!(both.hits.len(), 2);
    assert!((both.hits[0].fraction - 0.25).abs() < 1e-12);
    assert!((both.hits[1].fraction - 0.75).abs() < 1e-12);
    let edge = get(Point3::new(0.5, 0.5, 0.5), Point3::new(1.5, 0.5, 0.5));
    assert!(edge.hits.len() >= 2);
    let end = get(Point3::new(0.5, 0.37, 0.29), Point3::new(1.0, 0.37, 0.29));
    assert!(end.hits.iter().any(|h| (h.fraction - 1.).abs() < 1e-12));
    let no = get(Point3::new(2., 2., 2.), Point3::new(3., 2., 2.));
    assert!(no.hits.is_empty());
    let coplanar = get(Point3::new(0., 0.2, 0.2), Point3::new(0., 0.8, 0.2));
    assert!(coplanar.uncertain_parallel);
    assert!(matches!(
        index.segment_hits(
            Point3::origin(),
            Point3::new(1., 1., 1.),
            SegmentOptions {
                maximum_work: 1,
                ..o
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        index.segment_hits(
            Point3::new(-0.5, 0.37, 0.29),
            Point3::new(1.5, 0.37, 0.29),
            SegmentOptions {
                maximum_hits: 1,
                ..o
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        index.segment_hits(Point3::origin(), Point3::new(1., 1., 1.), o, || true),
        Err(Error::Cancelled)
    ));
    let tri = TriangleMesh::new(
        vec![
            Point3::origin(),
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
        ],
        vec![[0, 1, 2]],
    )
    .unwrap();
    assert!(
        SurfaceIndex::new(&tri)
            .segment_hits(
                Point3::new(0.1, 0.1, 0.),
                Point3::new(0.8, 0.1, 0.),
                o,
                || false
            )
            .unwrap()
            .uncertain_parallel
    );
    // Both barycentric coordinates can lie just below zero at once. The BVH
    // padding must not discard such a hit before the triangle test sees it.
    let wedge = TriangleMesh::new(
        vec![
            Point3::origin(),
            Point3::new(1., 0., 0.),
            Point3::new(1., 1., 0.),
        ],
        vec![[0, 1, 2]],
    )
    .unwrap();
    let hit = SurfaceIndex::new(&wedge)
        .segment_hits(
            Point3::new(-1.5e-10, -0.75e-10, -1e-4),
            Point3::new(-1.5e-10, -0.75e-10, 1e-4),
            o,
            || false,
        )
        .unwrap();
    assert_eq!(hit.hits.len(), 1);
}

#[test]
fn labels_budgets_outer_links_and_cancellation_are_explicit() {
    let mesh = cube();
    let map = map(&mesh);
    let labels = labels(&mesh);
    assert!(matches!(
        voxel_links::trace_links(&map, &labels[..1], Default::default(), || false),
        Err(Error::InvalidInput(_))
    ));
    for o in [
        voxel_links::Options {
            maximum_surface_faces: 1,
            ..Default::default()
        },
        voxel_links::Options {
            maximum_links: 1,
            ..Default::default()
        },
        voxel_links::Options {
            maximum_total_work: 1,
            ..Default::default()
        },
        voxel_links::Options {
            maximum_work_per_link: 1,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            voxel_links::trace_links(&map, &labels, o, || false),
            Err(Error::ResourceLimit(_))
        ));
    }
    let count = Cell::new(0);
    let result = voxel_links::trace_links(&map, &labels, Default::default(), || {
        count.set(count.get() + 1);
        count.get() >= 2
    });
    assert!(matches!(result, Err(Error::Cancelled)));
    let unknown = vec![FaceLabel::Unspecified; labels.len()];
    let r = voxel_links::trace_links(&map, &unknown, Default::default(), || false).unwrap();
    assert!(
        r.links
            .iter()
            .any(|l| l.classification == Classification::Unspecified)
    );
    let outer = VoxelMap::build(
        &mesh,
        Grid {
            origin_m: [0.; 3],
            spacing_m: 0.25,
            dimensions: [4; 3],
        },
        MapOptions::default(),
        || false,
    )
    .unwrap();
    let r = voxel_links::trace_links(&outer, &labels, Default::default(), || false).unwrap();
    assert!(!r.links.is_empty());
    assert!(
        r.links
            .iter()
            .all(|l| l.classification == Classification::OuterGrid && l.face.is_none())
    );
}

#[test]
fn endpoint_and_hidden_second_component_are_not_labeled() {
    let first = cube();
    let mut points = first.vertices_m().to_vec();
    points.extend(
        first
            .vertices_m()
            .iter()
            .map(|p| Point3::new(1.02 + 0.06 * p.x, p.y, p.z)),
    );
    let mut cells = first.cells().to_vec();
    cells.extend(first.cells().iter().map(|c| c.map(|v| v + 8)));
    let mesh = TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap();
    let map = VoxelMap::build(&mesh, grid(), MapOptions::default(), || false).unwrap();
    let labels = vec![FaceLabel::Wall; mesh.boundary_faces().len()];
    let links = voxel_links::trace_links(&map, &labels, Default::default(), || false).unwrap();
    let voxel = (2 * 6 + 2) * 6 + 4;
    let link = links
        .links
        .iter()
        .find(|l| l.voxel_index == voxel && l.direction == [1, 0, 0])
        .unwrap();
    assert_eq!(link.classification, Classification::MultipleCrossings);
    assert!(link.face.is_none() && link.fraction.is_none());

    let mesh = cube();
    let g = Grid {
        origin_m: [-0.375; 3],
        spacing_m: 0.25,
        dimensions: [7; 3],
    };
    let map = VoxelMap::build(&mesh, g, MapOptions::default(), || false).unwrap();
    let labels = vec![FaceLabel::Wall; mesh.boundary_faces().len()];
    let links = voxel_links::trace_links(&map, &labels, Default::default(), || false).unwrap();
    let voxel = (3 * 7 + 3) * 7 + 1;
    let link = links
        .links
        .iter()
        .find(|l| l.voxel_index == voxel && l.direction == [-1, 0, 0])
        .unwrap();
    assert_eq!(link.classification, Classification::Endpoint);
    assert!(link.face.is_none() && link.fraction.is_none());
}

#[test]
fn fluid_links_match_analytic_two_box_gap_for_every_link() {
    use hemo_geom::voxel_links::{FluidLinkClassification as C, trace_fluid_links};
    let base = cube();
    let mut points: Vec<_> = base
        .vertices_m()
        .iter()
        .map(|p| Point3::new(0.45 * p.x, p.y, p.z))
        .collect();
    points.extend(
        base.vertices_m()
            .iter()
            .map(|p| Point3::new(0.55 + 0.45 * p.x, p.y, p.z)),
    );
    let mut cells = base.cells().to_vec();
    cells.extend(base.cells().iter().map(|v| v.map(|x| x + 8)));
    let mesh = TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap();
    let map = map(&mesh);
    let before = map.mask().to_vec();
    let result = trace_fluid_links(&map, Default::default(), || false).unwrap();
    let mut expected = std::collections::BTreeSet::new();
    let mut crossing = 0;
    for (i, &fluid) in map.mask().iter().enumerate() {
        if fluid == 0 {
            continue;
        }
        let xyz = [i % 6, (i / 6) % 6, i / 36];
        // Independently enumerate nine canonical directions from all 27 offsets.
        for dz in -1i8..=1 {
            for dy in -1i8..=1 {
                for dx in -1i8..=1 {
                    let d = [dx, dy, dz];
                    let n = d.iter().map(|x| x.abs()).sum::<i8>();
                    if n == 0 || n > 2 || d.iter().find(|&&x| x != 0).is_none_or(|&x| x < 0) {
                        continue;
                    }
                    let target = std::array::from_fn::<_, 3, _>(|j| (xyz[j] as i8 + d[j]) as usize);
                    if map.mask()[(target[2] * 6 + target[1]) * 6 + target[0]] != 0 {
                        expected.insert((i, d));
                    }
                }
            }
        }
    }
    assert_eq!(result.links.len(), expected.len());
    for l in &result.links {
        assert!(expected.remove(&(l.voxel_index, l.direction)));
        let x = l.voxel_index % 6;
        // Analytic box x-intervals [0,.45] and [.55,1] leave a gap.
        let gap = x == 2 && l.direction[0] == 1;
        assert_eq!(
            l.classification,
            if gap {
                crossing += 1;
                C::BoundaryHit
            } else {
                C::Clear
            }
        );
    }
    assert!(expected.is_empty() && crossing > 0);
    assert_eq!(map.mask(), before);
}

#[test]
fn fluid_link_endpoint_wrap_limits_and_cancellation() {
    use hemo_geom::voxel_links::{FluidLinkClassification as C, trace_fluid_links};
    let mesh = cube();
    let g = Grid {
        origin_m: [-0.375; 3],
        spacing_m: 0.25,
        dimensions: [7; 3],
    };
    let map = VoxelMap::build(&mesh, g, MapOptions::default(), || false).unwrap();
    let labels = trace_fluid_links(&map, Default::default(), || false).unwrap();
    let i = (3 * 7 + 3) * 7 + 4;
    let link = labels
        .links
        .iter()
        .find(|x| x.voxel_index == i && x.direction == [1, 0, 0])
        .unwrap();
    assert_eq!(link.classification, C::Endpoint);
    let i = (3 * 7 + 3) * 7 + 1;
    let link = labels
        .links
        .iter()
        .find(|x| x.voxel_index == i && x.direction == [0, 1, 0])
        .unwrap();
    assert_eq!(link.classification, C::Parallel);
    let periodic = VoxelMap::build(
        &mesh,
        Grid {
            origin_m: [0.; 3],
            spacing_m: 0.25,
            dimensions: [4; 3],
        },
        MapOptions::default(),
        || false,
    )
    .unwrap();
    let trace = trace_fluid_links(&periodic, Default::default(), || false).unwrap();
    assert_eq!(trace.links.len(), 64 * 9);
    assert!(
        trace
            .links
            .iter()
            .any(|x| x.classification == C::PeriodicWrap)
    );
    assert!(trace.links.iter().any(|x| x.classification == C::Clear));
    for o in [
        voxel_links::Options {
            maximum_surface_faces: 1,
            ..Default::default()
        },
        voxel_links::Options {
            maximum_links: 1,
            ..Default::default()
        },
        voxel_links::Options {
            maximum_work_per_link: 1,
            ..Default::default()
        },
        voxel_links::Options {
            maximum_total_work: 1,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            trace_fluid_links(&periodic, o, || false),
            Err(Error::ResourceLimit(_))
        ));
    }
    let c = Cell::new(0);
    assert!(matches!(
        trace_fluid_links(&periodic, Default::default(), || {
            c.set(c.get() + 1);
            c.get() >= 2
        }),
        Err(Error::Cancelled)
    ));
}
