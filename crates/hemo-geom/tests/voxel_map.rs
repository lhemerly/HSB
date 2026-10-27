use hemo_core::Error;
use hemo_geom::{
    Point3,
    volume::TetrahedralMesh,
    voxel_map::{Grid, Options, VoxelMap},
};
use std::cell::Cell;
fn cube(offset: [f64; 3], reverse: bool) -> TetrahedralMesh {
    let idx = |x: usize, y: usize, z: usize| (z * 4 + y * 2 + x) as u32;
    let mut points = Vec::new();
    for z in 0..=1 {
        for y in 0..=1 {
            for x in 0..=1 {
                points.push(Point3::new(
                    offset[0] + x as f64,
                    offset[1] + y as f64,
                    offset[2] + z as f64,
                ));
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
        let a = idx(p[0], p[1], p[2]);
        p[order[0]] += 1;
        let b = idx(p[0], p[1], p[2]);
        p[order[1]] += 1;
        let c = idx(p[0], p[1], p[2]);
        p[order[2]] += 1;
        let d = idx(p[0], p[1], p[2]);
        cells.push([a, b, c, d]);
    }
    if reverse {
        cells.reverse();
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn grid(offset: [f64; 3]) -> Grid {
    Grid {
        origin_m: offset.map(|v| v - 0.25),
        spacing_m: 0.25,
        dimensions: [6, 6, 6],
    }
}
#[test]
fn cube_mask_affine_interpolation_and_deterministic_boundary_ownership() {
    let mesh = cube([0.; 3], false);
    let g = grid([0.; 3]);
    let map = VoxelMap::build(&mesh, g, Options::default(), || false).unwrap();
    for z in 0..6 {
        for y in 0..6 {
            for x in 0..6 {
                let i = (z * 6 + y) * 6 + x;
                assert_eq!(
                    map.mask()[i],
                    u8::from((1..=4).contains(&x) && (1..=4).contains(&y) && (1..=4).contains(&z))
                );
            }
        }
    }
    assert_eq!(map.mask().iter().map(|&x| x as usize).sum::<usize>(), 64);
    assert!(map.ambiguous_centers > 0);
    assert_eq!(map.outer_face_fluid_counts, [0; 6]);
    assert!((map.sampled_volume_m3 - 1.).abs() < 1e-14);
    let fields: Vec<[f64; 2]> = mesh
        .vertices_m()
        .iter()
        .map(|p| [1. + 2. * p.x - 3. * p.y + 4. * p.z, p.x - p.z])
        .collect();
    let sampled = map.interpolate(&fields, || false).unwrap();
    for z in 1..=4 {
        for y in 1..=4 {
            for x in 1..=4 {
                let i = (z * 6 + y) * 6 + x;
                let p = g.center([x, y, z]).unwrap();
                let v = sampled[i].unwrap();
                assert!((v[0] - (1. + 2. * p.x - 3. * p.y + 4. * p.z)).abs() < 1e-13);
                assert!((v[1] - (p.x - p.z)).abs() < 1e-13);
                let s = map.samples()[i].unwrap();
                assert!((s.barycentric.iter().sum::<f64>() - 1.).abs() < 1e-14);
            }
        }
    }
    let another = VoxelMap::build(&mesh, g, Options::default(), || false).unwrap();
    assert_eq!(map.mask(), another.mask());
    for (a, b) in map.samples().iter().zip(another.samples()) {
        assert_eq!(a.map(|v| v.cell_index), b.map(|v| v.cell_index));
    }
}
#[test]
fn mesh_reordering_and_translation_preserve_mask_and_field() {
    let a = cube([0.; 3], false);
    let b = cube([10., -4., 7.], true);
    let x = VoxelMap::build(&a, grid([0.; 3]), Options::default(), || false).unwrap();
    let y = VoxelMap::build(&b, grid([10., -4., 7.]), Options::default(), || false).unwrap();
    assert_eq!(x.mask(), y.mask());
    let f: Vec<[f64; 1]> = a
        .vertices_m()
        .iter()
        .map(|p| [p.x + 2. * p.y - 3. * p.z])
        .collect();
    let g: Vec<[f64; 1]> = b
        .vertices_m()
        .iter()
        .map(|p| [(p.x - 10.) + 2. * (p.y + 4.) - 3. * (p.z - 7.)])
        .collect();
    for (left, right) in x
        .interpolate(&f, || false)
        .unwrap()
        .iter()
        .zip(y.interpolate(&g, || false).unwrap())
    {
        match (left, right) {
            (Some(l), Some(r)) => assert!((l[0] - r[0]).abs() < 1e-12),
            (None, None) => (),
            _ => panic!("mask mismatch"),
        }
    }
}
#[test]
fn rejects_bad_grid_budget_empty_and_cancellation_without_mutation() {
    let mesh = cube([0.; 3], false);
    let g = grid([0.; 3]);
    let before = mesh.vertices_m().to_vec();
    assert!(
        VoxelMap::build(
            &mesh,
            Grid { spacing_m: 0., ..g },
            Options::default(),
            || false
        )
        .is_err()
    );
    assert!(
        VoxelMap::build(
            &mesh,
            Grid {
                origin_m: [1e30; 3],
                ..g
            },
            Options::default(),
            || false
        )
        .is_err()
    );
    assert!(
        VoxelMap::build(
            &mesh,
            Grid {
                origin_m: [100.; 3],
                ..g
            },
            Options::default(),
            || false
        )
        .is_err()
    );
    assert!(matches!(
        VoxelMap::build(
            &mesh,
            g,
            Options {
                maximum_voxels: 1,
                ..Options::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        VoxelMap::build(
            &mesh,
            g,
            Options {
                maximum_candidate_tests: 1,
                ..Options::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        VoxelMap::build(&mesh, g, Options::default(), || true),
        Err(Error::Cancelled)
    ));
    let map = VoxelMap::build(&mesh, g, Options::default(), || false).unwrap();
    assert!(map.interpolate(&[[0.; 1]; 1], || false).is_err());
    let mut field = vec![[0.; 1]; mesh.vertices_m().len()];
    field[0][0] = f64::NAN;
    assert!(map.interpolate(&field, || false).is_err());
    let calls = Cell::new(0);
    assert!(matches!(
        map.interpolate(&vec![[1.; 1]; mesh.vertices_m().len()], || {
            let n = calls.get() + 1;
            calls.set(n);
            n > 1
        }),
        Err(Error::Cancelled)
    ));
    assert_eq!(mesh.vertices_m(), before);
}
#[test]
fn overlapping_distinct_tetrahedra_are_rejected_at_interior_center() {
    let mut p = vec![];
    for d in [0., 0.05] {
        p.extend([
            Point3::new(d, d, d),
            Point3::new(1. + d, d, d),
            Point3::new(d, 1. + d, d),
            Point3::new(d, d, 1. + d),
        ]);
    }
    let mesh = TetrahedralMesh::new(
        p,
        vec![[0, 1, 2, 3], [4, 5, 6, 7]],
        Default::default(),
        || false,
    )
    .unwrap();
    let g = Grid {
        origin_m: [0.; 3],
        spacing_m: 0.4,
        dimensions: [2, 2, 2],
    };
    assert!(matches!(
        VoxelMap::build(&mesh, g, Options::default(), || false),
        Err(Error::InvalidInput(
            "overlapping tetrahedral interiors at voxel center"
        ))
    ));
}

#[test]
fn every_voxel_matches_independent_tetrahedral_matrix_solve() {
    use nalgebra::{Matrix3, Vector3};
    let mesh = cube([0.; 3], false);
    let g = grid([0.; 3]);
    let map = VoxelMap::build(&mesh, g, Options::default(), || false).unwrap();
    let matrices: Vec<_> = mesh
        .cells()
        .iter()
        .map(|ids| {
            let p = ids.map(|j| mesh.vertices_m()[j as usize]);
            let matrix = Matrix3::from_columns(&[p[1] - p[0], p[2] - p[0], p[3] - p[0]]);
            (p[0], matrix.try_inverse().unwrap())
        })
        .collect();
    for z in 0..6 {
        for y in 0..6 {
            for x in 0..6 {
                let point = g.center([x, y, z]).unwrap();
                let mut candidates = Vec::new();
                for (cell, (origin, inverse)) in matrices.iter().enumerate() {
                    let d: Vector3<f64> = point - origin;
                    let b = inverse * d;
                    let weights = [1. - b.x - b.y - b.z, b.x, b.y, b.z];
                    if weights.iter().all(|v| *v >= -1e-10 && *v <= 1. + 1e-10) {
                        candidates.push((cell, weights));
                    }
                }
                let actual = map.samples()[(z * 6 + y) * 6 + x];
                assert_eq!(actual.is_some(), !candidates.is_empty());
                if let Some(found) = actual {
                    let first = candidates.first().unwrap();
                    assert_eq!(found.cell_index, first.0);
                    for (a, b) in found.barycentric.iter().zip(first.1) {
                        assert!((a - b).abs() < 1e-12);
                    }
                }
            }
        }
    }
    assert!(Grid { spacing_m: 0., ..g }.center([0, 0, 0]).is_err());
}
