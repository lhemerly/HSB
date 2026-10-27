#[allow(dead_code)]
mod support;

use hemo_core::Error;
use hemo_fields::section_selection::{DiskSelectionLimits, select_disk_cells};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use support::*;

fn crossing(mesh: &TetrahedralMesh, x: f64) -> Vec<u32> {
    mesh.cells()
        .iter()
        .enumerate()
        .filter_map(|(i, c)| {
            let s = c.map(|v| mesh.vertices_m()[v as usize].x - x);
            (s.iter().any(|v| *v < 0.) && s.iter().any(|v| *v > 0.)).then_some(i as u32)
        })
        .collect()
}

#[test]
fn contained_section_and_reversed_normal_select_same_cells() {
    let mesh = grid_shape(2, 3, 4);
    let origin = [0.007, 0., 0.002];
    let a = select_disk_cells(
        &mesh,
        origin,
        [1., 0., 0.],
        0.003,
        1e-12,
        Default::default(),
        || false,
    )
    .unwrap();
    let b = select_disk_cells(
        &mesh,
        origin,
        [-1., 0., 0.],
        0.003,
        1e-12,
        Default::default(),
        || false,
    )
    .unwrap();
    assert_eq!(a, crossing(&mesh, origin[0]));
    assert_eq!(a, b);
    assert!(
        select_disk_cells(
            &mesh,
            [0.007, 1., 0.],
            [1., 0., 0.],
            0.003,
            1e-12,
            Default::default(),
            || false
        )
        .unwrap()
        .is_empty()
    );
}

#[test]
fn straddling_and_enclosed_disks_are_rejected() {
    let mesh = grid_shape(2, 3, 4);
    assert!(
        select_disk_cells(
            &mesh,
            [0.007, 0., 0.002],
            [1., 0., 0.],
            0.0001,
            1e-12,
            Default::default(),
            || false
        )
        .is_err()
    );
    let p = vec![
        Point3::new(-3., -3., 0.),
        Point3::new(3., -3., 0.),
        Point3::new(0., 3., 0.),
        Point3::new(0., 0., 1.),
    ];
    let mesh = TetrahedralMesh::new(p, vec![[0, 1, 2, 3]], Default::default(), || false).unwrap();
    assert!(
        select_disk_cells(
            &mesh,
            [0., 0., 0.5],
            [0., 0., 1.],
            0.1,
            1e-12,
            Default::default(),
            || false
        )
        .is_err()
    );
}

#[test]
fn exact_disk_tangency_is_rejected() {
    let points = vec![
        Point3::new(2., 0., 0.),
        Point3::new(4., 0., 0.),
        Point3::new(2., 2., 0.),
        Point3::new(0., 0., 1.),
    ];
    let mesh =
        TetrahedralMesh::new(points, vec![[0, 1, 2, 3]], Default::default(), || false).unwrap();
    assert!(
        select_disk_cells(
            &mesh,
            [0., 0., 0.5],
            [0., 0., 1.],
            1.,
            1e-12,
            Default::default(),
            || false
        )
        .is_err()
    );
}

#[test]
fn ambiguous_plane_is_rejected_only_if_disk_may_reach_cell() {
    let mesh = grid_shape(2, 2, 2);
    assert!(
        select_disk_cells(
            &mesh,
            [0.01, 0., 0.002],
            [1., 0., 0.],
            0.003,
            1e-12,
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(
        select_disk_cells(
            &mesh,
            [0.01, 1., 0.],
            [1., 0., 0.],
            0.003,
            1e-12,
            Default::default(),
            || false
        )
        .unwrap()
        .is_empty()
    );
}

#[test]
fn invalid_limits_and_cancellation_fail() {
    let mesh = grid_shape(2, 2, 2);
    let o = [0.007, 0., 0.002];
    let n = [1., 0., 0.];
    assert!(
        select_disk_cells(
            &mesh,
            o,
            [2., 0., 0.],
            0.003,
            1e-12,
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(select_disk_cells(&mesh, o, n, 1e-12, 1e-12, Default::default(), || false).is_err());
    assert!(matches!(
        select_disk_cells(
            &mesh,
            o,
            n,
            0.003,
            1e-12,
            DiskSelectionLimits {
                maximum_scanned_cells: 1,
                maximum_selected_cells: 1
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        select_disk_cells(
            &mesh,
            o,
            n,
            0.003,
            1e-12,
            DiskSelectionLimits {
                maximum_scanned_cells: 1000,
                maximum_selected_cells: 1
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    let calls = std::cell::Cell::new(0usize);
    assert!(matches!(
        select_disk_cells(&mesh, o, n, 0.003, 1e-12, Default::default(), || {
            calls.set(calls.get() + 1);
            calls.get() == 2
        }),
        Err(Error::Cancelled)
    ));
}
