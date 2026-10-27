#[allow(dead_code)]
mod support;

use hemo_core::uom::si::pressure::pascal;
use hemo_core::{Error, Pressure};
use hemo_fields::interior_section::{InteriorSection, SectionLimits};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use support::*;

fn close(a: f64, b: f64, tolerance: f64) {
    assert!(
        (a - b).abs() <= tolerance,
        "{a} != {b} (tolerance {tolerance})"
    );
}

fn selection(mesh: &TetrahedralMesh, x: f64) -> Vec<u32> {
    mesh.cells()
        .iter()
        .enumerate()
        .filter_map(|(i, c)| {
            let values = c.map(|v| mesh.vertices_m()[v as usize].x - x);
            (values.iter().any(|x| *x < 0.) && values.iter().any(|x| *x > 0.)).then_some(i as u32)
        })
        .collect()
}

fn pressures(mesh: &TetrahedralMesh, f: impl Fn(Point3<f64>) -> f64) -> Vec<Pressure> {
    mesh.vertices_m()
        .iter()
        .map(|&x| Pressure::new::<pascal>(f(x)))
        .collect()
}

#[test]
fn rectangular_affine_fields_and_normal_reversal() {
    let mesh = grid_shape(2, 3, 4);
    let ids = selection(&mesh, 0.007);
    let section = InteriorSection::new(
        &mesh,
        &ids,
        [0.007, 0., 0.],
        [1., 0., 0.],
        1e-12,
        Default::default(),
        || false,
    )
    .unwrap();
    assert!(std::ptr::eq(section.mesh(), &mesh));
    assert_eq!(section.polygon_count(), ids.len());
    assert!(section.boundary_edges() > 0 && section.internal_edges() > 0);
    let u = velocity(&mesh, |x| [0.2 + 5. * x.y, 0., 0.]);
    let p = pressures(&mesh, |x| 12000. + 100000. * x.y);
    let result = section.observe(&u, &p, || false).unwrap();
    let area = 0.004 * 0.004;
    close(result.area_m2, area, 1e-19);
    close(result.signed_flow_m3_s, area * 0.2, 1e-20);
    close(result.mean_pressure_pa, 12000., 1e-9);
    close(
        result.signed_pressure_power_w,
        area * (2400. + 500000. * 0.002_f64.powi(2) / 3.),
        1e-15,
    );
    let shifted = pressures(&mesh, |x| 12345. + 12000. + 100000. * x.y);
    let shifted_result = section.observe(&u, &shifted, || false).unwrap();
    close(
        shifted_result.mean_pressure_pa - result.mean_pressure_pa,
        12345.,
        1e-9,
    );
    close(
        shifted_result.signed_pressure_power_w - result.signed_pressure_power_w,
        12345. * result.signed_flow_m3_s,
        1e-15,
    );
    let reverse = InteriorSection::new(
        &mesh,
        &ids,
        [0.007, 0., 0.],
        [-1., 0., 0.],
        1e-12,
        Default::default(),
        || false,
    )
    .unwrap();
    let other = reverse.observe(&u, &p, || false).unwrap();
    close(other.area_m2, area, 1e-19);
    close(other.signed_flow_m3_s, -result.signed_flow_m3_s, 1e-20);
    close(
        other.signed_pressure_power_w,
        -result.signed_pressure_power_w,
        1e-15,
    );
}

#[test]
fn paired_p1_norms_remove_pressure_gauge() {
    let mesh = grid_shape(2, 3, 4);
    let ids = selection(&mesh, 0.007);
    let section = InteriorSection::new(
        &mesh,
        &ids,
        [0.007, 0., 0.],
        [1., 0., 0.],
        1e-12,
        Default::default(),
        || false,
    )
    .unwrap();
    let u0 = velocity(&mesh, |x| [0.2 + 5. * x.y, 0., 0.]);
    let u1 = velocity(&mesh, |x| [0.4 + 10. * x.y, 0., 0.]);
    let p0 = pressures(&mesh, |x| 1e6 + 100000. * x.y);
    let p1 = pressures(&mesh, |x| -2e6 + 200000. * x.y);
    let r = section.compare(&u0, &p0, &u1, &p1, || false).unwrap();
    close(r.velocity_relative_l2, 1., 1e-12);
    close(r.mean_free_pressure_relative_l2, 1., 1e-10);
    let constant = pressures(&mesh, |_| 1.);
    assert!(matches!(
        section.compare(&u0, &constant, &u1, &p1, || false),
        Err(Error::Numerical(_))
    ));
    let zero = velocity(&mesh, |_| [0., 0., 0.]);
    assert!(matches!(
        section.compare(&zero, &p0, &u1, &p1, || false),
        Err(Error::Numerical(_))
    ));
}

#[test]
fn quadrilateral_section_is_integrated_exactly() {
    let points = vec![
        Point3::new(0., 0., 0.),
        Point3::new(1., 0., 0.),
        Point3::new(0., 1., 1.),
        Point3::new(0., 0., 1.),
    ];
    let mesh =
        TetrahedralMesh::new(points, vec![[0, 1, 2, 3]], Default::default(), || false).unwrap();
    let section = InteriorSection::new(
        &mesh,
        &[0],
        [0., 0., 0.5],
        [0., 0., 1.],
        1e-12,
        Default::default(),
        || false,
    )
    .unwrap();
    assert_eq!(section.boundary_edges(), 4);
    assert_eq!(section.internal_edges(), 0);
    close(section.area_m2(), 0.25, 1e-14);
    let u = velocity(&mesh, |_| [0., 0., 2.]);
    let p = pressures(&mesh, |x| 10. + x.x);
    let r = section.observe(&u, &p, || false).unwrap();
    close(r.signed_flow_m3_s, 0.5, 1e-14);
    close(r.mean_pressure_pa, 10.25, 1e-13);
    close(r.signed_pressure_power_w, 5.125, 1e-13);
}

#[test]
fn guards_reject_invalid_selection_fields_limits_and_cancellation() {
    let mesh = grid_shape(2, 2, 2);
    let ids = selection(&mesh, 0.007);
    let normal = [1., 0., 0.];
    let origin = [0.007, 0., 0.];
    let noncrossing = (0..mesh.cells().len() as u32)
        .find(|id| !ids.contains(id))
        .unwrap();
    assert!(
        InteriorSection::new(
            &mesh,
            &[noncrossing],
            origin,
            normal,
            1e-12,
            Default::default(),
            || false
        )
        .is_err()
    );
    let calls = std::cell::Cell::new(0usize);
    assert!(matches!(
        InteriorSection::new(
            &mesh,
            &ids,
            origin,
            normal,
            1e-12,
            Default::default(),
            || {
                calls.set(calls.get() + 1);
                calls.get() == 2
            }
        ),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        InteriorSection::new(
            &mesh,
            &ids,
            origin,
            normal,
            1e-12,
            Default::default(),
            || true
        ),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        InteriorSection::new(
            &mesh,
            &ids,
            origin,
            normal,
            1e-12,
            SectionLimits { maximum_cells: 1 },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(
        InteriorSection::new(
            &mesh,
            &[ids[0], ids[0]],
            origin,
            normal,
            1e-12,
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(
        InteriorSection::new(
            &mesh,
            &[u32::MAX],
            origin,
            normal,
            1e-12,
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(
        InteriorSection::new(
            &mesh,
            &ids,
            origin,
            [2., 0., 0.],
            1e-12,
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(
        InteriorSection::new(
            &mesh,
            &ids,
            [0.01, 0., 0.],
            normal,
            1e-12,
            Default::default(),
            || false
        )
        .is_err()
    );
    let section = InteriorSection::new(
        &mesh,
        &ids,
        origin,
        normal,
        1e-12,
        Default::default(),
        || false,
    )
    .unwrap();
    let u = velocity(&mesh, |_| [0.2, 0., 0.]);
    let p = pressures(&mesh, |_| 1.);
    assert!(matches!(
        section.observe(&u, &p, || true),
        Err(Error::Cancelled)
    ));
    let calls = std::cell::Cell::new(0usize);
    assert!(matches!(
        section.observe(&u, &p, || {
            calls.set(calls.get() + 1);
            calls.get() == 2
        }),
        Err(Error::Cancelled)
    ));
    assert!(section.observe(&u[..u.len() - 1], &p, || false).is_err());
    let invalid = pressures(&mesh, |_| f64::NAN);
    assert!(section.observe(&u, &invalid, || false).is_err());
    let huge = pressures(&mesh, |_| f64::MAX);
    assert!(section.observe(&u, &huge, || false).is_err());
}
