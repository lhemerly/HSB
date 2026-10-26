#[allow(dead_code)]
mod support;

use hemo_core::uom::si::pressure::pascal;
use hemo_core::{Error, Pressure};
use hemo_fields::{
    VolumeFields,
    ports::{BoundaryPartition, BoundaryRole, PortLimits},
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use support::*;

fn roles(mesh: &TetrahedralMesh) -> Vec<BoundaryRole> {
    mesh.boundary_faces()
        .iter()
        .map(|f| {
            let n = f.outward_normal();
            if n[0] < -0.99 {
                BoundaryRole::Port(90)
            } else if n[0] > 0.99 {
                BoundaryRole::Port(7)
            } else if n[1].abs() > 0.99 {
                BoundaryRole::Wall
            } else {
                BoundaryRole::Symmetry
            }
        })
        .collect()
}
fn pressure(mesh: &TetrahedralMesh, f: impl Fn(Point3<f64>) -> f64) -> Vec<Pressure> {
    mesh.vertices_m()
        .iter()
        .map(|&p| Pressure::new::<pascal>(f(p)))
        .collect()
}
fn close(a: f64, b: f64, tolerance: f64) {
    assert!(
        (a - b).abs() <= tolerance,
        "{a} != {b}; tolerance {tolerance}"
    );
}

#[test]
fn port_signs_area_pressure_and_power_follow_the_supplied_field_and_identity() {
    let mesh = grid_shape(2, 3, 4);
    let partition =
        BoundaryPartition::new(&mesh, roles(&mesh), PortLimits::default(), || false).unwrap();
    let u = velocity(&mesh, |_| [0.2, 0., 0.]);
    let p = pressure(&mesh, |x| 12000. - 50000. * x.x);
    let result = partition.observe(&u, &p, || false).unwrap();
    assert!(std::ptr::eq(result.partition(), &partition));
    assert!(std::ptr::eq(partition.mesh(), &mesh));
    assert_eq!(
        result.ports().iter().map(|p| p.id).collect::<Vec<_>>(),
        [7, 90]
    );
    for (port, sign, expected_p) in [
        (result.ports()[0], 1., 11000.),
        (result.ports()[1], -1., 12000.),
    ] {
        close(port.area_m2, 1.6e-5, 1e-19);
        close(port.outward_flow_m3_s, sign * 3.2e-6, 1e-20);
        close(port.area_mean_pressure_pa, expected_p, 1e-10);
        close(
            port.outward_pressure_power_w,
            expected_p * sign * 3.2e-6,
            1e-15,
        );
    }
    close(result.net_outward_flow_m3_s(), 0., 1e-20);
    close(result.net_outward_pressure_power_w(), -0.0032, 1e-15);
    assert_eq!(result.wall().maximum_nodal_normal_speed_m_s, 0.);
    assert_eq!(result.symmetry().maximum_nodal_normal_speed_m_s, 0.);
    let fields =
        VolumeFields::evaluate(&mesh, &u, Some(&p), blood(), Default::default(), || false).unwrap();
    close(
        result.net_outward_flow_m3_s(),
        fields.diagnostics().net_outward_flow_m3_s,
        1e-23,
    );
    let reversed = velocity(&mesh, |_| [-0.2, 0., 0.]);
    let reverse = partition.observe(&reversed, &p, || false).unwrap();
    for (a, b) in result.ports().iter().zip(reverse.ports()) {
        assert_eq!(a.id, b.id);
        assert_eq!(a.area_mean_pressure_pa, b.area_mean_pressure_pa);
        close(a.outward_flow_m3_s, -b.outward_flow_m3_s, 1e-23);
        close(
            a.outward_pressure_power_w,
            -b.outward_pressure_power_w,
            1e-23,
        );
    }
}

#[test]
fn counterflow_has_zero_net_flow_but_nonzero_exact_pressure_work() {
    for resolution in [1, 2, 4, 8] {
        let mesh = grid_shape(1, resolution, resolution);
        let partition =
            BoundaryPartition::new(&mesh, roles(&mesh), Default::default(), || false).unwrap();
        let u = velocity(&mesh, |x| [x.y, 0., 0.]);
        let p = pressure(&mesh, |x| 10000. + 1e6 * x.y);
        let result = partition.observe(&u, &p, || false).unwrap();
        let expected = 1e6 * 0.004 * (2. * 0.002_f64.powi(3) / 3.);
        for (port, sign) in [(result.ports()[0], 1.), (result.ports()[1], -1.)] {
            close(port.outward_flow_m3_s, 0., 1e-23);
            close(port.area_mean_pressure_pa, 10000., 1e-10);
            close(port.outward_pressure_power_w, sign * expected, 1e-18);
            assert!(
                (port.outward_pressure_power_w
                    - port.area_mean_pressure_pa * port.outward_flow_m3_s)
                    .abs()
                    > 1e-5
            );
        }
        close(result.net_outward_pressure_power_w(), 0., 1e-18);
    }
}

#[test]
fn pressure_gauge_and_rigid_motion_have_the_expected_transformations() {
    let mesh = grid_shape(2, 3, 2);
    let label = roles(&mesh);
    let partition =
        BoundaryPartition::new(&mesh, label.clone(), Default::default(), || false).unwrap();
    let field = |x: Point3<f64>| [0.2 + 5. * x.y, 0.03 * x.x, 0.];
    let u = velocity(&mesh, field);
    let p = pressure(&mesh, |x| 12000. - 50000. * x.x + 1e5 * x.y);
    let original = partition.observe(&u, &p, || false).unwrap();
    let shifted: Vec<_> = p
        .iter()
        .map(|p| Pressure::new::<pascal>(p.value + 123.75))
        .collect();
    let shift = partition.observe(&u, &shifted, || false).unwrap();
    for (a, b) in original.ports().iter().zip(shift.ports()) {
        close(
            b.area_mean_pressure_pa,
            a.area_mean_pressure_pa + 123.75,
            1e-10,
        );
        close(
            b.outward_pressure_power_w,
            a.outward_pressure_power_w + 123.75 * a.outward_flow_m3_s,
            1e-15,
        );
    }
    let rotate = |v: [f64; 3]| [-v[2], v[0], -v[1]];
    let points = mesh
        .vertices_m()
        .iter()
        .map(|x| {
            let v = rotate([x.x, x.y, x.z]);
            Point3::new(v[0] + 5., v[1] - 7., v[2] + 3.)
        })
        .collect();
    let transformed =
        TetrahedralMesh::new(points, mesh.cells().to_vec(), Default::default(), || false).unwrap();
    let partition2 =
        BoundaryPartition::new(&transformed, label, Default::default(), || false).unwrap();
    let velocity2: Vec<_> = u
        .iter()
        .map(|v| {
            rotate(v.map(|v| v.value))
                .map(hemo_core::Velocity::new::<hemo_core::uom::si::velocity::meter_per_second>)
        })
        .collect();
    let result2 = partition2.observe(&velocity2, &p, || false).unwrap();
    for (a, b) in original.ports().iter().zip(result2.ports()) {
        assert_eq!(a.id, b.id);
        close(a.area_m2, b.area_m2, 1e-16);
        close(a.outward_flow_m3_s, b.outward_flow_m3_s, 1e-16);
        close(a.area_mean_pressure_pa, b.area_mean_pressure_pa, 1e-9);
        close(
            a.outward_pressure_power_w,
            b.outward_pressure_power_w,
            1e-11,
        );
    }
}

#[test]
fn ports_reject_disconnected_caps_annuli_closed_shells_and_pinched_rims() {
    let mesh = grid_shape(1, 4, 4);
    let mut both = roles(&mesh);
    for r in &mut both {
        if matches!(r, BoundaryRole::Port(_)) {
            *r = BoundaryRole::Port(1);
        }
    }
    assert!(BoundaryPartition::new(&mesh, both, Default::default(), || false).is_err());
    let all = vec![BoundaryRole::Port(1); mesh.boundary_faces().len()];
    assert!(BoundaryPartition::new(&mesh, all, Default::default(), || false).is_err());
    let mut ring = roles(&mesh);
    for (role, face) in ring.iter_mut().zip(mesh.boundary_faces()) {
        if *role == BoundaryRole::Port(7) {
            let [a, b, c] = face.vertices().map(|i| mesh.vertices_m()[i as usize]);
            let centre = (a.coords + b.coords + c.coords) / 3.;
            if centre.y.abs() < 0.001 && (centre.z - 0.002).abs() < 0.001 {
                *role = BoundaryRole::Wall;
            }
        }
    }
    assert!(BoundaryPartition::new(&mesh, ring, Default::default(), || false).is_err());
    // Two diagonal cap squares meet at one vertex and share the same port ID.
    let mut pinched = vec![BoundaryRole::Wall; mesh.boundary_faces().len()];
    for (role, face) in pinched.iter_mut().zip(mesh.boundary_faces()) {
        if face.outward_normal()[0] > 0.99 {
            let [a, b, c] = face.vertices().map(|i| mesh.vertices_m()[i as usize]);
            let centre = (a.coords + b.coords + c.coords) / 3.;
            if (centre.y < 0. && centre.z < 0.002) || (centre.y > 0. && centre.z > 0.002) {
                *role = BoundaryRole::Port(4);
            }
        }
    }
    assert!(BoundaryPartition::new(&mesh, pinched, Default::default(), || false).is_err());

    // The remaining cap is edge-connected, but two interior holes meet at
    // one vertex, producing a degree-four rim there.
    let mut touching_holes = roles(&mesh);
    for (role, face) in touching_holes.iter_mut().zip(mesh.boundary_faces()) {
        if *role == BoundaryRole::Port(7) {
            let [a, b, c] = face.vertices().map(|i| mesh.vertices_m()[i as usize]);
            let centre = (a.coords + b.coords + c.coords) / 3.;
            if centre.y.abs() < 0.001
                && (centre.z - 0.002).abs() < 0.001
                && ((centre.y < 0. && centre.z < 0.002) || (centre.y > 0. && centre.z > 0.002))
            {
                *role = BoundaryRole::Wall;
            }
        }
    }
    assert!(BoundaryPartition::new(&mesh, touching_holes, Default::default(), || false).is_err());
}

#[test]
fn nonplanar_connected_ports_integrate_each_triangle_normal() {
    let mesh = grid(3);
    let mut label = roles(&mesh);
    for (r, f) in label.iter_mut().zip(mesh.boundary_faces()) {
        if f.outward_normal()[2] > 0.99 {
            *r = BoundaryRole::Port(7);
        }
    }
    let partition = BoundaryPartition::new(&mesh, label, Default::default(), || false).unwrap();
    let u = velocity(&mesh, |_| [0.2, 0., 0.]);
    let p = pressure(&mesh, |x| 12000. - 50000. * x.x);
    let result = partition.observe(&u, &p, || false).unwrap();
    let port = result.ports()[0];
    close(port.area_m2, 9.6e-5, 1e-18);
    close(port.outward_flow_m3_s, 3.2e-6, 1e-20);
    close(
        port.area_mean_pressure_pa,
        (1.6e-5 * 11000. + 8e-5 * 11500.) / 9.6e-5,
        1e-10,
    );
    close(port.outward_pressure_power_w, 0.0352, 1e-15);
}

#[test]
fn wall_and_symmetry_diagnostics_expose_leakage_without_cancelling_it_away() {
    let mesh = grid(2);
    let partition =
        BoundaryPartition::new(&mesh, roles(&mesh), Default::default(), || false).unwrap();
    let u = velocity(&mesh, |_| [0., 0.1, 0.2]);
    let p = pressure(&mesh, |_| 10000.);
    let result = partition.observe(&u, &p, || false).unwrap();
    close(result.wall().outward_flow_m3_s, 0., 1e-23);
    close(result.symmetry().outward_flow_m3_s, 0., 1e-23);
    assert_eq!(result.wall().maximum_nodal_normal_speed_m_s, 0.1);
    assert_eq!(result.symmetry().maximum_nodal_normal_speed_m_s, 0.2);
    let sealed = BoundaryPartition::new(
        &mesh,
        vec![BoundaryRole::Wall; mesh.boundary_faces().len()],
        PortLimits {
            maximum_ports: 0,
            maximum_port_edge_visits: 0,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    assert!(sealed.ports().is_empty());
    assert!(sealed.observe(&u, &p, || false).unwrap().ports().is_empty());
}

#[test]
fn dimensions_limits_finite_values_and_cancellation_return_no_observation() {
    let mesh = grid(2);
    let label = roles(&mesh);
    assert!(BoundaryPartition::new(&mesh, vec![], Default::default(), || false).is_err());
    for limits in [
        PortLimits {
            maximum_boundary_faces: 1,
            ..Default::default()
        },
        PortLimits {
            maximum_ports: 1,
            ..Default::default()
        },
        PortLimits {
            maximum_port_edge_visits: 1,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            BoundaryPartition::new(&mesh, label.clone(), limits, || false),
            Err(Error::ResourceLimit(_))
        ));
    }
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        BoundaryPartition::new(&mesh, label.clone(), Default::default(), || {
            calls.set(calls.get() + 1);
            calls.get() > 3
        }),
        Err(Error::Cancelled)
    ));
    let partition = BoundaryPartition::new(&mesh, label, Default::default(), || false).unwrap();
    let mut u = velocity(&mesh, |_| [0.2, 0., 0.]);
    let mut p = pressure(&mesh, |_| 10000.);
    assert!(partition.observe(&u[1..], &p, || false).is_err());
    assert!(partition.observe(&u, &p[1..], || false).is_err());
    assert!(matches!(
        partition.observe(&u, &p, || true),
        Err(Error::Cancelled)
    ));
    calls.set(0);
    assert!(matches!(
        partition.observe(&u, &p, || {
            calls.set(calls.get() + 1);
            calls.get() > 3
        }),
        Err(Error::Cancelled)
    ));
    p[0].value = f64::NAN;
    assert!(partition.observe(&u, &p, || false).is_err());
    p[0].value = 10000.;
    u[0][0].value = f64::INFINITY;
    assert!(partition.observe(&u, &p, || false).is_err());
    let enormous = velocity(&mesh, |_| [1e308, 0., 0.]);
    let enormous_pressure = pressure(&mesh, |_| 1e308);
    assert!(matches!(
        partition.observe(&enormous, &enormous_pressure, || false),
        Err(Error::Numerical(_))
    ));
    assert_eq!(partition.ports().len(), 2);
}
