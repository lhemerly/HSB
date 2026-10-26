#[path = "support/flow_profiles.rs"]
mod flow_profiles;
use flow_profiles::{nodes, roles};
#[path = "../../hemo-coupling/tests/common/mod.rs"]
mod circulation_fixture;
#[allow(dead_code)]
mod support;

use hemo_core::uom::si::{
    pressure::pascal, time::second, velocity::meter_per_second, volume_rate::cubic_meter_per_second,
};
use hemo_core::{Error, Pressure, Time, Velocity, VolumeRate};
use hemo_fields::{
    flow_conditions::{FlowProfileLimits, PortFlowProfile, ProfileNode},
    ports::{BoundaryPartition, BoundaryRole},
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use support::*;

fn q(value: f64) -> VolumeRate {
    VolumeRate::new::<cubic_meter_per_second>(value)
}
fn close(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() <= tolerance, "{a} != {b}, tol {tolerance}");
}

#[test]
fn signed_flow_is_exact_on_the_discrete_mesh_and_preserves_wall_and_symmetry_constraints() {
    for ny in [2, 4, 8] {
        let mesh = grid_shape(2, ny, 4);
        let partition =
            BoundaryPartition::new(&mesh, roles(&mesh), Default::default(), || false).unwrap();
        for id in [7, 90] {
            let profile = PortFlowProfile::new(
                &partition,
                id,
                nodes(&partition, id),
                Default::default(),
                || false,
            )
            .unwrap();
            let sign = if id == 7 { 1. } else { -1. };
            let expected_area = 1.6e-5 * (2. / 3.) * (1. - 1. / (ny * ny) as f64);
            close(profile.normal_flux_area_m2(), sign * expected_area, 1e-19);
            for flow in [-2e-6, 0., 2e-6] {
                let trace = profile.prescribe(q(flow), || false).unwrap();
                assert!(std::ptr::eq(trace.profile(), &profile));
                assert!(std::ptr::eq(profile.partition(), &partition));
                assert_eq!(trace.requested_outward_flow().value, flow);
                close(trace.achieved_outward_flow().value, flow, 1e-20);
                close(
                    trace.maximum_speed().value,
                    flow.abs() / expected_area,
                    1e-14,
                );
                // Placeholders on other nodes are used only to check the port
                // integral with the separately implemented boundary observer.
                let mut u = velocity(&mesh, |_| [0.; 3]);
                for (&vertex, &value) in trace.vertex_ids().iter().zip(trace.velocity()) {
                    u[vertex as usize] = value;
                }
                let p = vec![Pressure::new::<pascal>(0.); u.len()];
                let observation = partition.observe(&u, &p, || false).unwrap();
                let port = observation.ports().iter().find(|p| p.id == id).unwrap();
                close(port.outward_flow_m3_s, flow, 1e-20);
                assert_eq!(observation.wall().maximum_nodal_normal_speed_m_s, 0.);
                assert_eq!(observation.symmetry().maximum_nodal_normal_speed_m_s, 0.);
                for (&vertex, v) in trace.vertex_ids().iter().zip(trace.velocity()) {
                    if mesh.vertices_m()[vertex as usize].y.abs() == 0.002 {
                        assert!(v.iter().all(|v| v.value == 0.));
                    }
                }
            }
        }
    }
}

#[test]
fn node_order_and_extreme_uniform_shape_scaling_do_not_change_the_prescription() {
    let mesh = grid(4);
    let partition =
        BoundaryPartition::new(&mesh, roles(&mesh), Default::default(), || false).unwrap();
    let shape = nodes(&partition, 90);
    let original =
        PortFlowProfile::new(&partition, 90, shape.clone(), Default::default(), || false).unwrap();
    let expected = original.prescribe(q(-2e-6), || false).unwrap();
    for scale in [1e-300, -1e-300, 1., -1., 1e300, -1e300] {
        let mut shuffled: Vec<_> = shape
            .iter()
            .map(|n| ProfileNode {
                vertex: n.vertex,
                shape: n.shape.map(|v| v * scale),
            })
            .collect();
        shuffled.reverse();
        let profile =
            PortFlowProfile::new(&partition, 90, shuffled, Default::default(), || false).unwrap();
        let result = profile.prescribe(q(-2e-6), || false).unwrap();
        assert_eq!(expected.vertex_ids(), result.vertex_ids());
        for (a, b) in expected
            .velocity()
            .iter()
            .flatten()
            .zip(result.velocity().iter().flatten())
        {
            close(a.value, b.value, 1e-14);
        }
    }
}

#[test]
fn finite_shapes_with_an_unrepresentable_raw_norm_can_be_normalized() {
    let mesh = grid_shape(2, 4, 4);
    let partition =
        BoundaryPartition::new(&mesh, roles(&mesh), Default::default(), || false).unwrap();
    let shape: Vec<_> = nodes(&partition, 7)
        .into_iter()
        .map(|mut n| {
            let z = mesh.vertices_m()[n.vertex as usize].z;
            let value = n.shape[0] * (1. - ((z - 0.002) / 0.002).powi(2));
            n.shape = [value; 3];
            n
        })
        .collect();
    let reference =
        PortFlowProfile::new(&partition, 7, shape.clone(), Default::default(), || false).unwrap();
    let expected = reference.prescribe(q(2e-6), || false).unwrap();
    for scale in [f64::MAX, -f64::MAX, 1e-300] {
        let nodes = shape
            .iter()
            .map(|n| ProfileNode {
                vertex: n.vertex,
                shape: n.shape.map(|v| v * scale),
            })
            .collect();
        let profile =
            PortFlowProfile::new(&partition, 7, nodes, Default::default(), || false).unwrap();
        let actual = profile.prescribe(q(2e-6), || false).unwrap();
        for (a, b) in expected
            .velocity()
            .iter()
            .flatten()
            .zip(actual.velocity().iter().flatten())
        {
            close(a.value, b.value, 1e-14);
        }
    }
}

#[test]
fn rigid_motion_and_geometry_scaling_preserve_flow_and_velocity_conventions() {
    let mesh = grid(4);
    let label = roles(&mesh);
    let partition =
        BoundaryPartition::new(&mesh, label.clone(), Default::default(), || false).unwrap();
    let shape = nodes(&partition, 7);
    let profile =
        PortFlowProfile::new(&partition, 7, shape.clone(), Default::default(), || false).unwrap();
    let expected = profile.prescribe(q(2e-6), || false).unwrap();
    let rotate = |v: [f64; 3]| {
        let (s, c) = 0.37_f64.sin_cos();
        let (t, d) = 0.61_f64.sin_cos();
        let x = c * v[0] + s * v[2];
        [d * x - t * v[1], t * x + d * v[1], -s * v[0] + c * v[2]]
    };
    let vertices = mesh
        .vertices_m()
        .iter()
        .map(|p| {
            let v = rotate([p.x, p.y, p.z]);
            Point3::new(v[0] + 0.3, v[1] - 0.2, v[2] + 0.5)
        })
        .collect();
    let moved = TetrahedralMesh::new(vertices, mesh.cells().to_vec(), Default::default(), || {
        false
    })
    .unwrap();
    let moved_partition =
        BoundaryPartition::new(&moved, label.clone(), Default::default(), || false).unwrap();
    let moved_shape = shape
        .iter()
        .map(|n| ProfileNode {
            vertex: n.vertex,
            shape: rotate(n.shape),
        })
        .collect();
    let moved_profile =
        PortFlowProfile::new(&moved_partition, 7, moved_shape, Default::default(), || {
            false
        })
        .unwrap();
    let result = moved_profile.prescribe(q(2e-6), || false).unwrap();
    for (a, b) in expected.velocity().iter().zip(result.velocity()) {
        for (a, b) in rotate(a.map(|v| v.value)).into_iter().zip(b) {
            close(a, b.value, 2e-11);
        }
    }
    for scale in [1e-6, 1e3] {
        let scaled = TetrahedralMesh::new(
            mesh.vertices_m()
                .iter()
                .map(|p| Point3::from(p.coords * scale))
                .collect(),
            mesh.cells().to_vec(),
            Default::default(),
            || false,
        )
        .unwrap();
        let labels =
            BoundaryPartition::new(&scaled, label.clone(), Default::default(), || false).unwrap();
        let scaled_profile =
            PortFlowProfile::new(&labels, 7, shape.clone(), Default::default(), || false).unwrap();
        let values = scaled_profile
            .prescribe(q(2e-6 * scale * scale), || false)
            .unwrap();
        for (a, b) in expected
            .velocity()
            .iter()
            .flatten()
            .zip(values.velocity().iter().flatten())
        {
            close(a.value, b.value, 1e-14);
        }
    }
}

#[test]
fn wall_symmetry_and_shared_port_vertices_cannot_receive_conflicting_shapes() {
    let mesh = grid(4);
    let partition =
        BoundaryPartition::new(&mesh, roles(&mesh), Default::default(), || false).unwrap();
    let good = nodes(&partition, 7);
    let mut wall = good.clone();
    for n in &mut wall {
        n.shape = [1., 0., 0.];
    }
    assert!(PortFlowProfile::new(&partition, 7, wall, Default::default(), || false).is_err());
    let mut symmetry = good.clone();
    for n in &mut symmetry {
        n.shape[2] = 0.1 * n.shape[0];
    }
    assert!(PortFlowProfile::new(&partition, 7, symmetry, Default::default(), || false).is_err());
    let mut label = roles(&mesh);
    for (role, face) in label.iter_mut().zip(mesh.boundary_faces()) {
        if face.outward_normal()[2] > 0.99 {
            *role = BoundaryRole::Port(8);
        }
    }
    let adjacent = BoundaryPartition::new(&mesh, label, Default::default(), || false).unwrap();
    assert!(
        PortFlowProfile::new(&adjacent, 7, good.clone(), Default::default(), || false).is_err()
    );
    let mut compatible = good;
    for n in &mut compatible {
        if mesh.vertices_m()[n.vertex as usize].z == 0.004 {
            n.shape = [0.; 3];
        }
    }
    let p = PortFlowProfile::new(&adjacent, 7, compatible, Default::default(), || false).unwrap();
    assert!(p.prescribe(q(2e-6), || false).is_ok());
}

#[test]
fn zero_tangential_and_cancelling_shapes_are_not_normalized_into_large_velocities() {
    let mesh = grid(4);
    let partition =
        BoundaryPartition::new(&mesh, roles(&mesh), Default::default(), || false).unwrap();
    for kind in [0, 1, 2, 3] {
        let shape = nodes(&partition, 7)
            .into_iter()
            .map(|mut n| {
                let f = n.shape[0];
                let y = mesh.vertices_m()[n.vertex as usize].y;
                n.shape = match kind {
                    0 => [0.; 3],
                    1 => [0., f, 0.],
                    2 => [f * y, 0., 0.],
                    _ => [f * 1e-12, f, 0.],
                };
                n
            })
            .collect();
        assert!(PortFlowProfile::new(&partition, 7, shape, Default::default(), || false).is_err());
    }
    let coarse = grid_shape(1, 1, 1);
    let partition =
        BoundaryPartition::new(&coarse, roles(&coarse), Default::default(), || false).unwrap();
    assert!(
        PortFlowProfile::new(
            &partition,
            7,
            nodes(&partition, 7),
            Default::default(),
            || false
        )
        .is_err()
    );
}

#[test]
fn invalid_dimensions_limits_speeds_and_cancellation_are_atomic() {
    let mesh = grid(4);
    let partition =
        BoundaryPartition::new(&mesh, roles(&mesh), Default::default(), || false).unwrap();
    let good = nodes(&partition, 7);
    assert!(
        PortFlowProfile::new(&partition, 777, good.clone(), Default::default(), || false).is_err()
    );
    assert!(
        PortFlowProfile::new(
            &partition,
            7,
            good[1..].to_vec(),
            Default::default(),
            || false
        )
        .is_err()
    );
    let mut duplicate = good.clone();
    duplicate[1] = duplicate[0];
    assert!(PortFlowProfile::new(&partition, 7, duplicate, Default::default(), || false).is_err());
    let mut invalid = good.clone();
    invalid[0].vertex = u32::MAX;
    assert!(PortFlowProfile::new(&partition, 7, invalid, Default::default(), || false).is_err());
    let mut invalid = good.clone();
    invalid[0].shape[0] = f64::NAN;
    assert!(PortFlowProfile::new(&partition, 7, invalid, Default::default(), || false).is_err());
    for limits in [
        FlowProfileLimits {
            maximum_profile_nodes: 1,
            ..Default::default()
        },
        FlowProfileLimits {
            maximum_boundary_face_visits: 1,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            PortFlowProfile::new(&partition, 7, good.clone(), limits, || false),
            Err(Error::ResourceLimit(_))
        ));
    }
    for limits in [
        FlowProfileLimits {
            minimum_flux_efficiency: 0.,
            ..Default::default()
        },
        FlowProfileLimits {
            relative_flow_tolerance: f64::NAN,
            ..Default::default()
        },
        FlowProfileLimits {
            maximum_speed: Velocity::new::<meter_per_second>(-1.),
            ..Default::default()
        },
    ] {
        assert!(PortFlowProfile::new(&partition, 7, good.clone(), limits, || false).is_err());
    }
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        PortFlowProfile::new(&partition, 7, good.clone(), Default::default(), || {
            calls.set(calls.get() + 1);
            calls.get() > 3
        }),
        Err(Error::Cancelled)
    ));
    let profile = PortFlowProfile::new(&partition, 7, good, Default::default(), || false).unwrap();
    assert!(profile.prescribe(q(f64::NAN), || false).is_err());
    assert!(profile.prescribe(q(1.), || false).is_err());
    calls.set(0);
    assert!(matches!(
        profile.prescribe(q(2e-6), || {
            calls.set(calls.get() + 1);
            calls.get() > 2
        }),
        Err(Error::Cancelled)
    ));
    assert!(profile.prescribe(q(2e-6), || false).is_ok());
}

#[test]
fn actual_circulation_port_samples_lift_with_the_opposite_outward_sign() {
    let mesh = grid(4);
    let partition =
        BoundaryPartition::new(&mesh, roles(&mesh), Default::default(), || false).unwrap();
    let profile = PortFlowProfile::new(
        &partition,
        90,
        nodes(&partition, 90),
        Default::default(),
        || false,
    )
    .unwrap();
    for reversed in [false, true] {
        let mut circulation = circulation_fixture::passive([120., 60.], 0.0001, reversed);
        for _ in 0..21 {
            let port = circulation
                .port_states()
                .unwrap()
                .into_iter()
                .find(|p| p.network_node == 1)
                .unwrap();
            let trace = profile.prescribe(-port.outward_flow, || false).unwrap();
            close(
                trace.achieved_outward_flow().value + port.outward_flow.value,
                0.,
                1e-17,
            );
            circulation.advance(Time::new::<second>(0.01)).unwrap();
        }
    }
}
