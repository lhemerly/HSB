#[allow(dead_code)]
mod support;
use hemo_core::{Error, VolumeRate, uom::si::volume_rate::cubic_meter_per_second};
use hemo_fields::conservative_flux::{
    BoundaryFlux, FluxTopology, FluxTopologyLimits, ProjectionOptions,
};
use hemo_geom::{Point3, volume::TetrahedralMesh};

fn q(v: f64) -> VolumeRate {
    VolumeRate::new::<cubic_meter_per_second>(v)
}
fn single() -> TetrahedralMesh {
    TetrahedralMesh::new(
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(0., 0., 1.),
        ],
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap()
}

#[test]
fn solenoidal_affine_field_is_unchanged() {
    let mesh = support::grid(4);
    let topology = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let velocity = support::velocity(&mesh, |p| [0.5 + 2. * p.y, -p.z, 3. * p.x]);
    let bc = vec![BoundaryFlux::Correctable; mesh.boundary_faces().len()];
    let result = topology
        .project(&velocity, &bc, Default::default(), || false)
        .unwrap();
    assert_eq!(result.diagnostics().iterations, 0);
    assert_eq!(result.initial_face_flows_m3_s(), result.face_flows_m3_s());
    assert!(result.cell_balances_m3_s().iter().all(|q| q.abs() < 1e-20));
}

#[test]
fn single_cell_matches_weighted_minimum_analytically() {
    let mesh = single();
    let topology = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let velocity = support::velocity(&mesh, |p| [p.x, p.y, p.z]);
    let bc = vec![BoundaryFlux::Correctable; 4];
    let result = topology
        .project(&velocity, &bc, Default::default(), || false)
        .unwrap();
    let total: f64 = result.initial_face_flows_m3_s().iter().sum();
    let weight: f64 = topology.faces().iter().map(|f| f.weight_m).sum();
    for ((f, initial), final_q) in topology
        .faces()
        .iter()
        .zip(result.initial_face_flows_m3_s())
        .zip(result.face_flows_m3_s())
    {
        assert!((final_q - (initial - total * f.weight_m / weight)).abs() < 1e-14);
    }
    assert_eq!(result.diagnostics().iterations, 1);
}

#[test]
fn fixed_inlet_and_wall_preserved_with_free_outlet() {
    let mesh = support::grid(4);
    let topology = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let velocity = support::velocity(&mesh, |p| [0.3 + 10. * p.x, 2. * p.y, -3. * p.z]);
    let bc: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .map(|f| {
            if f.outward_normal()[0] > 0.99 {
                BoundaryFlux::Correctable
            } else {
                BoundaryFlux::Prescribed(q(if f.outward_normal()[0] < -0.99 {
                    -0.2 * f.area_m2()
                } else {
                    0.
                }))
            }
        })
        .collect();
    let result = topology
        .project(&velocity, &bc, Default::default(), || false)
        .unwrap();
    for (boundary, actual) in bc.iter().zip(result.boundary_flows()) {
        if let BoundaryFlux::Prescribed(expected) = boundary {
            assert_eq!(actual.value.to_bits(), expected.value.to_bits());
        }
    }
    assert!(
        result
            .boundary_flows()
            .iter()
            .map(|v| v.value)
            .sum::<f64>()
            .abs()
            < 1e-13
    );
    assert!(result.diagnostics().maximum_initial_cell_balance_m3_s > 1e-8);
    assert!(
        result.diagnostics().maximum_final_cell_balance_m3_s
            <= result.diagnostics().balance_tolerance_m3_s
    );
    let again = topology
        .project(&velocity, &bc, Default::default(), || false)
        .unwrap();
    assert_eq!(result.face_flows_m3_s(), again.face_flows_m3_s());
}

#[test]
fn balanced_closed_component_and_zero_flow() {
    let mesh = support::grid(3);
    let topology = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let velocity = support::velocity(&mesh, |p| [0.3 + 10. * p.x, 2. * p.y, -3. * p.z]);
    let bc = vec![BoundaryFlux::Prescribed(q(0.)); mesh.boundary_faces().len()];
    let result = topology
        .project(&velocity, &bc, Default::default(), || false)
        .unwrap();
    assert_eq!(result.diagnostics().closed_components, 1);
    assert!(result.diagnostics().iterations > 0);
    assert!(result.boundary_flows().iter().all(|v| v.value == 0.));
    let mesh = single();
    let topology = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let result = topology
        .project(
            &support::velocity(&mesh, |_| [0.; 3]),
            &[BoundaryFlux::Prescribed(q(-0.)); 4],
            Default::default(),
            || false,
        )
        .unwrap();
    assert_eq!(result.diagnostics().iterations, 0);
    assert!(
        result
            .boundary_flows()
            .iter()
            .all(|v| v.value.to_bits() == (-0.0_f64).to_bits())
    );
}

#[test]
fn rejects_unbalanced_components_even_when_global_sum_is_zero() {
    let mesh = single();
    let mut points = mesh.vertices_m().to_vec();
    points.extend(
        mesh.vertices_m()
            .iter()
            .map(|p| p + hemo_geom::Vector3::new(3., 0., 0.)),
    );
    let mesh = TetrahedralMesh::new(
        points,
        vec![[0, 1, 2, 3], [4, 5, 6, 7]],
        Default::default(),
        || false,
    )
    .unwrap();
    let topology = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let velocity = support::velocity(&mesh, |_| [0.; 3]);
    let mut bc = vec![BoundaryFlux::Prescribed(q(0.)); 8];
    bc[0] = BoundaryFlux::Prescribed(q(1.));
    bc[4] = BoundaryFlux::Prescribed(q(-1.));
    assert!(matches!(
        topology.project(&velocity, &bc, Default::default(), || false),
        Err(Error::InvalidInput(_))
    ));
    bc[1] = BoundaryFlux::Correctable;
    bc[5] = BoundaryFlux::Correctable;
    let result = topology
        .project(&velocity, &bc, Default::default(), || false)
        .unwrap();
    assert_eq!(result.diagnostics().components, 2);
    assert_eq!(result.diagnostics().closed_components, 0);
    assert!(result.cell_balances_m3_s().iter().all(|v| v.abs() < 1e-14));
}

#[test]
fn winding_invariant_and_linear_signed_flow_response() {
    let mesh = support::grid(2);
    let mut cells = mesh.cells().to_vec();
    for c in &mut cells {
        c.swap(1, 2);
    }
    let permuted = TetrahedralMesh::new(
        mesh.vertices_m().to_vec(),
        cells,
        Default::default(),
        || false,
    )
    .unwrap();
    let a = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let b = FluxTopology::new(&permuted, Default::default(), || false).unwrap();
    let bc = vec![BoundaryFlux::Correctable; mesh.boundary_faces().len()];
    let u = support::velocity(&mesh, |p| [p.x, p.y, p.z]);
    let v = support::velocity(&mesh, |p| [-2. * p.x, -2. * p.y, -2. * p.z]);
    let r = a.project(&u, &bc, Default::default(), || false).unwrap();
    let s = b.project(&v, &bc, Default::default(), || false).unwrap();
    for (x, y) in r.face_flows_m3_s().iter().zip(s.face_flows_m3_s()) {
        assert!((2. * x + y).abs() < 1e-14);
    }
}

#[test]
fn input_limits_and_cancellation_are_enforced_without_mutation() {
    let mesh = support::grid(3);
    assert!(matches!(
        FluxTopology::new(
            &mesh,
            FluxTopologyLimits {
                maximum_cells: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        FluxTopology::new(
            &mesh,
            FluxTopologyLimits {
                maximum_faces: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        FluxTopology::new(&mesh, Default::default(), || true),
        Err(Error::Cancelled)
    ));
    let topology = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let u = support::velocity(&mesh, |p| [p.x, p.y, p.z]);
    let bc = vec![BoundaryFlux::Correctable; mesh.boundary_faces().len()];
    assert!(matches!(
        topology.project(
            &u,
            &bc,
            ProjectionOptions {
                maximum_iterations: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        topology.project(
            &u,
            &bc,
            ProjectionOptions {
                maximum_face_visits: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        topology.project(
            &u,
            &bc,
            ProjectionOptions {
                relative_balance_tolerance: f64::NAN,
                ..Default::default()
            },
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        topology.project(&u, &bc[..1], Default::default(), || false),
        Err(Error::InvalidInput(_))
    ));
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        topology.project(&u, &bc, Default::default(), || {
            calls.set(calls.get() + 1);
            calls.get() > 8
        }),
        Err(Error::Cancelled)
    ));
    let mut bad = u.clone();
    bad[0][0].value = f64::NAN;
    assert!(matches!(
        topology.project(&bad, &bc, Default::default(), || false),
        Err(Error::InvalidInput(_))
    ));
    let mut bad_bc = bc.clone();
    bad_bc[0] = BoundaryFlux::Prescribed(q(f64::INFINITY));
    assert!(matches!(
        topology.project(&u, &bad_bc, Default::default(), || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(
        topology
            .project(&u, &bc, Default::default(), || false)
            .is_ok()
    );
}
