#[allow(dead_code)]
mod support;
use hemo_core::Error;
use hemo_fields::{
    conservative_flux::{BoundaryFlux, FluxTopology},
    rt_face_velocity::{Options, RtFaceVelocity},
};
use hemo_geom::volume::TetrahedralMesh;

fn face_bary(mesh: &TetrahedralMesh, cell: usize, face: [u32; 3], weights: [f64; 3]) -> [f64; 4] {
    let mut b = [0.; 4];
    for (id, w) in face.into_iter().zip(weights) {
        let idx = mesh.cells()[cell].iter().position(|v| *v == id).unwrap();
        b[idx] = w;
    }
    b
}
fn assert_trace(field: &RtFaceVelocity<'_, '_>, flows: &[f64]) {
    let topo = field.topology();
    let mesh = topo.mesh();
    for (face, &q) in topo.faces().iter().zip(flows) {
        for cell in [Some(face.owner), face.neighbour].into_iter().flatten() {
            for weights in [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [1. / 3.; 3]] {
                let u = field
                    .velocity_at_barycentric(
                        cell as usize,
                        face_bary(mesh, cell as usize, face.vertices, weights),
                    )
                    .unwrap();
                let normal = (0..3).map(|i| u[i] * face.outward_normal[i]).sum::<f64>();
                assert!(
                    (normal * face.area_m2 - q).abs() < 1e-11,
                    "flow={q}, trace={}",
                    normal * face.area_m2
                );
            }
        }
    }
}
fn affine_flows(topology: &FluxTopology<'_>, offset: [f64; 3], slope: f64) -> Vec<f64> {
    topology
        .faces()
        .iter()
        .map(|face| {
            let mut centroid = [0.; 3];
            for id in face.vertices {
                let p = topology.mesh().vertices_m()[id as usize];
                for j in 0..3 {
                    centroid[j] += p[j] / 3.;
                }
            }
            (0..3)
                .map(|j| (offset[j] + slope * centroid[j]) * face.outward_normal[j])
                .sum::<f64>()
                * face.area_m2
        })
        .collect()
}
#[test]
fn constant_and_affine_reconstruction_respect_face_trace_and_cell_winding() {
    let original = support::grid(3);
    for reverse in [false, true] {
        let mut cells = original.cells().to_vec();
        if reverse {
            for c in &mut cells {
                c.swap(0, 1);
            }
        }
        let mesh = TetrahedralMesh::new(
            original.vertices_m().to_vec(),
            cells,
            Default::default(),
            || false,
        )
        .unwrap();
        let topo = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
        for slope in [0., 0.2] {
            let offset = [0.3, -0.7, 1.1];
            let q = affine_flows(&topo, offset, slope);
            let options = Options {
                absolute_balance_tolerance_m3_s: 1.,
                relative_balance_tolerance: 0.,
                ..Default::default()
            };
            let field = RtFaceVelocity::new(&topo, &q, options, || false).unwrap();
            assert_trace(&field, &q);
            for (i, ids) in mesh.cells().iter().enumerate() {
                for weights in [[0.25; 4], [0.1, 0.2, 0.3, 0.4]] {
                    let u = field.velocity_at_barycentric(i, weights).unwrap();
                    let mut p = [0.; 3];
                    for (&id, w) in ids.iter().zip(weights) {
                        let v = mesh.vertices_m()[id as usize];
                        for j in 0..3 {
                            p[j] += w * v[j];
                        }
                    }
                    for j in 0..3 {
                        assert!((u[j] - (offset[j] + slope * p[j])).abs() < 1e-11);
                    }
                    assert!((field.cells()[i].divergence_per_second - 3. * slope).abs() < 1e-10);
                }
            }
        }
    }
}
#[test]
fn corrected_projection_yields_continuous_face_flow_and_bounded_divergence() {
    let mesh = support::grid(3);
    let topo = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let velocity = support::velocity(&mesh, |p| [p.x * 3. + 0.2, p.y * 2., -p.z]);
    let bc = vec![BoundaryFlux::Correctable; mesh.boundary_faces().len()];
    let projection = topo
        .project(&velocity, &bc, Default::default(), || false)
        .unwrap();
    assert!(projection.diagnostics().iterations > 0);
    let field = RtFaceVelocity::from_projection(&projection, Options::default(), || false).unwrap();
    assert_trace(&field, projection.face_flows_m3_s());
    assert!(
        field.diagnostics().maximum_absolute_cell_balance_m3_s
            <= field.diagnostics().balance_tolerance_m3_s
    );
    for (i, c) in field.cells().iter().enumerate() {
        let qsum = c.outward_face_flows_m3_s.iter().sum::<f64>();
        assert!(
            (qsum - c.divergence_per_second * mesh.cell_geometry()[i].volume_m3()).abs() < 1e-14
        );
    }
}
#[test]
fn malformed_unbalanced_and_cancelled_inputs_are_rejected() {
    let mesh = support::grid(2);
    let topo = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let zero = vec![0.; topo.faces().len()];
    assert!(matches!(
        RtFaceVelocity::new(&topo, &zero, Options::default(), || true),
        Err(Error::Cancelled)
    ));
    assert!(
        RtFaceVelocity::new(&topo, &zero[..zero.len() - 1], Options::default(), || false).is_err()
    );
    let mut bad = zero.clone();
    bad[0] = f64::NAN;
    assert!(RtFaceVelocity::new(&topo, &bad, Options::default(), || false).is_err());
    bad[0] = 1.;
    assert!(RtFaceVelocity::new(&topo, &bad, Options::default(), || false).is_err());
    assert!(
        RtFaceVelocity::new(
            &topo,
            &zero,
            Options {
                maximum_cells: 1,
                ..Default::default()
            },
            || false
        )
        .is_err()
    );
    let field = RtFaceVelocity::new(&topo, &zero, Options::default(), || false).unwrap();
    for b in [[0.; 4], [-0.1, 0.4, 0.4, 0.3], [f64::NAN, 0., 0., 1.]] {
        assert!(field.velocity_at_barycentric(0, b).is_err());
    }
    assert!(
        field
            .velocity_at_barycentric(mesh.cells().len(), [0.25; 4])
            .is_err()
    );
}

#[test]
fn disconnected_components_are_checked_independently() {
    use hemo_geom::{Point3, Vector3};
    let points = [
        Point3::new(0., 0., 0.),
        Point3::new(1., 0., 0.),
        Point3::new(0., 1., 0.),
        Point3::new(0., 0., 1.),
    ];
    let mut vertices = points.to_vec();
    vertices.extend(points.map(|p| p + Vector3::new(3., 0., 0.)));
    let mesh = TetrahedralMesh::new(
        vertices,
        vec![[0, 1, 2, 3], [4, 5, 6, 7]],
        Default::default(),
        || false,
    )
    .unwrap();
    let topo = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let mut flows = vec![0.; topo.faces().len()];
    flows[topo.faces().iter().position(|f| f.owner == 0).unwrap()] = 1.;
    flows[topo.faces().iter().position(|f| f.owner == 1).unwrap()] = -1.;
    assert!(RtFaceVelocity::new(&topo, &flows, Options::default(), || false).is_err());
}
