#[allow(dead_code)]
mod support;

use hemo_core::{
    Error, Pressure,
    uom::si::{pressure::pascal, velocity::meter_per_second},
};
use hemo_fields::{
    VolumeFields,
    cut_transfer::{TransferLimits, transfer},
};
use hemo_geom::tetra_conforming_cut::{SelectedCutPlane, cut_mesh, cut_selected};
use support::{blood, grid, velocity};

#[test]
fn transferred_fields_recover_gradients_and_opposite_cap_flows() {
    let input = grid(3);
    let cut = cut_mesh(
        &input,
        [0.0093, 0., 0.],
        [1., 0., 0.],
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let source_velocity = velocity(&input, |p| [1. + 2. * p.x, -2. * p.y, 0.]);
    let source_pressure: Vec<_> = input
        .vertices_m()
        .iter()
        .map(|p| Pressure::new::<pascal>(100. + 3. * p.x))
        .collect();
    let mut cap_flows = Vec::new();
    for domain in [&cut.positive, &cut.negative] {
        let transferred = transfer(
            domain,
            &source_velocity,
            Some(&source_pressure),
            Default::default(),
            || false,
        )
        .unwrap();
        let fields = transferred
            .evaluate(blood(), Default::default(), || false)
            .unwrap();
        assert!(std::ptr::eq(fields.mesh(), domain.mesh()));
        for c in fields.cells() {
            for (i, row) in c.velocity_gradient_per_second.iter().enumerate() {
                for (j, &value) in row.iter().enumerate() {
                    let expected = if i == j && i == 0 {
                        2.
                    } else if i == j && i == 1 {
                        -2.
                    } else {
                        0.
                    };
                    assert!((value - expected).abs() < 1e-10);
                }
            }
        }
        let flow: f64 = domain
            .cap_faces()
            .iter()
            .map(|&i| fields.boundary()[i as usize].outward_flow_m3_s)
            .sum();
        cap_flows.push(flow);
        for &id in domain.cap_faces() {
            let p = fields.boundary()[id as usize].centroid_pressure_pa.unwrap();
            assert!((p - (100. + 3. * 0.0093)).abs() < 1e-12);
        }
        assert!(fields.diagnostics().divergence_theorem_residual_m3_s.abs() < 1e-16);
    }
    let expected = 0.004 * 0.004 * (1. + 2. * 0.0093);
    assert!((cap_flows[0] + expected).abs() < 1e-16);
    assert!((cap_flows[1] - expected).abs() < 1e-16);
}

#[test]
fn arbitrary_nodal_p1_fields_keep_source_cell_gradients() {
    let input = grid(3);
    let cut = cut_mesh(
        &input,
        [0.0093, 0., 0.],
        [1., 0., 0.],
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let source_velocity: Vec<_> = (0..input.vertices_m().len())
        .map(|i| {
            [
                ((i * 17 % 19) as f64) / 17.,
                ((i * 7 % 13) as f64) / 13.,
                ((i * 3 % 11) as f64) / 11.,
            ]
            .map(hemo_core::Velocity::new::<meter_per_second>)
        })
        .collect();
    let source_pressure: Vec<_> = (0..input.vertices_m().len())
        .map(|i| Pressure::new::<pascal>((i * 13 % 23) as f64))
        .collect();
    let source = VolumeFields::evaluate(
        &input,
        &source_velocity,
        None,
        blood(),
        Default::default(),
        || false,
    )
    .unwrap();
    for domain in [&cut.positive, &cut.negative] {
        let transferred = transfer(
            domain,
            &source_velocity,
            Some(&source_pressure),
            Default::default(),
            || false,
        )
        .unwrap();
        let fields = transferred
            .evaluate(blood(), Default::default(), || false)
            .unwrap();
        for (index, (child, &parent)) in
            fields.cells().iter().zip(domain.source_cells()).enumerate()
        {
            for i in 0..3 {
                for j in 0..3 {
                    let expected =
                        source.cells()[parent as usize].velocity_gradient_per_second[i][j];
                    let actual = child.velocity_gradient_per_second[i][j];
                    assert!((actual - expected).abs() <= 1e-8 * expected.abs().max(1.));
                }
            }
            let ids = input.cells()[parent as usize];
            let gradients = input.cell_geometry()[parent as usize].basis_gradients_per_meter();
            let origin = input.vertices_m()[ids[0] as usize];
            for &vertex in &domain.mesh().cells()[index] {
                let point = domain.mesh().vertices_m()[vertex as usize];
                let delta = point - origin;
                let expected = source_pressure[ids[0] as usize].value
                    + (1..4)
                        .map(|j| {
                            let dp = source_pressure[ids[j] as usize].value
                                - source_pressure[ids[0] as usize].value;
                            dp * (0..3).map(|k| gradients[j][k] * delta[k]).sum::<f64>()
                        })
                        .sum::<f64>();
                assert!(
                    (transferred.pressure().unwrap()[vertex as usize].value - expected).abs()
                        < 1e-10
                );
            }
        }
    }
}

#[test]
fn transfer_rejects_invalid_inputs_limits_and_cancellation() {
    let input = grid(3);
    let cut = cut_mesh(
        &input,
        [0.0093, 0., 0.],
        [1., 0., 0.],
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let source = velocity(&input, |_| [1., 0., 0.]);
    assert!(
        transfer(&cut.positive, &source, None, Default::default(), || false)
            .unwrap()
            .pressure()
            .is_none()
    );
    assert!(matches!(
        transfer(
            &cut.positive,
            &source[..source.len() - 1],
            None,
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let mut bad = source.clone();
    bad[0][0] = hemo_core::Velocity::new::<meter_per_second>(f64::NAN);
    assert!(matches!(
        transfer(&cut.positive, &bad, None, Default::default(), || false),
        Err(Error::InvalidInput(_))
    ));
    let mut pressure = vec![Pressure::new::<pascal>(1.); source.len()];
    assert!(matches!(
        transfer(
            &cut.positive,
            &source,
            Some(&pressure[..pressure.len() - 1]),
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    pressure[0] = Pressure::new::<pascal>(f64::NAN);
    assert!(matches!(
        transfer(
            &cut.positive,
            &source,
            Some(&pressure),
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        transfer(
            &cut.positive,
            &source,
            None,
            TransferLimits {
                maximum_output_vertices: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        transfer(&cut.positive, &source, None, Default::default(), || {
            calls.set(calls.get() + 1);
            calls.get() >= 3
        }),
        Err(Error::Cancelled)
    ));
}

#[test]
fn selected_section_transfer_has_matching_cap_pressure_and_opposite_flows() {
    use hemo_geom::{Point3, volume::TetrahedralMesh};
    use std::collections::BTreeMap;
    let mut ids = BTreeMap::new();
    let mut points = Vec::new();
    let mut cells = Vec::new();
    for x in 0..3 {
        for y in 0..3 {
            if x == 1 && y != 2 {
                continue;
            }
            for axes in [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ] {
                let mut xyz = [x, y, 0];
                let mut cell = [0; 4];
                for i in 0..4 {
                    if i > 0 {
                        xyz[axes[i - 1]] += 1;
                    }
                    let next = points.len() as u32;
                    cell[i] = *ids.entry(xyz).or_insert_with(|| {
                        points.push(Point3::new(xyz[0] as f64, xyz[1] as f64, xyz[2] as f64));
                        next
                    });
                }
                cells.push(cell);
            }
        }
    }
    let mesh = TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap();
    let wrapper = hemo_fields::disk_conforming_section::build(
        &mesh,
        SelectedCutPlane {
            origin_m: [0.5, 0.3, 0.5],
            normal: [0., 1., 0.],
            disk_radius_m: 0.8,
        },
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let cut = wrapper.cut();
    assert!(std::ptr::eq(wrapper.section().mesh(), &mesh));
    assert!(matches!(
        hemo_fields::disk_conforming_section::build(
            &mesh,
            SelectedCutPlane {
                origin_m: [1.5, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 2.0
            },
            Default::default(),
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput("disk section is not one connected cut"))
    ));
    assert!(matches!(
        hemo_fields::disk_conforming_section::build(
            &mesh,
            SelectedCutPlane {
                origin_m: [10., 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8
            },
            Default::default(),
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput("empty disk section"))
    ));
    assert!(matches!(
        hemo_fields::disk_conforming_section::build(
            &mesh,
            SelectedCutPlane {
                origin_m: [0.5, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8
            },
            Default::default(),
            Default::default(),
            || true
        ),
        Err(Error::Cancelled)
    ));
    let plane = SelectedCutPlane {
        origin_m: [0.5, 0.3, 0.5],
        normal: [0., 1., 0.],
        disk_radius_m: 0.8,
    };
    let reverse = hemo_fields::disk_conforming_section::build(
        &mesh,
        SelectedCutPlane {
            normal: [0., -1., 0.],
            ..plane
        },
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    assert_eq!(reverse.cut().selected_cells(), cut.selected_cells());
    assert!((reverse.section().area_m2() - wrapper.section().area_m2()).abs() < 1e-12);
    let mut limited = hemo_fields::disk_conforming_section::Limits::default();
    limited.selection.maximum_selected_cells = 1;
    assert!(matches!(
        hemo_fields::disk_conforming_section::build(
            &mesh,
            plane,
            Default::default(),
            limited,
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    let mut limited = hemo_fields::disk_conforming_section::Limits::default();
    limited.section.maximum_cells = 1;
    assert!(matches!(
        hemo_fields::disk_conforming_section::build(
            &mesh,
            plane,
            Default::default(),
            limited,
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    let mut limited = hemo_fields::disk_conforming_section::Limits::default();
    limited.cut.mesh.maximum_input_cells = 1;
    assert!(matches!(
        hemo_fields::disk_conforming_section::build(
            &mesh,
            plane,
            Default::default(),
            limited,
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        hemo_fields::disk_conforming_section::build(
            &mesh,
            SelectedCutPlane {
                disk_radius_m: 0.3,
                ..plane
            },
            Default::default(),
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let selected = hemo_fields::section_selection::select_disk_cells(
        &mesh,
        [0.5, 0.3, 0.5],
        [0., 1., 0.],
        0.8,
        1e-12,
        Default::default(),
        || false,
    )
    .unwrap();
    assert_eq!(cut.selected_cells(), selected);
    let v = velocity(&mesh, |_| [0., 2., 0.]);
    let p: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|q| Pressure::new::<pascal>(100. + 3. * q.x + 5. * q.y - 2. * q.z))
        .collect();
    let transfers: Vec<_> = cut
        .domains()
        .iter()
        .map(|domain| transfer(domain, &v, Some(&p), Default::default(), || false).unwrap())
        .collect();
    let fields: Vec<_> = transfers
        .iter()
        .map(|t| t.evaluate(blood(), Default::default(), || false).unwrap())
        .collect();
    let mut positive_flow = 0.;
    let mut negative_flow = 0.;
    for pair in cut.cap_pairs() {
        let a = fields[pair.positive.domain].boundary()[pair.positive.boundary_face as usize];
        let b = fields[pair.negative.domain].boundary()[pair.negative.boundary_face as usize];
        assert!((a.centroid_pressure_pa.unwrap() - b.centroid_pressure_pa.unwrap()).abs() < 1e-12);
        assert!((a.outward_flow_m3_s + b.outward_flow_m3_s).abs() < 1e-12);
        positive_flow += a.outward_flow_m3_s;
        negative_flow += b.outward_flow_m3_s;
    }
    assert!((positive_flow + 2.).abs() < 1e-12);
    assert!((negative_flow - 2.).abs() < 1e-12);
    let labels = hemo_geom::tetra_cut_labels::transfer(
        &mesh,
        cut,
        &vec![hemo_geom::voxel_links::FaceLabel::Wall; mesh.boundary_faces().len()],
        &[],
        hemo_geom::tetra_cut_labels::CapPorts {
            positive: 40,
            negative: 41,
        },
        Default::default(),
        || false,
    )
    .unwrap();
    let mut cap_observations = Vec::new();
    use hemo_fields::ports::{BoundaryPartition, PortLimits};
    assert!(matches!(
        BoundaryPartition::from_cut_labels(
            &labels,
            cut.domains().len(),
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        BoundaryPartition::from_cut_labels(
            &labels,
            0,
            PortLimits {
                maximum_boundary_faces: 0,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        BoundaryPartition::from_cut_labels(&labels, 0, Default::default(), || true),
        Err(Error::Cancelled)
    ));
    for (i, transferred) in transfers.iter().enumerate() {
        let partition =
            BoundaryPartition::from_cut_labels(&labels, i, Default::default(), || false).unwrap();
        let observation = partition
            .observe(
                transferred.velocity(),
                transferred.pressure().unwrap(),
                || false,
            )
            .unwrap();
        cap_observations.extend_from_slice(observation.ports());
    }
    cap_observations.sort_by_key(|p| p.id);
    assert_eq!(cap_observations.len(), 2);
    for (p, id, flow) in cap_observations
        .iter()
        .zip([40, 41])
        .zip([-2., 2.])
        .map(|((p, id), flow)| (p, id, flow))
    {
        assert_eq!(p.id, id);
        assert!((p.area_m2 - 1.).abs() < 1e-12);
        assert!((p.outward_flow_m3_s - flow).abs() < 1e-12);
        assert!((p.area_mean_pressure_pa - 102.).abs() < 1e-12);
        assert!((p.outward_pressure_power_w - 102. * flow).abs() < 1e-10);
    }
    let section_observation = wrapper.section().observe(&v, &p, || false).unwrap();
    assert!((section_observation.area_m2 - cap_observations[1].area_m2).abs() < 1e-12);
    assert!(
        (section_observation.signed_flow_m3_s - cap_observations[1].outward_flow_m3_s).abs()
            < 1e-12
    );
    assert!(
        (section_observation.mean_pressure_pa - cap_observations[1].area_mean_pressure_pa).abs()
            < 1e-12
    );
    assert!(
        (section_observation.signed_pressure_power_w
            - cap_observations[1].outward_pressure_power_w)
            .abs()
            < 1e-10
    );
    // Independent nodal values create piecewise-linear, nonuniform fields;
    // pressure power is quadratic on each section polygon.
    let arbitrary_v: Vec<_> = mesh
        .vertices_m()
        .iter()
        .enumerate()
        .map(|(i, _)| {
            [0., (i * 17 % 23) as f64 / 7. - 1., 0.]
                .map(hemo_core::Velocity::new::<meter_per_second>)
        })
        .collect();
    let arbitrary_p: Vec<_> = mesh
        .vertices_m()
        .iter()
        .enumerate()
        .map(|(i, _)| Pressure::new::<pascal>(70. + (i * 11 % 29) as f64))
        .collect();
    let source_observation = wrapper
        .section()
        .observe(&arbitrary_v, &arbitrary_p, || false)
        .unwrap();
    for (i, domain) in cut.domains().iter().enumerate() {
        let transferred = transfer(
            domain,
            &arbitrary_v,
            Some(&arbitrary_p),
            Default::default(),
            || false,
        )
        .unwrap();
        let partition =
            BoundaryPartition::from_cut_labels(&labels, i, Default::default(), || false).unwrap();
        let observation = partition
            .observe(
                transferred.velocity(),
                transferred.pressure().unwrap(),
                || false,
            )
            .unwrap();
        for cap in observation.ports() {
            let sign = if cap.id == 40 { -1. } else { 1. };
            assert!((cap.area_m2 - source_observation.area_m2).abs() < 1e-12);
            assert!(
                (cap.outward_flow_m3_s - sign * source_observation.signed_flow_m3_s).abs() < 1e-12
            );
            assert!(
                (cap.area_mean_pressure_pa - source_observation.mean_pressure_pa).abs() < 1e-12
            );
            assert!(
                (cap.outward_pressure_power_w - sign * source_observation.signed_pressure_power_w)
                    .abs()
                    < 1e-10
            );
        }
    }
    // Continue the still-connected domain through a second, independently
    // selected cut and transfer both labels and fields a second time.
    let (right, second_seed) = cut
        .domains()
        .iter()
        .enumerate()
        .find_map(|(i, d)| {
            d.mesh()
                .cells()
                .iter()
                .position(|cell| {
                    let p = cell.map(|v| d.mesh().vertices_m()[v as usize]);
                    p.iter().all(|v| v.x >= 2.)
                        && p.iter().any(|v| v.y < 0.3)
                        && p.iter().any(|v| v.y > 0.3)
                })
                .map(|seed| (i, seed as u32))
        })
        .unwrap();
    let intermediate = cut.domains()[right].mesh();
    let second = cut_selected(
        intermediate,
        SelectedCutPlane {
            origin_m: [2.5, 0.3, 0.5],
            normal: [0., 1., 0.],
            disk_radius_m: 0.8,
        },
        second_seed,
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let second_labels = hemo_geom::tetra_cut_labels::transfer(
        intermediate,
        &second,
        &labels.domains()[right],
        &[40, 41],
        hemo_geom::tetra_cut_labels::CapPorts {
            positive: 42,
            negative: 43,
        },
        Default::default(),
        || false,
    )
    .unwrap();
    let mut seen = Vec::new();
    for (i, domain) in second.domains().iter().enumerate() {
        let twice = transfer(
            domain,
            transfers[right].velocity(),
            transfers[right].pressure(),
            Default::default(),
            || false,
        )
        .unwrap();
        let partition =
            BoundaryPartition::from_cut_labels(&second_labels, i, Default::default(), || false)
                .unwrap();
        let observation = partition
            .observe(twice.velocity(), twice.pressure().unwrap(), || false)
            .unwrap();
        for port in observation.ports() {
            let expected = match port.id {
                40 | 42 => -2.,
                41 | 43 => 2.,
                _ => panic!("unexpected port"),
            };
            assert!((port.outward_flow_m3_s - expected).abs() < 1e-12);
            let expected_pressure = if port.id >= 42 { 108. } else { 102. };
            assert!((port.area_mean_pressure_pa - expected_pressure).abs() < 1e-12);
            seen.push(port.id);
        }
    }
    seen.sort_unstable();
    assert_eq!(seen.iter().filter(|&&id| id == 42 || id == 43).count(), 2);
    assert_eq!(seen.iter().filter(|&&id| id == 40 || id == 41).count(), 1);
    for f in fields {
        assert!(f.diagnostics().divergence_theorem_residual_m3_s.abs() < 1e-12);
    }
}
