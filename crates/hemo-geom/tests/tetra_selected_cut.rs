use std::collections::BTreeMap;

use hemo_core::Error;
use hemo_geom::{
    Point3,
    tetra_conforming_cut::{
        BoundarySource, CutDomain, SelectedCutLimits, SelectedCutPlane, VertexSource, cut_selected,
    },
    tetra_cut_labels::{self, Limits as LabelLimits},
    volume::TetrahedralMesh,
    voxel_links::FaceLabel,
};

fn voxels(ring: bool, moved: Option<(usize, usize, usize, f64)>) -> TetrahedralMesh {
    let mut ids = BTreeMap::new();
    let mut points = Vec::new();
    let mut cells = Vec::new();
    for x in 0..3 {
        for y in 0..3 {
            if if ring {
                x == 1 && y == 1
            } else {
                x == 1 && y != 2
            } {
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
                let mut t = [0; 4];
                for slot in 0..4 {
                    if slot > 0 {
                        xyz[axes[slot - 1]] += 1;
                    }
                    let next = points.len() as u32;
                    t[slot] = *ids.entry(xyz).or_insert_with(|| {
                        let y_value = match moved {
                            Some((mx, my, mz, value)) if xyz == [mx, my, mz] => value,
                            _ => xyz[1] as f64,
                        };
                        points.push(Point3::new(xyz[0] as f64, y_value, xyz[2] as f64));
                        next
                    });
                }
                cells.push(t);
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}

fn seed(mesh: &TetrahedralMesh, y: f64, arm: usize, touching: bool) -> u32 {
    mesh.cells()
        .iter()
        .enumerate()
        .find(|(_, c)| {
            let p = c.map(|i| mesh.vertices_m()[i as usize]);
            p.iter()
                .all(|v| if arm == 0 { v.x <= 1. } else { v.x >= 2. })
                && p.iter().any(|v| v.y < y - 1e-12)
                && p.iter().any(|v| v.y > y + 1e-12)
                && (!touching || p.iter().any(|v| (v.y - y).abs() <= 1e-12))
        })
        .unwrap()
        .0 as u32
}

fn volume(domain: &CutDomain<'_>) -> f64 {
    domain
        .mesh()
        .cell_geometry()
        .iter()
        .map(|g| g.volume_m3())
        .sum()
}

fn validate(input: &TetrahedralMesh, domains: &[CutDomain<'_>]) {
    let mut parent_volume = vec![0.; input.cells().len()];
    let mut boundary = vec![0.; input.boundary_faces().len()];
    let values: Vec<_> = input
        .vertices_m()
        .iter()
        .enumerate()
        .map(|(i, _)| (i * 17 % 23) as f64)
        .collect();
    let mut integral = vec![0.; input.cells().len()];
    for d in domains {
        let nodal: Vec<_> = d
            .vertex_sources()
            .iter()
            .map(|source| match *source {
                VertexSource::Original(v) => values[v as usize],
                VertexSource::Edge { vertices, fraction } => {
                    values[vertices[0] as usize] * (1. - fraction)
                        + values[vertices[1] as usize] * fraction
                }
                VertexSource::CellInterior { cell, weights } => input.cells()[cell as usize]
                    .iter()
                    .zip(weights)
                    .map(|(&v, w)| values[v as usize] * w)
                    .sum(),
            })
            .collect();
        for (i, (cell, g)) in d
            .mesh()
            .cells()
            .iter()
            .zip(d.mesh().cell_geometry())
            .enumerate()
        {
            let parent = d.source_cells()[i] as usize;
            parent_volume[parent] += g.volume_m3();
            integral[parent] +=
                g.volume_m3() * cell.iter().map(|&v| nodal[v as usize]).sum::<f64>() / 4.;
        }
        for (face, source) in d.mesh().boundary_faces().iter().zip(d.boundary_sources()) {
            if let BoundarySource::OriginalFace(id) = source {
                boundary[*id as usize] += face.area_m2();
            }
        }
    }
    for (i, cell) in input.cells().iter().enumerate() {
        let v = input.cell_geometry()[i].volume_m3();
        assert!((parent_volume[i] - v).abs() < 1e-12);
        assert!(
            (integral[i] - v * cell.iter().map(|&id| values[id as usize]).sum::<f64>() / 4.).abs()
                < 1e-11
        );
    }
    for (a, f) in boundary.iter().zip(input.boundary_faces()) {
        assert!((a - f.area_m2()).abs() < 1e-12);
    }
}

#[test]
fn selects_one_arm_and_preserves_the_other() {
    let mesh = voxels(false, None);
    for arm in 0..2 {
        let center = if arm == 0 { 0.5 } else { 2.5 };
        let result = cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [center, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8,
            },
            seed(&mesh, 0.3, arm, false),
            Default::default(),
            Default::default(),
            || false,
        )
        .unwrap();
        assert_eq!(result.domains().len(), 2);
        assert!(!result.cap_pairs().is_empty());
        let mut vols: Vec<_> = result.domains().iter().map(volume).collect();
        vols.sort_by(f64::total_cmp);
        assert!((vols[0] - 0.3).abs() < 1e-12 && (vols[1] - 6.7).abs() < 1e-12);
        validate(&mesh, result.domains());
        let mut area = 0.;
        for pair in result.cap_pairs() {
            assert_ne!(pair.positive.domain, pair.negative.domain);
            let a = &result.domains()[pair.positive.domain]
                .mesh()
                .boundary_faces()[pair.positive.boundary_face as usize];
            let b = &result.domains()[pair.negative.domain]
                .mesh()
                .boundary_faces()[pair.negative.boundary_face as usize];
            assert!((a.area_m2() - b.area_m2()).abs() < 1e-14);
            assert!((a.outward_normal()[1] + 1.).abs() < 1e-14);
            assert!((b.outward_normal()[1] - 1.).abs() < 1e-14);
            let mut a_points = a.vertices().map(|v| {
                let p = result.domains()[pair.positive.domain].mesh().vertices_m()[v as usize];
                [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
            });
            let mut b_points = b.vertices().map(|v| {
                let p = result.domains()[pair.negative.domain].mesh().vertices_m()[v as usize];
                [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
            });
            a_points.sort_unstable();
            b_points.sort_unstable();
            assert_eq!(a_points, b_points);
            area += a.area_m2();
        }
        assert!((area - 1.).abs() < 1e-12);
        for &selected in result.selected_cells() {
            assert!(
                mesh.cells()[selected as usize]
                    .iter()
                    .all(|&v| if arm == 0 {
                        mesh.vertices_m()[v as usize].x <= 1.
                    } else {
                        mesh.vertices_m()[v as usize].x >= 2.
                    })
            );
        }
        for (i, cell) in mesh.cells().iter().enumerate() {
            let opposite = cell.iter().all(|&v| {
                if arm == 0 {
                    mesh.vertices_m()[v as usize].x >= 2.
                } else {
                    mesh.vertices_m()[v as usize].x <= 1.
                }
            });
            if opposite {
                assert_eq!(
                    result
                        .domains()
                        .iter()
                        .flat_map(|d| d.source_cells())
                        .filter(|&&p| p as usize == i)
                        .count(),
                    1
                );
            }
        }
        let repeat = cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [center, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8,
            },
            seed(&mesh, 0.3, arm, false),
            Default::default(),
            Default::default(),
            || false,
        )
        .unwrap();
        assert_eq!(result.selected_cells(), repeat.selected_cells());
        assert_eq!(result.cap_pairs(), repeat.cap_pairs());
        for (a, b) in result.domains().iter().zip(repeat.domains()) {
            assert_eq!(a.mesh().cells(), b.mesh().cells());
            assert_eq!(a.mesh().vertices_m(), b.mesh().vertices_m());
        }
        let other_seed = *result.selected_cells().last().unwrap();
        let same_section = cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [center, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8,
            },
            other_seed,
            Default::default(),
            Default::default(),
            || false,
        )
        .unwrap();
        assert_eq!(result.selected_cells(), same_section.selected_cells());
        assert_eq!(result.cap_pairs(), same_section.cap_pairs());
        let reversed = cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [center, 0.3, 0.5],
                normal: [0., -1., 0.],
                disk_radius_m: 0.8,
            },
            seed(&mesh, 0.3, arm, false),
            Default::default(),
            Default::default(),
            || false,
        )
        .unwrap();
        assert_eq!(result.selected_cells(), reversed.selected_cells());
        validate(&mesh, reversed.domains());
        let mut reversed_volumes: Vec<_> = reversed.domains().iter().map(volume).collect();
        reversed_volumes.sort_by(f64::total_cmp);
        for (a, b) in vols.iter().zip(reversed_volumes) {
            assert!((a - b).abs() < 1e-12);
        }
    }
}

#[test]
fn labels_survive_two_independent_cuts_and_match_port_graph() {
    let mesh = voxels(false, None);
    let labels: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .map(|(i, _)| {
            if i % 5 == 0 {
                FaceLabel::Port(10)
            } else if i % 7 == 0 {
                FaceLabel::Port(11)
            } else {
                FaceLabel::Wall
            }
        })
        .collect();
    let first = cut_selected(
        &mesh,
        SelectedCutPlane {
            origin_m: [0.5, 0.3, 0.5],
            normal: [0., 1., 0.],
            disk_radius_m: 0.8,
        },
        seed(&mesh, 0.3, 0, false),
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let first_labels = tetra_cut_labels::transfer(
        &mesh,
        &first,
        &labels,
        &[10, 11],
        tetra_cut_labels::CapPorts {
            positive: 20,
            negative: 21,
        },
        Default::default(),
        || false,
    )
    .unwrap();
    assert!(std::ptr::eq(first_labels.cut(), &first));
    for pair in first.cap_pairs() {
        assert_eq!(
            first_labels.domains()[pair.positive.domain][pair.positive.boundary_face as usize],
            FaceLabel::Port(20)
        );
        assert_eq!(
            first_labels.domains()[pair.negative.domain][pair.negative.boundary_face as usize],
            FaceLabel::Port(21)
        );
    }
    let right = first
        .domains()
        .iter()
        .position(|d| {
            d.mesh().cells().iter().any(|cell| {
                let p = cell.map(|v| d.mesh().vertices_m()[v as usize]);
                p.iter().all(|v| v.x >= 2.)
                    && p.iter().any(|v| v.y < 0.3)
                    && p.iter().any(|v| v.y > 0.3)
            })
        })
        .unwrap();
    let input = first.domains()[right].mesh();
    let second = cut_selected(
        input,
        SelectedCutPlane {
            origin_m: [2.5, 0.3, 0.5],
            normal: [0., 1., 0.],
            disk_radius_m: 0.8,
        },
        seed(input, 0.3, 1, false),
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let second_labels = tetra_cut_labels::transfer(
        input,
        &second,
        &first_labels.domains()[right],
        &[10, 11, 20, 21],
        tetra_cut_labels::CapPorts {
            positive: 30,
            negative: 31,
        },
        Default::default(),
        || false,
    )
    .unwrap();
    let mut original_area = [0.; 3];
    for (face, label) in mesh.boundary_faces().iter().zip(&labels) {
        let index = match label {
            FaceLabel::Wall => 0,
            FaceLabel::Port(10) => 1,
            FaceLabel::Port(11) => 2,
            _ => unreachable!(),
        };
        original_area[index] += face.area_m2();
    }
    let mut area = [0.; 7];
    let mut observe = |m: &TetrahedralMesh, ls: &[FaceLabel]| {
        hemo_geom::tetra_port_graph::analyze(
            m,
            ls,
            &[10, 11, 20, 21, 30, 31],
            Default::default(),
            || false,
        )
        .unwrap();
        for (face, label) in m.boundary_faces().iter().zip(ls) {
            let index = match label {
                FaceLabel::Wall => 0,
                FaceLabel::Port(10) => 1,
                FaceLabel::Port(11) => 2,
                FaceLabel::Port(20) => 3,
                FaceLabel::Port(21) => 4,
                FaceLabel::Port(30) => 5,
                FaceLabel::Port(31) => 6,
                _ => panic!("unexpected face label"),
            };
            area[index] += face.area_m2();
        }
    };
    for (i, domain) in first.domains().iter().enumerate() {
        if i != right {
            observe(domain.mesh(), &first_labels.domains()[i]);
        }
    }
    for (domain, labels) in second.domains().iter().zip(second_labels.domains()) {
        observe(domain.mesh(), labels);
    }
    for i in 0..3 {
        assert!((area[i] - original_area[i]).abs() < 1e-12);
    }
    for a in &area[3..] {
        assert!((*a - 1.).abs() < 1e-12);
    }
}

#[test]
fn label_transfer_rejects_ambiguous_inputs_limits_and_cancellation() {
    use std::cell::Cell;
    let mesh = voxels(false, None);
    let other = voxels(false, None);
    let cut = cut_selected(
        &mesh,
        SelectedCutPlane {
            origin_m: [0.5, 0.3, 0.5],
            normal: [0., 1., 0.],
            disk_radius_m: 0.8,
        },
        seed(&mesh, 0.3, 0, false),
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let labels = vec![FaceLabel::Wall; mesh.boundary_faces().len()];
    let run = |source: &TetrahedralMesh, labels: &[FaceLabel], declared: &[u32], a, b, limits| {
        tetra_cut_labels::transfer(
            source,
            &cut,
            labels,
            declared,
            tetra_cut_labels::CapPorts {
                positive: a,
                negative: b,
            },
            limits,
            || false,
        )
    };
    assert!(matches!(
        run(&other, &labels, &[], 20, 21, LabelLimits::default()),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        run(&mesh, &labels[1..], &[], 20, 21, LabelLimits::default()),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        run(&mesh, &labels, &[1, 1], 20, 21, LabelLimits::default()),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        run(&mesh, &labels, &[20], 20, 21, LabelLimits::default()),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        run(&mesh, &labels, &[], 20, 20, LabelLimits::default()),
        Err(Error::InvalidInput(_))
    ));
    let mut invalid = labels.clone();
    invalid[0] = FaceLabel::Unspecified;
    assert!(matches!(
        run(&mesh, &invalid, &[], 20, 21, LabelLimits::default()),
        Err(Error::InvalidInput(_))
    ));
    invalid[0] = FaceLabel::Port(1);
    assert!(matches!(
        run(&mesh, &invalid, &[], 20, 21, LabelLimits::default()),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        run(
            &mesh,
            &labels,
            &[],
            20,
            21,
            LabelLimits {
                maximum_source_faces: 1,
                ..Default::default()
            }
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        run(
            &mesh,
            &labels,
            &[],
            20,
            21,
            LabelLimits {
                maximum_output_faces: 1,
                ..Default::default()
            }
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        run(
            &mesh,
            &labels,
            &[1, 2],
            20,
            21,
            LabelLimits {
                maximum_port_ids: 1,
                ..Default::default()
            }
        ),
        Err(Error::ResourceLimit(_))
    ));
    let calls = Cell::new(0);
    assert!(matches!(
        tetra_cut_labels::transfer(
            &mesh,
            &cut,
            &labels,
            &[],
            tetra_cut_labels::CapPorts {
                positive: 20,
                negative: 21
            },
            Default::default(),
            || {
                calls.set(calls.get() + 1);
                calls.get() >= 3
            }
        ),
        Err(Error::Cancelled)
    ));
}

#[test]
fn rejects_disk_truncation_limits_and_nonseparating_cut() {
    let mesh = voxels(false, None);
    let s = seed(&mesh, 0.3, 0, false);
    assert!(matches!(
        cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [0.5, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8
            },
            u32::MAX,
            Default::default(),
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [0.5, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.4
            },
            s,
            Default::default(),
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [0.5, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8
            },
            s,
            Default::default(),
            SelectedCutLimits {
                maximum_domains: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [0.5, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8
            },
            s,
            Default::default(),
            SelectedCutLimits {
                maximum_face_records: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [0.5, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8
            },
            s,
            Default::default(),
            SelectedCutLimits {
                maximum_total_output_vertices: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [0.5, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8
            },
            s,
            Default::default(),
            SelectedCutLimits {
                maximum_total_output_cells: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [0.5, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8
            },
            s,
            Default::default(),
            Default::default(),
            || true
        ),
        Err(Error::Cancelled)
    ));
    let calls = std::cell::Cell::new(0);
    let input_cells = mesh.cells().to_vec();
    assert!(matches!(
        cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [0.5, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8
            },
            s,
            Default::default(),
            Default::default(),
            || {
                calls.set(calls.get() + 1);
                calls.get() >= 8
            }
        ),
        Err(Error::Cancelled)
    ));
    assert!(calls.get() >= 8);
    assert_eq!(mesh.cells(), input_cells);
    let ring = voxels(true, None);
    let s = seed(&ring, 1.3, 0, false);
    assert!(matches!(
        cut_selected(
            &ring,
            SelectedCutPlane {
                origin_m: [0.5, 1.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8
            },
            s,
            Default::default(),
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput("selected cut is nonseparating"))
    ));
}

#[test]
fn untouched_disconnected_components_are_returned() {
    let p = [
        [0., 0., 0.],
        [1., 0., 0.],
        [1., 1., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [1., 0., 1.],
        [1., 1., 1.],
        [0., 1., 1.],
    ];
    let cells = [
        [0, 1, 2, 6],
        [0, 2, 3, 6],
        [0, 3, 7, 6],
        [0, 7, 4, 6],
        [0, 4, 5, 6],
        [0, 5, 1, 6],
    ];
    let mut points: Vec<_> = p.iter().map(|q| Point3::new(q[0], q[1], q[2])).collect();
    points.extend(p.iter().map(|q| Point3::new(q[0] + 3., q[1], q[2])));
    let mut all = cells.to_vec();
    all.extend(cells.iter().map(|c| c.map(|v| v + 8)));
    let mesh = TetrahedralMesh::new(points, all, Default::default(), || false).unwrap();
    let s = seed(&mesh, 0.3, 0, false);
    let result = cut_selected(
        &mesh,
        SelectedCutPlane {
            origin_m: [0.5, 0.3, 0.5],
            normal: [0., 1., 0.],
            disk_radius_m: 0.8,
        },
        s,
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    assert_eq!(result.domains().len(), 3);
    let unaffected = result
        .domains()
        .iter()
        .find(|d| d.cap_faces().is_empty())
        .unwrap();
    assert_eq!(unaffected.source_cells().len(), 6);
    assert!(unaffected.source_cells().iter().all(|id| *id >= 6));
    assert!((volume(unaffected) - 1.).abs() < 1e-12);
    validate(&mesh, result.domains());
}

#[test]
fn unrelated_vertex_contact_is_not_cut_but_selected_contact_is_rejected() {
    let mesh = voxels(false, Some((3, 0, 0, 0.3)));
    let result = cut_selected(
        &mesh,
        SelectedCutPlane {
            origin_m: [0.5, 0.3, 0.5],
            normal: [0., 1., 0.],
            disk_radius_m: 0.8,
        },
        seed(&mesh, 0.3, 0, false),
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    validate(&mesh, result.domains());
    let mesh = voxels(false, Some((1, 0, 0, 0.3)));
    let s = seed(&mesh, 0.3, 0, true);
    assert!(matches!(
        cut_selected(
            &mesh,
            SelectedCutPlane {
                origin_m: [0.5, 0.3, 0.5],
                normal: [0., 1., 0.],
                disk_radius_m: 0.8
            },
            s,
            Default::default(),
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput("selected cut touches vertex"))
    ));
}
